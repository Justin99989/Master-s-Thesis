#ifndef PEXIT_ANALYSIS_H
#define PEXIT_ANALYSIS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "header.h"
#include "pexit_utils.h"

// =====================================================================================
// --- P-EXIT 分析核心函式宣告 ---
// =====================================================================================
bool run_pexit_analysis(double EbN0_db, double code_rate, const int *const *H_BG, int m_bg_total, int n_bg_total, int m_bg_active, int max_iter, double (*trajectory_out)[3]);

// =====================================================================================
// --- 核心函式實現 ---
// =====================================================================================

/**
 * @brief [通用 PEXIT 版本] 執行 P-EXIT 分析，使用帶有權重 b_ij 的通用公式。
 * @details 此版本嚴格遵循論文中的 PEXIT 公式，將基圖矩陣 H_BG 中的值視為邊的權重 (b_ij)，
 *          能夠分析更廣泛的、包含多重邊的原模圖。
 */
bool run_pexit_analysis(double EbN0_db, double code_rate, const int *const *H_BG, int m_bg_total, int n_bg_total, int m_bg_active, int max_iter, double (*trajectory_out)[3])
{
    // --- 1. 初始化 ---
    if (!H_BG || m_bg_active <= 0 || n_bg_total <= 0 || m_bg_active > m_bg_total)
        return false;

    const double EbN0_linear = pow(10.0, EbN0_db / 10.0);
    const double sigma_ch_sq = 8.0 * code_rate * EbN0_linear;

    double (*I_Ev)[n_bg_total] = (double (*)[n_bg_total])malloc(sizeof(double[m_bg_total][n_bg_total]));
    double (*I_Ec)[n_bg_total] = (double (*)[n_bg_total])malloc(sizeof(double[m_bg_total][n_bg_total]));
    if (!I_Ev || !I_Ec)
    {
        free(I_Ev);
        free(I_Ec);
        return false;
    }

    for (int i = 0; i < m_bg_total; ++i)
    {
        for (int j = 0; j < n_bg_total; ++j)
        {
            I_Ev[i][j] = 0.0;
            I_Ec[i][j] = 0.0;
        }
    }
    if (trajectory_out)
    {
        trajectory_out[0][0] = 0.0;
        trajectory_out[0][1] = 0.0;
        trajectory_out[0][2] = 0.0;
    }

    int kb = (n_bg_total == BG1_COLS) ? 22 : 10;

    // --- 2. 迭代解碼主迴圈 ---
    for (int iter = 1; iter <= max_iter; ++iter)
    {
        // --- 步驟 2A: 變數節點更新 (V2C) ---
        for (int i = 0; i < m_bg_active; ++i)
        {
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG[i][j];
                if (b_ij == 0)
                    continue; // H_BG 中的 0 代表無連接

                double sigma_sq_sum_extrinsic = 0.0;
                // 累加來自其他校驗節點 s (s≠i) 的方差貢獻
                for (int s = 0; s < m_bg_active; ++s)
                {
                    if (s == i)
                        continue;
                    int b_sj = H_BG[s][j];
                    if (b_sj > 0)
                    {
                        const double I_av = mi_clip(I_Ec[s][j]);
                        const double s_v = J_inv_from_I(I_av);
                        sigma_sq_sum_extrinsic += (double)b_sj * s_v * s_v;
                    }
                }

                if (b_ij > 1)
                {
                    const double I_av_internal = mi_clip(I_Ec[i][j]);
                    const double s_v_internal = J_inv_from_I(I_av_internal);
                    sigma_sq_sum_extrinsic += (double)(b_ij - 1) * s_v_internal * s_v_internal;
                }

                const bool punctured = (j < 2);
                const double sigma_sq_ch_eff = punctured ? 0.0 : sigma_ch_sq;
                const double total_variance = sigma_sq_sum_extrinsic + sigma_sq_ch_eff;
                I_Ev[i][j] = J_from_sigma(sqrt(fmax(0.0, total_variance)));
            }
        }

        // --- 步驟 2B: 校驗節點更新 (C2V) ---
        for (int i = 0; i < m_bg_active; ++i)
        {
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG[i][j];
                if (b_ij == 0)
                    continue;

                double sigma_sq_sum_extrinsic = 0.0;
                // 累加來自其他變數節點 s (s≠j) 的方差貢獻
                for (int s = 0; s < n_bg_total; ++s)
                {
                    if (s == j)
                        continue;
                    int b_is = H_BG[i][s];
                    if (b_is > 0)
                    {
                        const double I_ac = mi_clip(I_Ev[i][s]);
                        const double one_minus_Iac = mi_clip(1.0 - I_ac);
                        const double s_v = J_inv_from_I(one_minus_Iac);
                        sigma_sq_sum_extrinsic += (double)b_is * s_v * s_v;
                    }
                }

                if (b_ij > 1)
                {
                    const double I_ac_internal = mi_clip(I_Ev[i][j]);
                    const double one_minus_Iac_internal = mi_clip(1.0 - I_ac_internal);
                    const double s_v_internal = J_inv_from_I(one_minus_Iac_internal);
                    sigma_sq_sum_extrinsic += (double)(b_ij - 1) * s_v_internal * s_v_internal;
                }

                I_Ec[i][j] = 1.0 - J_from_sigma(sqrt(fmax(0.0, sigma_sq_sum_extrinsic)));
            }
        }

        // --- 步驟 2C & 2D: I_APP 計算、收斂判斷、軌跡記錄  ---
        bool all_nodes_converged = true;
        double avg_I_APP_iter = 0.0;
        long nodes_to_check_count = 0;

        for (int j = 0; j < n_bg_total; ++j)
        {
            bool is_node_active = false;
            if (j >= 2 && j < kb)
            {
                is_node_active = true;
            }
            else if (j >= kb)
            {
                for (int i = 0; i < m_bg_active; ++i)
                {
                    if (H_BG[i][j] > 0)
                    {
                        is_node_active = true;
                        break;
                    }
                }
            }
            if (!is_node_active)
                continue;

            nodes_to_check_count++;

            double sigma_sq_sum_from_checks = 0.0;
            for (int i = 0; i < m_bg_active; ++i)
            {
                int b_ij = H_BG[i][j];
                if (b_ij > 0)
                {
                    const double I_av = mi_clip(I_Ec[i][j]);
                    const double s_v = J_inv_from_I(I_av);
                    sigma_sq_sum_from_checks += (double)b_ij * s_v * s_v;
                }
            }
            const bool punctured = (j < 2);
            const double sigma_sq_ch_eff = punctured ? 0.0 : sigma_ch_sq;
            const double total_variance = fmax(0.0, sigma_sq_sum_from_checks + sigma_sq_ch_eff);
            const double I_APP = J_from_sigma(sqrt(total_variance));

            avg_I_APP_iter += I_APP;

            if (I_APP < (1.0 - 1e-7))
            {
                all_nodes_converged = false;
            }
        }

        if (trajectory_out)
        {
            double avg_I_Ev = 0.0, avg_I_Ec = 0.0;
            long total_edge_count = 0;
            for (int i = 0; i < m_bg_active; ++i)
            {
                for (int j = 0; j < n_bg_total; ++j)
                {
                    if (H_BG[i][j] > 0)
                    {
                        avg_I_Ev += I_Ev[i][j];
                        avg_I_Ec += I_Ec[i][j];
                        total_edge_count++;
                    }
                }
            }
            trajectory_out[iter][0] = total_edge_count > 0 ? avg_I_Ev / total_edge_count : 0;
            trajectory_out[iter][1] = total_edge_count > 0 ? avg_I_Ec / total_edge_count : 0;
            trajectory_out[iter][2] = nodes_to_check_count > 0 ? avg_I_APP_iter / nodes_to_check_count : 0;
        }

        if (all_nodes_converged)
        {
            free(I_Ev);
            free(I_Ec);
            return true;
        }
    }

    free(I_Ev);
    free(I_Ec);
    return false;
}

#endif