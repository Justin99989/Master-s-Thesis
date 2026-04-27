#ifndef PEXIT_ANALYSIS_256_H
#define PEXIT_ANALYSIS_256_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "header.h"
#include "pexit_utils.h"

// =====================================================================
// Row-by-Row Layered PEXIT Analysis (256 Optimized & Corrected)
// =====================================================================

/**
 * @brief 執行分層 PEXIT 分析
 *
 * 修改說明：已同步 pexit_analysis.h 的 V2C/C2V 核心運算邏輯，
 * 確保平行邊 (Parallel edges) 的權重權重計算正確。
 */
bool run_layered_pexit_analysis(const double *I_ch_base,
                                const int *const *H_BG_topo,
                                int m_bg_total, int n_bg_total, int m_bg_active,
                                const double *channel_scales,
                                int max_iter,
                                double (*trajectory_out)[3])
{
    // --- 基本檢查 ---
    if (!I_ch_base || !H_BG_topo || m_bg_active <= 0 || n_bg_total <= 0 || m_bg_active > m_bg_total || !channel_scales)
        return false;

    // --- 分配記憶體 ---
    double (*I_Ev)[n_bg_total] = (double (*)[n_bg_total])malloc(sizeof(double[m_bg_total][n_bg_total]));
    double (*I_Ec)[n_bg_total] = (double (*)[n_bg_total])malloc(sizeof(double[m_bg_total][n_bg_total]));
    double *var_ch_eq = (double *)malloc(n_bg_total * sizeof(double));

    if (!I_Ev || !I_Ec || !var_ch_eq)
    {
        if (I_Ev)
            free(I_Ev);
        if (I_Ec)
            free(I_Ec);
        if (var_ch_eq)
            free(var_ch_eq);
        fprintf(stderr, "[ERROR][PEXIT] Memory allocation failed.\n");
        return false;
    }

    // 初始化 MI 陣列
    for (int i = 0; i < m_bg_total; ++i)
        for (int j = 0; j < n_bg_total; ++j)
            I_Ev[i][j] = I_Ec[i][j] = 0.0;

    // --- 預先計算等效通道方差 ---
    // σ_{ch,eq}^2 =[J^-1( (1 - α_j) * I_ch^{(j)} )]^2
    for (int j = 0; j < n_bg_total; ++j)
    {
        double scale = channel_scales[j];
        double I_ch_scaled = scale * I_ch_base[j];
        if (I_ch_scaled > 1e-12)
        {
            double s_ch_scaled = J_inv_from_I(mi_clip(I_ch_scaled));
            var_ch_eq[j] = s_ch_scaled * s_ch_scaled;
        }
        else
        {
            var_ch_eq[j] = 0.0;
        }
    }

    if (trajectory_out)
    {
        for (int t = 0; t <= max_iter; ++t)
            trajectory_out[t][0] = trajectory_out[t][1] = trajectory_out[t][2] = 0.0;
    }

    // ==============================
    //   主迴圈：Row-by-Row Layered
    // ==============================
    for (int iter = 1; iter <= max_iter; ++iter)
    {
        for (int i = 0; i < m_bg_active; ++i)
        {
            // ---- V2C Update (Variable-to-Check) ----
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij <= 0)
                    continue;

                double sigma_sq_sum_extrinsic = 0.0;

                // 1. 來自其他層 (s != i) 的外部信息
                for (int s = 0; s < m_bg_active; ++s)
                {
                    if (s == i)
                        continue;
                    int b_sj = H_BG_topo[s][j];
                    if (b_sj > 0)
                    {
                        const double I_av = mi_clip(I_Ec[s][j]);
                        const double s_v = J_inv_from_I(I_av);
                        sigma_sq_sum_extrinsic += ((double)b_sj) * s_v * s_v;
                    }
                }

                // 2. 來自同一層的平行邊補償 (b_ij - 1)
                if (b_ij > 1)
                {
                    const double I_av_internal = mi_clip(I_Ec[i][j]);
                    const double s_v_internal = J_inv_from_I(I_av_internal);
                    sigma_sq_sum_extrinsic += ((double)(b_ij - 1)) * s_v_internal * s_v_internal;
                }

                double total_var = fmax(0.0, sigma_sq_sum_extrinsic + var_ch_eq[j]);
                I_Ev[i][j] = J_from_sigma(sqrt(total_var));
            }

            // ---- C2V Update (Check-to-Variable) ----
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij <= 0)
                    continue;

                double sigma_sq_sum_extrinsic = 0.0;

                // 1. 來自同一層其他變量節點的信息
                for (int s = 0; s < n_bg_total; ++s)
                {
                    if (s == j)
                        continue;
                    int b_is = H_BG_topo[i][s];
                    if (b_is > 0)
                    {
                        const double I_ac = mi_clip(I_Ev[i][s]);
                        const double one_minus = mi_clip(1.0 - I_ac);
                        const double s_v = J_inv_from_I(one_minus);
                        sigma_sq_sum_extrinsic += ((double)b_is) * s_v * s_v;
                    }
                }

                // 2. 同一邊的平行邊補償
                if (b_ij > 1)
                {
                    const double I_ac_internal = mi_clip(I_Ev[i][j]);
                    const double one_minus_internal = mi_clip(1.0 - I_ac_internal);
                    const double s_v_internal = J_inv_from_I(one_minus_internal);
                    sigma_sq_sum_extrinsic += ((double)(b_ij - 1)) * s_v_internal * s_v_internal;
                }

                I_Ec[i][j] = 1.0 - J_from_sigma(sqrt(fmax(0.0, sigma_sq_sum_extrinsic)));
            }
        } // 結束 Layer

        // ---- APP 計算與收斂檢查 ----
        bool all_nodes_converged = true;
        double avg_I_APP_iter = 0.0;
        long nodes_to_check_count = 0;

        for (int j = 0; j < n_bg_total; ++j)
        {
            // 如果該列完全打孔，不計入收斂判斷
            if (channel_scales[j] < 1e-6)
                continue;

            bool connected = false;
            for (int i = 0; i < m_bg_active; ++i)
            {
                if (H_BG_topo[i][j] > 0)
                {
                    connected = true;
                    break;
                }
            }
            if (!connected)
                continue;

            nodes_to_check_count++;

            double sigma_sq_sum_from_checks = 0.0;
            for (int i = 0; i < m_bg_active; ++i)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij > 0)
                {
                    const double I_av = mi_clip(I_Ec[i][j]);
                    const double s_v = J_inv_from_I(I_av);
                    sigma_sq_sum_from_checks += ((double)b_ij) * s_v * s_v;
                }
            }

            double total_var = fmax(0.0, sigma_sq_sum_from_checks + var_ch_eq[j]);
            double I_APP = J_from_sigma(sqrt(total_var));
            avg_I_APP_iter += I_APP;

            if (I_APP < (1.0 - 1e-7))
            {
                all_nodes_converged = false;
            }
        }

        // 記錄軌跡
        if (trajectory_out)
        {
            double avg_I_Ev = 0.0, avg_I_Ec = 0.0;
            long total_edge_count = 0;
            for (int i = 0; i < m_bg_active; ++i)
            {
                for (int j = 0; j < n_bg_total; ++j)
                {
                    if (H_BG_topo[i][j] > 0)
                    {
                        avg_I_Ev += I_Ev[i][j];
                        avg_I_Ec += I_Ec[i][j];
                        total_edge_count++;
                    }
                }
            }
            trajectory_out[iter][0] = total_edge_count > 0 ? avg_I_Ev / total_edge_count : 0.0;
            trajectory_out[iter][1] = total_edge_count > 0 ? avg_I_Ec / total_edge_count : 0.0;
            trajectory_out[iter][2] = nodes_to_check_count > 0 ? avg_I_APP_iter / nodes_to_check_count : 0.0;
        }

        if (nodes_to_check_count > 0 && all_nodes_converged)
        {
            free(var_ch_eq);
            free(I_Ev);
            free(I_Ec);
            return true;
        }
    }

    free(var_ch_eq);
    free(I_Ev);
    free(I_Ec);
    return false;
}

#endif // PEXIT_ANALYSIS_256_H