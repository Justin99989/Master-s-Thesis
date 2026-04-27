#ifndef PEXIT_ANALYSIS_H
#define PEXIT_ANALYSIS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "header.h"
#include "pexit_utils.h"

bool run_layered_pexit_analysis(double EbN0_db, double code_rate, const int *const *H_BG_topo,
                                int m_bg_total, int n_bg_total, int m_bg_active,
                                const int *punctured_cols_list, int num_punctured_cols,
                                int max_iter,
                                double (*trajectory_out)[3]);

// =====================================================================
// Row-by-Row Layered PEXIT：每一列 i 就是一層
// =====================================================================
bool run_layered_pexit_analysis(double EbN0_db, double code_rate, const int *const *H_BG_topo,
                                int m_bg_total, int n_bg_total, int m_bg_active,
                                const int *punctured_cols_list, int num_punctured_cols,
                                int max_iter,
                                double (*trajectory_out)[3])
{
    // --- 基本檢查 ---
    if (!H_BG_topo || m_bg_active <= 0 || n_bg_total <= 0 || m_bg_active > m_bg_total)
        return false;
    if (num_punctured_cols > 0 && !punctured_cols_list)
        return false;

    // --- 通道參數 ---
    const double EbN0_linear = pow(10.0, EbN0_db / 10.0);
    const double sigma_ch_sq = 8.0 * code_rate * EbN0_linear;

    // --- 配置 MI 陣列與穿孔遮罩 ---
    double (*I_Ev)[n_bg_total] = (double (*)[n_bg_total])malloc(sizeof(double[m_bg_total][n_bg_total]));
    double (*I_Ec)[n_bg_total] = (double (*)[n_bg_total])malloc(sizeof(double[m_bg_total][n_bg_total]));
    bool *is_punctured = (bool *)calloc((size_t)n_bg_total, sizeof(bool));

    if (!I_Ev || !I_Ec || !is_punctured)
    {
        free(I_Ev);
        free(I_Ec);
        free(is_punctured);
        fprintf(stderr, "[ERROR][PEXIT] Memory allocation failed.\n");
        return false;
    }

    // 預處理穿孔向量以優化性能
    for (int k = 0; k < num_punctured_cols; ++k)
    {
        int col = punctured_cols_list[k];
        if (col >= 0 && col < n_bg_total)
            is_punctured[col] = true;
    }

    // 初始化 MI
    for (int i = 0; i < m_bg_total; ++i)
        for (int j = 0; j < n_bg_total; ++j)
            I_Ev[i][j] = I_Ec[i][j] = 0.0;

    if (trajectory_out)
    {
        for (int t = 0; t <= max_iter; ++t)
            trajectory_out[t][0] = trajectory_out[t][1] = trajectory_out[t][2] = 0.0;
    }

    // ==============================
    //   主迴圈：row-by-row layered
    // ==============================
    for (int iter = 1; iter <= max_iter; ++iter)
    {

        // 逐「檢查列 i」：先 V->C，再立刻 C->V，並即時回灌 I_Ec
        for (int i = 0; i < m_bg_active; ++i)
        {

            // ---- V -> C：本列 i 針對所有 j ----
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij <= 0) // 跳過無連接的邊
                    continue;

                // Σ_{s≠i} b_sj * [J^{-1}(I_Ec[s][j])]²，累加來自【其他行 s != i】的外部信息
                double sigma_sq_sum_extrinsic = 0.0;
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
                // 同列同欄的平行邊 (b_ij - 1) 項
                if (b_ij > 1)
                {
                    const double I_av_internal = mi_clip(I_Ec[i][j]);
                    const double s_v_internal = J_inv_from_I(I_av_internal);
                    sigma_sq_sum_extrinsic += ((double)(b_ij - 1)) * s_v_internal * s_v_internal;
                }

                // 通道（被穿孔的 VN：σ_ch² = 0）
                const double sigma_sq_ch_eff = is_punctured[j] ? 0.0 : sigma_ch_sq;
                const double total_variance = fmax(0.0, sigma_sq_sum_extrinsic + sigma_sq_ch_eff);

                I_Ev[i][j] = J_from_sigma(sqrt(total_variance));
            }

            // ---- C -> V：本列 i 針對所有 j（立刻寫回 I_Ec）----
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij <= 0)
                    continue;

                // Σ_{s≠j} b_is * [J^{-1}(1 - I_Ev[i][s])]²
                double sigma_sq_sum_extrinsic = 0.0;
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
                        sigma_sq_sum_extrinsic += ((double)b_is) * s_v * s_v; // 權重 b_is
                    }
                }
                // 同邊的平行邊 (b_ij - 1) 項
                if (b_ij > 1)
                {
                    const double I_ac_internal = mi_clip(I_Ev[i][j]);
                    const double one_minus_internal = mi_clip(1.0 - I_ac_internal);
                    const double s_v_internal = J_inv_from_I(one_minus_internal);
                    sigma_sq_sum_extrinsic += ((double)(b_ij - 1)) * s_v_internal * s_v_internal;
                }

                I_Ec[i][j] = 1.0 - J_from_sigma(sqrt(fmax(0.0, sigma_sq_sum_extrinsic)));
            }
            // 立刻回灌完成，下一列 i+1 的 V->C 會用到更新後的 I_Ec
        } // 結束行(層)迴圈

        // ---- APP 與收斂檢查：和原版語意一致（不把穿孔 VN 納入“必須到 1”）----
        bool all_nodes_converged = true;
        double avg_I_APP_iter = 0.0;
        long nodes_to_check_count = 0;

        for (int j = 0; j < n_bg_total; ++j)
        {
            if (is_punctured[j])
                continue; // 穿孔 VN 不納入收斂判定

            // 跳過孤立 VN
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

            // Σ_i b_ij * [J^{-1}(I_Ec[i][j])]²
            double sigma_sq_sum_from_checks = 0.0;
            for (int i = 0; i < m_bg_active; ++i)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij > 0)
                {
                    const double I_av = mi_clip(I_Ec[i][j]);
                    const double s_v = J_inv_from_I(I_av);
                    sigma_sq_sum_from_checks += ((double)b_ij) * s_v * s_v; // 權重 b_ij
                }
            }

            const double sigma_sq_ch_eff = is_punctured[j] ? 0.0 : sigma_ch_sq;
            const double total_variance = fmax(0.0, sigma_sq_sum_from_checks + sigma_sq_ch_eff);
            const double I_APP = J_from_sigma(sqrt(total_variance));

            avg_I_APP_iter += I_APP;
            if (I_APP < (1.0 - 1e-7))
                all_nodes_converged = false;
        }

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
            free(I_Ev);
            free(I_Ec);
            free(is_punctured);
            return true;
        }
    }

    free(I_Ev);
    free(I_Ec);
    free(is_punctured);
    return false;
}

#endif
