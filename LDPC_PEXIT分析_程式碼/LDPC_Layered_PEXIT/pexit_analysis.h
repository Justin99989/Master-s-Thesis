#ifndef PEXIT_ANALYSIS_H
#define PEXIT_ANALYSIS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "header.h"
#include "pexit_utils.h"

// =====================================================================
// Row-by-Row Layered PEXIT Analysis
// =====================================================================

/**
 * @brief 執行分層 PEXIT 分析
 *
 * @param EbN0_db           信噪比 (dB)
 * @param code_rate         碼率
 * @param H_BG_topo         基體矩陣拓撲 (0/1 或大於0的權重)
 * @param m_bg_total        總行數
 * @param n_bg_total        總列數
 * @param m_bg_active       當前活躍行數 (A區塊設計時為4)
 * @param channel_scales    通道縮放因子陣列 (長度為 n_bg_total)，對應公式中的 (1 - α_j)
 *                          1.0=全傳，0.0=全打孔，0.xx=部分打孔
 * @param max_iter          最大迭代次數
 * @param trajectory_out    (可選) 輸出軌跡
 * @return true             收斂
 * @return false            未收斂
 */
bool run_layered_pexit_analysis(double EbN0_db, double code_rate, const int *const *H_BG_topo,
                                int m_bg_total, int n_bg_total, int m_bg_active,
                                const double *channel_scales,
                                int max_iter,
                                double (*trajectory_out)[3])
{
    // --- 基本檢查 ---
    if (!H_BG_topo || m_bg_active <= 0 || n_bg_total <= 0 || m_bg_active > m_bg_total)
        return false;
    if (!channel_scales)
        return false;

    // --- 通道參數與等效通道模型初始化 ---
    const double EbN0_linear = pow(10.0, EbN0_db / 10.0);
    // σ_ch^2 = 8 * R * Eb/N0 (適用於BPSK)
    const double sigma_ch_sq = 8.0 * code_rate * EbN0_linear;

    // 計算若為「完全傳輸」時的通道互信息 I_ch^{(j)}
    const double I_ch_full = J_from_sigma(sqrt(sigma_ch_sq));

    // 分配記憶體：MI 陣列與等效通道方差陣列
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

    // 依據公式一：預先計算每個變數節點的「等效通道 LLR 方差」
    // σ_{ch,eq}^2 =[J^-1( (1 - α_j) * I_ch^{(j)} )]^2
    for (int j = 0; j < n_bg_total; ++j)
    {
        double scale = channel_scales[j]; // scale 對應於 (1 - α_j)
        double I_ch_scaled = scale * I_ch_full;
        double s_ch_scaled = J_inv_from_I(mi_clip(I_ch_scaled));
        var_ch_eq[j] = s_ch_scaled * s_ch_scaled;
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
        // 逐「檢查列 i」：先 V->C，再立刻 C->V，並即時回灌 I_Ec (Layered Scheduling)
        for (int i = 0; i < m_bg_active; ++i)
        {
            // ---- 依據公式二：Variable-to-Check Update (V2C) ----
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij <= 0)
                    continue; // 跳過無連接的邊

                // 計算來自「其他」校驗節點的外部信息變異數總和
                // Σ_{s!=i} b_sj *[J^-1(I_Av(s,j))]^2
                double sigma_sq_sum_extrinsic = 0.0;

                // 1. 來自其他層 (s != i)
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

                // 2. 來自同一層的平行邊 (b_ij - 1) * [J^-1(I_Av(i,j))]^2
                if (b_ij > 1)
                {
                    const double I_av_internal = mi_clip(I_Ec[i][j]);
                    const double s_v_internal = J_inv_from_I(I_av_internal);
                    sigma_sq_sum_extrinsic += ((double)(b_ij - 1)) * s_v_internal * s_v_internal;
                }

                // 將外部變異數與等效通道變異數相加，然後取 J 函數
                double total_var = fmax(0.0, sigma_sq_sum_extrinsic + var_ch_eq[j]);
                I_Ev[i][j] = J_from_sigma(sqrt(total_var));
            }

            // ---- 依據公式三：Check-to-Variable Update (C2V) ----
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij <= 0)
                    continue;

                // 計算來自同一層「其他」變量節點的信息
                // Σ_{s!=j} b_is * [J^-1(1 - I_Ac(i,s))]^2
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
                        sigma_sq_sum_extrinsic += ((double)b_is) * s_v * s_v;
                    }
                }

                // 同邊的平行邊 (b_ij - 1) *[J^-1(1 - I_Ac(i,j))]^2
                if (b_ij > 1)
                {
                    const double I_ac_internal = mi_clip(I_Ev[i][j]);
                    const double one_minus_internal = mi_clip(1.0 - I_ac_internal);
                    const double s_v_internal = J_inv_from_I(one_minus_internal);
                    sigma_sq_sum_extrinsic += ((double)(b_ij - 1)) * s_v_internal * s_v_internal;
                }

                // 這裡使用對偶性近似：I_Ec = 1 - J(sigma)
                I_Ec[i][j] = 1.0 - J_from_sigma(sqrt(fmax(0.0, sigma_sq_sum_extrinsic)));
            }
        } // 結束 Layer 循環

        // ---- 依據公式四與五：APP 計算與收斂檢查 ----
        bool all_nodes_converged = true;
        double avg_I_APP_iter = 0.0;
        long nodes_to_check_count = 0;

        for (int j = 0; j < n_bg_total; ++j)
        {
            // 如果該列完全打孔 (α_j = 1 => Scale ~ 0)，則其 I_APP 無法達到1，不計入收斂判準
            if (channel_scales[j] < 1e-6)
                continue;

            // 跳過沒有連接任何 active Check Node 的孤立變量節點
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

            // 收集所有校驗節點傳來的訊息：Σ_{s=1}^{m} b_sj *[J^-1(I_Av(s,j))]^2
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

            // 計算最終後驗互信息 APP
            double total_var = fmax(0.0, sigma_sq_sum_from_checks + var_ch_eq[j]);
            double I_APP = J_from_sigma(sqrt(total_var));

            avg_I_APP_iter += I_APP;

            // 依據公式五：收斂判準 I_APP(j) -> 1
            if (I_APP < (1.0 - 1e-7))
            {
                all_nodes_converged = false;
            }
        }

        // 記錄軌跡 (可選)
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

        // 如果所有需要檢查的節點都收斂了，提早結束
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

#endif // PEXIT_ANALYSIS_H