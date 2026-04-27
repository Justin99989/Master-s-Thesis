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
 * @param H_BG_topo         基體矩陣拓撲 (0/1)
 * @param m_bg_total        總行數
 * @param n_bg_total        總列數
 * @param m_bg_active       當前活躍行數 (A區塊設計時為4)
 * @param channel_scales    通道縮放因子陣列 (長度為 n_bg_total)，1.0=全傳，0.0=全打孔，0.xx=部分打孔
 * @param max_iter          最大迭代次數
 * @param trajectory_out    (可選) 輸出軌跡
 * @return true             收斂
 * @return false            未收斂
 */
bool run_layered_pexit_analysis(double EbN0_db, double code_rate, const int *const *H_BG_topo,
                                int m_bg_total, int n_bg_total, int m_bg_active,
                                const double *channel_scales, // MODIFIED: 接收 double 陣列支持部分打孔
                                int max_iter,
                                double (*trajectory_out)[3])
{
    // --- 基本檢查 ---
    if (!H_BG_topo || m_bg_active <= 0 || n_bg_total <= 0 || m_bg_active > m_bg_total)
        return false;
    if (!channel_scales)
        return false;

    // --- 通道參數 ---
    const double EbN0_linear = pow(10.0, EbN0_db / 10.0);
    const double sigma_ch_sq = 8.0 * code_rate * EbN0_linear;

    // --- 配置 MI 陣列 ---
    // 使用動態分配以適應不同大小的矩陣
    double (*I_Ev)[n_bg_total] = (double (*)[n_bg_total])malloc(sizeof(double[m_bg_total][n_bg_total]));
    double (*I_Ec)[n_bg_total] = (double (*)[n_bg_total])malloc(sizeof(double[m_bg_total][n_bg_total]));

    if (!I_Ev || !I_Ec)
    {
        if (I_Ev)
            free(I_Ev);
        if (I_Ec)
            free(I_Ec);
        fprintf(stderr, "[ERROR][PEXIT] Memory allocation failed.\n");
        return false;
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
    //   主迴圈：Row-by-Row Layered
    // ==============================
    for (int iter = 1; iter <= max_iter; ++iter)
    {
        // 逐「檢查列 i」：先 V->C，再立刻 C->V，並即時回灌 I_Ec (Layered Scheduling)
        for (int i = 0; i < m_bg_active; ++i)
        {
            // ---- V -> C 更新：對於第 i 行的每個非零元素 j ----
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij <= 0)
                    continue; // 跳過無連接的邊

                // 計算來自「其他」校驗節點的外部信息變異數總和
                // Sigma_ext^2 = Sum_{s!=i} b_sj * [J^-1(I_Ec[s][j])]^2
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

                // 2. 來自同一層的平行邊 (b_ij - 1)
                if (b_ij > 1)
                {
                    const double I_av_internal = mi_clip(I_Ec[i][j]);
                    const double s_v_internal = J_inv_from_I(I_av_internal);
                    sigma_sq_sum_extrinsic += ((double)(b_ij - 1)) * s_v_internal * s_v_internal;
                }

                // --- MODIFIED: 混合模型計算 V -> C 的 MI ---
                // I_Ev = scale * J(sqrt(sigma_ext^2 + sigma_ch^2)) + (1-scale) * J(sqrt(sigma_ext^2))

                double scale = channel_scales[j];
                double I_Ev_out;

                // 情況 1: 完全傳輸 (Scale ~ 1.0)
                if (scale >= 0.999999)
                {
                    double total_var = fmax(0.0, sigma_sq_sum_extrinsic + sigma_ch_sq);
                    I_Ev_out = J_from_sigma(sqrt(total_var));
                }
                // 情況 2: 完全打孔 (Scale ~ 0.0)
                else if (scale <= 0.000001)
                {
                    double total_var = fmax(0.0, sigma_sq_sum_extrinsic); // 無通道信息
                    I_Ev_out = J_from_sigma(sqrt(total_var));
                }
                // 情況 3: 部分打孔 (Rate Matching / Mixture Model)
                else
                {
                    // 分支 A: 位元被傳輸
                    double var_A = fmax(0.0, sigma_sq_sum_extrinsic + sigma_ch_sq);
                    double I_A = J_from_sigma(sqrt(var_A));

                    // 分支 B: 位元被打孔
                    double var_B = fmax(0.0, sigma_sq_sum_extrinsic);
                    double I_B = J_from_sigma(sqrt(var_B));

                    // 加權平均
                    I_Ev_out = scale * I_A + (1.0 - scale) * I_B;
                }

                I_Ev[i][j] = I_Ev_out;
            }

            // ---- C -> V 更新：對於第 i 行的每個非零元素 j (立刻更新 I_Ec) ----
            for (int j = 0; j < n_bg_total; ++j)
            {
                int b_ij = H_BG_topo[i][j];
                if (b_ij <= 0)
                    continue;

                // 計算來自同一層「其他」變量節點的信息
                // Sigma_check_ext^2 = Sum_{s!=j} b_is * [J^-1(1 - I_Ev[i][s])]^2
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

                // 同邊的平行邊 (b_ij - 1)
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

        // ---- APP 計算與收斂檢查 ----
        bool all_nodes_converged = true;
        double avg_I_APP_iter = 0.0;
        long nodes_to_check_count = 0;

        for (int j = 0; j < n_bg_total; ++j)
        {
            // 如果該列完全打孔 (Scale ~ 0)，則不計入收斂檢查
            // 但如果是部分打孔 (Scale > 0)，則必須收斂
            if (channel_scales[j] < 1e-6)
                continue;

            // 跳過沒有連接任何 Check Node 的孤立變量節點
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

            // 收集所有校驗節點傳來的訊息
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

            // --- MODIFIED: 混合模型計算 APP ---
            double scale = channel_scales[j];
            double I_APP;

            if (scale >= 0.999999)
            {
                // 完全傳輸
                double total_var = fmax(0.0, sigma_sq_sum_from_checks + sigma_ch_sq);
                I_APP = J_from_sigma(sqrt(total_var));
            }
            else if (scale <= 0.000001)
            {
                // 理論上不會執行到這，因為上面有 continue，但保持邏輯完整性
                double total_var = fmax(0.0, sigma_sq_sum_from_checks);
                I_APP = J_from_sigma(sqrt(total_var));
            }
            else
            {
                // 部分打孔 (混合)
                double var_A = fmax(0.0, sigma_sq_sum_from_checks + sigma_ch_sq);
                double I_A = J_from_sigma(sqrt(var_A));

                double var_B = fmax(0.0, sigma_sq_sum_from_checks);
                double I_B = J_from_sigma(sqrt(var_B));

                I_APP = scale * I_A + (1.0 - scale) * I_B;
            }

            avg_I_APP_iter += I_APP;

            // 收斂判斷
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
            free(I_Ev);
            free(I_Ec);
            return true;
        }
    }

    free(I_Ev);
    free(I_Ec);
    return false;
}

#endif // PEXIT_ANALYSIS_H