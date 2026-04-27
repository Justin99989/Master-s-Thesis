/*
 * 3GPP 5G NR Modulation and Bit Interleaving Implementation (Corrected)
 *
 * References:
 * 1. 3GPP TS 38.211 Section 5.1 (Modulation mapping)
 * 2. 3GPP TS 38.212 Section 5.4.2.2 (Bit interleaving)
 */

#ifndef MODULATION_H
#define MODULATION_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdbool.h>
#include <float.h>

// 假設 header.h 定義了 Complex 和 ModulationOrder
// 如果沒有，請取消以下註解或確保 header.h 包含此定義

#include "header.h"

// =====================================================================================
// 1. 內部星座圖映射表 (Constellation Maps, 已歸一化)
// =====================================================================================
static Complex map_bpsk[2];
static Complex map_qpsk[4];
static Complex map_16qam[16];
static Complex map_64qam[64];
static Complex map_256qam[256];

static bool g_constellation_ready = false;

// =====================================================================================
// 2. 星座圖初始化 (依據 TS 38.211 Section 5.1)
// =====================================================================================

/**
 * @brief 初始化所有調變階數的查找表
 * @details 使用 TS 38.211 的公式直接計算，包含 I/Q 位元交錯與功率歸一化。
 */
static inline void initialize_qam_maps(void)
{
    // 1. BPSK (TS 38.211 5.1.2)
    // b(i) -> 1/sqrt(2) * [(1-2b) + j(1-2b)]
    double norm_bpsk = 1.0 / sqrt(2.0);
    for (int i = 0; i < 2; i++)
    {
        int b0 = i & 1;
        double val = (1 - 2 * b0) * norm_bpsk;
        map_bpsk[i].i = val;
        map_bpsk[i].q = val;
    }

    // 2. QPSK (TS 38.211 5.1.3)
    // b(2i), b(2i+1) -> 1/sqrt(2) * [(1-2b(2i)) + j(1-2b(2i+1))]
    double norm_qpsk = 1.0 / sqrt(2.0);
    for (int i = 0; i < 4; i++)
    {
        int b0 = (i >> 0) & 1; // I axis
        int b1 = (i >> 1) & 1; // Q axis
        map_qpsk[i].i = (1 - 2 * b0) * norm_qpsk;
        map_qpsk[i].q = (1 - 2 * b1) * norm_qpsk;
    }

    // 3. 16QAM (TS 38.211 5.1.4)
    // 歸一化因子 1/sqrt(10)
    double norm_16 = 1.0 / sqrt(10.0);
    for (int i = 0; i < 16; i++)
    {
        int b0 = (i >> 0) & 1;
        int b1 = (i >> 1) & 1;
        int b2 = (i >> 2) & 1;
        int b3 = (i >> 3) & 1;

        // Standard Formula: (1-2b_i)[2-(1-2b_{i+2})]
        double I = (1 - 2 * b0) * (2 - (1 - 2 * b2));
        double Q = (1 - 2 * b1) * (2 - (1 - 2 * b3));

        map_16qam[i].i = I * norm_16;
        map_16qam[i].q = Q * norm_16;
    }

    // 4. 64QAM (TS 38.211 5.1.5)
    // 歸一化因子 1/sqrt(42)
    double norm_64 = 1.0 / sqrt(42.0);
    for (int i = 0; i < 64; i++)
    {
        int b0 = (i >> 0) & 1;
        int b1 = (i >> 1) & 1;
        int b2 = (i >> 2) & 1;
        int b3 = (i >> 3) & 1;
        int b4 = (i >> 4) & 1;
        int b5 = (i >> 5) & 1;

        // Standard Formula
        double I = (1 - 2 * b0) * (4 - (1 - 2 * b2) * (2 - (1 - 2 * b4)));
        double Q = (1 - 2 * b1) * (4 - (1 - 2 * b3) * (2 - (1 - 2 * b5)));

        map_64qam[i].i = I * norm_64;
        map_64qam[i].q = Q * norm_64;
    }

    // 5. 256QAM (TS 38.211 5.1.6)
    // 歸一化因子 1/sqrt(170)
    double norm_256 = 1.0 / sqrt(170.0);
    for (int i = 0; i < 256; i++)
    {
        int b0 = (i >> 0) & 1;
        int b1 = (i >> 1) & 1;
        int b2 = (i >> 2) & 1;
        int b3 = (i >> 3) & 1;
        int b4 = (i >> 4) & 1;
        int b5 = (i >> 5) & 1;
        int b6 = (i >> 6) & 1;
        int b7 = (i >> 7) & 1;

        // Standard Formula
        double I = (1 - 2 * b0) * (8 - (1 - 2 * b2) * (4 - (1 - 2 * b4) * (2 - (1 - 2 * b6))));
        double Q = (1 - 2 * b1) * (8 - (1 - 2 * b3) * (4 - (1 - 2 * b5) * (2 - (1 - 2 * b7))));

        map_256qam[i].i = I * norm_256;
        map_256qam[i].q = Q * norm_256;
    }

    g_constellation_ready = true;
}

static inline void ensure_constellation_ready(void)
{
    if (!g_constellation_ready)
    {
        initialize_qam_maps();
    }
}

// =====================================================================================
// 3. 調變 (Modulation)
// =====================================================================================

/**
 * @brief 執行調變映射
 * @param bits_in     輸入位元序列 (必須已經過位元交織!)
 * @param symbols_out 輸出複數符號序列
 * @param num_bits    總位元數 E
 * @param mod_order   調變階數 Qm
 */
static inline void modulation(const int *bits_in, Complex *symbols_out, int num_bits, ModulationOrder mod_order)
{
    if (!bits_in || !symbols_out || num_bits <= 0)
        return;
    ensure_constellation_ready();

    int Qm = (int)mod_order;
    if (num_bits % Qm != 0)
    {
        fprintf(stderr, "[ERROR] num_bits %d not multiple of Qm %d\n", num_bits, Qm);
        return;
    }

    int num_symbols = num_bits / Qm;
    const Complex *map = NULL;

    switch (mod_order)
    {
    case BPSK:
        map = map_bpsk;
        break;
    case QPSK:
        map = map_qpsk;
        break;
    case QAM16:
        map = map_16qam;
        break;
    case QAM64:
        map = map_64qam;
        break;
    case QAM256:
        map = map_256qam;
        break;
    default:
        return;
    }

    for (int i = 0; i < num_symbols; ++i)
    {
        int idx = 0;
        // 將 Qm 個位元組合成整數索引 (bits_in 已經是交織後的順序，直接按順序讀取)
        // bit k 對應 2^k 權重
        for (int k = 0; k < Qm; ++k)
        {
            if (bits_in[i * Qm + k])
            {
                idx |= (1 << k);
            }
        }
        symbols_out[i] = map[idx];
    }
}

// =====================================================================================
// 4. 軟解調 (Soft Demodulation / LLR Calculation)
// =====================================================================================

/**
 * @brief 計算 LLR (Max-Log-MAP 近似)
 * @param rx_symbol     接收到的符號
 * @param mod_order     調變階數 Qm
 * @param sigma_squared 噪聲變異數 N0/2
 * @param llr_out       輸出 Qm 個 LLR 值
 */
static inline void soft_demodulation(Complex rx_symbol, ModulationOrder mod_order, double sigma_squared, double *llr_out)
{
    ensure_constellation_ready();
    int Qm = (int)mod_order;

    const Complex *map = NULL;
    int M = 0;

    switch (mod_order)
    {
    case BPSK:
        map = map_bpsk;
        M = 2;
        break;
    case QPSK:
        map = map_qpsk;
        M = 4;
        break;
    case QAM16:
        map = map_16qam;
        M = 16;
        break;
    case QAM64:
        map = map_64qam;
        M = 64;
        break;
    case QAM256:
        map = map_256qam;
        M = 256;
        break;
    default:
        return;
    }

    // Factor for LLR calculation: 1 / (2 * sigma^2) * (d1^2 - d0^2) -> factor is 1/(2*sigma^2)??
    // Wait, LLR = log(P(b=0)/P(b=1)).
    // P(y|x) ~ exp(-|y-x|^2 / 2sigma^2)
    // LLR = (-|y-x0|^2 / 2sigma^2) - (-|y-x1|^2 / 2sigma^2)
    //     = (|y-x1|^2 - |y-x0|^2) / 2sigma^2
    double inv_2sigma2 = 1.0 / (2.0 * sigma_squared);

    for (int bit_idx = 0; bit_idx < Qm; ++bit_idx)
    {
        double min_dist2_0 = DBL_MAX; // bit = 0 的最小距離平方
        double min_dist2_1 = DBL_MAX; // bit = 1 的最小距離平方

        for (int sym_idx = 0; sym_idx < M; ++sym_idx)
        {
            // 取得該星座點的第 bit_idx 個位元值
            int bit_val = (sym_idx >> bit_idx) & 1;

            double dx = rx_symbol.i - map[sym_idx].i;
            double dy = rx_symbol.q - map[sym_idx].q;
            double dist2 = dx * dx + dy * dy;

            if (bit_val == 0)
            {
                if (dist2 < min_dist2_0)
                    min_dist2_0 = dist2;
            }
            else
            {
                if (dist2 < min_dist2_1)
                    min_dist2_1 = dist2;
            }
        }
        // LLR > 0 代表 bit 0 機率較高
        llr_out[bit_idx] = (min_dist2_1 - min_dist2_0) * inv_2sigma2;

        // 數值鉗制以防溢位 (選用)
        if (llr_out[bit_idx] > 500.0)
            llr_out[bit_idx] = 500.0;
        if (llr_out[bit_idx] < -500.0)
            llr_out[bit_idx] = -500.0;
    }
}

// =====================================================================================
// 5. 位元交織 (Bit Interleaving) - TS 38.212 5.4.2.2
// =====================================================================================

/**
 * @brief 發送端位元交織
 * @details 邏輯：Row-in (by Qm rows), Column-out
 *          輸入 e (長度 E), 輸出 f (長度 E)
 *          f[i + j*Qm] = e[i*R + j]
 *          其中 R = E/Qm
 */
static inline void bit_interleave_int(const int *in, int *out, int E, ModulationOrder mod_order)
{
    int Qm = (int)mod_order;
    if (E % Qm != 0)
    {
        fprintf(stderr, "[ERROR] bit_interleave E=%d not multiple of Qm=%d\n", E, Qm);
        return;
    }
    int R = E / Qm;

    // i 是符號內的位元索引 (0 ~ Qm-1)
    // j 是時間/資源索引 (0 ~ R-1)
    // 標準公式：f_(i + j*Qm) = e_(i*R + j)

    // 我們按輸出順序寫入，這樣存取 out 是連續的 (Cache friendly for write)
    for (int j = 0; j < R; ++j)
    {
        for (int i = 0; i < Qm; ++i)
        {
            out[i + j * Qm] = in[i * R + j];
        }
    }
}

// =====================================================================================
// 6. 位元解交織 (Bit De-interleaving)
// =====================================================================================

/**
 * @brief 接收端位元解交織 (LLR)
 * @details 這是發送端的逆運算。
 *          輸入 f (LLRs), 輸出 e (LLRs)
 *          e[i*R + j] = f[i + j*Qm]
 */
static inline void bit_deinterleave_double(const double *in, double *out, int E, ModulationOrder mod_order)
{
    int Qm = (int)mod_order;
    if (E % Qm != 0)
        return;
    int R = E / Qm;

    for (int i = 0; i < Qm; ++i)
    {
        for (int j = 0; j < R; ++j)
        {
            out[i * R + j] = in[i + j * Qm];
        }
    }
}

// 用於整數位元的輔助函式 (Debug 用)
static inline void bit_interleave_double(const double *in, double *out, int E, ModulationOrder mod_order)
{
    int Qm = (int)mod_order;
    int R = E / Qm;
    for (int j = 0; j < R; ++j)
    {
        for (int i = 0; i < Qm; ++i)
        {
            out[i + j * Qm] = in[i * R + j];
        }
    }
}

static inline void bit_deinterleave_int(const int *in, int *out, int E, ModulationOrder mod_order)
{
    int Qm = (int)mod_order;
    int R = E / Qm;
    for (int i = 0; i < Qm; ++i)
    {
        for (int j = 0; j < R; ++j)
        {
            out[i * R + j] = in[i + j * Qm];
        }
    }
}

#endif /* MODULATION_H */