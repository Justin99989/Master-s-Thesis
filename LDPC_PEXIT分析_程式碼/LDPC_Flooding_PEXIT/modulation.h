#ifndef MODULATION_H
#define MODULATION_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include "header.h"

// =====================================================================================
// --- 內部星座圖映射表 (未歸一化幅度) ---
// 預先定義靜態陣列以儲存各階調變的星座點，避免在每次調用時重複計算。
// =====================================================================================
static Complex constellation_map_bpsk[2];
static Complex constellation_map_qpsk[4];
static Complex constellation_map_16[16];
static Complex constellation_map_64[64];
static Complex constellation_map_256[256];

static bool g_constellation_ready = false;

// =====================================================================================
// --- 內部輔助函式 ---
// =====================================================================================

/**
 * @brief (內部函式) 將格雷碼 (Gray Code) 轉換為標準二進制碼。
 * @param g [輸入] 格雷碼整數值。
 * @return  對應的二進制碼整數值。
 */
static inline int gray_to_binary(int g)
{
    int b = 0;
    for (; g; g >>= 1)
        b ^= g;
    return b;
}

/**
 * @brief (內部函式) 根據格雷碼索引計算 PAM (脈衝幅度調變) 的幅度。
 * @details 3GPP 標準中的 QAM 星座圖是基於格雷碼映射的。此函數為 I 或 Q 軸的一維 PAM 調變生成幅度。
 *          幅度電平是對稱的奇數整數，例如: n=1: {-1, +1}, n=2: {-3, -1, +1, +3}。
 *          公式為 `(2^n - 1) - 2*b`，其中 b 是格雷碼 g 的二進制逆映射，確保 g=0 對應最大正幅度。
 * @param g        [輸入] 格雷碼索引。
 * @param n_bits   [輸入] 該軸上的位元數 (例如，16QAM 的 I 軸為 2 bits)。
 * @return double  計算出的未歸一化幅度值。
 */
static inline double pam_amplitude_from_gray(int g, int n_bits)
{
    if (n_bits <= 0)
        return 0.0;
    const int maxv = (1 << n_bits) - 1;
    const int b = gray_to_binary(g) & maxv;
    return (double)(maxv - 2 * b);
}

/* 。
 * 傳回一個軸上格雷碼整數值的非歸一化 PAM 振幅。
 */
static inline double get_qam_amplitude_from_raw_bits(int raw_bits_decimal_val, int num_bits_comp)
{
    return pam_amplitude_from_gray(raw_bits_decimal_val, num_bits_comp);
}

/**
 * @brief (內部函式) 填充一個 QAM 星座圖映射表。
 * @details 根據 I 軸和 Q 軸的位元數，生成完整的二維星座圖。
 * @param map    [輸出] 指向要填充的 Complex 陣列。
 * @param bits_I [輸入] I 軸 (實部) 的位元數。
 * @param bits_Q [輸入] Q 軸 (虛部) 的位元數。
 */
static inline void fill_qam_map(Complex *map, int bits_I, int bits_Q)
{
    const int Qm = bits_I + bits_Q;
    const int M = 1 << Qm;

    for (int pat = 0; pat < M; ++pat)
    {
        // 從輸入的位元模式 `pat` 中分離出 I 軸和 Q 軸各自的格雷碼索引
        const int mask_I = (1 << bits_I) - 1;
        const int gI = (bits_I > 0) ? (pat & mask_I) : 0;
        const int gQ = (bits_Q > 0) ? ((pat >> bits_I) & ((1 << bits_Q) - 1)) : 0;

        // 根據格雷碼索引計算 I/Q 軸的幅度
        const double aI = (bits_I > 0) ? pam_amplitude_from_gray(gI, bits_I) : 0.0;
        const double aQ = (bits_Q > 0) ? pam_amplitude_from_gray(gQ, bits_Q) : 0.0;

        map[pat].i = aI;
        map[pat].q = aQ;
    }
}

/**
 * @brief (內部函式) 確保所有星座圖都已生成並準備就緒。
 * @details 採用延遲初始化 (lazy initialization) 模式，僅在第一次需要時執行計算。
 */
static inline void ensure_constellation_ready(void)
{
    if (g_constellation_ready)
        return;

    fill_qam_map(constellation_map_bpsk, 1, 0); // BPSK: I=1 bit, Q=0 bits
    fill_qam_map(constellation_map_qpsk, 1, 1); // QPSK: I=1, Q=1
    fill_qam_map(constellation_map_16, 2, 2);   // 16QAM: I=2, Q=2
    fill_qam_map(constellation_map_64, 3, 3);   // 64QAM: I=3, Q=3
    fill_qam_map(constellation_map_256, 4, 4);  // 256QAM: I=4, Q=4

    g_constellation_ready = true;
}

// =====================================================================================
// --- 公共函式 ---
// =====================================================================================

/**
 * @brief (公共接口) 強制初始化所有 QAM 星座圖。
 * @details 雖然各函數會自動初始化，但提供此接口可以在程式啟動時統一完成所有初始化工作。
 */
void initialize_qam_maps(void)
{
    g_constellation_ready = false;
    ensure_constellation_ready();
}

/**
 * @brief (公共接口) 獲取指定調變階數的功率歸一化因子。
 * @details 歸一化因子用於調整星座點的幅度，使其平均功率 E{|s|^2} 等於 1。
 *          這是確保 SNR 計算正確性的關鍵步驟。
 * @param mod_order [輸入] 調變階數枚舉值。
 * @return double   對應的歸一化因子。
 */
double get_qam_normalization_factor(ModulationOrder mod_order)
{
    switch (mod_order)
    {
    case BPSK:
        return 1.0; // 平均功率: ((-1)^2 + 1^2)/2 = 1
    case QPSK:
        return sqrt(2.0); // 平均功率: E[I^2]+E[Q^2] = 1+1 = 2
    case QAM16:
        return sqrt(10.0); // 平均功率: E[I^2]+E[Q^2] = 5+5 = 10
    case QAM64:
        return sqrt(42.0); // 平均功率: E[I^2]+E[Q^2] = 21+21 = 42
    case QAM256:
        return sqrt(170.0); // 平均功率: E[I^2]+E[Q^2] = 85+85 = 170
    default:
        fprintf(stderr, "[ERROR] (get_qam_normalization_factor) Unsupported mod_order=%d\n", mod_order);
        return 1.0;
    }
}

/**
 * @brief (公共接口) 對輸入位元流進行調變。
 * @details 根據 3GPP 標準，輸入的位元流 `bits_in` 是速率匹配和位元交織後的結果。
 *          此函數將 `Qm` 個位元組合為一個符號，並將其映射到歸一化的星座點上。
 * @param bits_in     [輸入] 經過交織的位元流，長度為 E (num_bits)。
 * @param symbols_out [輸出] 存儲調變後複數符號的陣列，長度為 R = E/Qm。
 * @param num_bits    [輸入] 輸入位元流的總長度 E。
 * @param mod_order   [輸入] 調變階數 Qm。
 */
void modulation(const int *bits_in, Complex *symbols_out, int num_bits, ModulationOrder mod_order)
{
    if (!bits_in || !symbols_out)
        return;
    if (num_bits <= 0)
        return;

    ensure_constellation_ready();

    const int Qm = (int)mod_order;
    if (Qm <= 0)
    {
        fprintf(stderr, "[ERROR] (modulation) invalid mod_order=%d\n", Qm);
        return;
    }
    if (num_bits % Qm != 0)
    {
        fprintf(stderr, "[ERROR] (modulation) E (%d) not divisible by Qm (%d)\n", num_bits, Qm);
        return;
    }

    const int R = num_bits / Qm;                               // 總符號數
    const double nf = get_qam_normalization_factor(mod_order); // 功率歸一化因子

    const Complex *map = NULL;
    switch (mod_order)
    {
    case BPSK:
        map = constellation_map_bpsk;
        break;
    case QPSK:
        map = constellation_map_qpsk;
        break;
    case QAM16:
        map = constellation_map_16;
        break;
    case QAM64:
        map = constellation_map_64;
        break;
    case QAM256:
        map = constellation_map_256;
        break;
    default:
        fprintf(stderr, "[ERROR] (modulation) unsupported mod_order=%d\n", Qm);
        return;
    }

    for (int i = 0; i < R; ++i)
    {
        int pat = 0;
        // 從交織後的位元流中，為第 i 個符號提取 Qm 個位元
        for (int j = 0; j < Qm; ++j)
        {
            // bits_in[i + j * R] 的索引方式是實現行列轉置的關鍵，符合標準流程。
            const int b = bits_in[i + j * R] ? 1 : 0;
            pat |= (b << j);
        }

        const Complex su = map[pat];
        // 進行功率歸一化後輸出
        symbols_out[i].i = su.i / nf;
        symbols_out[i].q = su.q / nf;
    }
}

/**
 * @brief (公共接口) 對接收到的複數符號進行軟解調，計算每個位元的 LLR。
 * @details 採用 Max-Log-MAP 近似演算法計算 LLR，在性能和複雜度之間取得了良好平衡。
 *          LLR(b_j) ≈ (min(d^2 | b_j=1) - min(d^2 | b_j=0)) / N0
 *          其中 d^2 是接收符號與星座點之間的歐氏距離平方，N0 是噪聲功率譜密度 (N0 = 2*sigma_squared)。
 * @param rx_symbol     [輸入] 接收到的單個複數符號 (已歸一化)。
 * @param mod_order     [輸入] 調變階數 Qm。
 * @param sigma_squared [輸入] 每一個維度(I或Q)上的噪聲方差 σ^2。
 * @param llr_out       [輸出] 存儲 Qm 個位元 LLR 的陣列。
 */
void soft_demodulation(Complex rx_symbol, ModulationOrder mod_order, double sigma_squared, double *llr_out)
{
    if (!llr_out)
        return;

    ensure_constellation_ready();

    const int Qm = (int)mod_order;
    const double two_sigma2 = 2.0 * sigma_squared;

    if (mod_order == BPSK)
    {
        // BPSK 的 LLR 有精確的簡化公式 LLR = 2*y/σ^2 (假設幅度為+/-1)，無需遍歷。
        llr_out[0] = 2.0 * rx_symbol.i / sigma_squared;
        return;
    }

    const double nf = get_qam_normalization_factor(mod_order);
    const Complex *map = NULL;
    int M = 0;

    switch (mod_order)
    {
    case QPSK:
        map = constellation_map_qpsk;
        M = 4;
        break;
    case QAM16:
        map = constellation_map_16;
        M = 16;
        break;
    case QAM64:
        map = constellation_map_64;
        M = 64;
        break;
    case QAM256:
        map = constellation_map_256;
        M = 256;
        break;
    default:
        fprintf(stderr, "[ERROR] (soft_demodulation) unsupported mod_order=%d\n", Qm);
        return;
    }
    // 對每個位元位置 j (從 0 到 Qm-1) 獨立計算 LLR
    for (int j = 0; j < Qm; ++j)
    {
        double d0_min = DBL_MAX, d1_min = DBL_MAX;

        // 遍歷所有 M 個星座點，尋找最小距離
        for (int pat = 0; pat < M; ++pat)
        {
            const int bj = (pat >> j) & 1; // 當前星座點對應的第 j 個位元值
            const double si = map[pat].i / nf;
            const double sq = map[pat].q / nf;

            const double di = rx_symbol.i - si;
            const double dq = rx_symbol.q - sq;
            const double d2 = di * di + dq * dq;

            if (bj == 0) // 如果第 j 位是 0
            {
                if (d2 < d0_min)
                    d0_min = d2;
            }
            else // 如果第 j 位是 1
            {
                if (d2 < d1_min)
                    d1_min = d2;
            }
        }
        // 應用 Max-Log-MAP 公式
        llr_out[j] = (d1_min - d0_min) / two_sigma2;
    }
}

// =====================================================================================
// --- 位元交織器/解交織器 (用於 double 和 int 類型) ---
// 這些是通用工具，用於在行主序(row-major)和列主序(column-major)數據佈局之間進行轉換。
// =====================================================================================

static inline void bit_interleave_double(const double *in, double *out, int E, ModulationOrder mod_order)
{
    if (!in || !out || E <= 0)
        return;
    const int Qm = (int)mod_order;
    if (Qm <= 0 || (E % Qm) != 0)
    {
        fprintf(stderr, "[ERROR] (bit_interleave_double) E=%d Qm=%d not compatible\n", E, Qm);
        return;
    }
    const int R = E / Qm;
    for (int i = 0; i < R; ++i)
    {
        for (int j = 0; j < Qm; ++j)
        {
            out[i + j * R] = in[i * Qm + j];
        }
    }
}

static inline void bit_deinterleave_double(const double *llr_in, double *llr_out, int E, ModulationOrder mod_order)
{
    if (!llr_in || !llr_out || E <= 0)
        return;
    const int Qm = (int)mod_order;
    if (Qm <= 0 || (E % Qm) != 0)
    {
        fprintf(stderr, "[ERROR] (bit_deinterleave_double) E=%d Qm=%d not compatible\n", E, Qm);
        return;
    }
    const int R = E / Qm;
    for (int i = 0; i < R; ++i)
    {
        for (int j = 0; j < Qm; ++j)
        {
            llr_out[i * Qm + j] = llr_in[i + j * R];
        }
    }
}

static inline void bit_interleave_int(const int *in, int *out, int E, ModulationOrder mod_order)
{
    if (!in || !out || E <= 0)
        return;
    const int Qm = (int)mod_order;
    if (Qm <= 0 || (E % Qm) != 0)
    {
        fprintf(stderr, "[ERROR] (bit_interleave_int) E=%d Qm=%d not compatible\n", E, Qm);
        return;
    }
    const int R = E / Qm;
    for (int i = 0; i < R; ++i)
    {
        for (int j = 0; j < Qm; ++j)
        {
            out[i + j * R] = in[i * Qm + j];
        }
    }
}

static inline void bit_deinterleave_int(const int *in, int *out, int E, ModulationOrder mod_order)
{
    if (!in || !out || E <= 0)
        return;
    const int Qm = (int)mod_order;
    if (Qm <= 0 || (E % Qm) != 0)
    {
        fprintf(stderr, "[ERROR] (bit_deinterleave_int) E=%d Qm=%d not compatible\n", E, Qm);
        return;
    }
    const int R = E / Qm;
    for (int i = 0; i < R; ++i)
    {
        for (int j = 0; j < Qm; ++j)
        {
            out[i * Qm + j] = in[i + j * R];
        }
    }
}

#endif
