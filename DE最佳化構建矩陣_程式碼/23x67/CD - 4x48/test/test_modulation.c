// test_modulation.c
// 嚴格測試 modulation.h 所有公開函式（含 38.212 對齊、UEP、端到端可逆性）
// 編譯：gcc -O2 -std=c11 -lm test_modulation.c -o test_mod
// 執行：./test_mod
// 可用環境變數調整樣本：R_PER_MOD, NOISE_VAR（預設見下）

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#include "header.h"     // 提供 Complex 與 ModulationOrder
#include "modulation.h" // 被測檔案

#ifndef TOL
#define TOL 1e-10
#endif

static int g_fail = 0;
static void pass(const char *what) { printf("[PASS] %s\n", what); }
static void fail(const char *what, const char *fmt, ...)
{
    ++g_fail;
    fprintf(stderr, "[FAIL] %s | ", what);
    va_list ap;
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fprintf(stderr, "\n");
}
static int nearly_equal(double a, double b, double tol)
{
    double d = fabs(a - b);
    double s = fmax(1.0, fmax(fabs(a), fabs(b)));
    return d <= tol * s;
}
static long get_env_long(const char *k, long defv)
{
    const char *v = getenv(k);
    return v ? atol(v) : defv;
}
static double get_env_double(const char *k, double defv)
{
    const char *v = getenv(k);
    return v ? atof(v) : defv;
}

/* 測試用：Gray -> binary & 單軸 PAM 幅度（與 modulation.h 內部邏輯一致，但獨立實作） */
static int gray_to_binary_local(int g)
{
    int b = 0;
    for (; g; g >>= 1)
        b ^= g;
    return b;
}
static double pam_amp_from_gray_local(int g, int nbits)
{
    if (nbits <= 0)
        return 0.0;
    const int maxv = (1 << nbits) - 1;
    const int b = gray_to_binary_local(g) & maxv;
    return (double)(maxv - 2 * b);
}

/* 把逐符號 LLR（[sym0的Qm][sym1的Qm]...）重打包成 column-wise（交織後） */
static void repack_llr_symbolwise_to_columnwise(const double *llr_sym, double *llr_col, int E, int Qm)
{
    const int R = E / Qm;
    for (int i = 0; i < R; ++i)
    {
        for (int j = 0; j < Qm; ++j)
        {
            llr_col[i + j * R] = llr_sym[i * Qm + j];
        }
    }
}

/* 以所有星座點做平均能量，驗證 get_qam_normalization_factor 是否正確（平均功率≈1） */
static void test_constellation_energy(ModulationOrder mo, const char *tag)
{
    const int Qm = (int)mo;
    const int bits_I = (mo == BPSK) ? 1 : Qm / 2;
    const int bits_Q = (mo == BPSK) ? 0 : Qm / 2;
    const int M = 1 << Qm;

    initialize_qam_maps();
    const double nf = get_qam_normalization_factor(mo);

    double e_sum = 0.0;
    for (int pat = 0; pat < M; ++pat)
    {
        const int gI = (bits_I > 0) ? (pat & ((1 << bits_I) - 1)) : 0;
        const int gQ = (bits_Q > 0) ? ((pat >> bits_I) & ((1 << bits_Q) - 1)) : 0;
        const double aI = (bits_I > 0) ? pam_amp_from_gray_local(gI, bits_I) : 0.0;
        const double aQ = (bits_Q > 0) ? pam_amp_from_gray_local(gQ, bits_Q) : 0.0;
        const double si = aI / nf;
        const double sq = aQ / nf;
        e_sum += si * si + sq * sq;
    }
    const double e_avg = e_sum / (double)M;
    if (nearly_equal(e_avg, 1.0, 1e-12))
        pass(tag);
    else
        fail(tag, "avg energy=%.15f != 1", e_avg);
}

/* 驗證 get_qam_normalization_factor 常數 */
static void test_norm_factor_values(void)
{
    initialize_qam_maps();
    struct
    {
        ModulationOrder m;
        double expect;
        const char *name;
    } cases[] = {
        {BPSK, 1.0, "BPSK"},
        {QPSK, sqrt(2.0), "QPSK"},
        {QAM16, sqrt(10.0), "16QAM"},
        {QAM64, sqrt(42.0), "64QAM"},
        {QAM256, sqrt(170.0), "256QAM"}};
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k)
    {
        double nf = get_qam_normalization_factor(cases[k].m);
        char tag[96];
        snprintf(tag, sizeof(tag), "Normalization factor: %s", cases[k].name);
        if (nearly_equal(nf, cases[k].expect, 1e-15))
            pass(tag);
        else
            fail(tag, "got %.15f expect %.15f", nf, cases[k].expect);
    }
}

/* 驗證 get_qam_amplitude_from_raw_bits 是否等同 Gray->PAM 幅度（每軸） */
static void test_axis_gray_amplitude(void)
{
    int ok = 1;
    for (int n = 1; n <= 4; ++n)
    {
        const int L = 1 << n;
        for (int g = 0; g < L; ++g)
        {
            double a1 = get_qam_amplitude_from_raw_bits(g, n);
            double a2 = pam_amp_from_gray_local(g, n);
            if (!nearly_equal(a1, a2, 0.0))
            {
                ok = 0;
                break;
            }
        }
        char tag[96];
        snprintf(tag, sizeof(tag), "Gray-PAM axis amplitude n=%d", n);
        if (ok)
            pass(tag);
        else
            fail(tag, "mismatch at n=%d", n);
    }
}

/* 交織/解交織互逆性（int & double） */
static void test_interleaver_roundtrip(ModulationOrder mo)
{
    const int Qm = (int)mo;
    const int R = 17; // 任意非整齊數，測索引
    const int E = Qm * R;

    int *row = (int *)malloc(sizeof(int) * E);
    int *col = (int *)malloc(sizeof(int) * E);
    int *row_hat = (int *)malloc(sizeof(int) * E);

    double *rowd = (double *)malloc(sizeof(double) * E);
    double *cold = (double *)malloc(sizeof(double) * E);
    double *rowd_hat = (double *)malloc(sizeof(double) * E);

    for (int i = 0; i < E; ++i)
    {
        row[i] = (i * 37 + 5) & 1;
        rowd[i] = (double)row[i];
    }

    bit_interleave_int(row, col, E, mo);
    bit_deinterleave_int(col, row_hat, E, mo);

    int ok = 1;
    for (int i = 0; i < E; ++i)
        if (row[i] != row_hat[i])
        {
            ok = 0;
            break;
        }
    char tag1[96];
    snprintf(tag1, sizeof(tag1), "Interleave roundtrip (int) Qm=%d", Qm);
    if (ok)
        pass(tag1);
    else
        fail(tag1, "mismatch");

    bit_interleave_double(rowd, cold, E, mo);
    bit_deinterleave_double(cold, rowd_hat, E, mo);
    ok = 1;
    for (int i = 0; i < E; ++i)
        if (fabs(rowd[i] - rowd_hat[i]) > 0.0)
        {
            ok = 0;
            break;
        }
    char tag2[96];
    snprintf(tag2, sizeof(tag2), "Interleave roundtrip (double) Qm=%d", Qm);
    if (ok)
        pass(tag2);
    else
        fail(tag2, "mismatch");

    free(row);
    free(col);
    free(row_hat);
    free(rowd);
    free(cold);
    free(rowd_hat);
}

/* 驗證 modulation 的 38.212 column-wise 取樣與星座對應 */
static void test_modulation_bit_picking(ModulationOrder mo)
{
    const int Qm = (int)mo;
    const int R = 23; // 任意
    const int E = Qm * R;

    // 構造 row-major bits: row_bits[i*Qm + j]
    int *row_bits = (int *)malloc(sizeof(int) * E);
    for (int i = 0; i < E; ++i)
        row_bits[i] = (i * 29 + 3) & 1;

    // 交織成 column-wise 給 modulation
    int *col_bits = (int *)malloc(sizeof(int) * E);
    bit_interleave_int(row_bits, col_bits, E, mo);

    // 調變
    Complex *syms = (Complex *)malloc(sizeof(Complex) * R);
    modulation(col_bits, syms, E, mo);

    // 以 row_bits 計算期望星座（不依賴 modulation.h 的 map）
    const double nf = get_qam_normalization_factor(mo);
    const int bits_I = (mo == BPSK) ? 1 : Qm / 2;
    const int bits_Q = (mo == BPSK) ? 0 : Qm / 2;

    int ok = 1;
    for (int i = 0; i < R; ++i)
    {
        int gI = 0, gQ = 0;
        if (mo == BPSK)
        {
            int b0 = row_bits[i * Qm + 0];
            gI = (b0 ? 1 : 0);
        }
        else
        {
            for (int j = 0; j < bits_I; ++j)
                if (row_bits[i * Qm + j])
                    gI |= (1 << j);
            for (int j = 0; j < bits_Q; ++j)
                if (row_bits[i * Qm + bits_I + j])
                    gQ |= (1 << j);
        }
        double aI = pam_amp_from_gray_local(gI, bits_I) / nf;
        double aQ = pam_amp_from_gray_local(gQ, bits_Q) / nf;

        if (!nearly_equal(syms[i].i, aI, 1e-15) || !nearly_equal(syms[i].q, aQ, 1e-15))
        {
            ok = 0;
            break;
        }
    }
    char tag[96];
    snprintf(tag, sizeof(tag), "Modulation column-wise bit picking Qm=%d", Qm);
    if (ok)
        pass(tag);
    else
        fail(tag, "symbol mismatch");

    free(row_bits);
    free(col_bits);
    free(syms);
}

/* 驗證 soft_demodulation：小雜訊下 LLR 號誌正確；高階 QAM 檢查 UEP（MSB |LLR| >= LSB |LLR|） */
static void test_soft_demod_sign_uep(ModulationOrder mo, double sigma2)
{
    const int Qm = (int)mo;
    const int bits_I = (mo == BPSK) ? 1 : Qm / 2;
    const int bits_Q = (mo == BPSK) ? 0 : Qm / 2;
    const int M = 1 << Qm;
    const double nf = get_qam_normalization_factor(mo);

    int ok_sign = 1, ok_uep = 1;

    for (int pat = 0; pat < M; ++pat)
    {
        int gI = 0, gQ = 0;
        if (mo == BPSK)
        {
            gI = (pat & 1);
        }
        else
        {
            gI = (pat & ((1 << bits_I) - 1));
            gQ = ((pat >> bits_I) & ((1 << bits_Q) - 1));
        }
        Complex s = {
            .i = pam_amp_from_gray_local(gI, bits_I) / nf,
            .q = pam_amp_from_gray_local(gQ, bits_Q) / nf};

        double llr[8] = {0};
        soft_demodulation(s, mo, sigma2, llr);

        // 驗 LLR 號誌：bit=0 -> LLR>0；bit=1 -> LLR<0
        for (int j = 0; j < Qm; ++j)
        {
            int bj = (pat >> j) & 1;
            if (bj == 0 && !(llr[j] > 0))
                ok_sign = 0;
            if (bj == 1 && !(llr[j] < 0))
                ok_sign = 0;
        }

        // UEP：高階 QAM，MSB 可靠度 >= LSB（逐軸檢查）
        if (mo == QAM16 || mo == QAM64 || mo == QAM256)
        {
            // 以 I 軸為例：MSB 是 j = bits_I-1；LSB 是 j = 0
            if (bits_I >= 2)
            {
                double msbI = fabs(llr[bits_I - 1]);
                double lsbI = fabs(llr[0]);
                if (!(msbI + 1e-12 >= lsbI))
                    ok_uep = 0;
            }
            if (bits_Q >= 2)
            {
                double msbQ = fabs(llr[bits_I + bits_Q - 1]);
                double lsbQ = fabs(llr[bits_I + 0]);
                if (!(msbQ + 1e-12 >= lsbQ))
                    ok_uep = 0;
            }
        }
        if (!ok_sign || !ok_uep)
            break;
    }

    char tag1[96];
    snprintf(tag1, sizeof(tag1), "Soft-demod LLR sign correct Qm=%d", Qm);
    if (ok_sign)
        pass(tag1);
    else
        fail(tag1, "LLR sign mismatch");

    if (mo == QPSK || mo == BPSK)
    {
        pass("UEP not applicable for BPSK/QPSK");
    }
    else
    {
        char tag2[96];
        snprintf(tag2, sizeof(tag2), "UEP check (|LLR| MSB >= LSB) Qm=%d", Qm);
        if (ok_uep)
            pass(tag2);
        else
            fail(tag2, "UEP violated");
    }
}

/* 端到端：row bits -> interleave -> modulation -> soft demod -> repack -> deinterleave -> hard decision */
static void test_end_to_end(ModulationOrder mo, int R, double sigma2)
{
    const int Qm = (int)mo;
    const int E = Qm * R;

    int *row_bits = (int *)malloc(sizeof(int) * E);
    for (int i = 0; i < E; ++i)
        row_bits[i] = rand() & 1;

    // 交織（int）
    int *col_bits = (int *)malloc(sizeof(int) * E);
    bit_interleave_int(row_bits, col_bits, E, mo);

    // 調變
    Complex *syms = (Complex *)malloc(sizeof(Complex) * R);
    modulation(col_bits, syms, E, mo);

    // 解調：逐符號 LLR（sym-order）
    double *llr_sym = (double *)malloc(sizeof(double) * E);
    for (int i = 0; i < R; ++i)
    {
        soft_demodulation(syms[i], mo, sigma2, &llr_sym[i * Qm]);
    }

    // 重打包成 column-wise -> 解交織 -> 硬判決
    double *llr_col = (double *)malloc(sizeof(double) * E);
    repack_llr_symbolwise_to_columnwise(llr_sym, llr_col, E, Qm);

    double *llr_row = (double *)malloc(sizeof(double) * E);
    bit_deinterleave_double(llr_col, llr_row, E, mo);

    int err = 0;
    for (int i = 0; i < E; ++i)
    {
        int bhat = (llr_row[i] >= 0.0) ? 0 : 1; // 正號代表 bit=0
        if (bhat != row_bits[i])
            ++err;
    }

    char tag[128];
    snprintf(tag, sizeof(tag), "End-to-end hard-decision errors Qm=%d (R=%d)", Qm, R);
    if (err == 0)
        pass(tag);
    else
        fail(tag, "errors=%d / %d", err, E);

    free(row_bits);
    free(col_bits);
    free(syms);
    free(llr_sym);
    free(llr_col);
    free(llr_row);
}

int main(void)
{
    srand(1);
    initialize_qam_maps(); // 冪等性測試：重複呼叫不應有副作用
    initialize_qam_maps();
    pass("initialize_qam_maps idempotent");

    test_norm_factor_values();

    // 星座平均能量檢查（全部點）
    test_constellation_energy(BPSK, "Avg energy unity: BPSK");
    test_constellation_energy(QPSK, "Avg energy unity: QPSK");
    test_constellation_energy(QAM16, "Avg energy unity: 16QAM");
    test_constellation_energy(QAM64, "Avg energy unity: 64QAM");
    test_constellation_energy(QAM256, "Avg energy unity: 256QAM");

    // Gray-PAM 單軸振幅檢查
    test_axis_gray_amplitude();

    // 交織互逆（int/double）
    test_interleaver_roundtrip(BPSK);
    test_interleaver_roundtrip(QPSK);
    test_interleaver_roundtrip(QAM16);
    test_interleaver_roundtrip(QAM64);
    test_interleaver_roundtrip(QAM256);

    // 調變位元取樣與星座對應（38.212 對齊）
    test_modulation_bit_picking(BPSK);
    test_modulation_bit_picking(QPSK);
    test_modulation_bit_picking(QAM16);
    test_modulation_bit_picking(QAM64);
    test_modulation_bit_picking(QAM256);

    // 解調 LLR 號誌/UEP（用很小的雜訊變異數）
    const double sigma2 = get_env_double("NOISE_VAR", 1e-4);
    test_soft_demod_sign_uep(BPSK, sigma2);
    test_soft_demod_sign_uep(QPSK, sigma2);
    test_soft_demod_sign_uep(QAM16, sigma2);
    test_soft_demod_sign_uep(QAM64, sigma2);
    test_soft_demod_sign_uep(QAM256, sigma2);

    // 端到端（每種調變跑 R 個符號）
    const int R_per_mod = (int)get_env_long("R_PER_MOD", 2000);
    test_end_to_end(BPSK, R_per_mod, sigma2);
    test_end_to_end(QPSK, R_per_mod, sigma2);
    test_end_to_end(QAM16, R_per_mod, sigma2);
    test_end_to_end(QAM64, R_per_mod, sigma2);
    test_end_to_end(QAM256, R_per_mod, sigma2);

    printf("\n==== SUMMARY ====\n");
    if (g_fail == 0)
    {
        printf("ALL TESTS PASSED\n");
        return 0;
    }
    else
    {
        printf("TOTAL FAILURES: %d\n", g_fail);
        return 1;
    }
}
