#ifndef ALGEBRA_UTILS_H
#define ALGEBRA_UTILS_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* ============================================================================
 *  有限域 GF(p) 的結構與基本運算
 * ==========================================================================*/

typedef struct
{
    int p;          /* 素數模數 */
    int generator;  /* 乘法群生成元 (primitive root) */
    int *exp_table; /* 指數表：k -> g^k (mod p) */
    int *log_table; /* 對數表：x -> k, 使得 g^k = x */
} GaloisField;

/* -------------------- 內部輔助函式 -------------------- */

/* 整數模指數運算：計算 base^exp mod mod */
static inline int int_modexp(int base, int exp, int mod)
{
    long long result = 1;
    long long b = base % mod;
    int e = exp;
    if (mod <= 1)
        return 0;
    if (e < 0)
    {
        fprintf(stderr, "[GF] Negative exponent in int_modexp: %d\n", exp);
        return 0;
    }
    while (e > 0)
    {
        if (e & 1)
            result = (result * b) % mod;
        b = (b * b) % mod;
        e >>= 1;
    }
    return (int)result;
}

/* 判斷整數是否為質數 */
static inline bool is_prime_int(int n)
{
    if (n <= 1)
        return false;
    if (n <= 3)
        return true;
    if ((n % 2) == 0 || (n % 3) == 0)
        return false;
    for (int i = 5; (long long)i * i <= n; i = i + 6)
    {
        if ((n % i) == 0 || (n % (i + 2)) == 0)
            return false;
    }
    return true;
}

/* 對 p-1 做質因數分解，結果存到 prime_factors 中 */
static inline int factor_p_minus_1(int p, int *prime_factors, int max_factors)
{
    int n = p - 1;
    int count = 0;
    if ((n % 2) == 0)
    {
        if (count < max_factors)
            prime_factors[count++] = 2;
        while ((n % 2) == 0)
            n /= 2;
    }
    for (int f = 3; (long long)f * f <= n; f += 2)
    {
        if ((n % f) == 0)
        {
            if (count < max_factors)
                prime_factors[count++] = f;
            while ((n % f) == 0)
                n /= f;
        }
    }
    if (n > 1)
    {
        if (count < max_factors)
            prime_factors[count++] = n;
    }
    return count;
}

/* 檢查 g 是否為 GF(p) 的 primitive root */
static inline bool is_primitive_root_for_prime(int p, int g, const int *prime_factors, int num_factors)
{
    if (g <= 0 || g >= p)
        return false;
    int phi = p - 1;
    for (int i = 0; i < num_factors; ++i)
    {
        int q = prime_factors[i];
        if (int_modexp(g, phi / q, p) == 1)
        {
            return false;
        }
    }
    return true;
}

/* 檢查 GF 結構內部 exp/log table 是否一致 */
static inline bool validate_galois_field(const GaloisField *gf)
{
    if (!gf || !gf->exp_table || !gf->log_table)
        return false;
    int p = gf->p;
    if (!is_prime_int(p))
    {
        fprintf(stderr, "[GF] Validation failed: p=%d is not prime.\n", p);
        return false;
    }
    if (gf->log_table[0] != -1)
    {
        fprintf(stderr, "[GF] Validation failed: log_table[0] must be -1.\n");
        return false;
    }
    for (int k = 0; k < p - 1; ++k)
    {
        int e = gf->exp_table[k];
        if (e <= 0 || e >= p)
        {
            fprintf(stderr, "[GF] Validation failed: exp_table[%d]=%d out of range.\n", k, e);
            return false;
        }
        if (gf->log_table[e] != k)
        {
            fprintf(stderr, "[GF] Validation failed: exp/log mismatch at exp[%d]=%d, log(%d)=%d.\n", k, e, e, gf->log_table[e]);
            return false;
        }
    }
    return true;
}

/* -------------------- 公共接口：建立與釋放 GF(p) -------------------- */

/* 建立 GF(p) 結構並初始化 exp/log table，p 必須為質數 */
static inline GaloisField *create_galois_field(int p)
{
    if (!is_prime_int(p))
    {
        fprintf(stderr, "[GF] create_galois_field: p=%d is not prime.\n", p);
        return NULL;
    }
    printf("[GF] Creating GF(%d)...\n", p);
    clock_t t_start = clock(); /* 記錄開始時間 */

    int generator = -1;

    /* 對 p=769，依論文指定直接使用 g=11 */
    if (p == 769)
    {
        generator = 11;
        printf("[GF] Using forced generator g=%d for GF(%d) as per paper.\n", generator, p);
    }
    else
    {
        int prime_factors[32];
        int num_factors = factor_p_minus_1(p, prime_factors, 32);
        for (int g = 2; g < p; ++g)
        {
            if (is_primitive_root_for_prime(p, g, prime_factors, num_factors))
            {
                generator = g;
                break;
            }
        }
        if (generator < 0)
        {
            fprintf(stderr, "[GF] Failed to find primitive root for p=%d.\n", p);
            return NULL;
        }
        printf("[GF] Found primitive root g=%d for p=%d.\n", generator, p);
    }

    GaloisField *gf = (GaloisField *)malloc(sizeof(GaloisField));
    if (!gf)
    {
        fprintf(stderr, "[GF] malloc GaloisField failed.\n");
        return NULL;
    }

    gf->p = p;
    gf->generator = generator;
    gf->exp_table = (int *)malloc((size_t)p * sizeof(int));
    gf->log_table = (int *)malloc((size_t)p * sizeof(int));

    if (!gf->exp_table || !gf->log_table)
    {
        fprintf(stderr, "[GF] malloc exp/log table failed.\n");
        free(gf->exp_table);
        free(gf->log_table);
        free(gf);
        return NULL;
    }

    /* 初始化 log_table 為 -1，表示尚未指派 */
    for (int i = 0; i < p; ++i)
        gf->log_table[i] = -1;

    /* 建立 exp/log 對應表：exp_table[k] = g^k (mod p)，log_table[x] = k */
    int x = 1;
    for (int k = 0; k < p - 1; ++k)
    {
        gf->exp_table[k] = x;
        if (gf->log_table[x] != -1)
        {
            fprintf(stderr, "[GF] Duplicate mapping in log_table for x=%d.\n", x);
            free(gf->exp_table);
            free(gf->log_table);
            free(gf);
            return NULL;
        }
        gf->log_table[x] = k;
        x = (int)((1LL * x * generator) % p);
    }
    /* 週期 p-1，方便 gf_exp 使用 */
    gf->exp_table[p - 1] = 1;

    if (!validate_galois_field(gf))
    {
        fprintf(stderr, "[GF] validate_galois_field failed after creation.\n");
        free(gf->exp_table);
        free(gf->log_table);
        free(gf);
        return NULL;
    }

    clock_t t_end = clock();
    double elapsed = (double)(t_end - t_start) / CLOCKS_PER_SEC;
    printf("[GF] GF(%d) created successfully. generator=%d, elapsed=%.3f sec\n", p, generator, elapsed);
    return gf;
}

/* 釋放 GF 結構 */
static inline void free_galois_field(GaloisField *gf)
{
    if (!gf)
        return;
    free(gf->exp_table);
    free(gf->log_table);
    free(gf);
}

/* -------------------- 公共接口：GF(p) 運算 -------------------- */

/* 加法：a + b (mod p) */
static inline int gf_add(const GaloisField *gf, int a, int b)
{
    int s = (a + b) % gf->p;
    return (s < 0) ? s + gf->p : s;
}

/* 減法：a - b (mod p) */
static inline int gf_sub(const GaloisField *gf, int a, int b)
{
    int d = (a - b) % gf->p;
    return (d < 0) ? d + gf->p : d;
}

/* 乘法：a * b (mod p) */
static inline int gf_mul(const GaloisField *gf, int a, int b)
{
    long long m = (long long)a * (long long)b;
    return (int)(m % gf->p);
}

/* 對數：log_g(a)，a=0 時傳回 -1 */
static inline int gf_log(const GaloisField *gf, int a)
{
    return (a > 0 && a < gf->p) ? gf->log_table[a] : -1;
}

/* 指數：g^k，k 以 (p-1) 為週期 */
static inline int gf_exp(const GaloisField *gf, int k)
{
    int period = gf->p - 1;
    int kk = k % period;
    return gf->exp_table[(kk < 0) ? kk + period : kk];
}

/* ============================================================================
 *  T_cc 相關定義與工具
 * ==========================================================================*/

/* Tcc 生成方法，對應論文中各種代數構造形式 */
typedef enum
{
    TCC_METHOD_ADD_POWERS = 0,
    TCC_METHOD_SUB_POWERS = 1,
    TCC_METHOD_ETA_ALPHA_IR_PLUS_ALPHA_JC = 2,
    TCC_METHOD_LOG_ADD_POWERS = 3,
    TCC_METHOD_LOG_SUB_POWERS = 4,
    TCC_METHOD_LOG_ETA_ALPHA_IR_PLUS_ALPHA_JC = 5
} TccMethod;

/* 配置整數矩陣 (rows x cols)，並初始化為 -1 */
static inline int **alloc_int_mat(int rows, int cols)
{
    if (rows <= 0 || cols <= 0)
        return NULL;
    int **mat = (int **)malloc((size_t)rows * sizeof(int *));
    if (!mat)
    {
        fprintf(stderr, "[INT_MAT] malloc rows failed (rows=%d).\n", rows);
        return NULL;
    }
    for (int i = 0; i < rows; ++i)
    {
        mat[i] = (int *)malloc((size_t)cols * sizeof(int));
        if (!mat[i])
        {
            fprintf(stderr, "[INT_MAT] malloc row %d failed.\n", i);
            for (int k = 0; k < i; ++k)
                free(mat[k]);
            free(mat);
            return NULL;
        }
        memset(mat[i], -1, (size_t)cols * sizeof(int));
    }
    return mat;
}

/* 釋放 Tcc 表 (或一般 int 矩陣) */
static inline void free_tcc_table(int **T_cc, int rows)
{
    if (!T_cc)
        return;
    for (int i = 0; i < rows; ++i)
        free(T_cc[i]);
    free(T_cc);
}

/* 產生多行 T_cc 候選表：
 *   - gf:        GF(p)
 *   - ns_row:    S_row 長度
 *   - n_cols:    設計用的列長 (對應 BG 有效欄數，例如 26)
 *   - S_row:     row seeds (i_r)
 *   - S_col:     column seeds (j_c)
 *   - eta_list:  eta 參數集合
 *   - num_eta:   eta 數量
 *   - method_list:  TCC_METHOD_* 集合
 *   - num_method:   方法數量
 *   - Nt_rows_out:  輸出實際有效 rows 數
 */
static inline int **generate_tcc_table_multi(GaloisField *gf, int ns_row, int n_cols, const long *S_row, const long *S_col,
                                             const long *eta_list, int num_eta, const TccMethod *method_list, int num_method, int *Nt_rows_out)
{
    if (!gf || !S_row || !S_col || !eta_list || !method_list || !Nt_rows_out)
    {
        fprintf(stderr, "[TCC] Invalid arguments to generate_tcc_table_multi.\n");
        return NULL;
    }
    if (ns_row <= 0 || n_cols <= 0 || num_eta <= 0 || num_method <= 0)
    {
        fprintf(stderr, "[TCC] Non-positive dimension in generate_tcc_table_multi.\n");
        return NULL;
    }

    int p = gf->p;
    *Nt_rows_out = 0;
    long long max_rows_ll = (long long)ns_row * (long long)num_eta * (long long)num_method;
    if (max_rows_ll <= 0 || max_rows_ll > 10000000LL)
    {
        fprintf(stderr, "[TCC] max_rows=%lld unreasonable.\n", max_rows_ll);
        return NULL;
    }

    int max_rows = (int)max_rows_ll;
    int **T_cc_full = alloc_int_mat(max_rows, n_cols);
    if (!T_cc_full)
    {
        fprintf(stderr, "[TCC] Failed to alloc T_cc_full (rows=%d, cols=%d).\n", max_rows, n_cols);
        return NULL;
    }

    printf("[TCC] Generating T_cc table: ns_row=%d, n_cols=%d, num_eta=%d, num_method=%d (max_rows=%d)\n",
           ns_row, n_cols, num_eta, num_method, max_rows);

    clock_t t_start = clock(); /* 記錄 T_cc 生成開始時間 */

    int row_idx = 0;
    for (int ir_idx = 0; ir_idx < ns_row; ++ir_idx)
    {
        long ir_seed = S_row[ir_idx];

        for (int eta_idx = 0; eta_idx < num_eta; ++eta_idx)
        {
            int eta_mod = (int)(eta_list[eta_idx] % p);
            if (eta_mod < 0)
                eta_mod += p;

            for (int m_idx = 0; m_idx < num_method; ++m_idx)
            {
                if (row_idx >= max_rows)
                    break;

                TccMethod method = method_list[m_idx];
                bool valid_row = true;

                for (int j = 0; j < n_cols; ++j)
                {
                    /* i_r, j_c 為 index (0..p-2)，用於 gf_exp 取得 alpha_ir, alpha_jc */
                    int i_r = (int)(ir_seed % (p - 1));
                    int j_c = (int)(S_col[j] % (p - 1));

                    int alpha_ir = gf_exp(gf, i_r);
                    int alpha_jc = gf_exp(gf, j_c);
                    int val = 0;

                    switch (method)
                    {
                    /* 非 log 類：直接在 GF(p) 上做加/減/線性組合，結果視為一個整數值 */
                    case TCC_METHOD_ADD_POWERS:
                        val = gf_add(gf, alpha_ir, gf_mul(gf, eta_mod, alpha_jc));
                        break;
                    case TCC_METHOD_SUB_POWERS:
                        val = gf_sub(gf, alpha_ir, gf_mul(gf, eta_mod, alpha_jc));
                        break;
                    case TCC_METHOD_ETA_ALPHA_IR_PLUS_ALPHA_JC:
                        val = gf_add(gf, gf_mul(gf, eta_mod, alpha_ir), alpha_jc);
                        break;

                    /* log 類：先做相同線性組合，再取 log_g(...) 當成指數值 */
                    case TCC_METHOD_LOG_ADD_POWERS:
                        val = gf_add(gf, alpha_ir, gf_mul(gf, eta_mod, alpha_jc));
                        break;
                    case TCC_METHOD_LOG_SUB_POWERS:
                        val = gf_sub(gf, alpha_ir, gf_mul(gf, eta_mod, alpha_jc));
                        break;
                    case TCC_METHOD_LOG_ETA_ALPHA_IR_PLUS_ALPHA_JC:
                        val = gf_add(gf, gf_mul(gf, eta_mod, alpha_ir), alpha_jc);
                        break;
                    default:
                        valid_row = false;
                        break;
                    }

                    if (!valid_row)
                        break;

                    /* LOG 類方法：不允許 val=0，且需轉換為 log(index) */
                    if (method >= TCC_METHOD_LOG_ADD_POWERS)
                    {
                        if (val == 0)
                        {
                            valid_row = false;
                            break;
                        }
                        val = gf_log(gf, val);
                        if (val < 0)
                        {
                            valid_row = false;
                            break;
                        }
                    }

                    T_cc_full[row_idx][j] = val;
                }

                if (valid_row)
                    row_idx++;
            }
        }

        /* 每處理一定數量的 S_row，輸出一次進度，避免卡死時看不到狀態 */
        if (ir_idx % 100 == 0 && ir_idx > 0)
            printf("[TCC]  ... processed ir_idx %d / %d, valid_rows=%d\n", ir_idx, ns_row, row_idx);
    }

    printf("[TCC] Generation finished. Valid rows = %d\n", row_idx);
    if (row_idx <= 0)
    {
        free_tcc_table(T_cc_full, max_rows);
        return NULL;
    }

    /* 將有效 row 壓縮成精簡版 T_cc */
    int **T_cc = (int **)malloc((size_t)row_idx * sizeof(int *));
    if (!T_cc)
    {
        free_tcc_table(T_cc_full, max_rows);
        return NULL;
    }
    for (int i = 0; i < row_idx; ++i)
        T_cc[i] = T_cc_full[i];
    for (int i = row_idx; i < max_rows; ++i)
        free(T_cc_full[i]);
    free(T_cc_full);

    *Nt_rows_out = row_idx;

    clock_t t_end = clock();
    double elapsed = (double)(t_end - t_start) / CLOCKS_PER_SEC;
    printf("[TCC] T_cc table generation done. rows=%d, cols=%d, elapsed=%.3f sec\n",
           row_idx, n_cols, elapsed);

    return T_cc;
}

/* ============================================================================
 *  新 BG1' (46x68) 的固定區塊
 *  - B 區塊: row 0..3, col 22..25 (4x4)
 *  - I 區塊: row 4..44, col 26..66，且 (row-4) == (col-26) (41x41 單位矩陣)
 * ==========================================================================*/

/* 判斷是否屬於 B 區塊 (4x4) */
static inline bool is_in_B_block(int row, int col)
{
    return (row >= 0 && row < 4 && col >= 22 && col < 26);
}

/* 判斷是否屬於 I 區塊 (對角線為 1 的 41x41 單位矩陣對應 exponent=0) */
static inline bool is_in_I_block(int row, int col)
{
    if (row < 4 || row >= 46 || col < 26 || col >= 68)
        return false;
    return ((row - 4) == (col - 26));
}

/* 判斷此位置是否為固定 exponent (B 區或 I 區) */
static inline bool is_fixed_exponent_position(int row, int col)
{
    return is_in_B_block(row, col) || is_in_I_block(row, col);
}

/* 取得 I 區固定 exponent 值：I 區為 0，其餘為 -1 */
static inline int get_fixed_exponent_I_block(int row, int col)
{
    return is_in_I_block(row, col) ? 0 : -1;
}

/* 初始化 exponent 矩陣 P：
 *   - 先根據 BG(0/1) 對應：
 *       B=0 → P=-1
 *       B=1 且在 B 區 → 使用 fixed_b_block
 *       B=1 且在 I 區 → exponent=0
 *       B=1 其他區 → 初始設為 -1，留給搜尋程序填入
 */
static inline void init_exponent_matrix_with_fixed_blocks(int **P, const uint8_t *const *B, int m, int n, const int fixed_b_block[4][4])
{
    if (!P || !B || !fixed_b_block)
        return;
    printf("[P_INIT] Initializing exponent matrix with fixed B/I blocks...\n");

    clock_t t_start = clock(); /* 記錄初始化開始時間 */

    for (int i = 0; i < m; ++i)
    {
        const uint8_t *Brow = B[i];
        for (int j = 0; j < n; ++j)
        {
            if (!Brow || !Brow[j])
            {
                /* BG 上為 0 的位置 → 永遠為 -1 (無 edge) */
                P[i][j] = -1;
            }
            else if (is_in_B_block(i, j))
            {
                /* B 區塊：固定為給定的 4x4 exponent 模式 */
                P[i][j] = fixed_b_block[i][j - 22];
            }
            else if (is_in_I_block(i, j))
            {
                /* I 區塊：固定為單位矩陣 exponent=0 */
                P[i][j] = 0;
            }
            else
            {
                /* 其他有 edge 的位置，先給 -1，後續由 T_cc 搜尋結果填入 */
                P[i][j] = -1;
            }
        }
    }

    clock_t t_end = clock();
    double elapsed = (double)(t_end - t_start) / CLOCKS_PER_SEC;
    printf("[P_INIT] Exponent matrix initialization done. elapsed=%.6f sec\n", elapsed);
}

/* 使用 T_cc 的某一行覆蓋 LDPC 的某一 row：
 *   - 僅對「BG=1 且非固定 B/I 位置」覆蓋 exponent
 *   - BG=0 → P=-1
 *   - 固定區塊保留原值
 */
static inline void apply_row_from_tcc(int **P, const int *const *T_cc, const uint8_t *const *B, int ldpc_row, int tcc_row, int n_cols)
{
    if (!P || !T_cc || !B || ldpc_row < 0 || tcc_row < 0)
        return;

    const uint8_t *Brow = B[ldpc_row];
    const int *Trow = T_cc[tcc_row];
    if (!Brow || !Trow)
        return;

    for (int j = 0; j < n_cols; ++j)
    {
        if (!Brow[j])
        {
            /* 沒有 edge → P=-1 */
            P[ldpc_row][j] = -1;
        }
        else if (!is_fixed_exponent_position(ldpc_row, j))
        {
            /* 非固定位置 → 套用 T_cc 對應值 */
            P[ldpc_row][j] = Trow[j];
        }
        /* 若為固定位置 (B/I)，則保持原本的 exponent，不在此覆寫 */
    }
}

/* ============================================================================
 *  Graph Adjacency Structure for Optimized DFS
 *  - 用於將稀疏矩陣 B 轉換為鄰接表，加速 Cycle 搜尋
 * ==========================================================================*/

typedef struct
{
    int m_rows;       /* 總行數 */
    int n_cols;       /* 總列數 */
    int *row_degrees; /* row_degrees[i] = Row i 連接的 Col 數量 (Degree) */
    int **row_adj;    /* row_adj[i][k] = Row i 連接的第 k 個 Col index */
    int *col_degrees; /* col_degrees[j] = Col j 連接的 Row 數量 (Degree) */
    int **col_adj;    /* col_adj[j][k] = Col j 連接的第 k 個 Row index */
} AdjacencyGraph;

/* 建立 AdjacencyGraph 結構
 * 輸入：Binary Base Matrix B (m x n)
 * 輸出：指標指向新建的 AdjacencyGraph (失敗回傳 NULL)
 */
static inline AdjacencyGraph *build_adjacency_graph(const uint8_t *const *B, int m, int n)
{
    if (!B || m <= 0 || n <= 0)
    {
        fprintf(stderr, "[GRAPH] Invalid input to build_adjacency_graph.\n");
        return NULL;
    }

    AdjacencyGraph *ag = (AdjacencyGraph *)malloc(sizeof(AdjacencyGraph));
    if (!ag)
        return NULL;

    ag->m_rows = m;
    ag->n_cols = n;

    /* 1. 分配 Degree 陣列並初始化 */
    ag->row_degrees = (int *)calloc((size_t)m, sizeof(int));
    ag->col_degrees = (int *)calloc((size_t)n, sizeof(int));
    if (!ag->row_degrees || !ag->col_degrees)
    {
        free(ag->row_degrees);
        free(ag->col_degrees);
        free(ag);
        return NULL;
    }

    /* 計算每個 Row 和 Col 的 Degree */
    for (int i = 0; i < m; ++i)
    {
        if (!B[i])
            continue;
        for (int j = 0; j < n; ++j)
        {
            if (B[i][j])
            {
                ag->row_degrees[i]++;
                ag->col_degrees[j]++;
            }
        }
    }

    /* 2. 分配 Adjacency List 指標陣列 */
    ag->row_adj = (int **)malloc((size_t)m * sizeof(int *));
    ag->col_adj = (int **)malloc((size_t)n * sizeof(int *));
    if (!ag->row_adj || !ag->col_adj)
    {
        /* Error handling: free partially allocated */
        free(ag->row_degrees);
        free(ag->col_degrees);
        free(ag->row_adj); // free(NULL) is safe
        free(ag->col_adj);
        free(ag);
        return NULL;
    }

    /* 為每個 Row/Col 分配具體的鄰接陣列空間 */
    for (int i = 0; i < m; ++i)
    {
        if (ag->row_degrees[i] > 0)
        {
            ag->row_adj[i] = (int *)malloc((size_t)ag->row_degrees[i] * sizeof(int));
        }
        else
        {
            ag->row_adj[i] = NULL;
        }
    }
    for (int j = 0; j < n; ++j)
    {
        if (ag->col_degrees[j] > 0)
        {
            ag->col_adj[j] = (int *)malloc((size_t)ag->col_degrees[j] * sizeof(int));
        }
        else
        {
            ag->col_adj[j] = NULL;
        }
    }

    /* 3. 填入鄰接資訊 (使用暫時的 counter 來追蹤填寫進度) */
    int *row_current = (int *)calloc((size_t)m, sizeof(int));
    int *col_current = (int *)calloc((size_t)n, sizeof(int));
    if (!row_current || !col_current)
    {
        // Cleanup is complex here, relying on OS or simplified error exit in practice
        fprintf(stderr, "[GRAPH] Memory allocation failed during graph population.\n");
        // For strict correctness, we should implement a full cleanup here
        free(row_current);
        free(col_current);
        // ... (skip full cleanup for brevity, in production do proper free)
        return NULL;
    }

    for (int i = 0; i < m; ++i)
    {
        if (!B[i])
            continue;
        for (int j = 0; j < n; ++j)
        {
            if (B[i][j])
            {
                /* 加到 Row i 的鄰接表 */
                ag->row_adj[i][row_current[i]++] = j;
                /* 加到 Col j 的鄰接表 */
                ag->col_adj[j][col_current[j]++] = i;
            }
        }
    }

    free(row_current);
    free(col_current);

    printf("[GRAPH] Adjacency graph built: %d rows, %d cols.\n", m, n);
    return ag;
}

/* 釋放 AdjacencyGraph 記憶體 */
static inline void free_adjacency_graph(AdjacencyGraph *ag)
{
    if (!ag)
        return;

    if (ag->row_adj)
    {
        for (int i = 0; i < ag->m_rows; ++i)
        {
            free(ag->row_adj[i]);
        }
        free(ag->row_adj);
    }
    if (ag->col_adj)
    {
        for (int j = 0; j < ag->n_cols; ++j)
        {
            free(ag->col_adj[j]);
        }
        free(ag->col_adj);
    }

    free(ag->row_degrees);
    free(ag->col_degrees);
    free(ag);
}

#endif /* ALGEBRA_UTILS_H */