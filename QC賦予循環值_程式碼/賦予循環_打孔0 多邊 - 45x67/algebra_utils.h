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

static inline int int_modexp(int base, int exp, int mod)
{
    long long result = 1;
    long long b = base % mod;
    int e = exp;
    if (mod <= 1) return 0;
    if (e < 0) {
        fprintf(stderr, "[GF] Negative exponent in int_modexp: %d\n", exp);
        return 0;
    }
    while (e > 0) {
        if (e & 1) result = (result * b) % mod;
        b = (b * b) % mod;
        e >>= 1;
    }
    return (int)result;
}

static inline bool is_prime_int(int n)
{
    if (n <= 1) return false;
    if (n <= 3) return true;
    if ((n % 2) == 0 || (n % 3) == 0) return false;
    for (int i = 5; (long long)i * i <= n; i = i + 6) {
        if ((n % i) == 0 || (n % (i + 2)) == 0) return false;
    }
    return true;
}

static inline int factor_p_minus_1(int p, int *prime_factors, int max_factors)
{
    int n = p - 1;
    int count = 0;
    if ((n % 2) == 0) {
        if (count < max_factors) prime_factors[count++] = 2;
        while ((n % 2) == 0) n /= 2;
    }
    for (int f = 3; (long long)f * f <= n; f += 2) {
        if ((n % f) == 0) {
            if (count < max_factors) prime_factors[count++] = f;
            while ((n % f) == 0) n /= f;
        }
    }
    if (n > 1) {
        if (count < max_factors) prime_factors[count++] = n;
    }
    return count;
}

static inline bool is_primitive_root_for_prime(int p, int g, const int *prime_factors, int num_factors)
{
    if (g <= 0 || g >= p) return false;
    int phi = p - 1;
    for (int i = 0; i < num_factors; ++i) {
        int q = prime_factors[i];
        if (int_modexp(g, phi / q, p) == 1) return false;
    }
    return true;
}

static inline bool validate_galois_field(const GaloisField *gf)
{
    if (!gf || !gf->exp_table || !gf->log_table) return false;
    int p = gf->p;
    if (!is_prime_int(p)) return false;
    if (gf->log_table[0] != -1) return false;
    for (int k = 0; k < p - 1; ++k) {
        int e = gf->exp_table[k];
        if (e <= 0 || e >= p) return false;
        if (gf->log_table[e] != k) return false;
    }
    return true;
}

/* -------------------- 公共接口：建立與釋放 GF(p) -------------------- */

static inline GaloisField *create_galois_field(int p)
{
    if (!is_prime_int(p)) return NULL;
    printf("[GF] Creating GF(%d)...\n", p);
    clock_t t_start = clock(); 

    int generator = -1;
    if (p == 769) {
        generator = 11;
        printf("[GF] Using forced generator g=%d for GF(%d) as per paper.\n", generator, p);
    } else {
        int prime_factors[32];
        int num_factors = factor_p_minus_1(p, prime_factors, 32);
        for (int g = 2; g < p; ++g) {
            if (is_primitive_root_for_prime(p, g, prime_factors, num_factors)) {
                generator = g;
                break;
            }
        }
    }

    if (generator < 0) return NULL;

    GaloisField *gf = (GaloisField *)malloc(sizeof(GaloisField));
    if (!gf) return NULL;

    gf->p = p;
    gf->generator = generator;
    gf->exp_table = (int *)malloc((size_t)p * sizeof(int));
    gf->log_table = (int *)malloc((size_t)p * sizeof(int));

    if (!gf->exp_table || !gf->log_table) {
        free(gf->exp_table); free(gf->log_table); free(gf);
        return NULL;
    }

    for (int i = 0; i < p; ++i) gf->log_table[i] = -1;

    int x = 1;
    for (int k = 0; k < p - 1; ++k) {
        gf->exp_table[k] = x;
        gf->log_table[x] = k;
        x = (int)((1LL * x * generator) % p);
    }
    gf->exp_table[p - 1] = 1;

    if (!validate_galois_field(gf)) {
        free(gf->exp_table); free(gf->log_table); free(gf);
        return NULL;
    }

    clock_t t_end = clock();
    double elapsed = (double)(t_end - t_start) / CLOCKS_PER_SEC;
    printf("[GF] GF(%d) created successfully. generator=%d, elapsed=%.3f sec\n", p, generator, elapsed);
    return gf;
}

static inline void free_galois_field(GaloisField *gf)
{
    if (!gf) return;
    free(gf->exp_table);
    free(gf->log_table);
    free(gf);
}

/* -------------------- 公共接口：GF(p) 運算 -------------------- */

static inline int gf_add(const GaloisField *gf, int a, int b) {
    int s = (a + b) % gf->p;
    return (s < 0) ? s + gf->p : s;
}

static inline int gf_sub(const GaloisField *gf, int a, int b) {
    int d = (a - b) % gf->p;
    return (d < 0) ? d + gf->p : d;
}

static inline int gf_mul(const GaloisField *gf, int a, int b) {
    long long m = (long long)a * (long long)b;
    return (int)(m % gf->p);
}

static inline int gf_log(const GaloisField *gf, int a) {
    return (a > 0 && a < gf->p) ? gf->log_table[a] : -1;
}

static inline int gf_exp(const GaloisField *gf, int k) {
    int period = gf->p - 1;
    int kk = k % period;
    return gf->exp_table[(kk < 0) ? kk + period : kk];
}

/* ============================================================================
 *  T_cc 相關定義與工具
 * ==========================================================================*/

typedef enum {
    TCC_METHOD_ADD_POWERS = 0,
    TCC_METHOD_SUB_POWERS = 1,
    TCC_METHOD_ETA_ALPHA_IR_PLUS_ALPHA_JC = 2,
    TCC_METHOD_LOG_ADD_POWERS = 3,
    TCC_METHOD_LOG_SUB_POWERS = 4,
    TCC_METHOD_LOG_ETA_ALPHA_IR_PLUS_ALPHA_JC = 5
} TccMethod;

static inline int **alloc_int_mat(int rows, int cols)
{
    if (rows <= 0 || cols <= 0) return NULL;
    int **mat = (int **)malloc((size_t)rows * sizeof(int *));
    if (!mat) return NULL;
    for (int i = 0; i < rows; ++i) {
        mat[i] = (int *)malloc((size_t)cols * sizeof(int));
        if (!mat[i]) {
            for (int k = 0; k < i; ++k) free(mat[k]);
            free(mat);
            return NULL;
        }
        memset(mat[i], -1, (size_t)cols * sizeof(int));
    }
    return mat;
}

static inline void free_tcc_table(int **T_cc, int rows)
{
    if (!T_cc) return;
    for (int i = 0; i < rows; ++i) free(T_cc[i]);
    free(T_cc);
}

static inline int **generate_tcc_table_multi(GaloisField *gf, int ns_row, int n_cols, const long *S_row, const long *S_col,
                                             const long *eta_list, int num_eta, const TccMethod *method_list, int num_method, int *Nt_rows_out)
{
    if (!gf || !S_row || !S_col || !eta_list || !method_list || !Nt_rows_out) return NULL;
    
    int p = gf->p;
    *Nt_rows_out = 0;
    long long max_rows_ll = (long long)ns_row * (long long)num_eta * (long long)num_method;
    int max_rows = (int)max_rows_ll;
    
    int **T_cc_full = alloc_int_mat(max_rows, n_cols);
    if (!T_cc_full) return NULL;

    printf("[TCC] Generating T_cc table...\n");
    clock_t t_start = clock();

    int row_idx = 0;
    for (int ir_idx = 0; ir_idx < ns_row; ++ir_idx) {
        long ir_seed = S_row[ir_idx];
        for (int eta_idx = 0; eta_idx < num_eta; ++eta_idx) {
            int eta_mod = (int)(eta_list[eta_idx] % p);
            if (eta_mod < 0) eta_mod += p;

            for (int m_idx = 0; m_idx < num_method; ++m_idx) {
                if (row_idx >= max_rows) break;
                TccMethod method = method_list[m_idx];
                bool valid_row = true;

                for (int j = 0; j < n_cols; ++j) {
                    int i_r = (int)(ir_seed % (p - 1));
                    int j_c = (int)(S_col[j] % (p - 1));
                    int alpha_ir = gf_exp(gf, i_r);
                    int alpha_jc = gf_exp(gf, j_c);
                    int val = 0;

                    switch (method) {
                    case TCC_METHOD_ADD_POWERS: val = gf_add(gf, alpha_ir, gf_mul(gf, eta_mod, alpha_jc)); break;
                    case TCC_METHOD_SUB_POWERS: val = gf_sub(gf, alpha_ir, gf_mul(gf, eta_mod, alpha_jc)); break;
                    case TCC_METHOD_ETA_ALPHA_IR_PLUS_ALPHA_JC: val = gf_add(gf, gf_mul(gf, eta_mod, alpha_ir), alpha_jc); break;
                    case TCC_METHOD_LOG_ADD_POWERS: val = gf_add(gf, alpha_ir, gf_mul(gf, eta_mod, alpha_jc)); break;
                    case TCC_METHOD_LOG_SUB_POWERS: val = gf_sub(gf, alpha_ir, gf_mul(gf, eta_mod, alpha_jc)); break;
                    case TCC_METHOD_LOG_ETA_ALPHA_IR_PLUS_ALPHA_JC: val = gf_add(gf, gf_mul(gf, eta_mod, alpha_ir), alpha_jc); break;
                    default: valid_row = false; break;
                    }

                    if (!valid_row) break;
                    if (method >= TCC_METHOD_LOG_ADD_POWERS) {
                        if (val == 0) { valid_row = false; break; }
                        val = gf_log(gf, val);
                        if (val < 0) { valid_row = false; break; }
                    }
                    T_cc_full[row_idx][j] = val;
                }
                if (valid_row) row_idx++;
            }
        }
        if (ir_idx % 100 == 0 && ir_idx > 0)
            printf("[TCC] ... processed ir_idx %d / %d\n", ir_idx, ns_row);
    }

    if (row_idx <= 0) { free_tcc_table(T_cc_full, max_rows); return NULL; }

    int **T_cc = (int **)malloc((size_t)row_idx * sizeof(int *));
    if (!T_cc) { free_tcc_table(T_cc_full, max_rows); return NULL; }
    for (int i = 0; i < row_idx; ++i) T_cc[i] = T_cc_full[i];
    for (int i = row_idx; i < max_rows; ++i) free(T_cc_full[i]);
    free(T_cc_full);

    *Nt_rows_out = row_idx;
    printf("[TCC] T_cc table generation done. rows=%d, elapsed=%.3f sec\n", row_idx, (double)(clock()-t_start)/CLOCKS_PER_SEC);
    return T_cc;
}

/* ============================================================================
 *  BG1 Helper (適配 45x67, 內部擴充至 68)
 * ==========================================================================*/

// 定義矩陣結構參數
#define KERNEL_ROWS 4
#define KERNEL_COLS 26 // (22 Info + 4 Parity)
#define VIRTUAL_COL_IDX 67 // Col 0 的分身放在第 68 列 (Index 67)

static inline bool is_in_B_block(int row, int col) {
    // B Block 在 Kernel 的最後 4 個 Column (Cols 22-25)
    // 絕對排除虛擬列
    if (col == VIRTUAL_COL_IDX) return false;
    
    return (row >= 0 && row < KERNEL_ROWS && col >= (KERNEL_COLS - 4) && col < KERNEL_COLS);
}

static inline bool is_in_I_block(int row, int col) {
    // 1. 如果在 Kernel 範圍內 (Row < 4)，絕對不是 I block
    if (row < KERNEL_ROWS) return false;
    
    // 2. 虛擬列 (Col 67) 是 Kernel 的分身，不屬於 I Block
    if (col == VIRTUAL_COL_IDX) return false;
    
    // 3. 檢查是否為 Extension 的對角線
    // 45x67 結構: Extension 從 Row 4, Col 26 開始
    // 關係式: Col = Row + 22 (例如 Row 4 -> Col 26)
    int expected_col = row + 22; 
    
    if (col == expected_col) return true;
    
    return false;
}

static inline bool is_fixed_exponent_position(int row, int col) {
    return is_in_B_block(row, col) || is_in_I_block(row, col);
}

static inline int get_fixed_exponent_I_block(int row, int col) {
    return is_in_I_block(row, col) ? 0 : -1;
}

static inline void init_exponent_matrix_with_fixed_blocks(int **P, const uint8_t *const *B, int m, int n, const int fixed_b_block[4][4])
{
    if (!P || !B || !fixed_b_block) return;
    printf("[P_INIT] Initializing exponent matrix (m=%d, n=%d)...\n", m, n);

    for (int i = 0; i < m; ++i) {
        const uint8_t *Brow = B[i];
        for (int j = 0; j < n; ++j) {
            // 優先檢查 BG 是否有邊
            if (!Brow[j]) {
                P[i][j] = -1;
            }
            // 檢查是否為 B Block (雙對角)
            else if (is_in_B_block(i, j)) {
                P[i][j] = fixed_b_block[i][j - (KERNEL_COLS - 4)];
            }
            // 檢查是否為 I Block (單位矩陣)
            else if (is_in_I_block(i, j)) {
                P[i][j] = 0; // 強制鎖定為 0
            }
            else {
                P[i][j] = -1; // 待優化區域 (包含虛擬列)
            }
        }
    }
}

static inline void apply_row_from_tcc(int **P, const int *const *T_cc, const uint8_t *const *B, int ldpc_row, int tcc_row, int n_cols)
{
    if (!P || !T_cc || !B || ldpc_row < 0 || tcc_row < 0) return;
    const uint8_t *Brow = B[ldpc_row];
    const int *Trow = T_cc[tcc_row];
    if (!Brow || !Trow) return;

    for (int j = 0; j < n_cols; ++j) {
        if (!Brow[j]) P[ldpc_row][j] = -1;
        else if (!is_fixed_exponent_position(ldpc_row, j)) P[ldpc_row][j] = Trow[j];
    }
}

/* ============================================================================
 *  Graph Adjacency Structure
 * ==========================================================================*/

typedef struct {
    int m_rows;
    int n_cols;
    int *row_degrees;
    int **row_adj;
    int *col_degrees;
    int **col_adj;
} AdjacencyGraph;

static inline AdjacencyGraph *build_adjacency_graph(const uint8_t *const *B, int m, int n)
{
    if (!B || m <= 0 || n <= 0) return NULL;
    AdjacencyGraph *ag = (AdjacencyGraph *)malloc(sizeof(AdjacencyGraph));
    if (!ag) return NULL;
    ag->m_rows = m; ag->n_cols = n;
    ag->row_degrees = (int *)calloc((size_t)m, sizeof(int));
    ag->col_degrees = (int *)calloc((size_t)n, sizeof(int));
    for (int i = 0; i < m; ++i) {
        if (!B[i]) continue;
        for (int j = 0; j < n; ++j) if (B[i][j]) { ag->row_degrees[i]++; ag->col_degrees[j]++; }
    }
    ag->row_adj = (int **)malloc((size_t)m * sizeof(int *));
    ag->col_adj = (int **)malloc((size_t)n * sizeof(int *));
    for (int i = 0; i < m; ++i) ag->row_adj[i] = (ag->row_degrees[i] > 0) ? (int *)malloc((size_t)ag->row_degrees[i] * sizeof(int)) : NULL;
    for (int j = 0; j < n; ++j) ag->col_adj[j] = (ag->col_degrees[j] > 0) ? (int *)malloc((size_t)ag->col_degrees[j] * sizeof(int)) : NULL;

    int *row_current = (int *)calloc((size_t)m, sizeof(int));
    int *col_current = (int *)calloc((size_t)n, sizeof(int));
    for (int i = 0; i < m; ++i) {
        if (!B[i]) continue;
        for (int j = 0; j < n; ++j) if (B[i][j]) {
            ag->row_adj[i][row_current[i]++] = j;
            ag->col_adj[j][col_current[j]++] = i;
        }
    }
    free(row_current); free(col_current);
    printf("[GRAPH] Adjacency graph built: %d rows, %d cols.\n", m, n);
    return ag;
}

static inline void free_adjacency_graph(AdjacencyGraph *ag)
{
    if (!ag) return;
    if (ag->row_adj) { for (int i = 0; i < ag->m_rows; ++i) free(ag->row_adj[i]); free(ag->row_adj); }
    if (ag->col_adj) { for (int j = 0; j < ag->n_cols; ++j) free(ag->col_adj[j]); free(ag->col_adj); }
    free(ag->row_degrees); free(ag->col_degrees); free(ag);
}

/* ============================================================================
 * [NEW] 記憶體與矩陣操作工具
 * ============================================================================
 */

/* 快速矩陣複製 - OpenMP 平行運算專用 */
static inline void copy_int_mat_fast(int **dst, const int *const *src, int rows, int cols)
{
    if (!dst || !src) return;
    for (int i = 0; i < rows; ++i)
    {
        memcpy(dst[i], src[i], (size_t)cols * sizeof(int));
    }
}

/* 釋放 int 矩陣 */
static inline void free_int_mat(int **mat, int rows)
{
    if (!mat) return;
    for (int i = 0; i < rows; ++i)
        free(mat[i]);
    free(mat);
}

#endif /* ALGEBRA_UTILS_H */