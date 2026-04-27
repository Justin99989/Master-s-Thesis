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

typedef struct {
    int p;
    int generator;
    int *exp_table;
    int *log_table;
} GaloisField;

static inline int int_modexp(int base, int exp, int mod) {
    long long result = 1;
    long long b = base % mod;
    if (mod <= 1) return 0;
    while (exp > 0) {
        if (exp & 1) result = (result * b) % mod;
        b = (b * b) % mod;
        exp >>= 1;
    }
    return (int)result;
}

static inline bool is_prime_int(int n) {
    if (n <= 1) return false;
    if (n <= 3) return true;
    if ((n % 2) == 0 || (n % 3) == 0) return false;
    for (int i = 5; (long long)i * i <= n; i = i + 6)
        if ((n % i) == 0 || (n % (i + 2)) == 0) return false;
    return true;
}

static inline int factor_p_minus_1(int p, int *prime_factors, int max_factors) {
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

static inline bool is_primitive_root_for_prime(int p, int g, const int *prime_factors, int num_factors) {
    if (g <= 0 || g >= p) return false;
    int phi = p - 1;
    for (int i = 0; i < num_factors; ++i) {
        int q = prime_factors[i];
        if (int_modexp(g, phi / q, p) == 1) return false;
    }
    return true;
}

static inline bool validate_galois_field(const GaloisField *gf) {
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

static inline GaloisField *create_galois_field(int p) {
    if (!is_prime_int(p)) return NULL;
    printf("[GF] Creating GF(%d)...\n", p);
    clock_t t_start = clock(); 

    int generator = -1;
    if (p == 769) {
        generator = 11;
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
    return gf;
}

static inline void free_galois_field(GaloisField *gf) {
    if (!gf) return;
    free(gf->exp_table); free(gf->log_table); free(gf);
}

static inline int gf_add(const GaloisField *gf, int a, int b) { int s = (a + b) % gf->p; return (s < 0) ? s + gf->p : s; }
static inline int gf_sub(const GaloisField *gf, int a, int b) { int d = (a - b) % gf->p; return (d < 0) ? d + gf->p : d; }
static inline int gf_mul(const GaloisField *gf, int a, int b) { long long m = (long long)a * (long long)b; return (int)(m % gf->p); }
static inline int gf_log(const GaloisField *gf, int a) { return (a > 0 && a < gf->p) ? gf->log_table[a] : -1; }
static inline int gf_exp(const GaloisField *gf, int k) { int period = gf->p - 1; int kk = k % period; return gf->exp_table[(kk < 0) ? kk + period : kk]; }

/* ============================================================================
 * [NEW] 記憶體與矩陣操作工具
 * ============================================================================ */
static inline int **alloc_int_mat(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    int **mat = (int **)malloc((size_t)rows * sizeof(int *));
    for (int i = 0; i < rows; ++i) {
        mat[i] = (int *)malloc((size_t)cols * sizeof(int));
        memset(mat[i], -1, (size_t)cols * sizeof(int));
    }
    return mat;
}

static inline void free_int_mat(int **mat, int rows) {
    if (!mat) return;
    for (int i = 0; i < rows; ++i) free(mat[i]);
    free(mat);
}

static inline void copy_int_mat_fast(int **dst, const int *const *src, int rows, int cols) {
    if (!dst || !src) return;
    for (int i = 0; i < rows; ++i) memcpy(dst[i], src[i], cols * sizeof(int));
}

static inline bool **alloc_bool_mat(int rows, int cols) {
    bool **mat = (bool **)malloc(rows * sizeof(bool *));
    for (int i = 0; i < rows; ++i) mat[i] = (bool *)calloc(cols, sizeof(bool));
    return mat;
}

static inline void free_bool_mat(bool **mat, int rows) {
    if (!mat) return;
    for (int i = 0; i < rows; ++i) free(mat[i]);
    free(mat);
}

/* ============================================================================
 *  T_cc 生成工具
 * ==========================================================================*/
typedef enum {
    TCC_METHOD_ADD_POWERS = 0,
    TCC_METHOD_SUB_POWERS = 1,
    TCC_METHOD_ETA_ALPHA_IR_PLUS_ALPHA_JC = 2,
    TCC_METHOD_LOG_ADD_POWERS = 3,
    TCC_METHOD_LOG_SUB_POWERS = 4,
    TCC_METHOD_LOG_ETA_ALPHA_IR_PLUS_ALPHA_JC = 5
} TccMethod;

static inline int **generate_tcc_table_multi(GaloisField *gf, int ns_row, int n_cols, const long *S_row, const long *S_col,
                                             const long *eta_list, int num_eta, const TccMethod *method_list, int num_method, int *Nt_rows_out) {
    if (!gf || !S_row || !S_col || !eta_list || !method_list || !Nt_rows_out) return NULL;
    
    int p = gf->p;
    *Nt_rows_out = 0;
    int max_rows = ns_row * num_eta * num_method;
    int **T_cc_full = alloc_int_mat(max_rows, n_cols);

    printf("[TCC] Generating T_cc table...\n");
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
    }

    if (row_idx <= 0) { free_int_mat(T_cc_full, max_rows); return NULL; }
    int **T_cc = (int **)malloc(row_idx * sizeof(int *));
    for (int i = 0; i < row_idx; ++i) T_cc[i] = T_cc_full[i];
    for (int i = row_idx; i < max_rows; ++i) free(T_cc_full[i]);
    free(T_cc_full);
    *Nt_rows_out = row_idx;
    return T_cc;
}

/* ============================================================================
 * [核心架構] 矩陣演化歷史 (Evolution History)
 * ==========================================================================*/

typedef enum { 
    EVOLVE_EXT = 0,   
    EVOLVE_SPLIT = 1  
} EvolType;

typedef struct {
    EvolType type;
    int src_row;      
    int target_row;   
    int target_col;   
} EvolutionStep;

static inline void build_family_mapping(int *family_id, int base_rows, const EvolutionStep *steps, int num_steps) 
{
    for (int i = 0; i < base_rows; ++i) family_id[i] = i;
    for (int i = 0; i < num_steps; ++i) {
        int tgt = steps[i].target_row;
        if (steps[i].type == EVOLVE_SPLIT) {
            family_id[tgt] = family_id[steps[i].src_row]; 
        } else {
            family_id[tgt] = tgt; 
        }
    }
}

/* ============================================================================
 * [核心架構] 動態子矩陣重建引擎 (GF(2) XOR Reconstructor)
 * ==========================================================================*/

typedef struct {
    int num_matrices;   
    int *m_rows;        
    int *n_cols;        
    uint8_t ***B;       
    int ***src_map;     
} SubmatrixSet;

static inline void free_submatrix_set(SubmatrixSet *set) {
    if (!set) return;
    for (int s = 0; s < set->num_matrices; ++s) {
        for (int i = 0; i < set->m_rows[s]; ++i) {
            free(set->B[s][i]);
            free(set->src_map[s][i]);
        }
        free(set->B[s]);
        free(set->src_map[s]);
    }
    free(set->B); free(set->src_map);
    free(set->m_rows); free(set->n_cols);
    free(set);
}

static inline SubmatrixSet* generate_all_submatrices(
    const uint8_t *const *B_final, int m_final, int n_final, 
    const EvolutionStep *steps, int num_steps)
{
    int m_base = m_final - num_steps;
    int n_base = n_final - num_steps;
    if (m_base <= 0 || n_base <= 0) return NULL;

    SubmatrixSet *set = (SubmatrixSet *)malloc(sizeof(SubmatrixSet));
    set->num_matrices = num_steps + 1;
    set->m_rows = (int *)malloc(set->num_matrices * sizeof(int));
    set->n_cols = (int *)malloc(set->num_matrices * sizeof(int));
    set->B = (uint8_t ***)malloc(set->num_matrices * sizeof(uint8_t **));
    set->src_map = (int ***)malloc(set->num_matrices * sizeof(int **));

    int s = num_steps;
    set->m_rows[s] = m_final;
    set->n_cols[s] = n_final;
    set->B[s] = (uint8_t **)malloc(m_final * sizeof(uint8_t *));
    set->src_map[s] = (int **)malloc(m_final * sizeof(int *));
    
    for (int r = 0; r < m_final; ++r) {
        set->B[s][r] = (uint8_t *)malloc(n_final * sizeof(uint8_t));
        set->src_map[s][r] = (int *)malloc(n_final * sizeof(int));
        for (int c = 0; c < n_final; ++c) {
            set->B[s][r][c] = B_final[r][c];
            set->src_map[s][r][c] = B_final[r][c] ? r : -1; 
        }
    }

    for (s = num_steps - 1; s >= 0; --s) 
    {
        int m_curr = set->m_rows[s+1] - 1; 
        int n_curr = set->n_cols[s+1] - 1; 
        set->m_rows[s] = m_curr;
        set->n_cols[s] = n_curr;
        
        set->B[s] = (uint8_t **)malloc(m_curr * sizeof(uint8_t *));
        set->src_map[s] = (int **)malloc(m_curr * sizeof(int *));
        
        for (int r = 0; r < m_curr; ++r) {
            set->B[s][r] = (uint8_t *)malloc(n_curr * sizeof(uint8_t));
            set->src_map[s][r] = (int *)malloc(n_curr * sizeof(int));
            for (int c = 0; c < n_curr; ++c) {
                set->B[s][r][c] = set->B[s+1][r][c];
                set->src_map[s][r][c] = set->src_map[s+1][r][c];
            }
        }

        EvolutionStep step = steps[s];
        if (step.type == EVOLVE_SPLIT) {
            int src = step.src_row;
            int tgt = step.target_row;
            for (int c = 0; c < n_curr; ++c) {
                uint8_t v_src = set->B[s+1][src][c];
                uint8_t v_tgt = set->B[s+1][tgt][c];
                set->B[s][src][c] = v_src ^ v_tgt; // GF(2) XOR 還原
                if (set->B[s][src][c] == 1) {
                    set->src_map[s][src][c] = (v_tgt == 1) ? set->src_map[s+1][tgt][c] : set->src_map[s+1][src][c];
                } else {
                    set->src_map[s][src][c] = -1;
                }
            }
        }
    }
    return set;
}

/* ============================================================================
 * [動態約束] 保護區塊判定與矩陣初始化
 * ==========================================================================*/

// ★★★ 更新 kb=44 的設定 ★★★
#define KERNEL_ROWS 4
#define KERNEL_COLS 48  // Info 44 + Core Parity 4

static inline bool is_in_B_block(int row, int col) {
    return (row >= 0 && row < KERNEL_ROWS && col >= (KERNEL_COLS - 4) && col < KERNEL_COLS);
}

static inline bool is_in_I_block(int row, int col) {
    if (row < KERNEL_ROWS) return false;
    // 根據公式：col = row + (KERNEL_COLS - KERNEL_ROWS) = row + 44
    int expected_col = row + (KERNEL_COLS - KERNEL_ROWS); 
    return (col == expected_col);
}

static inline bool is_fixed_exponent_position(int row, int col) {
    return is_in_B_block(row, col) || is_in_I_block(row, col);
}

static inline void init_exponent_matrix_and_mask(
    int **P, bool **is_fixed, const uint8_t *const *B_final, int m, int n,
    const EvolutionStep *steps, int num_steps, const int fixed_b_block[4][4]) 
{
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            if (B_final[i][j] == 0) {
                P[i][j] = -1;
                is_fixed[i][j] = true;
            } else {
                int fixed_val = -1;
                
                if (is_in_B_block(i, j)) {
                    fixed_val = fixed_b_block[i][j - (KERNEL_COLS - 4)];
                } 
                else if (is_in_I_block(i, j)) {
                    fixed_val = 0;
                }
                else {
                    for (int k = 0; k < num_steps; ++k) {
                        if (steps[k].type == EVOLVE_SPLIT) {
                            if (j == steps[k].target_col && (i == steps[k].src_row || i == steps[k].target_row)) {
                                fixed_val = 0; break;
                            }
                        }
                    }
                }
                
                if (fixed_val >= 0) {
                    P[i][j] = fixed_val;
                    is_fixed[i][j] = true;
                } else {
                    P[i][j] = -1;
                    is_fixed[i][j] = false; 
                }
            }
        }
    }
}

static inline void apply_tcc_to_family(
    int **P, const int *const *T_cc, const uint8_t *const *B_final, 
    int family_id, const int *family_map, bool const *const *is_fixed, 
    int m, int n, int tcc_row_idx) 
{
    const int *Trow = T_cc[tcc_row_idx];
    for (int r = 0; r < m; ++r) {
        if (family_map[r] == family_id) { 
            for (int c = 0; c < n; ++c) {
                if (!is_fixed[r][c] && B_final[r][c]) { 
                    P[r][c] = Trow[c];
                }
            }
        }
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
    ag->m_rows = m; ag->n_cols = n;
    ag->row_degrees = (int *)calloc(m, sizeof(int));
    ag->col_degrees = (int *)calloc(n, sizeof(int));
    for (int i = 0; i < m; ++i) {
        if (!B[i]) continue;
        for (int j = 0; j < n; ++j) if (B[i][j]) { ag->row_degrees[i]++; ag->col_degrees[j]++; }
    }
    ag->row_adj = (int **)malloc(m * sizeof(int *));
    ag->col_adj = (int **)malloc(n * sizeof(int *));
    for (int i = 0; i < m; ++i) ag->row_adj[i] = (ag->row_degrees[i] > 0) ? (int *)malloc(ag->row_degrees[i] * sizeof(int)) : NULL;
    for (int j = 0; j < n; ++j) ag->col_adj[j] = (ag->col_degrees[j] > 0) ? (int *)malloc(ag->col_degrees[j] * sizeof(int)) : NULL;

    int *row_current = (int *)calloc(m, sizeof(int));
    int *col_current = (int *)calloc(n, sizeof(int));
    for (int i = 0; i < m; ++i) {
        if (!B[i]) continue;
        for (int j = 0; j < n; ++j) if (B[i][j]) {
            ag->row_adj[i][row_current[i]++] = j;
            ag->col_adj[j][col_current[j]++] = i;
        }
    }
    free(row_current); free(col_current);
    return ag;
}

static inline void free_adjacency_graph(AdjacencyGraph *ag)
{
    if (!ag) return;
    if (ag->row_adj) { for (int i = 0; i < ag->m_rows; ++i) free(ag->row_adj[i]); free(ag->row_adj); }
    if (ag->col_adj) { for (int j = 0; j < ag->n_cols; ++j) free(ag->col_adj[j]); free(ag->col_adj); }
    free(ag->row_degrees); free(ag->col_degrees); free(ag);
}

#endif /* ALGEBRA_UTILS_H */