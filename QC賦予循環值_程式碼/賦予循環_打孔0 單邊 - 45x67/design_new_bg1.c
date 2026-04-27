#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <limits.h>
#include <float.h>
#include <time.h>
#include <stdarg.h> 
#include <omp.h> /* OpenMP 支援 */

#include "rand_t_c.h"
#include "algebra_utils.h"
#include "wanc.h"
#include "algebraic_search.h"

/* ============================================================================
 *  全域 log 機制
 * ========================================================================== */
static FILE *g_log_fp = NULL;

static void open_log_file_once(void)
{
    if (g_log_fp) return;
    g_log_fp = fopen("design_new_bg1.log", "w");
    if (!g_log_fp) printf("[LOG] Warning: failed to open log file.\n");
}

static void log_printf(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    vprintf(fmt, ap);
    va_end(ap);

    if (g_log_fp) {
        va_list ap2;
        va_start(ap2, fmt);
        vfprintf(g_log_fp, fmt, ap2);
        va_end(ap2);
        fflush(g_log_fp);
    }
}

/* ============================================================================
 *  核心參數
 * ========================================================================== */
#define NEW_BG_ROWS 45
#define NEW_BG_COLS 67
#define NEW_BG_INFO_COLS 22
#define NEW_BG_PARITY_COLS_GROUP1 4
#define NEW_BG_DESIGN_COLS (NEW_BG_INFO_COLS + NEW_BG_PARITY_COLS_GROUP1)

#define TCC_PRIME 769
#define TCC_GENERATOR 11 
#define TCC_CANDIDATE_ROWS 741
#define TCC_DESIGN_COLS NEW_BG_DESIGN_COLS

#define NUM_GRASP_STARTS 13

/* ============================================================================
 *  輔助結構與函式原型
 * ========================================================================== */
typedef struct {
    int ils_index;
    int num_Z;
    const int *Z_values;
} IlsSetInfo;

static int read_ils_index_interactive(void);
static bool get_Z_set_from_ils(int ils_index, int **Z_set_out, int *num_Z_out);
static uint8_t **load_base_graph(const char *filename, int rows, int cols);
static void free_base_graph(uint8_t **B, int rows);
static bool export_exponent_matrix(const int *const *P, int rows, int cols, const char *prefix, int ils_index, const int *Z_set, int num_Z);
static void free_int_mat(int **mat, int rows);
static void copy_int_mat(int **dst, const int *const *src, int rows, int cols);

/* ============================================================================
 *  iLS Table
 * ========================================================================== */
static const int Z_SET_ILS0[] = {2, 4, 8, 16, 32, 64, 128, 256};
static const int Z_SET_ILS1[] = {3, 6, 12, 24, 48, 96, 192, 384};
static const int Z_SET_ILS2[] = {5, 10, 20, 40, 80, 160, 320};
static const int Z_SET_ILS3[] = {7, 14, 28, 56, 112, 224};
static const int Z_SET_ILS4[] = {9, 18, 36, 72, 144, 288};
static const int Z_SET_ILS5[] = {11, 22, 44, 88, 176, 352};
static const int Z_SET_ILS6[] = {13, 26, 52, 104, 208};
static const int Z_SET_ILS7[] = {15, 30, 60, 120, 240};
static const IlsSetInfo ILS_TABLE[] = {
    {0, 8, Z_SET_ILS0}, {1, 8, Z_SET_ILS1}, {2, 7, Z_SET_ILS2}, {3, 6, Z_SET_ILS3},
    {4, 6, Z_SET_ILS4}, {5, 6, Z_SET_ILS5}, {6, 5, Z_SET_ILS6}, {7, 5, Z_SET_ILS7}
};
static const int NUM_ILS_TABLE = 8;

/* ============================================================================
 *  主程序
 * ========================================================================== */
int main(void)
{
    clock_t t_total_start = clock();

#ifdef _OPENMP
    omp_set_num_threads(23);
    printf("[MAIN] OpenMP enabled. Setting number of threads to 13.\n");
#else
    printf("[MAIN] Warning: OpenMP not enabled. Running in single-threaded mode.\n");
#endif

    open_log_file_once();
    rand_init("phase2_grasp_seed_reproduce_paper_final");
    
    int ils_index = read_ils_index_interactive();
    int *Z_set = NULL;
    int num_Z = 0;
    if (!get_Z_set_from_ils(ils_index, &Z_set, &num_Z)) return EXIT_FAILURE;

    const char *bg_filename = "FINAL_BG_45x67_BINARY.txt";
    log_printf("[MAIN] Loading BG from %s ...\n", bg_filename);
    uint8_t **B = load_base_graph(bg_filename, NEW_BG_ROWS, NEW_BG_COLS);
    if (!B) { free(Z_set); return EXIT_FAILURE; }

    /* 代數準備 */
    GaloisField *gf = create_galois_field(TCC_PRIME);
    long *S_col_seeds = (long *)malloc(TCC_DESIGN_COLS * sizeof(long));
    bool *is_in_scol = (bool *)calloc(gf->p - 1, sizeof(bool));
    for (int j = 0; j < TCC_DESIGN_COLS; ++j) {
        long exponent = 11 * (j + 1);
        S_col_seeds[j] = exponent;
        if (exponent < (gf->p - 1)) is_in_scol[exponent] = true;
    }

    long *S_row_seeds = (long *)malloc(TCC_CANDIDATE_ROWS * sizeof(long));
    int s_row_count = 0;
    for (long i = 1; i <= 767; ++i) {
        if (i < (gf->p - 1) && is_in_scol[i]) continue;
        if (s_row_count < TCC_CANDIDATE_ROWS) S_row_seeds[s_row_count++] = i;
    }
    free(is_in_scol);

    TccMethod method_list[] = {TCC_METHOD_LOG_ADD_POWERS, TCC_METHOD_LOG_SUB_POWERS, TCC_METHOD_LOG_ETA_ALPHA_IR_PLUS_ALPHA_JC};
    long eta_list[] = {1};
    int Nt_rows_generated = 0;
    int **T_cc_small = generate_tcc_table_multi(gf, TCC_CANDIDATE_ROWS, TCC_DESIGN_COLS, S_row_seeds, S_col_seeds, eta_list, 1, method_list, 3, &Nt_rows_generated);
    free(S_row_seeds); free(S_col_seeds);

    int **T_cc_full = alloc_int_mat(Nt_rows_generated, NEW_BG_COLS);
    for (int i = 0; i < Nt_rows_generated; ++i) {
        memcpy(T_cc_full[i], T_cc_small[i], TCC_DESIGN_COLS * sizeof(int));
        for (int j = TCC_DESIGN_COLS; j < NEW_BG_COLS; ++j) T_cc_full[i][j] = -1;
    }
    free_tcc_table(T_cc_small, Nt_rows_generated);
    free_galois_field(gf);

    /* WANC 權重 */
    int num_w_c = MAX_CYCLE_LEN_TO_CHECK / 2 - 1;
    double *w_c = (double *)malloc(num_w_c * sizeof(double));
    double *w_z = (double *)malloc(num_Z * sizeof(double));
    if (num_w_c >= 1) w_c[0] = 10000.0;
    if (num_w_c >= 2) w_c[1] = 100.0;
    if (num_w_c >= 3) w_c[2] = 1.0;
    for (int i = 0; i < num_Z; ++i) w_z[i] = 1.0 / (double)Z_set[i];

    static const int fixed_b_block[4][4] = {{1, 0, -1, -1}, {0, 0, 0, -1}, {-1, -1, 0, 0}, {1, -1, -1, 0}};
    int **P_best = alloc_int_mat(NEW_BG_ROWS, NEW_BG_COLS);
    double best_WANC = DBL_MAX;

    /* ----------------------------------------------------------------------
     * 1. GRASP Phase (海選)
     * ---------------------------------------------------------------------- */
    log_printf("[MAIN] Starting GRASP multi-start (%d runs)...\n", NUM_GRASP_STARTS);
    clock_t t_grasp_start = clock();

    for (int run = 0; run < NUM_GRASP_STARTS; ++run)
    {
        log_printf("\n[MAIN] === GRASP run %d / %d ===\n", run + 1, NUM_GRASP_STARTS);
        
        int **P_current = alloc_int_mat(NEW_BG_ROWS, NEW_BG_COLS);
        bool ok = search_exponent_matrix_grasp(
            P_current, (const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS,
            (const int *const *)T_cc_full, Nt_rows_generated, NEW_BG_COLS,
            Z_set, num_Z, w_c, num_w_c, w_z, fixed_b_block);

        if (ok)
        {
            /* 用 L6 快速評估 (因為 GRASP 內部只優化到 L6) */
            // 為了評分，需建立臨時 cycles (GRASP 內的已釋放)
            BaseCycleSet cycles_temp;
            init_base_cycle_set(&cycles_temp);
            enumerate_base_cycles((const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, MAX_CYCLE_LEN_TO_CHECK, &cycles_temp);
            
            double w = calculate_wanc_from_pre_enumerated_cycles(
                (const int *const *)P_current, &cycles_temp, Z_set, num_Z, w_c, num_w_c, w_z, 6);
            free_base_cycle_set(&cycles_temp);

            if (w < best_WANC) {
                log_printf("[MAIN]   New best found: %.6f (old=%.6f)\n", w, best_WANC);
                best_WANC = w;
                copy_int_mat(P_best, (const int *const *)P_current, NEW_BG_ROWS, NEW_BG_COLS);
            }
        }
        free_int_mat(P_current, NEW_BG_ROWS);
    }
    
    if (best_WANC == DBL_MAX) {
        fprintf(stderr, "[MAIN] No valid solution found.\n");
        return EXIT_FAILURE;
    }
    log_printf("[MAIN] Best WANC(L6) after GRASP: %.6f\n", best_WANC);

    /* ----------------------------------------------------------------------
     * Post-Processing (三階段微調)
     * ---------------------------------------------------------------------- */
    log_printf("\n[MAIN] Starting 3-Stage Fine-Tuning Strategy...\n");

    // 準備完整的 Cycle Set (L8) 供微調使用
    BaseCycleSet cycles_ft;
    init_base_cycle_set(&cycles_ft);
    log_printf("[MAIN] Enumerating cycles for Fine-Tuning (Length 8)...\n");
    enumerate_base_cycles((const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, MAX_CYCLE_LEN_TO_CHECK, &cycles_ft);

    // ★★★ Phase 1: Global Tuning (Open) ★★★
    // 目的：先讓整體矩陣有個好的基礎，不設限。
    log_printf("\n[MAIN] >>> Phase 1: Global Tuning (Warm-up) <<<\n");
    fine_tune_exponent_matrix_exhaustive(
        P_best, &cycles_ft, (const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, 
        Z_set, num_Z, w_c, num_w_c, w_z, 
        500,   // limit: 前 500 個嚴重邊
        false  // lock_kernel: false (全域可修)
    );

    // ★★★ Phase 2: Kernel Tuning (Iterative) ★★★
    // 目的：利用重複轟炸，專注解決 Kernel (Rows 0-3) 的短環，消除 High Rate Error Floor。
    // 注意：此階段只看 Kernel 子矩陣的分數。
    log_printf("\n[MAIN] >>> Phase 2: Kernel Tuning (The Hammer) <<<\n");
    fine_tune_kernel_iterative(
        P_best, &cycles_ft, (const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS,
        Z_set, num_Z, w_c, num_w_c, w_z, 
        15      // repeat: 5 次迭代
    );

    // ★★★ Phase 3: Extension Tuning (Kernel Locked) ★★★
    // 目的：Kernel 已經完美了，鎖定它，然後修復 Extension 來適應新的 Kernel。
    log_printf("\n[MAIN] >>> Phase 3: Extension Tuning (Repair) <<<\n");
    fine_tune_exponent_matrix_exhaustive(
        P_best, &cycles_ft, (const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, 
        Z_set, num_Z, w_c, num_w_c, w_z, 
        500,   // limit
        true   // lock_kernel: true (鎖定 Row 0-3 不准動)
    );

    /* ----------------------------------------------------------------------
     * 輸出最終結果
     * ---------------------------------------------------------------------- */
    log_printf("\n[MAIN] Optimization Completed.\n");
    
    // 顯示最終 Cycle Spectrum
    dump_cycle_spectrum((const int *const *)P_best, (const uint8_t *const *)B,
                        NEW_BG_ROWS, NEW_BG_COLS,
                        Z_set, num_Z, MAX_CYCLE_LEN_TO_CHECK);
    
    // 匯出檔案
    export_exponent_matrix((const int *const *)P_best, NEW_BG_ROWS, NEW_BG_COLS,
                           "BEST_BG1p_45x67_EXPONENT", ils_index, Z_set, num_Z);

    /* 清理 */
    free_base_cycle_set(&cycles_ft);
    free_int_mat(P_best, NEW_BG_ROWS);
    free(w_z); free(w_c);
    free_tcc_table(T_cc_full, Nt_rows_generated);
    free_base_graph(B, NEW_BG_ROWS);
    free(Z_set);

    log_printf("[MAIN] All done. Total elapsed time = %.3f sec\n", (double)(clock()-t_total_start)/CLOCKS_PER_SEC);
    if (g_log_fp) fclose(g_log_fp);

    return 0;
}

/* ============================================================================
 *  輔助函式實作
 * ========================================================================== */


static inline void copy_int_mat(int **dst, const int *const *src, int rows, int cols) {
    if (!dst || !src) return;
    for (int i = 0; i < rows; ++i) memcpy(dst[i], src[i], cols * sizeof(int));
}

static int read_ils_index_interactive(void) {
    int ils_index = -1;
    char line[128];
    while (1) {
        printf("Enter iLS index (0..7): ");
        fflush(stdout);
        if (!fgets(line, sizeof(line), stdin)) return 0;
        char *endptr = NULL;
        long v = strtol(line, &endptr, 10);
        if (endptr == line || (v < 0 || v > 7)) {
            printf("Invalid input.\n"); continue;
        }
        ils_index = (int)v; break;
    }
    return ils_index;
}

static bool get_Z_set_from_ils(int ils_index, int **Z_set_out, int *num_Z_out) {
    if (!Z_set_out || !num_Z_out || ils_index < 0 || ils_index >= NUM_ILS_TABLE) return false;
    const IlsSetInfo *info = &ILS_TABLE[ils_index];
    int *Z = (int *)malloc(info->num_Z * sizeof(int));
    if (!Z) return false;
    memcpy(Z, info->Z_values, info->num_Z * sizeof(int));
    *Z_set_out = Z;
    *num_Z_out = info->num_Z;
    return true;
}

static uint8_t **load_base_graph(const char *filename, int rows, int cols) {
    FILE *fp = fopen(filename, "r");
    if (!fp) return NULL;
    uint8_t **B = (uint8_t **)malloc(rows * sizeof(uint8_t *));
    for (int i = 0; i < rows; ++i) {
        B[i] = (uint8_t *)malloc(cols * sizeof(uint8_t));
        for (int j = 0; j < cols; ++j) {
            int v;
            fscanf(fp, "%d", &v);
            B[i][j] = (v != 0) ? 1 : 0;
        }
    }
    fclose(fp);
    return B;
}

static void free_base_graph(uint8_t **B, int rows) {
    if (!B) return;
    for (int i = 0; i < rows; ++i) free(B[i]);
    free(B);
}

static bool export_exponent_matrix(const int *const *P, int rows, int cols, const char *prefix, int ils_index, const int *Z_set, int num_Z) {
    if (!P) return false;
    for (int zi = 0; zi < num_Z; ++zi) {
        int Z = Z_set[zi];
        char fname[256];
        snprintf(fname, sizeof(fname), "%s_iLS%d_Z%d.txt", prefix, ils_index, Z);
        FILE *fp = fopen(fname, "w");
        if (!fp) continue;
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                int v = P[i][j];
                fprintf(fp, "%3d ", (v < 0) ? -1 : (v % Z));
            }
            fprintf(fp, "\n");
        }
        fclose(fp);
    }
    return true;
}