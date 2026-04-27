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
 *  核心參數 (針對新設計 45x67 + 1 Virtual Column)
 * ========================================================================== */
#define NEW_BG_ROWS 45
// 內部邏輯使用 68 列 (Index 0~66 為原矩陣, Index 67 為 Col 0 的分身)
#define NEW_BG_COLS 68 

#define NEW_BG_INFO_COLS 22
#define NEW_BG_PARITY_COLS_GROUP1 4
#define NEW_BG_DESIGN_COLS (NEW_BG_INFO_COLS + NEW_BG_PARITY_COLS_GROUP1) // 26 (Kernel Columns)

#define TCC_PRIME 769
#define TCC_GENERATOR 11 
// Tcc 需要涵蓋所有列，確保 Virtual Column 也有獨立種子
#define TCC_CANDIDATE_ROWS 741
#define TCC_TOTAL_COLS NEW_BG_COLS 

#define NUM_GRASP_STARTS 15

/* ============================================================================
 *  輔助函式原型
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

/* ============================================================================
 *  iLS Table
 * ========================================================================== */
static const int Z_SET_ILS0[] = {2, 4, 8, 16, 32, 64, 128, 256};
static const int Z_SET_ILS1[] = {192, 384};
//static const int Z_SET_ILS1[] = {3, 6, 12, 24, 48, 96, 192, 384};
static const int Z_SET_ILS2[] = {5, 10, 20, 40, 80, 160, 320};
static const int Z_SET_ILS3[] = {7, 14, 28, 56, 112, 224};
static const int Z_SET_ILS4[] = {9, 18, 36, 72, 144, 288};
static const int Z_SET_ILS5[] = {11, 22, 44, 88, 176, 352};
static const int Z_SET_ILS6[] = {13, 26, 52, 104, 208};
static const int Z_SET_ILS7[] = {15, 30, 60, 120, 240};
static const IlsSetInfo ILS_TABLE[] = {
    {0, 8, Z_SET_ILS0}, {1, 2, Z_SET_ILS1}, {2, 7, Z_SET_ILS2}, {3, 6, Z_SET_ILS3},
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
    omp_set_num_threads(20);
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

    // 載入 BG (45x67 檔案 -> 45x68 記憶體)
    const char *bg_filename = "FINAL_BG_45x67_BINARY.txt";
    log_printf("[MAIN] Loading BG from %s (Expected 45x67, Expanding to 45x68)...\n", bg_filename);
    uint8_t **B = load_base_graph(bg_filename, NEW_BG_ROWS, NEW_BG_COLS);
    if (!B) { free(Z_set); return EXIT_FAILURE; }

    /* 代數準備: 建立 Tcc 表 */
    GaloisField *gf = create_galois_field(TCC_PRIME);
    
    // 生成 Seeds: 涵蓋所有 68 列，確保每一列都有獨立的代數特徵
    long *S_col_seeds = (long *)malloc(TCC_TOTAL_COLS * sizeof(long));
    bool *is_in_scol = (bool *)calloc(gf->p - 1, sizeof(bool));
    
    for (int j = 0; j < TCC_TOTAL_COLS; ++j) {
        // 公式: exponent = 11 * (j + 1)
        // Col 0: 11
        // Col 67: 11 * 68 = 748 (合法，因為 < 769)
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

    TccMethod method_list[] = {TCC_METHOD_LOG_SUB_POWERS};
    long eta_list[] = {1};
    int Nt_rows_generated = 0;
    
    // 生成完整 68 列的 Tcc
    int **T_cc_full = generate_tcc_table_multi(
        gf, TCC_CANDIDATE_ROWS, TCC_TOTAL_COLS, 
        S_row_seeds, S_col_seeds, 
        eta_list, 1, method_list, 1, &Nt_rows_generated);
        
    free(S_row_seeds); free(S_col_seeds);
    free_galois_field(gf);

    if (!T_cc_full) {
        fprintf(stderr, "[MAIN] Failed to generate Tcc.\n");
        return EXIT_FAILURE;
    }

    /* WANC 權重 */
    int num_w_c = MAX_CYCLE_LEN_TO_CHECK / 2 - 1;
    double *w_c = (double *)malloc(num_w_c * sizeof(double));
    double *w_z = (double *)malloc(num_Z * sizeof(double));
    if (num_w_c >= 1) w_c[0] = 10000.0;
    if (num_w_c >= 2) w_c[1] = 100.0;
    if (num_w_c >= 3) w_c[2] = 1.0;
    for (int i = 0; i < num_Z; ++i) w_z[i] = 1.0 / (double)Z_set[i];

    // 固定區塊設定 (Kernel 雙對角)
    static const int fixed_b_block[4][4] = {{1, 0, -1, -1}, {0, 0, 0, -1}, {-1, -1, 0, 0}, {1, -1, -1, 0}};
    int **P_best = alloc_int_mat(NEW_BG_ROWS, NEW_BG_COLS);
    double best_WANC = DBL_MAX;

    /* ----------------------------------------------------------------------
     * 1. GRASP Phase (海選) - 使用 L6 快速篩選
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
            /* 用 L6 快速評估 */
            BaseCycleSet cycles_temp;
            init_base_cycle_set(&cycles_temp);
            enumerate_base_cycles((const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, MAX_CYCLE_LEN_TO_CHECK, &cycles_temp);
            
            double w = calculate_wanc_from_pre_enumerated_cycles(
                (const int *const *)P_current, &cycles_temp, Z_set, num_Z, w_c, num_w_c, w_z, 6);
            free_base_cycle_set(&cycles_temp);

            if (w < best_WANC) {
                log_printf("[MAIN]   New best found: %.6f (old=%.6f)\n", w, best_WANC);
                best_WANC = w;
                copy_int_mat_fast(P_best, (const int *const *)P_current, NEW_BG_ROWS, NEW_BG_COLS); 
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
     * Post-Processing (三階段微調) - 使用 L8 全開
     * ---------------------------------------------------------------------- */
    log_printf("\n[MAIN] Starting 3-Stage Fine-Tuning Strategy...\n");

    BaseCycleSet cycles_ft;
    init_base_cycle_set(&cycles_ft);
    log_printf("[MAIN] Enumerating cycles for Fine-Tuning (Length 8)...\n");
    enumerate_base_cycles((const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, MAX_CYCLE_LEN_TO_CHECK, &cycles_ft);

    // ★★★ Phase 1: Global Tuning (Open) ★★★
    log_printf("\n[MAIN] >>> Phase 1: Global Tuning (Warm-up) <<<\n");
    fine_tune_exponent_matrix_exhaustive(
        P_best, &cycles_ft, (const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, 
        Z_set, num_Z, w_c, num_w_c, w_z, 
        500,   // limit
        false  // lock_kernel: false
    );

    // ★★★ Phase 2: Kernel Tuning (Iterative) ★★★
    log_printf("\n[MAIN] >>> Phase 2: Kernel Tuning (The Hammer) <<<\n");
    fine_tune_kernel_iterative(
        P_best, &cycles_ft, (const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS,
        Z_set, num_Z, w_c, num_w_c, w_z, 
        15      // repeat
    );

    // ★★★ Phase 3: Extension Tuning (Kernel Locked) ★★★
    log_printf("\n[MAIN] >>> Phase 3: Extension Tuning (Repair) <<<\n");
    fine_tune_exponent_matrix_exhaustive(
        P_best, &cycles_ft, (const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, 
        Z_set, num_Z, w_c, num_w_c, w_z, 
        500,   // limit
        true   // lock_kernel: true
    );

    /* ----------------------------------------------------------------------
     * 輸出最終結果
     * ---------------------------------------------------------------------- */
    log_printf("\n[MAIN] Optimization Completed.\n");
    
    // 顯示 Cycle Spectrum
    dump_cycle_spectrum((const int *const *)P_best, (const uint8_t *const *)B,
                        NEW_BG_ROWS, NEW_BG_COLS,
                        Z_set, num_Z, MAX_CYCLE_LEN_TO_CHECK);
    
    // 匯出檔案 (合併 Virtual Column)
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

// [修正] 讀取並拆分矩陣：輸入 45x67 -> 內部 45x68
static uint8_t **load_base_graph(const char *filename, int rows, int cols) {
    // 注意：這裡傳入的 rows=45, cols=68
    FILE *fp = fopen(filename, "r");
    if (!fp) return NULL;
    
    uint8_t **B = (uint8_t **)malloc(rows * sizeof(uint8_t *));
    
    for (int i = 0; i < rows; ++i) {
        B[i] = (uint8_t *)calloc(cols, sizeof(uint8_t)); // 先清零
        
        // 讀取檔案中的前 67 行 (j=0..66)
        for (int j = 0; j < 67; ++j) {
            int val;
            if (fscanf(fp, "%d", &val) != 1) val = 0; // Error handling
            
            if (j == 0) { 
                // ★★★ 處理 Col 0 的雙邊 ★★★
                if (val == 2) {
                    B[i][0] = 1;  // 本體
                    B[i][67] = 1; // 分身
                } else if (val == 1) {
                    B[i][0] = 1;
                    B[i][67] = 0;
                } else {
                    B[i][0] = 0;
                    B[i][67] = 0;
                }
            } else {
                // 一般 Column (1~66) 直接填入
                B[i][j] = (val != 0) ? 1 : 0;
            }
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

// [修正] 輸出並合併：內部 45x68 -> 輸出 45x67
static bool export_exponent_matrix(const int *const *P, int rows, int cols, const char *prefix, int ils_index, const int *Z_set, int num_Z) {
    if (!P) return false;
    for (int zi = 0; zi < num_Z; ++zi) {
        int Z = Z_set[zi];
        char fname[256];
        snprintf(fname, sizeof(fname), "%s_iLS%d_Z%d.txt", prefix, ils_index, Z);
        FILE *fp = fopen(fname, "w");
        if (!fp) continue;
        
        for (int i = 0; i < rows; ++i) {
            // 只遍歷前 67 列
            for (int j = 0; j < 67; ++j) {
                if (j == 0) {
                    // ★★★ 合併 Col 0 和 Col 67 ★★★
                    int v1 = P[i][0];
                    int v2 = P[i][67]; // 分身
                    
                    int out1 = (v1 < 0) ? -1 : (v1 % Z);
                    int out2 = (v2 < 0) ? -1 : (v2 % Z);
                    
                    if (out1 != -1 && out2 != -1) {
                        fprintf(fp, "%3d&%3d ", out1, out2);
                    } else if (out1 != -1) {
                        fprintf(fp, "%3d ", out1);
                    } else if (out2 != -1) {
                        fprintf(fp, "%3d ", out2);
                    } else {
                        fprintf(fp, "-1 ");
                    }
                } else {
                    // 一般輸出
                    int v = P[i][j];
                    fprintf(fp, "%3d ", (v < 0) ? -1 : (v % Z));
                }
            }
            fprintf(fp, "\n");
        }
        fclose(fp);
    }
    return true;
}