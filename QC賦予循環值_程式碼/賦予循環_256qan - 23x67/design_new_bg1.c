#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <limits.h>
#include <float.h>
#include <time.h>
#include <stdarg.h> 
#include <omp.h> 

#include "rand_t_c.h"
#include "algebra_utils.h"
#include "wanc.h"
#include "algebraic_search.h"

/* ============================================================================
 *  全域 log 機制
 * ========================================================================== */
static FILE *g_log_fp = NULL;

static void open_log_file_once(void) {
    if (g_log_fp) return;
    g_log_fp = fopen("design_new_bg1.log", "w");
    if (!g_log_fp) printf("[LOG] Warning: failed to open log file.\n");
}

static void log_printf(const char *fmt, ...) {
    va_list ap; va_start(ap, fmt); vprintf(fmt, ap); va_end(ap);
    if (g_log_fp) {
        va_list ap2; va_start(ap2, fmt); vfprintf(g_log_fp, fmt, ap2); va_end(ap2);
        fflush(g_log_fp);
    }
}

/* ============================================================================
 *  核心參數 (針對 23x67 新架構)
 * ========================================================================== */
#define NEW_BG_ROWS 23
#define NEW_BG_COLS 67

#define TCC_PRIME 769
#define TCC_CANDIDATE_ROWS 741
#define TCC_DESIGN_COLS 67  // Tcc 覆蓋全寬，由 Mask 保護固定區塊

#define NUM_GRASP_STARTS 20 // 海選次數

/* ============================================================================
 *  輔助函式原型
 * ========================================================================== */
typedef struct { int ils_index; int num_Z; const int *Z_values; } IlsSetInfo;
static int read_ils_index_interactive(void);
static bool get_Z_set_from_ils(int ils_index, int **Z_set_out, int *num_Z_out);
static uint8_t **load_base_graph(const char *filename, int rows, int cols);
static void free_base_graph(uint8_t **B, int rows); // ★ 補回此宣告

static void export_01_submatrices(const SubmatrixSet *sub_set);
static void export_all_shifted_submatrices(const int *const *P_mother, const SubmatrixSet *sub_set, int ils_index, const int *Z_set, int num_Z);
static bool export_exponent_matrix(const int *const *P, int rows, int cols, const char *prefix, int ils_index, const int *Z_set, int num_Z);

/* ============================================================================
 *  iLS Table
 * ========================================================================== */
static const int Z_SET_ILS1[] = {3, 6, 12, 24, 48, 96, 192}; // 最大 Z=192
static const IlsSetInfo ILS_TABLE[] = { {1, 7, Z_SET_ILS1} }; 

/* ============================================================================
 *  主程序
 * ========================================================================== */
int main(void)
{
    clock_t t_total_start = clock();

#ifdef _OPENMP
    omp_set_num_threads(23); // 指定使用 13 個執行緒
    printf("[MAIN] OpenMP enabled. Setting number of threads to 13.\n");
#else
    printf("[MAIN] Warning: OpenMP not enabled. Running in single-threaded mode.\n");
#endif

    open_log_file_once();
    rand_init("new_bg_multi_rate_seed");
    
    int ils_index = 0; // 預設使用 ILS_TABLE[0] (即 iLS 1)
    int *Z_set = NULL; int num_Z = 0;
    if (!get_Z_set_from_ils(ils_index, &Z_set, &num_Z)) return EXIT_FAILURE;

    // 1. 載入最終 23x67 母矩陣
    const char *bg_filename = "FINAL_BG_23x67_BINARY.txt";
    log_printf("[MAIN] Loading Mother BG from %s ...\n", bg_filename);
    uint8_t **B_final = load_base_graph(bg_filename, NEW_BG_ROWS, NEW_BG_COLS);
    if (!B_final) { free(Z_set); return EXIT_FAILURE; }

    /* ========================================================================
     * ★★★ 演化歷史定義 ★★★
     * 請依據您實際的 Split 設計更新這裡的 src_row 與 target_row 對應關係
     * ======================================================================== */
    int num_steps = 19;
    EvolutionStep history[19] = {
        {EVOLVE_EXT,   -1,  4, 48}, {EVOLVE_SPLIT,  1,  5, 49}, {EVOLVE_EXT,   -1,  6, 50}, 
        {EVOLVE_SPLIT,  0,  7, 51}, {EVOLVE_SPLIT,  3,  8, 52}, {EVOLVE_SPLIT,  2,  9, 53}, 
        {EVOLVE_EXT,   -1, 10, 54}, {EVOLVE_SPLIT,  1, 11, 55}, {EVOLVE_EXT,   -1, 12, 56}, 
        {EVOLVE_EXT,   -1, 13, 57}, {EVOLVE_EXT,   -1, 14, 58}, {EVOLVE_EXT,   -1, 15, 59}, 
        {EVOLVE_EXT,   -1, 16, 60}, {EVOLVE_EXT,   -1, 17, 61}, {EVOLVE_EXT,   -1, 18, 62}, 
        {EVOLVE_EXT,   -1, 19, 63}, {EVOLVE_EXT,   -1, 20, 64}, {EVOLVE_EXT,   -1, 21, 65}, 
        {EVOLVE_EXT,   -1, 22, 66}
    };

    // 2. 時空溯源：重構 20 個碼率的子矩陣
    log_printf("[MAIN] Reconstructing all 20 submatrices via GF(2) XOR...\n");
    SubmatrixSet *sub_set = generate_all_submatrices((const uint8_t *const *)B_final, NEW_BG_ROWS, NEW_BG_COLS, history, num_steps);
    export_01_submatrices(sub_set);

    // 3. 建立家族基因映射
    int *family_map = (int *)malloc(NEW_BG_ROWS * sizeof(int));
    build_family_mapping(family_map, 4, history, num_steps);

    // 4. 多重宇宙 DFS (找出 20 個子矩陣的專屬環)
    log_printf("[MAIN] Running multi-rate DFS for all 20 submatrices...\n");
    BaseCycleSet cycles_history[20];
    for (int s = 0; s < 20; ++s) {
        init_base_cycle_set(&cycles_history[s]);
        enumerate_base_cycles((const uint8_t *const *)sub_set->B[s], sub_set->m_rows[s], sub_set->n_cols[s], MAX_CYCLE_LEN_TO_CHECK, &cycles_history[s]);
        printf("  - Stage %02d (%dx%d): Found %d cycles.\n", s, sub_set->m_rows[s], sub_set->n_cols[s], cycles_history[s].count);
    }

    // 5. 代數準備 (生成 Tcc 候選表)
    GaloisField *gf = create_galois_field(TCC_PRIME);
    long *S_col_seeds = (long *)malloc(TCC_DESIGN_COLS * sizeof(long));
    for (int j = 0; j < TCC_DESIGN_COLS; ++j) S_col_seeds[j] = 11 * (j + 1);
    
    long *S_row_seeds = (long *)malloc(TCC_CANDIDATE_ROWS * sizeof(long));
    int s_row_count = 0;
    for (long i = 1; i <= 767 && s_row_count < TCC_CANDIDATE_ROWS; ++i) {
        bool used = false;
        for (int k = 0; k < TCC_DESIGN_COLS; ++k) if (S_col_seeds[k] == i) used = true;
        if (!used) S_row_seeds[s_row_count++] = i;
    }

    TccMethod method_list[] = {TCC_METHOD_LOG_SUB_POWERS};
    long eta_list[] = {1};
    int Nt_rows = 0;
    int **T_cc = generate_tcc_table_multi(gf, TCC_CANDIDATE_ROWS, TCC_DESIGN_COLS, S_row_seeds, S_col_seeds, eta_list, 1, method_list, 1, &Nt_rows);

    // 6. 初始化母矩陣保護遮罩
    int **P_mother = alloc_int_mat(NEW_BG_ROWS, NEW_BG_COLS);
    bool **is_fixed = alloc_bool_mat(NEW_BG_ROWS, NEW_BG_COLS);
    static const int fixed_b_block[4][4] = {{1, 0, -1, -1}, {0, 0, 0, -1}, {-1, -1, 0, 0}, {1, -1, -1, 0}};
    
    // 將固定區塊寫入 P_mother 並設定 is_fixed
    init_exponent_matrix_and_mask(P_mother, is_fixed, (const uint8_t *const *)B_final, NEW_BG_ROWS, NEW_BG_COLS, history, num_steps, fixed_b_block);

    // 7. WANC 權重設定
    int num_w_c = 3; 
    double w_c[] = {10000.0, 100.0, 1.0}; // L4, L6, L8
    double *w_z = (double *)malloc(num_Z * sizeof(double));
    for (int i = 0; i < num_Z; ++i) w_z[i] = 1.0 / (double)Z_set[i];
    
    // 各碼率階段權重 (高碼率 Stage 0 也就是 4x48 最容易 Error Floor，加重 5 倍)
    double stage_weights[20];
    for (int s = 0; s < 20; ++s) stage_weights[s] = 1.0;
    stage_weights[0] = 5.0; 


    /* ========================================================================
     * ★ GRASP 50 次海選階段 ★
     * ======================================================================== */
    log_printf("\n[MAIN] Starting Joint Optimization (GRASP %d runs)...\n", NUM_GRASP_STARTS);
    
    double best_WANC = DBL_MAX;
    int **P_best = alloc_int_mat(NEW_BG_ROWS, NEW_BG_COLS);

    for (int run = 0; run < NUM_GRASP_STARTS; ++run) 
    {
        log_printf("\n[MAIN] === GRASP run %d / %d ===\n", run + 1, NUM_GRASP_STARTS);
        
        // 每次 GRASP 都需要一個乾淨且有 Mask 保護的初始矩陣
        int **P_current = alloc_int_mat(NEW_BG_ROWS, NEW_BG_COLS);
        init_exponent_matrix_and_mask(P_current, is_fixed, (const uint8_t *const *)B_final, NEW_BG_ROWS, NEW_BG_COLS, history, num_steps, fixed_b_block);

        // 執行 GRASP 構造與 Local Search
        search_exponent_matrix_grasp_joint(
            P_current, sub_set, cycles_history, (const uint8_t *const *)B_final, NEW_BG_ROWS, NEW_BG_COLS,
            family_map, (bool const *const *)is_fixed,
            (const int *const *)T_cc, Nt_rows, TCC_DESIGN_COLS,
            Z_set, num_Z, w_c, num_w_c, w_z, stage_weights);

        // 評估這次的結果 (為求速度，GRASP 階段僅看 L6)
        double w = calculate_joint_wanc(
            (const int *const *)P_current, sub_set, cycles_history, 
            Z_set, num_Z, w_c, num_w_c, w_z, 6, stage_weights, -1);

        log_printf("[MAIN] Run %d finished. Joint WANC(L6) = %.6f\n", run + 1, w);

        // 紀錄最佳解
        if (w < best_WANC) {
            log_printf("[MAIN]   ★★★ New best found: %.6f (old=%.6f) ★★★\n", w, best_WANC);
            best_WANC = w;
            copy_int_mat_fast(P_best, (const int *const *)P_current, NEW_BG_ROWS, NEW_BG_COLS);
        }
        
        free_int_mat(P_current, NEW_BG_ROWS);
    }
    
    // 將 50 次跑出來最好的結果複製給 P_mother，進入後續的三階段 Fine-Tuning
    copy_int_mat_fast(P_mother, (const int *const *)P_best, NEW_BG_ROWS, NEW_BG_COLS);
    free_int_mat(P_best, NEW_BG_ROWS);
    log_printf("\n[MAIN] Best Joint WANC(L6) after GRASP: %.6f\n", best_WANC);


    /* ========================================================================
     * ★ 三階段 Fine-Tuning (Post-Processing) ★
     * ======================================================================== */
    log_printf("\n[MAIN] Starting 3-Stage Fine-Tuning Strategy...\n");

    // >>> Phase 1: Global Tuning (Warm-up) <<<
    log_printf("\n[MAIN] >>> Phase 1: Global Tuning (Warm-up) <<<\n");
    fine_tune_joint_exhaustive(
        P_mother, sub_set, cycles_history, (const uint8_t *const *)B_final, NEW_BG_ROWS, NEW_BG_COLS,
        family_map, (bool const *const *)is_fixed,
        Z_set, num_Z, w_c, num_w_c, w_z, stage_weights,
        500, false, -1); // limit: 500, lock_kernel: false, active_stage: All

    // >>> Phase 2: Kernel Tuning (The Hammer) <<<
    log_printf("\n[MAIN] >>> Phase 2: Kernel Tuning (The Hammer) <<<\n");
    for (int rep = 0; rep < 15; ++rep) {
        log_printf("  >> Kernel Iteration %d/5 <<\n", rep + 1);
        fine_tune_joint_exhaustive(
            P_mother, sub_set, cycles_history, (const uint8_t *const *)B_final, NEW_BG_ROWS, NEW_BG_COLS,
            family_map, (bool const *const *)is_fixed,
            Z_set, num_Z, w_c, num_w_c, w_z, stage_weights,
            500, false, 0); // limit: 100, lock_kernel: false, active_stage: 0 (僅看 4x48)
    }

    // >>> Phase 3: Extension Tuning (Repair, 多次迭代) <<<
    int phase3_repeats = 5;
    log_printf("\n[MAIN] >>> Phase 3: Extension Tuning (Repair, %d Iterations) <<<\n", phase3_repeats);
    for (int rep = 0; rep < phase3_repeats; ++rep) {
        log_printf("  >> Extension Iteration %d/%d <<\n", rep + 1, phase3_repeats);
        fine_tune_joint_exhaustive(
            P_mother, sub_set, cycles_history, (const uint8_t *const *)B_final, NEW_BG_ROWS, NEW_BG_COLS,
            family_map, (bool const *const *)is_fixed,
            Z_set, num_Z, w_c, num_w_c, w_z, stage_weights,
            500, true, -1); // limit: 200, lock_kernel: true (鎖定 0~3 行不動), active_stage: All
    }

    /* ========================================================================
     * 輸出與資源清理
     * ======================================================================== */
    log_printf("\n[MAIN] Optimization Completed.\n");
    
    // 顯示最高碼率 (4x48) 與最低碼率 (23x67) 的 Cycle Spectrum
    dump_cycle_spectrum_mapped((const int *const *)P_mother, (const int *const *)sub_set->src_map[0], &cycles_history[0], Z_set, num_Z, 8, "High Rate 4x48");
    dump_cycle_spectrum_mapped((const int *const *)P_mother, (const int *const *)sub_set->src_map[19], &cycles_history[19], Z_set, num_Z, 8, "Low Rate 23x67");

    // 自動導出所有碼率的 Shifted 子矩陣
    export_all_shifted_submatrices((const int *const *)P_mother, sub_set, ils_index, Z_set, num_Z);
    // 導出 23x67 的母矩陣 (未模 Z 版)
    export_exponent_matrix((const int *const *)P_mother, NEW_BG_ROWS, NEW_BG_COLS, "BEST_BG1p_23x67_EXPONENT", ils_index, Z_set, num_Z);

    /* 清理資源 */
    free_int_mat(P_mother, NEW_BG_ROWS);
    free_bool_mat(is_fixed, NEW_BG_ROWS);
    free_submatrix_set(sub_set);
    for(int s=0; s<20; ++s) free_base_cycle_set(&cycles_history[s]);
    free_int_mat(T_cc, Nt_rows); 
    free_galois_field(gf);
    free_base_graph(B_final, NEW_BG_ROWS); 
    free(Z_set);
    free(S_col_seeds);
    free(S_row_seeds);

    log_printf("[MAIN] All done. Total elapsed time = %.3f sec\n", (double)(clock()-t_total_start)/CLOCKS_PER_SEC);
    if (g_log_fp) fclose(g_log_fp);
    return 0;
}

/* ============================================================================
 *  輔助函式實作
 * ========================================================================== */

static int read_ils_index_interactive(void) { return 0; } // 預設 iLS 1

static bool get_Z_set_from_ils(int ils_index, int **Z_set_out, int *num_Z_out) {
    int *Z = (int *)malloc(7 * sizeof(int));
    memcpy(Z, Z_SET_ILS1, 7 * sizeof(int));
    *Z_set_out = Z; *num_Z_out = 7; return true;
}

static uint8_t **load_base_graph(const char *filename, int rows, int cols) {
    FILE *fp = fopen(filename, "r");
    if (!fp) return NULL;
    uint8_t **B = (uint8_t **)malloc(rows * sizeof(uint8_t *));
    for (int i = 0; i < rows; ++i) {
        B[i] = (uint8_t *)malloc(cols * sizeof(uint8_t));
        for (int j = 0; j < cols; ++j) { int v; fscanf(fp, "%d", &v); B[i][j] = (v != 0) ? 1 : 0; }
    }
    fclose(fp); return B;
}

static void free_base_graph(uint8_t **B, int rows) { // ★ 實作補回
    if (!B) return;
    for (int i = 0; i < rows; ++i) free(B[i]);
    free(B);
}

static void export_01_submatrices(const SubmatrixSet *sub_set) {
    printf("[IO] Exporting 0/1 Submatrices for verification...\n");
    for (int s = 0; s < sub_set->num_matrices; ++s) {
        char fname[256]; 
        snprintf(fname, sizeof(fname), "Sub_01_RateStep%02d_%dx%d.txt", s, sub_set->m_rows[s], sub_set->n_cols[s]);
        FILE *fp = fopen(fname, "w");
        if (!fp) continue;
        for (int r = 0; r < sub_set->m_rows[s]; ++r) {
            for (int c = 0; c < sub_set->n_cols[s]; ++c) {
                fprintf(fp, "%d ", sub_set->B[s][r][c]);
            }
            fprintf(fp, "\n");
        }
        fclose(fp);
    }
    printf("[IO] 0/1 Submatrices exported successfully.\n");
}

static void export_all_shifted_submatrices(const int *const *P_mother, const SubmatrixSet *sub_set, int ils_index, const int *Z_set, int num_Z) {
    printf("\n[IO] Exporting Final Shifted Matrices for all rates...\n");
    for (int zi = 0; zi < num_Z; ++zi) {
        int Z = Z_set[zi];
        for (int s = 0; s < sub_set->num_matrices; ++s) {
            char fname[256]; 
            snprintf(fname, sizeof(fname), "Shifted_iLS%d_Z%d_Step%02d_%dx%d.txt", ils_index, Z, s, sub_set->m_rows[s], sub_set->n_cols[s]);
            FILE *fp = fopen(fname, "w");
            if (!fp) continue;
            for (int r = 0; r < sub_set->m_rows[s]; ++r) {
                for (int c = 0; c < sub_set->n_cols[s]; ++c) {
                    if (sub_set->B[s][r][c] == 0) {
                        fprintf(fp, "%4d ", -1); // ★ 對齊處理
                    } else {
                        int true_r = sub_set->src_map[s][r][c];
                        int val = P_mother[true_r][c];
                        fprintf(fp, "%4d ", (val < 0) ? -1 : (val % Z)); // ★ 對齊處理
                    }
                }
                fprintf(fp, "\n");
            }
            fclose(fp);
        }
    }
    printf("[IO] All Shifted Submatrices exported successfully.\n");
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
                fprintf(fp, "%4d ", (v < 0) ? -1 : (v % Z)); // ★ 對齊處理
            }
            fprintf(fp, "\n");
        }
        fclose(fp);
    }
    return true;
}