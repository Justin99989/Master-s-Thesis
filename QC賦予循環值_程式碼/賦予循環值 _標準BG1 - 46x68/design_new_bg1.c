#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <limits.h>
#include <float.h>
#include <time.h>
#include <stdarg.h>

#include "rand_t_c.h"
#include "algebra_utils.h"
#include "wanc.h"
#include "algebraic_search.h"

/* ============================================================================
 *  全域 log 機制：同時輸出到 stdout 與 log 檔
 * ========================================================================== */

/* 全域日誌檔案指標 */
static FILE *g_log_fp = NULL;

/* 開啟日誌檔案，只在 main 一開始呼叫一次 */
static void open_log_file_once(void)
{
    if (g_log_fp)
        return;
    g_log_fp = fopen("design_new_bg1.log", "w");
    if (!g_log_fp)
    {
        /* 無法開啟 log 檔時，仍然讓程式繼續，只印出警告 */
        printf("[LOG] Warning: failed to open log file 'design_new_bg1.log'.\n");
    }
}

/* 統一日誌輸出：同時 printf + fprintf 到 log 檔 */
static void log_printf(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    vprintf(fmt, ap);
    va_end(ap);

    if (g_log_fp)
    {
        va_list ap2;
        va_start(ap2, fmt);
        vfprintf(g_log_fp, fmt, ap2);
        va_end(ap2);
        fflush(g_log_fp);
    }
}

/* ============================================================================
 *  核心參數：復現論文 "Algebra-Assisted Construction..." 的 Tcc 設計
 * ========================================================================== */

// 新 BG1' 的維度 (固定為 46x68)
#define NEW_BG_ROWS 46
#define NEW_BG_COLS 68
#define NEW_BG_INFO_COLS 22
#define NEW_BG_PARITY_COLS_GROUP1 4
#define NEW_BG_DESIGN_COLS (NEW_BG_INFO_COLS + NEW_BG_PARITY_COLS_GROUP1) // 26

// Tcc 表的代數參數
#define TCC_PRIME 769
#define TCC_GENERATOR 11 /* 實際上在 create_galois_field 內會強制使用 11 作為 generator */

// Tcc 表的維度
#define TCC_CANDIDATE_ROWS 741
#define TCC_DESIGN_COLS NEW_BG_DESIGN_COLS

// GRASP 搜索參數
#define NUM_GRASP_STARTS 10

/* ============================================================================
 *  輔助函式原型
 * ========================================================================== */
typedef struct
{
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
 *  iLS 與 Zc 集合 (來自 3GPP TS 38.212 Table 5.3.2-1)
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
    {0, (int)(sizeof(Z_SET_ILS0) / sizeof(Z_SET_ILS0[0])), Z_SET_ILS0},
    {1, (int)(sizeof(Z_SET_ILS1) / sizeof(Z_SET_ILS1[0])), Z_SET_ILS1},
    {2, (int)(sizeof(Z_SET_ILS2) / sizeof(Z_SET_ILS2[0])), Z_SET_ILS2},
    {3, (int)(sizeof(Z_SET_ILS3) / sizeof(Z_SET_ILS3[0])), Z_SET_ILS3},
    {4, (int)(sizeof(Z_SET_ILS4) / sizeof(Z_SET_ILS4[0])), Z_SET_ILS4},
    {5, (int)(sizeof(Z_SET_ILS5) / sizeof(Z_SET_ILS5[0])), Z_SET_ILS5},
    {6, (int)(sizeof(Z_SET_ILS6) / sizeof(Z_SET_ILS6[0])), Z_SET_ILS6},
    {7, (int)(sizeof(Z_SET_ILS7) / sizeof(Z_SET_ILS7[0])), Z_SET_ILS7}};
static const int NUM_ILS_TABLE = (int)(sizeof(ILS_TABLE) / sizeof(ILS_TABLE[0]));

/* ============================================================================
 *  主程序：整合所有步驟完成 Algorithm 2 + Fine-Tuning
 * ========================================================================== */

int main(void)
{
    clock_t t_total_start = clock(); /* 紀錄整體程式開始時間 */

    /* 開啟 log 檔案 */
    open_log_file_once();
    log_printf("[MAIN] Log file opened (if available).\n");

    /* 初始化隨機數生成器 */
    rand_init("phase2_grasp_seed_reproduce_paper_final");
    log_printf("[MAIN] RNG initialized.\n");

    /* 互動式讀取 iLS index，決定要支援哪一組 Zc 集合 */
    int ils_index = read_ils_index_interactive();

    /* 根據 iLS 取得對應 Z_set 集合 */
    int *Z_set = NULL;
    int num_Z = 0;
    if (!get_Z_set_from_ils(ils_index, &Z_set, &num_Z))
        return EXIT_FAILURE;

    /* 載入 46x68 的新 BG(0/1) 矩陣 */
    const char *bg_filename = "FINAL_BG_46x68_BINARY.txt";
    log_printf("[MAIN] Loading BG from %s ...\n", bg_filename);
    uint8_t **B = load_base_graph(bg_filename, NEW_BG_ROWS, NEW_BG_COLS);
    if (!B)
    {
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }

    /* 建立 GF(769) 與準備 Tcc 所需的代數結構與種子 */
    clock_t t_algebra_start = clock();
    GaloisField *gf = create_galois_field(TCC_PRIME);
    if (!gf)
    {
        free_base_graph(B, NEW_BG_ROWS);
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }

    // --- 復現論文中的 S_row 和 S_col 生成邏輯 ---
    log_printf("[MAIN] Preparing S_row and S_col based on paper's algebraic method...\n");

    long *S_col_seeds = (long *)malloc((size_t)TCC_DESIGN_COLS * sizeof(long));
    bool *is_in_scol = (bool *)calloc((size_t)(gf->p - 1), sizeof(bool));
    if (!S_col_seeds || !is_in_scol)
    {
        fprintf(stderr, "[MAIN] Failed to allocate memory for S_col setup.\n");
        free(S_col_seeds);
        free(is_in_scol);
        free_galois_field(gf);
        free_base_graph(B, NEW_BG_ROWS);
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }

    /* 生成 S_col：exponent = 11 * (j+1)，並在 is_in_scol 中標記 */
    for (int j = 0; j < TCC_DESIGN_COLS; ++j)
    {
        long exponent = 11 * (j + 1);
        S_col_seeds[j] = exponent;
        if (exponent < (gf->p - 1))
        {
            is_in_scol[exponent] = true;
        }
    }
    log_printf("[MAIN]  > S_col exponents generated.\n");

    /* 生成 S_row：從 1..p-2 中，排除已在 S_col 的指數，共 741 個 */
    long *S_row_seeds = (long *)malloc((size_t)TCC_CANDIDATE_ROWS * sizeof(long));
    if (!S_row_seeds)
    {
        fprintf(stderr, "[MAIN] Failed to allocate S_row.\n");
        free(S_col_seeds);
        free(is_in_scol);
        free_galois_field(gf);
        free_base_graph(B, NEW_BG_ROWS);
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }

    int s_row_count = 0;
    for (long i = 1; i <= 767; ++i)
    {
        if (i < (gf->p - 1) && is_in_scol[i])
            continue;
        if (s_row_count < TCC_CANDIDATE_ROWS)
        {
            S_row_seeds[s_row_count++] = i;
        }
    }
    free(is_in_scol);

    if (s_row_count != TCC_CANDIDATE_ROWS)
    {
        fprintf(stderr, "[MAIN] ERROR: Generated S_row count (%d) does not match target (%d).\n",
                s_row_count, TCC_CANDIDATE_ROWS);
        free(S_col_seeds);
        free(S_row_seeds);
        free_galois_field(gf);
        free_base_graph(B, NEW_BG_ROWS);
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }
    log_printf("[MAIN]  > S_row exponents generated.\n");

    /* 設定 Tcc 生成方法與 eta 參數 (依論文配置) */
    TccMethod method_list[6] = {

        TCC_METHOD_LOG_SUB_POWERS
        };

    long eta_list[] = {1};

    /* 生成 T_cc_small：大小為 Nt_rows_generated x TCC_DESIGN_COLS (26) */
    int Nt_rows_generated = 0;
    int **T_cc_small = generate_tcc_table_multi(gf, TCC_CANDIDATE_ROWS, TCC_DESIGN_COLS,
                                                S_row_seeds, S_col_seeds,
                                                eta_list, 1,
                                                method_list, 1,
                                                &Nt_rows_generated);
    free(S_row_seeds);
    free(S_col_seeds);

    if (!T_cc_small || Nt_rows_generated <= 0)
    {
        fprintf(stderr, "[MAIN] Failed to generate T_cc table.\n");
        free_galois_field(gf);
        free_base_graph(B, NEW_BG_ROWS);
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }

    /* 擴展 T_cc 到完整的 67 欄，後面欄位補 -1 */
    int **T_cc_full = alloc_int_mat(Nt_rows_generated, NEW_BG_COLS);
    if (!T_cc_full)
    {
        free_tcc_table(T_cc_small, Nt_rows_generated);
        free_galois_field(gf);
        free_base_graph(B, NEW_BG_ROWS);
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }
    for (int i = 0; i < Nt_rows_generated; ++i)
    {
        memcpy(T_cc_full[i], T_cc_small[i], TCC_DESIGN_COLS * sizeof(int));
        for (int j = TCC_DESIGN_COLS; j < NEW_BG_COLS; ++j)
        {
            T_cc_full[i][j] = -1;
        }
    }
    free_tcc_table(T_cc_small, Nt_rows_generated);
    clock_t t_algebra_end = clock();
    double elapsed_algebra = (double)(t_algebra_end - t_algebra_start) / CLOCKS_PER_SEC;
    log_printf("[MAIN] T_cc table generated and expanded: %d x %d. elapsed=%.3f sec\n",
               Nt_rows_generated, NEW_BG_COLS, elapsed_algebra);

    /* 準備 WANC 的權重參數 */
    clock_t t_wanc_param_start = clock();
    int num_w_c = MAX_CYCLE_LEN_TO_CHECK / 2 - 1;
    double *w_c = (double *)malloc((size_t)num_w_c * sizeof(double));
    double *w_z = (double *)malloc((size_t)num_Z * sizeof(double));
    if (!w_c || !w_z)
    {
        free(w_c);
        free(w_z);
        free_tcc_table(T_cc_full, Nt_rows_generated);
        free_galois_field(gf);
        free_base_graph(B, NEW_BG_ROWS);
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }
    /* L=4,6,8,10,12,14 的權重 */
    if (num_w_c >= 1)
        w_c[0] = 10000.0;
    if (num_w_c >= 2)
        w_c[1] = 100.0;
    if (num_w_c >= 3)
        w_c[2] = 1.0;

    /* 每一個 Z 的權重：1/Z */
    for (int i = 0; i < num_Z; ++i)
        w_z[i] = 1.0 / (double)Z_set[i];
    // for(int i=0; i<num_Z; ++i)
    // {
    //     int Z = Z_set[i];
    //     if (Z == 3 || Z == 6) w_z[i] = 4.0;
    //     else if (Z == 12 || Z == 24 || Z == 48) w_z[i] = 2.0;
    //     else w_z[i] = 1.0;
    // }
    clock_t t_wanc_param_end = clock();
    double elapsed_wanc_param = (double)(t_wanc_param_end - t_wanc_param_start) / CLOCKS_PER_SEC;
    log_printf("[MAIN] WANC weights prepared (num_w_c=%d, num_Z=%d). elapsed=%.6f sec\n",
               num_w_c, num_Z, elapsed_wanc_param);

    /* 固定 B 區的 exponent (4x4)，直接沿用 BG1 的 B 區循環值 */
    static const int fixed_b_block[4][4] = {
        {1, 0, -1, -1},
        {0, 0, 0, -1},
        {-1, -1, 0, 0},
        {1, -1, -1, 0}};

    /* P_best 用來紀錄所有 GRASP run 中最佳的 exponent matrix */
    int **P_best = alloc_int_mat(NEW_BG_ROWS, NEW_BG_COLS);
    if (!P_best)
    {
        fprintf(stderr, "[MAIN] ERROR: alloc P_best failed.\n");
        free(w_z);
        free(w_c);
        free_tcc_table(T_cc_full, Nt_rows_generated);
        free_galois_field(gf);
        free_base_graph(B, NEW_BG_ROWS);
        free(Z_set);
        if (g_log_fp)
            fclose(g_log_fp);
        return EXIT_FAILURE;
    }
    double best_WANC = DBL_MAX;

    log_printf("[MAIN] Starting GRASP multi-start (%d runs)...\n", NUM_GRASP_STARTS);
    clock_t t_grasp_all_start = clock();

    for (int run = 0; run < NUM_GRASP_STARTS; ++run)
    {
        log_printf("\n[MAIN] === GRASP run %d / %d ===\n", run + 1, NUM_GRASP_STARTS);
        clock_t t_run_start = clock();

        int **P_current = alloc_int_mat(NEW_BG_ROWS, NEW_BG_COLS);
        if (!P_current)
        {
            fprintf(stderr, "[MAIN] ERROR: alloc P_current failed in run %d.\n", run + 1);
            break;
        }

        bool ok = search_exponent_matrix_grasp(
            P_current, (const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS,
            (const int *const *)T_cc_full, Nt_rows_generated, NEW_BG_COLS,
            Z_set, num_Z, w_c, num_w_c, w_z, fixed_b_block);

        if (ok)
        {
            /* 使用完整 WANC 計算再次評估結果，確保與快速計算一致 */
            double w = calculate_wanc_full((const int *const *)P_current, (const uint8_t *const *)B,
                                           NEW_BG_ROWS, NEW_BG_COLS,
                                           Z_set, num_Z, w_c, num_w_c, w_z, num_Z);
            clock_t t_run_end = clock();
            double elapsed_run = (double)(t_run_end - t_run_start) / CLOCKS_PER_SEC;
            log_printf("[MAIN] Run %d finished. WANC = %.6f, elapsed=%.3f sec\n",
                       run + 1, w, elapsed_run);

            if (w >= 0 && w < best_WANC)
            {
                log_printf("[MAIN]   New best found: %.6f (old=%.6f)\n", w, best_WANC);
                best_WANC = w;
                copy_int_mat(P_best, (const int *const *)P_current, NEW_BG_ROWS, NEW_BG_COLS);
            }
        }
        else
        {
            clock_t t_run_end = clock();
            double elapsed_run = (double)(t_run_end - t_run_start) / CLOCKS_PER_SEC;
            fprintf(stderr, "[MAIN] GRASP run %d failed. elapsed=%.3f sec\n", run + 1, elapsed_run);
        }
        free_int_mat(P_current, NEW_BG_ROWS);
    }

    clock_t t_grasp_all_end = clock();
    double elapsed_grasp_all = (double)(t_grasp_all_end - t_grasp_all_start) / CLOCKS_PER_SEC;
    log_printf("[MAIN] All GRASP runs finished. Total GRASP time = %.3f sec\n", elapsed_grasp_all);

    /* 若沒有任何合法解，直接結束 */
    if (best_WANC == DBL_MAX)
    {
        fprintf(stderr, "[MAIN] No valid solution found.\n");
    }
    else
    {
        log_printf("[MAIN] Best WANC after GRASP: %.6f\n", best_WANC);

        /* ------------------------------------------------------------- */
        /*  NEW: 執行 Fine-Tuning (針對關鍵邊進行 0~383 暴力搜索)        */
        /* ------------------------------------------------------------- */
        log_printf("\n[MAIN] Starting Fine-Tuning (Post-Processing)...\n");

        // 1. 為了 Fine-Tuning，需要準備一個完整的 Cycle Set
        BaseCycleSet cycles_ft;
        init_base_cycle_set(&cycles_ft);
        log_printf("[MAIN] Enumerating cycles for Fine-Tuning (Length 8)...\n");
        enumerate_base_cycles((const uint8_t *const *)B, NEW_BG_ROWS, NEW_BG_COLS, MAX_CYCLE_LEN_TO_CHECK, &cycles_ft);

        // 2. 執行微調
        // 參數 500 代表嘗試調整前 500 個貢獻度最高的邊 (可視時間調整)
        fine_tune_exponent_matrix_exhaustive(P_best, &cycles_ft, (const uint8_t *const *)B,
                                             NEW_BG_ROWS, NEW_BG_COLS,
                                             Z_set, num_Z, w_c, num_w_c, w_z,
                                             500);

        free_base_cycle_set(&cycles_ft);
        /* ------------------------------------------------------------- */

        /* 顯示 cycle spectrum (各種 Z 下的 girth 與 L=4,6,8,... 的 QC cycle 數量) */
        dump_cycle_spectrum((const int *const *)P_best, (const uint8_t *const *)B,
                            NEW_BG_ROWS, NEW_BG_COLS,
                            Z_set, num_Z, MAX_CYCLE_LEN_TO_CHECK);
        /* 匯出最佳 exponent matrix（預期為母矩陣 Pt，未對 Z 取 mod） */
        export_exponent_matrix((const int *const *)P_best, NEW_BG_ROWS, NEW_BG_COLS,
                               "BEST_BG1p_46x68_EXPONENT", ils_index, Z_set, num_Z);
    }

    /* 資源釋放 */
    free_int_mat(P_best, NEW_BG_ROWS);
    free(w_z);
    free(w_c);
    free_tcc_table(T_cc_full, Nt_rows_generated);
    free_galois_field(gf);
    free_base_graph(B, NEW_BG_ROWS);
    free(Z_set);

    clock_t t_total_end = clock();
    double elapsed_total = (double)(t_total_end - t_total_start) / CLOCKS_PER_SEC;
    log_printf("[MAIN] All done. Total elapsed time = %.3f sec\n", elapsed_total);

    if (g_log_fp)
        fclose(g_log_fp);

    return 0;
}

/* ============================================================================
 *  輔助函式實現
 * ========================================================================== */

/* 釋放 int 矩陣 (rows x ?)，搭配 alloc_int_mat 使用 */
static inline void free_int_mat(int **mat, int rows)
{
    if (!mat)
        return;
    for (int i = 0; i < rows; ++i)
        free(mat[i]);
    free(mat);
}

/* 複製 int 矩陣內容 (rows x cols) */
static inline void copy_int_mat(int **dst, const int *const *src, int rows, int cols)
{
    if (!dst || !src)
        return;
    for (int i = 0; i < rows; ++i)
    {
        memcpy(dst[i], src[i], (size_t)cols * sizeof(int));
    }
}

/* 互動式讀取 iLS index (0..7)，並檢查有效性 */
static int read_ils_index_interactive(void)
{
    int ils_index = -1;
    char line[128];
    while (1)
    {
        printf("Enter iLS index (0..7): ");
        fflush(stdout);
        if (!fgets(line, sizeof(line), stdin))
            return 0;
        char *endptr = NULL;
        long v = strtol(line, &endptr, 10);
        if (endptr == line || (v < 0 || v > 7))
        {
            printf("[MAIN] Invalid input. Please enter an integer between 0 and 7.\n");
            continue;
        }
        ils_index = (int)v;
        break;
    }
    log_printf("[MAIN] Selected iLS index = %d\n", ils_index);
    return ils_index;
}

/* 根據 iLS 取得對應的 Z_set 集合 (動態配置) */
static bool get_Z_set_from_ils(int ils_index, int **Z_set_out, int *num_Z_out)
{
    if (!Z_set_out || !num_Z_out)
        return false;
    if (ils_index < 0 || ils_index >= NUM_ILS_TABLE)
        return false;

    const IlsSetInfo *info = &ILS_TABLE[ils_index];
    int *Z = (int *)malloc((size_t)info->num_Z * sizeof(int));
    if (!Z)
        return false;

    memcpy(Z, info->Z_values, (size_t)info->num_Z * sizeof(int));
    *Z_set_out = Z;
    *num_Z_out = info->num_Z;

    log_printf("[Z_SET] iLS=%d, num_Z=%d\n", ils_index, info->num_Z);
    return true;
}

/* 從檔案載入 BG(0/1) 矩陣，尺寸為 rows x cols */
static uint8_t **load_base_graph(const char *filename, int rows, int cols)
{
    FILE *fp = fopen(filename, "r");
    if (!fp)
    {
        fprintf(stderr, "[BG] Failed to open BG file: %s\n", filename);
        return NULL;
    }
    uint8_t **B = (uint8_t **)malloc((size_t)rows * sizeof(uint8_t *));
    if (!B)
    {
        fclose(fp);
        return NULL;
    }
    for (int i = 0; i < rows; ++i)
    {
        B[i] = (uint8_t *)malloc((size_t)cols * sizeof(uint8_t));
        if (!B[i])
        {
            for (int k = 0; k < i; ++k)
                free(B[k]);
            free(B);
            fclose(fp);
            return NULL;
        }
        for (int j = 0; j < cols; ++j)
        {
            int v = 0;
            if (fscanf(fp, "%d", &v) != 1)
            {
                fprintf(stderr, "[BG] Failed to read B[%d][%d] from file %s.\n", i, j, filename);
                for (int k = 0; k <= i; ++k)
                    free(B[k]);
                free(B);
                fclose(fp);
                return NULL;
            }
            B[i][j] = (uint8_t)((v != 0) ? 1 : 0);
        }
    }
    fclose(fp);
    log_printf("[BG] Loaded BG from %s (%d x %d).\n", filename, rows, cols);
    return B;
}

/* 釋放 BG(0/1) 矩陣 */
static void free_base_graph(uint8_t **B, int rows)
{
    if (!B)
        return;
    for (int i = 0; i < rows; ++i)
        free(B[i]);
    free(B);
}

/* 匯出 exponent matrix 到檔案 (一個 Zc 對應一個檔案，內容為同一個 P) */
static bool export_exponent_matrix(const int *const *P, int rows, int cols, const char *prefix, int ils_index, const int *Z_set, int num_Z)
{
    if (!P || !prefix || !Z_set || num_Z <= 0)
        return false;
    for (int zi = 0; zi < num_Z; ++zi)
    {
        int Z = Z_set[zi];
        char fname[256];
        snprintf(fname, sizeof(fname), "%s_iLS%d_Z%d.txt", prefix, ils_index, Z);
        FILE *fp = fopen(fname, "w");
        if (!fp)
        {
            fprintf(stderr, "[EXPORT] Failed to open file %s for write.\n", fname);
            return false;
        }
        log_printf("[EXPORT] Writing exponent matrix to %s ...\n", fname);
        for (int i = 0; i < rows; ++i)
        {
            for (int j = 0; j < cols; ++j)
            {
                int v = P[i][j];
                int outv = (v < 0) ? -1 : (v % Z);

                fprintf(fp, "%4d%s", outv, (j + 1 < cols) ? " " : "");
            }
            fprintf(fp, "\n");
        }
        fclose(fp);
    }
    log_printf("[EXPORT] All exponent matrices written.\n");
    return true;
}