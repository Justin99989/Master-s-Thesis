#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "header.h"
#include "pexit_search_256.h"

#define FULL_ROWS 23
#define FULL_COLS 67
#define KB 44
#define CORE_ROWS 4
#define CORE_COLS 48
#define MAX_RESULTS 21

static int compare_pexit_results(const void *a, const void *b)
{
    const PEXIT_Result *r1 = (const PEXIT_Result *)a;
    const PEXIT_Result *r2 = (const PEXIT_Result *)b;
    if (r1->code_rate < r2->code_rate)
        return 1;
    if (r1->code_rate > r2->code_rate)
        return -1;
    return 0;
}

static int load_full_matrix_23x67(const char *filename, int H[FULL_ROWS][FULL_COLS])
{
    FILE *fp = fopen(filename, "r");
    if (!fp)
        return 0;
    for (int i = 0; i < FULL_ROWS; ++i)
    {
        for (int j = 0; j < FULL_COLS; ++j)
        {
            if (fscanf(fp, "%d", &H[i][j]) != 1)
            {
                fclose(fp);
                return 0;
            }
            H[i][j] = (H[i][j] != 0) ? 1 : 0;
        }
    }
    fclose(fp);
    return 1;
}

static void build_row_pointers(const int *storage, int rows, int cols, const int **row_ptrs)
{
    for (int i = 0; i < rows; ++i)
        row_ptrs[i] = storage + (size_t)i * (size_t)cols;
}

static PEXIT_Result analyze_with_custom_matrix(const int *storage, int rows, int cols,
                                               int bg_choice, int ils, double code_rate,
                                               const double *scales)
{
    const int *row_ptrs[FULL_ROWS];
    build_row_pointers(storage, rows, cols, row_ptrs);
    set_custom_pexit_matrix(row_ptrs, rows, cols);
    PEXIT_Result res = find_single_pexit_threshold(bg_choice, ils, code_rate, rows, scales);
    clear_custom_pexit_matrix();
    return res;
}

static void init_zero_matrix(int *storage, int rows, int cols)
{
    memset(storage, 0, (size_t)rows * (size_t)cols * sizeof(int));
}

/*
 * [NEW LOGIC] 全自動逆向工程還原機制
 * 透過檢查 Anchor Column 的 '1' 的數量，自動判斷是 Extension 還是 Split，
 * 並完美適應任何次數、任何順序的交錯拆分。
 */
static void build_step_consistent_matrix(const int Hfull[FULL_ROWS][FULL_COLS], int cols, int *storage_out, int *rows_out)
{
    assert(cols >= 48 && cols <= FULL_COLS);
    const int rows = cols - KB;
    *rows_out = rows;
    init_zero_matrix(storage_out, rows, cols);

    /* 1. 先將最終矩陣的左上角直接複製過來 */
    for (int i = 0; i < rows; ++i)
    {
        for (int j = 0; j < cols; ++j)
        {
            storage_out[i * cols + j] = Hfull[i][j];
        }
    }

    /* 2. 時光倒流：自動偵測並 Undo 還沒發生的 Splits */
    for (int r = 4; r < FULL_ROWS; ++r)
    {
        int anchor_col = r + 44;

        /* 檢查該列的 Anchor Column，尋找是否有共用這個 '1' 的 parent */
        int parent = -1;
        int ones_count = 0;
        for (int i = 0; i < r; ++i)
        {
            if (Hfull[i][anchor_col] == 1)
            {
                ones_count++;
                parent = i;
            }
        }

        /* 如果剛好只有找到 1 個 '1'，且它是 Core Row，代表這是一個 Split 事件 */
        if (ones_count == 1 && parent >= 0 && parent < CORE_ROWS)
        {
            int split_col_activation = anchor_col + 1;

            /* 如果這個 Split 在目前的 cols 還沒發生 */
            if (cols < split_col_activation)
            {
                /* 撤銷 (Undo)：把被分出去的 0/1 遮罩，XOR 塞回原本的 Core Row */
                for (int j = 0; j < cols; ++j)
                {
                    storage_out[parent * cols + j] ^= Hfull[r][j];
                }
            }
        }
    }
}

int main(void)
{
    const int BG_TO_ANALYZE = 1;
    const int ILS_FOR_GRAPH = 0;
    const char *FULL_MATRIX_FILE = "full_matrix_23x67.txt";

    clock_t start_time = clock();
    printf("=================================================================\n");
    printf("--- Kb=44 Step-Consistent P-EXIT Analysis (Auto-Detect) ---\n");
    printf("=================================================================\n\n");

    printf("[PREPARATION] Initializing 256QAM utilities...\n");
    if (!load_qam256_mi_table("MI_3GPP_256QAM_4Unique_EbN0.csv"))
    {
        fprintf(stderr, "[FATAL] Failed to load QAM256 MI table. Exiting...\n");
        return -1;
    }

    int Hfull[FULL_ROWS][FULL_COLS];
    if (!load_full_matrix_23x67(FULL_MATRIX_FILE, Hfull))
    {
        fprintf(stderr, "[FATAL] Failed to load full matrix file: %s\n", FULL_MATRIX_FILE);
        free_qam256_mi_table();
        return -2;
    }
    printf("[PREPARATION] Loaded full matrix: %dx%d from %s\n\n", FULL_ROWS, FULL_COLS, FULL_MATRIX_FILE);

    /* 預先印出自動偵測到的矩陣結構，方便您驗證 */
    printf("[INFO] Auto-detected Matrix Structure:\n");
    for (int r = 4; r < FULL_ROWS; ++r)
    {
        int anchor_col = r + 44;
        int parent = -1;
        int ones_count = 0;
        for (int i = 0; i < r; ++i)
        {
            if (Hfull[i][anchor_col] == 1)
            {
                ones_count++;
                parent = i;
            }
        }
        if (ones_count == 1 && parent >= 0 && parent < CORE_ROWS)
            printf("       Row %02d : SPLIT     (Parent Core Row: %d)\n", r, parent);
        else
            printf("       Row %02d : EXTENSION\n", r);
    }
    printf("\n");

    PEXIT_Result results_array[MAX_RESULTS];
    int num_successful_results = 0;

    /* Analyze step-consistent matrices for 44/48 ~ 44/67 */
    for (int cols = 48; cols <= 67; ++cols)
    {
        int rows = 0;
        int *storage = (int *)malloc((size_t)(cols - KB) * (size_t)cols * sizeof(int));
        if (!storage)
        {
            fprintf(stderr, "[ERROR] Memory allocation failed for %d cols analysis.\n", cols);
            break;
        }

        build_step_consistent_matrix(Hfull, cols, storage, &rows);

        double *scales = (double *)malloc((size_t)cols * sizeof(double));
        if (!scales)
        {
            fprintf(stderr, "[ERROR] Memory allocation failed for scales (%d).\n", cols);
            free(storage);
            break;
        }

        printf("-----------------------------------------------------------------\n");
        printf(">>> Step-consistent Case: %dx%d, Rate = 44/%d = %.10f <<<\n", rows, cols, cols, (double)KB / (double)cols);
        printf("-----------------------------------------------------------------\n");

        for (int j = 0; j < cols; ++j)
            scales[j] = 1.0;
        PEXIT_Result res = analyze_with_custom_matrix(storage, rows, cols,
                                                      BG_TO_ANALYZE, ILS_FOR_GRAPH,
                                                      (double)KB / (double)cols, scales);
        if (res.code_rate > 0)
            results_array[num_successful_results++] = res;

        /* Special extra point 0.9258 on exact restored 4x48 core only */
        if (cols == 48)
        {
            printf("\n-----------------------------------------------------------------\n");
            printf(">>> Step-consistent Extra Case: restored 4x48 core, Rate ~ 0.9258 <<<\n");
            printf("-----------------------------------------------------------------\n");
            for (int j = 0; j < cols; ++j)
                scales[j] = 1.0;
            scales[47] = 0.5264;
            double n_eff = 47.0 + 0.5264;
            PEXIT_Result res09258 = analyze_with_custom_matrix(storage, rows, cols,
                                                               BG_TO_ANALYZE, ILS_FOR_GRAPH,
                                                               (double)KB / n_eff, scales);
            if (res09258.code_rate > 0)
                results_array[num_successful_results++] = res09258;
        }

        free(scales);
        free(storage);
        printf("\n");
    }

    if (num_successful_results > 0)
    {
        qsort(results_array, (size_t)num_successful_results, sizeof(PEXIT_Result), compare_pexit_results);

        char sim_name[FILENAME_BUFFER_SIZE];
        snprintf(sim_name, sizeof(sim_name), "PEXIT_256QAM_Kb44_StepConsistent_4x48_to_23x67");

        printf("[PEXIT_SCAN] Analysis complete. %d points successfully collected.\n", num_successful_results);
        printf("[PEXIT_SCAN] Generating summary plot...\n");
        plot_pexit_curve_vs_shannon(sim_name, results_array, num_successful_results);
    }
    else
    {
        printf("[WARNING] No PEXIT thresholds were successfully found.\n");
    }

    free_qam256_mi_table();

    printf("\n=================================================================\n");
    printf("P-EXIT 256QAM Step-Consistent Scan Finished.\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    printf("=================================================================\n");

    return 0;
}
