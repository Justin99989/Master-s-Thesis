
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <stdbool.h>

#include "header.h"
#include "pexit_search_256.h"

#define FULL_ROWS 23
#define FULL_COLS 67
#define KB 44
#define CORE_ROWS 4
#define CORE_COLS 48

/* ============================================================================
 * [Parameter Tuning Area]
 * You can freely control how many edges to force-delete in Step 16 ~ 19 here.
 * The program will ignore any threshold limits and faithfully delete the target
 * number of edges, always choosing the one that causes the least performance degradation.
 * ============================================================================ */

/* Target number of edges to force-delete for each row (Row Index 0~22) */
static int PRUNE_EDGES_COUNT[FULL_ROWS] = {
    0, 0, 0, 0,                   // Row 0~3 (Core Rows)
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, // Row 4~13 (Step 1~10)
    1, 1, 1, 1, 1,                // Row 14~18 (Step 11~15)
    3,                            // Row 19 (Step 16) - Tune freely
    0,                            // Row 20 (Step 17) - Tune freely
    0,                            // Row 21 (Step 18) - Tune freely
    0                             // Row 22 (Step 19) - Tune freely
};

/* ============================================================================ */

/* 3GPP Official Standard Thresholds (Step 1 ~ 19) */
static const double BG1_THRES[19] = {
    15.5028, 15.1096, 14.8001, 14.4995, 14.2332, 13.9502, 13.7446, 13.5340,
    13.2329, 12.9194, 12.6913, 12.4600, 12.2675, 12.0692, 11.8412, 11.6058,
    11.4655, 11.3338, 11.1992};

static int load_full_matrix(const char *filename, int H[FULL_ROWS][FULL_COLS])
{
    FILE *fp = fopen(filename, "r");
    if (!fp)
        return 0;
    for (int i = 0; i < FULL_ROWS; ++i)
        for (int j = 0; j < FULL_COLS; ++j)
        {
            if (fscanf(fp, "%d", &H[i][j]) != 1)
            {
                fclose(fp);
                return 0;
            }
            H[i][j] = (H[i][j] != 0) ? 1 : 0;
        }
    fclose(fp);
    return 1;
}

static void save_full_matrix(const char *filename, int H[FULL_ROWS][FULL_COLS])
{
    FILE *fp = fopen(filename, "w");
    if (!fp)
        return;
    for (int i = 0; i < FULL_ROWS; ++i)
    {
        for (int j = 0; j < FULL_COLS; ++j)
        {
            fprintf(fp, "%d", H[i][j]);
            if (j < FULL_COLS - 1)
                fprintf(fp, " ");
        }
        fprintf(fp, "\n");
    }
    fclose(fp);
}

static void build_row_pointers(const int *storage, int rows, int cols, const int **row_ptrs)
{
    for (int i = 0; i < rows; ++i)
        row_ptrs[i] = storage + (size_t)i * (size_t)cols;
}

/* Auto-detect and restore step-consistent matrix */
static void build_step_consistent_matrix(const int Hfull[FULL_ROWS][FULL_COLS], int cols, int *storage_out, int *rows_out)
{
    const int rows = cols - KB;
    *rows_out = rows;

    // Explicitly zero the allocated memory
    memset(storage_out, 0, (size_t)rows * (size_t)cols * sizeof(int));

    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            storage_out[i * cols + j] = Hfull[i][j];

    for (int r = 4; r < FULL_ROWS; ++r)
    {
        int anchor_col = r + 44;
        int parent = -1, ones_count = 0;
        for (int i = 0; i < r; ++i)
        {
            if (Hfull[i][anchor_col] == 1)
            {
                ones_count++;
                parent = i;
            }
        }
        if (ones_count == 1 && parent >= 0 && parent < CORE_ROWS)
        {
            int split_col_activation = anchor_col + 1;
            if (cols < split_col_activation)
            {
                for (int j = 0; j < cols; ++j)
                    storage_out[parent * cols + j] ^= Hfull[r][j];
            }
        }
    }
}

/* Evaluate the PEXIT Threshold of a specific Step */
static double evaluate_step(const int Hfull[FULL_ROWS][FULL_COLS], int target_row)
{
    int cols = target_row + 45;
    int rows = cols - KB;

    /*
     * [BUG FIXED] Use calloc to guarantee zero-initialized memory
     * on the heap, preventing any Floating Point Exceptions caused by sNaN.
     */
    int *storage = (int *)calloc((size_t)rows * (size_t)cols, sizeof(int));
    if (!storage)
    {
        fprintf(stderr, "[FATAL] Memory allocation failed!\n");
        exit(1);
    }

    int out_rows;
    build_step_consistent_matrix(Hfull, cols, storage, &out_rows);

    double *scales = (double *)calloc((size_t)cols, sizeof(double));
    if (!scales)
    {
        fprintf(stderr, "[FATAL] Memory allocation failed!\n");
        exit(1);
    }
    for (int j = 0; j < cols; ++j)
        scales[j] = 1.0;

    const int **row_ptrs = (const int **)calloc((size_t)rows, sizeof(const int *));
    if (!row_ptrs)
    {
        fprintf(stderr, "[FATAL] Memory allocation failed!\n");
        exit(1);
    }

    build_row_pointers(storage, rows, cols, row_ptrs);
    set_custom_pexit_matrix(row_ptrs, rows, cols);

    PEXIT_Result res = find_single_pexit_threshold(1, 0, (double)KB / cols, rows, scales);

    clear_custom_pexit_matrix();
    free(row_ptrs);
    free(scales);
    free(storage);

    return (res.code_rate > 0) ? res.threshold_ebn0_db : 99.0;
}

int main(void)
{
    printf("=================================================================\n");
    printf("--- LDPC Matrix Absolute Edge Pruner (256QAM) ---\n");
    printf("=================================================================\n\n");

    if (!load_qam256_mi_table("MI_3GPP_256QAM_4Unique_EbN0.csv"))
        return -1;

    int Hfull[FULL_ROWS][FULL_COLS];
    if (!load_full_matrix("full_matrix_23x67.txt", Hfull))
    {
        printf("[FATAL] Cannot find full_matrix_23x67.txt\n");
        return -2;
    }

    /* 1. Print Initial Performance Check (Step 16 ~ 19 matches Row 19 ~ 22) */
    printf("[INITIAL PERFORMANCE CHECK: Step 16 ~ 19]\n");
    for (int r = 4; r <= 22; r++)
    {
        double thres = evaluate_step(Hfull, r);
        int step = r - 3;
        double std_thres = BG1_THRES[step - 1];
        printf("  Step %d (Row %d) | Perf: %7.4f dB | Standard: %7.4f dB | Gap: %+.4f dB\n",
               step, r, thres, std_thres, thres - std_thres);
    }
    printf("-----------------------------------------------------------------\n");

    int total_pruned = 0;

    /* 2. Force-prune scanning line by line */
    for (int r = 4; r <= 22; r++)
    {
        int target_deletes = PRUNE_EDGES_COUNT[r];
        if (target_deletes <= 0)
            continue;

        int step = r - 3;
        printf("\n======================================================\n");
        printf(">>> Start pruning Step %d (Row %d) - Target to force-delete %d edges <<<\n", step, r, target_deletes);
        printf("======================================================\n");

        for (int k = 1; k <= target_deletes; k++)
        {
            int best_c = -1;
            double best_thres_r = DBL_MAX;

            int anchor_col = r + 44;

            /* Try to remove each '1' in the information region, find the one causing minimum damage */
            for (int c = 0; c < anchor_col; c++)
            {
                if (Hfull[r][c] == 1)
                {
                    Hfull[r][c] = 0; // Temporarily remove

                    double test_thres_r = evaluate_step(Hfull, r);

                    if (test_thres_r < best_thres_r)
                    {
                        best_thres_r = test_thres_r;
                        best_c = c;
                    }

                    Hfull[r][c] = 1; // Restore and test next
                }
            }

            if (best_c != -1)
            {
                /* Force remove the selected edge! */
                Hfull[r][best_c] = 0;
                total_pruned++;
                double std_r = BG1_THRES[step - 1];

                printf("\n[Delete %d/%d] Removed edge at Column %d\n", k, target_deletes, best_c);
                printf("    -> Current Step %d perf changed to: %.4f dB (Gap to standard: %+.4f dB)\n", step, best_thres_r, best_thres_r - std_r);

                /* Immediately evaluate the subsequent chain reaction on following Steps */
                if (r < 22)
                {
                    printf("    -> Impact on subsequent steps:\n");
                    for (int next_r = r + 1; next_r <= 22; next_r++)
                    {
                        double next_t = evaluate_step(Hfull, next_r);
                        int next_step = next_r - 3;
                        double next_std = BG1_THRES[next_step - 1];
                        printf("       - Step %d (Row %d): %.4f dB (Gap: %+.4f dB)\n", next_step, next_r, next_t, next_t - next_std);
                    }
                }
            }
            else
            {
                printf("  => No more edges can be removed. Stop pruning this row.\n");
                break;
            }
        }
    }

    printf("\n======================================================\n");
    printf("Forced pruning complete! Removed a total of %d edges.\n", total_pruned);
    printf("Saved pruned matrix to: pruned_matrix_23x67.txt\n");
    printf("======================================================\n");

    save_full_matrix("pruned_matrix_23x67.txt", Hfull);
    free_qam256_mi_table();

    return 0;
}
