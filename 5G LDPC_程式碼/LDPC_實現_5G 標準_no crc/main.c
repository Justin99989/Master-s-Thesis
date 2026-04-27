#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "header.h"

// =====================================================================================
// --- 主函式 (Main Function) ---
// 這是整個 5G NR LDPC 鏈路級模擬的入口點和主控制器。
// =====================================================================================
int main()
{
    // =====================================================================================
    // --- 0. 模擬參數設定 ---
    // 透過修改此區塊的參數來配置不同的模擬場景。
    // =====================================================================================

    const int K_INFO = 8448;           // 傳輸塊(TB)的原始資訊位元長度 A。
    const int E_TOTAL_TRANS = 10856;   // 每次 HARQ 傳輸要發送的總位元數 E。
    const int BG_CHOICE_OVERRIDE = 0; // 強制選擇 Base Graph (1 或 2)。設為0則自動根據標準選擇。

    const ModulationOrder MOD_ORDER = QAM256;          // 調變階數 (Qm)
    const DecoderType DECODER_TO_USE = DECODER_LSPA; // 解碼器類型
    const HARQMode HARQ_MODE_TO_USE = HARQ_MODE_IR;  // HARQ 模式選擇 (HARQ_MODE_IR 或 HARQ_MODE_CC)

    // 根據枚舉獲取字串名稱，用於日誌和檔名
    char decoder_name[20];
    switch (DECODER_TO_USE) {
    case DECODER_SPA: strcpy(decoder_name, "SPA"); break;
    case DECODER_LSPA: strcpy(decoder_name, "LSPA"); break;
    case DECODER_MSA: strcpy(decoder_name, "MSA"); break;
    case DECODER_LMSA: strcpy(decoder_name, "LMSA"); break;
    default: strcpy(decoder_name, "Unknown"); break;
    }
    const char *harq_mode_name = (HARQ_MODE_TO_USE == HARQ_MODE_IR) ? "IR-HARQ" : "CC-HARQ";

    // =====================================================================================
    // --- 1. 初始化 ---
    // =====================================================================================

    // 設定SNR軸的範圍和步長
    double *x_axis_values_dB_array = (double *)calloc(NUM_SNR_POINTS, sizeof(double));
    if (!x_axis_values_dB_array) {
        fprintf(stderr, "[ERROR] Memory allocation failed for SNR array.\n");
        return 1;
    }
    for (int i = 0; i < NUM_SNR_POINTS; i++)
        x_axis_values_dB_array[i] = 20.2 + i * 0.1;

    clock_t start_time = clock();
    rand_init("main.c");      // 初始化高品質隨機數產生器
    initialize_qam_maps();    // 初始化 QAM 星座圖

    printf("--- 5G NR LDPC Link Level Simulation ---\n");
    printf("[CONFIG] Decoder:                 %s\n", decoder_name);
    printf("[CONFIG] HARQ Mode:                 %s\n", harq_mode_name);
    printf("[CONFIG] Info Length (A):           %d bits\n", K_INFO);
    printf("[CONFIG] Transmitted Bits (E):    %d bits\n", E_TOTAL_TRANS);
    printf("[CONFIG] Modulation (Qm):           %d\n", MOD_ORDER);
    printf("[CONFIG] Max Decoder Iterations:  %d (Recording all)\n", N_MAX_ITE);
    printf("[CONFIG] Max HARQ Transmissions:  %d\n", N_MAX_HARQ_TX);
    printf("[CONFIG] LBRM Enabled:              %s\n", I_LBRM ? "Yes" : "No");
    printf("[CONFIG] X-Axis Mode:               %s\n", (NOISE_MEASUREMENT_MODE == MODE_EBN0) ? "Eb/N0 (dB)" : "SNR (dB)");
    printf("[CONFIG] Stop Condition:          %ld total frames OR %d block errors per point (at max iter)\n", (long)N_MAX_SIMU, MIN_ERR_BLOCKS);
    printf("\n");

    // =====================================================================================
    // --- 2. [預處理] 碼塊分割參數計算 (TS 38.212 Section 5.2.2) ---
    // =====================================================================================
    printf("[PRE-PROCESSING] Calculating simulation-wide parameters...\n");

    // [修改] 移除 TB CRC，B 直接等於 K_INFO
    const size_t B = K_INFO;

    // 計算碼率並選擇基圖
    const double code_rate_tb = (double)K_INFO / E_TOTAL_TRANS;
    int bg_choice;
    if (BG_CHOICE_OVERRIDE == 1 || BG_CHOICE_OVERRIDE == 2) {
        bg_choice = BG_CHOICE_OVERRIDE;
        printf("[PRE-PROCESSING]   Base Graph selection is manually overridden to BG%d.\n", bg_choice);
    } else {
        bg_choice = (K_INFO <= 292 || (K_INFO <= 3824 && code_rate_tb <= 0.67) || code_rate_tb <= 0.25) ? 2 : 1;
    }
    printf("[PRE-PROCESSING]   TB CRC: None (Custom), B = %zu\n", B);
    printf("[PRE-PROCESSING]   Effective Code Rate: %.4f -> Selected BG%d\n", code_rate_tb, bg_choice);

    // 碼塊分割計算
    const int K_max_cb = (bg_choice == 1) ? 8448 : 3840;
    const int L_cb_crc = 0; // [修改] 無 CRC 模式下，不附加 CB CRC
    int C;
    size_t B_prime;
    size_t K_prime_per_cb;

    if (B <= K_max_cb) {
        C = 1;
        B_prime = B;
    } else {
        // [修改] 即使分割，也不加 CRC，因此分母只是 K_max_cb
        C = (int)ceil((double)B / (double)(K_max_cb));
        B_prime = C * K_max_cb; // 這裡假設簡單分割，實際應用可能需要填充
    }
    // 這裡我們簡化處理：假設 B_prime 填充到 C 的倍數
    if (B_prime < B) B_prime = B; // 防禦性
    if (B_prime % C != 0) B_prime += (C - (B_prime % C));

    K_prime_per_cb = B_prime / C;

    printf("[PRE-PROCESSING]   Code Block Segmentation Results:\n");
    printf("[PRE-PROCESSING]     > Num Code Blocks (C) = %d\n", C);
    printf("[PRE-PROCESSING]     > B' (Total bits) = %zu\n", B_prime);
    printf("[PRE-PROCESSING]     > K' (Bits per Code Block) = %zu\n", K_prime_per_cb);

    // LBRM 參數計算
    size_t N_ref_per_cb = 0;
#if I_LBRM
    printf("[PRE-PROCESSING]   LBRM is enabled. Calculating reference buffer size (N_ref)...\n");
    const double R_LBRM = 2.0 / 3.0;
    // 無 CRC，TBS_LBRM = K_INFO
    const size_t TBS_LBRM = K_INFO; 
    const size_t N_ref_total = (size_t)floor((double)TBS_LBRM / R_LBRM);
    N_ref_per_cb = N_ref_total / C;
    printf("[PRE-PROCESSING]     > N_ref per Code Block = %zu\n", N_ref_per_cb);
#endif

    // =====================================================================================
    // --- 3. [預計算] Alist 結構體初始化 ---
    // =====================================================================================
    printf("[PRE-PROCESSING] Initializing Alist structures for %d code block(s)...\n", C);
    alist *alist_array = (alist *)calloc(C, sizeof(alist));
    if (!alist_array) return 1;

    for (int cb_idx = 0; cb_idx < C; ++cb_idx) {
        int Zc, iLS, k_b;
        select_ldpc_parameters((int)K_prime_per_cb, K_INFO, bg_choice, &Zc, &iLS, &k_b);
        init_alist_from_basegraph(&alist_array[cb_idx], bg_choice, Zc, iLS, k_b);
    }
    printf("--- Pre-calculation finished. Starting main simulation loop... ---\n\n");

    // =====================================================================================
    // --- 4. 模擬主迴圈 ---
    // =====================================================================================
    
    // [修改] 統計變數擴充為二維陣列 [SNR_Point][Iteration]
    long **total_bit_err_cnt = (long **)calloc(NUM_SNR_POINTS, sizeof(long *));
    long **total_blk_err_cnt = (long **)calloc(NUM_SNR_POINTS, sizeof(long *));
    for(int i=0; i<NUM_SNR_POINTS; ++i) {
        total_bit_err_cnt[i] = (long *)calloc(N_MAX_ITE, sizeof(long));
        total_blk_err_cnt[i] = (long *)calloc(N_MAX_ITE, sizeof(long));
    }
    long *total_simu_cnt = (long *)calloc(NUM_SNR_POINTS, sizeof(long)); // 模擬幀數對所有迭代是一樣的

    if (!total_bit_err_cnt || !total_blk_err_cnt || !total_simu_cnt) return 1;

    int rv_sequence_full[N_MAX_HARQ_TX];
    if (HARQ_MODE_TO_USE == HARQ_MODE_IR) {
        const int ir_sequence[] = {0, 2, 3, 1};
        for (int i = 0; i < N_MAX_HARQ_TX; ++i) rv_sequence_full[i] = ir_sequence[i % 4];
    } else { // CC-HARQ
        for (int i = 0; i < N_MAX_HARQ_TX; ++i) rv_sequence_full[i] = 0;
    }

    // 為每幀模擬循環使用的緩衝區
    int *random_info_bits = (int *)malloc((size_t)K_INFO * sizeof(int));
    // [修改] info_with_tb_crc 現在其實就是 random_info_bits (因為無 CRC)，但為了相容性保留變數名
    int *info_bits_to_seg = (int *)malloc(B * sizeof(int));
    CodeBlock *code_blocks = (CodeBlock *)calloc(C, sizeof(CodeBlock));
    if (!random_info_bits || !info_bits_to_seg || !code_blocks) return 1;

    // 暫存單次接收的迭代統計結果
    int *tb_bit_err_iter = (int *)calloc(N_MAX_ITE, sizeof(int));
    int *tb_blk_err_iter = (int *)calloc(N_MAX_ITE, sizeof(int));
    bool *tb_success_iter = (bool *)calloc(N_MAX_ITE, sizeof(bool));

    for (long n_simu = 1; n_simu <= N_MAX_SIMU; n_simu++)
    {
        // --- 4a. 數據生成與分割 ---
        for (int i = 0; i < K_INFO; ++i) {
            random_info_bits[i] = (uniform_rand() < 0.5) ? 0 : 1;
        }

        // 複製數據 (無 CRC 附加)
        memcpy(info_bits_to_seg, random_info_bits, (size_t)K_INFO * sizeof(int));

        size_t bits_from_tb_processed = 0;
        size_t original_info_bits_processed = 0;
        for (int i = 0; i < C; ++i) {
            // 簡單分割邏輯：平均分配或最後一個補齊，這裡使用固定長度 K_prime_per_cb
            size_t segment_len = K_prime_per_cb; 
            // 注意：實際應用中最後一個塊可能較短，但這裡為了對齊 alist 參數，通常做填充
            // 這裡假設 B_prime 已經填充到 C 的倍數
            
            code_blocks[i].data = (int *)calloc(K_prime_per_cb, sizeof(int));
            // 從 info_bits_to_seg 複製數據，如果 B < B_prime，超出部分為 0 (填充)
            size_t copy_len = (bits_from_tb_processed + segment_len <= B) ? segment_len : (B - bits_from_tb_processed);
            if (copy_len > 0) memcpy(code_blocks[i].data, info_bits_to_seg + bits_from_tb_processed, copy_len * sizeof(int));
            code_blocks[i].len = segment_len;
            bits_from_tb_processed += copy_len;

            // 計算原始資訊長度 (用於 BER)
            size_t original_len_in_cb = copy_len; // 無 CRC 下，複製的長度即為原始資訊長度
            code_blocks[i].original_info_len = original_len_in_cb;
            code_blocks[i].original_info_bits = (int *)malloc(original_len_in_cb * sizeof(int));
            memcpy(code_blocks[i].original_info_bits, random_info_bits + original_info_bits_processed, original_len_in_cb * sizeof(int));
            original_info_bits_processed += original_len_in_cb;
        }

        // --- 4b. SNR 遍歷 ---
        bool all_snr_done = true;
        for (int snr_idx = 0; snr_idx < NUM_SNR_POINTS; snr_idx++)
        {
            // 停止條件：檢查最大迭代次數 (N_MAX_ITE-1) 的錯誤塊數
            if (total_blk_err_cnt[snr_idx][N_MAX_ITE-1] < MIN_ERR_BLOCKS) {
                all_snr_done = false;
                total_simu_cnt[snr_idx]++;

                double **combined_llr_cbs = (double **)calloc(C, sizeof(double *));
                for (int i = 0; i < C; ++i)
                    combined_llr_cbs[i] = (double *)calloc(alist_array[i].n, sizeof(double));

                // 初始化迭代統計暫存
                for(int k=0; k<N_MAX_ITE; ++k) {
                    tb_bit_err_iter[k] = K_INFO; // 預設全錯
                    tb_blk_err_iter[k] = 1;      // 預設失敗
                    tb_success_iter[k] = false;
                }

                // --- 4c. HARQ 重傳 ---
                for (int harq_tx = 0; harq_tx < N_MAX_HARQ_TX; ++harq_tx)
                {
                    const int rv_id = rv_sequence_full[harq_tx];
                    int num_tx_symbols = E_TOTAL_TRANS / MOD_ORDER;
                    Complex *tx_symbols = (Complex *)calloc(num_tx_symbols, sizeof(Complex));
                    Complex *rx_symbols = (Complex *)calloc(num_tx_symbols, sizeof(Complex));

                    run_transmitter_chain(alist_array, code_blocks, C, rv_id, (double)B_prime, E_TOTAL_TRANS, MOD_ORDER, tx_symbols, N_ref_per_cb);

                    double x_val_linear = pow(10.0, x_axis_values_dB_array[snr_idx] / 10.0);
                    double snr_symbol = (NOISE_MEASUREMENT_MODE == MODE_EBN0) ? x_val_linear * code_rate_tb * MOD_ORDER : x_val_linear;
                    double sigma_squared = 1.0 / (2.0 * snr_symbol);

                    for (int i = 0; i < num_tx_symbols; ++i) {
                        Complex noise = {gaussian() * sqrt(sigma_squared), gaussian() * sqrt(sigma_squared)};
                        rx_symbols[i].i = tx_symbols[i].i + noise.i;
                        rx_symbols[i].q = tx_symbols[i].q + noise.q;
                    }

                    // [修改] 接收端返回所有迭代的統計
                    run_receiver_chain_single_tx(alist_array, code_blocks, C, rx_symbols, sigma_squared,
                                                 (double)B_prime, E_TOTAL_TRANS, MOD_ORDER,
                                                 rv_id, combined_llr_cbs, DECODER_TO_USE, K_INFO, N_ref_per_cb,
                                                 tb_bit_err_iter, tb_blk_err_iter, tb_success_iter);

                    free(tx_symbols); free(rx_symbols);
                    
                    // 如果在最大迭代次數下成功，則跳出 HARQ 迴圈
                    if (tb_success_iter[N_MAX_ITE-1]) break;
                }

                // --- 4d. 累加統計結果 ---
                for(int iter=0; iter<N_MAX_ITE; ++iter) {
                    total_bit_err_cnt[snr_idx][iter] += tb_bit_err_iter[iter];
                    total_blk_err_cnt[snr_idx][iter] += tb_blk_err_iter[iter];
                }

                for (int i = 0; i < C; ++i) free(combined_llr_cbs[i]);
                free(combined_llr_cbs);
            }
        }

        for (int i = 0; i < C; ++i) {
            free(code_blocks[i].data);
            free(code_blocks[i].original_info_bits);
        }

        if (n_simu % 100 == 0 || n_simu == 1 || n_simu == N_MAX_SIMU || all_snr_done) {
            printf("\n--- Progress: Frame %ld / %ld ---\n", n_simu, (long)N_MAX_SIMU);
            // 僅顯示最大迭代次數的結果，避免洗版
            printf(" %-10s | %-12s | %-13s | %-13s | %-13s | %-13s |\n", (NOISE_MEASUREMENT_MODE == MODE_EBN0) ? "Eb/N0(dB)" : "SNR(dB)", "Frames", "BER(MaxIter)", "BLER(MaxIter)", "BlkErr", "Total");
            printf("------------------------------------------------------------------------------------------------\n");
            for (int i = 0; i < NUM_SNR_POINTS; i++) {
                if (total_simu_cnt[i] > 0) {
                    int last_iter = N_MAX_ITE - 1;
                    double ber = (total_simu_cnt[i] * K_INFO > 0) ? (double)total_bit_err_cnt[i][last_iter] / ((double)total_simu_cnt[i] * K_INFO) : 0.0;
                    double bler = (double)total_blk_err_cnt[i][last_iter] / (double)total_simu_cnt[i];
                    printf(" %-10.2f | %-12ld | %-13.2e | %-13.2e | %-13ld | %-13ld |\n", x_axis_values_dB_array[i], total_simu_cnt[i], ber, bler, total_blk_err_cnt[i][last_iter], total_simu_cnt[i]);
                }
            }
            printf("\nTime elapsed: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
        }

        if (all_snr_done) break;
    }

    // =====================================================================================
    // --- 5. 結果輸出與記憶體釋放 ---
    // =====================================================================================
    char sim_name_with_params[FILENAME_BUFFER_SIZE];
    snprintf(sim_name_with_params, sizeof(sim_name_with_params), "%s_BG%d_K%d_E%d_Mod%d_%s_Tx%d_%s%s_NoCRC",
             decoder_name, bg_choice, K_INFO, E_TOTAL_TRANS, MOD_ORDER,
             harq_mode_name, N_MAX_HARQ_TX, (NOISE_MEASUREMENT_MODE == MODE_EBN0) ? "EbN0" : "SNR",
             I_LBRM ? "_LBRM" : "");

    // 準備二維結果陣列供輸出
    double **ber_final = (double **)calloc(N_MAX_ITE, sizeof(double *));
    double **bler_final = (double **)calloc(N_MAX_ITE, sizeof(double *));
    for(int iter=0; iter<N_MAX_ITE; ++iter) {
        ber_final[iter] = (double *)calloc(NUM_SNR_POINTS, sizeof(double));
        bler_final[iter] = (double *)calloc(NUM_SNR_POINTS, sizeof(double));
        for(int i=0; i<NUM_SNR_POINTS; ++i) {
            ber_final[iter][i] = (total_simu_cnt[i] > 0 && K_INFO > 0) ? (double)total_bit_err_cnt[i][iter] / ((double)total_simu_cnt[i] * K_INFO) : 0.0;
            bler_final[iter][i] = (total_simu_cnt[i] > 0) ? (double)total_blk_err_cnt[i][iter] / (double)total_simu_cnt[i] : 0.0;
        }
    }

    save_BER(sim_name_with_params, x_axis_values_dB_array, (const double **)ber_final, NOISE_MEASUREMENT_MODE, N_MAX_ITE);
    save_BLER(sim_name_with_params, x_axis_values_dB_array, (const double **)bler_final, NOISE_MEASUREMENT_MODE, N_MAX_ITE);
    plot_BER(sim_name_with_params, NOISE_MEASUREMENT_MODE, N_MAX_ITE);
    plot_BLER(sim_name_with_params, NOISE_MEASUREMENT_MODE, N_MAX_ITE);

    // 釋放記憶體
    for(int i=0; i<NUM_SNR_POINTS; ++i) {
        free(total_bit_err_cnt[i]);
        free(total_blk_err_cnt[i]);
    }
    free(total_bit_err_cnt);
    free(total_blk_err_cnt);
    free(total_simu_cnt);
    
    for(int iter=0; iter<N_MAX_ITE; ++iter) {
        free(ber_final[iter]);
        free(bler_final[iter]);
    }
    free(ber_final);
    free(bler_final);

    free(x_axis_values_dB_array);
    free(code_blocks);
    free(random_info_bits);
    free(info_bits_to_seg);
    free(tb_bit_err_iter);
    free(tb_blk_err_iter);
    free(tb_success_iter);

    if (alist_array) {
        for (int i = 0; i < C; i++) free_alist_memory(&alist_array[i]);
        free(alist_array);
    }

    printf("\nSimulation finished.\n");
    return 0;
}