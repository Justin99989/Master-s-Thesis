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

    const int K_INFO = 872;           // 傳輸塊(TB)的原始資訊位元長度 A。
    const int E_TOTAL_TRANS = 2400;   // 每次 HARQ 傳輸要發送的總位元數 E。
    const int BG_CHOICE_OVERRIDE = 0; // 強制選擇 Base Graph (1 或 2)。設為0則自動根據標準選擇。

    const ModulationOrder MOD_ORDER = BPSK;          // 調變階數 (Qm)
    const DecoderType DECODER_TO_USE = DECODER_LMSA; // 解碼器類型
    const HARQMode HARQ_MODE_TO_USE = HARQ_MODE_IR;  // HARQ 模式選擇 (HARQ_MODE_IR 或 HARQ_MODE_CC)

    // 根據枚舉獲取字串名稱，用於日誌和檔名
    char decoder_name[20];
    switch (DECODER_TO_USE)
    {
    case DECODER_SPA:
        strcpy(decoder_name, "SPA");
        break;
    case DECODER_LSPA:
        strcpy(decoder_name, "LSPA");
        break;
    case DECODER_MSA:
        strcpy(decoder_name, "MSA");
        break;
    case DECODER_LMSA:
        strcpy(decoder_name, "LMSA");
        break;
    default:
        strcpy(decoder_name, "Unknown");
        break;
    }
    const char *harq_mode_name = (HARQ_MODE_TO_USE == HARQ_MODE_IR) ? "IR-HARQ" : "CC-HARQ";

    // =====================================================================================
    // --- 1. 初始化 ---
    // =====================================================================================

    // 設定SNR軸的範圍和步長
    double *x_axis_values_dB_array = (double *)calloc(NUM_SNR_POINTS, sizeof(double));
    if (!x_axis_values_dB_array)
    {
        fprintf(stderr, "[ERROR] Memory allocation failed for SNR array.\n");
        return 1;
    }
    for (int i = 0; i < NUM_SNR_POINTS; i++)
        x_axis_values_dB_array[i] = 0.4 + i * 0.2; 

    clock_t start_time = clock();
    rand_init("main.c");      // 初始化高品質隨機數產生器
    init_crc_lookup_tables(); // 初始化 CRC24B 的查找表
    initialize_qam_maps();    // 初始化 QAM 星座圖

    printf("--- 5G NR LDPC Link Level Simulation ---\n");
    printf("[CONFIG] Decoder:                 %s\n", decoder_name);
    printf("[CONFIG] HARQ Mode:                 %s\n", harq_mode_name);
    printf("[CONFIG] Info Length (A):           %d bits\n", K_INFO);
    printf("[CONFIG] Transmitted Bits (E):    %d bits\n", E_TOTAL_TRANS);
    printf("[CONFIG] Modulation (Qm):           %d\n", MOD_ORDER);
    printf("[CONFIG] Max Decoder Iterations:  %d\n", N_MAX_ITE);
    printf("[CONFIG] Max HARQ Transmissions:  %d\n", N_MAX_HARQ_TX);
    printf("[CONFIG] LBRM Enabled:              %s\n", I_LBRM ? "Yes" : "No");
    printf("[CONFIG] X-Axis Mode:               %s\n", (NOISE_MEASUREMENT_MODE == MODE_EBN0) ? "Eb/N0 (dB)" : "SNR (dB)");
    printf("[CONFIG] Stop Condition:          %ld total frames OR %d block errors per point\n", (long)N_MAX_SIMU, MIN_ERR_BLOCKS);
    printf("\n");

    // =====================================================================================
    // --- 2. [預處理] 碼塊分割參數計算 (TS 38.212 Section 5.2.2 & 6.2.2) ---
    // 這些參數在整個模擬過程中是固定的，因此只需計算一次。
    // =====================================================================================
    printf("[PRE-PROCESSING] Calculating simulation-wide parameters...\n");

    // 步驟 2a: 計算 TB CRC 長度並得到 B (加擾前的總位元數)
    const int tb_crc_len = (K_INFO > 3824) ? 24 : 16;
    const size_t B = K_INFO + tb_crc_len;

    // 步驟 2b: 計算碼率並選擇基圖
    const double code_rate_tb = (double)K_INFO / E_TOTAL_TRANS;
    int bg_choice;
    if (BG_CHOICE_OVERRIDE == 1 || BG_CHOICE_OVERRIDE == 2)
    {
        bg_choice = BG_CHOICE_OVERRIDE;
        printf("[PRE-PROCESSING]   Base Graph selection is manually overridden to BG%d.\n", bg_choice);
    }
    else
    {
        // 嚴格遵循 TS 38.212, Sec 6.2.2/7.2.2 的基圖選擇規則
        bg_choice = (K_INFO <= 292 || (K_INFO <= 3824 && code_rate_tb <= 0.67) || code_rate_tb <= 0.25) ? 2 : 1;
    }
    printf("[PRE-PROCESSING]   TB CRC length: %d, B (TB size + CRC) = %zu\n", tb_crc_len, B);
    printf("[PRE-PROCESSING]   Effective Code Rate: %.4f -> Selected BG%d\n", code_rate_tb, bg_choice);

    // 步驟 2c: 執行碼塊分割計算
    const int K_max_cb = (bg_choice == 1) ? 8448 : 3840;
    const int L_cb_crc = 24; // 分割後的碼塊固定使用 24-bit CRC
    int C;                   // 碼塊數量
    size_t B_prime;          // 分割後所有碼塊的總位元數 (包含所有 CB-CRC)
    size_t K_prime_per_cb;   // 每個碼塊的長度 (包含 CB-CRC)

    if (B <= K_max_cb)
    {
        C = 1;
        B_prime = B;
    }
    else
    {
        // 使用 ceil 確保 C 的計算符合標準向上取整的要求 (TS 38.212, Sec 5.2.2)
        C = (int)ceil((double)B / (double)(K_max_cb - L_cb_crc));
        B_prime = B + (size_t)C * L_cb_crc;
    }

    // 根據標準，B' 必須是 C 的整數倍，此處的計算方式自然滿足此條件。
    K_prime_per_cb = B_prime / C;

    printf("[PRE-PROCESSING]   Code Block Segmentation Results (TS 38.212, Sec 5.2.2):\n");
    printf("[PRE-PROCESSING]     > Num Code Blocks (C) = %d\n", C);
    printf("[PRE-PROCESSING]     > B' (Total bits after potential CB-CRC attachment) = %zu\n", B_prime);
    printf("[PRE-PROCESSING]     > K' (Bits per Code Block, to encoder) = %zu\n", K_prime_per_cb);

    // 步驟 2d: LBRM 參數計算 (TS 38.212, Sec 5.4.2.1)
    size_t N_ref_per_cb = 0; // 如果LBRM禁用, 此值為0, 傳遞給函數也無影響
#if I_LBRM
    printf("[PRE-PROCESSING]   LBRM is enabled. Calculating reference buffer size (N_ref)...\n");
    const double R_LBRM = 2.0 / 3.0;
    const int tbs_lbrm_crc_len = (K_INFO > 3824) ? 24 : 16;
    const size_t TBS_LBRM_with_crc = K_INFO + tbs_lbrm_crc_len;
    const size_t N_ref_total = (size_t)floor((double)TBS_LBRM_with_crc / R_LBRM);
    N_ref_per_cb = N_ref_total / C;

    printf("[PRE-PROCESSING]     > R_LBRM = %.3f, TBS_LBRM(with CRC) = %zu, N_ref_total = %zu, N_ref_per_CB = %zu\n", R_LBRM, TBS_LBRM_with_crc, N_ref_total, N_ref_per_cb);
#endif

    // =====================================================================================
    // --- 3. [預計算] Alist 結構體初始化 ---
    // =====================================================================================
    printf("[PRE-PROCESSING] Initializing Alist structures for %d code block(s)...\n", C);
    alist *alist_array = (alist *)calloc(C, sizeof(alist));
    if (!alist_array)
        return 1;

    for (int cb_idx = 0; cb_idx < C; ++cb_idx)
    {
        int Zc, iLS, k_b;
        select_ldpc_parameters((int)K_prime_per_cb, K_INFO, bg_choice, &Zc, &iLS, &k_b);
        init_alist_from_basegraph(&alist_array[cb_idx], bg_choice, Zc, iLS, k_b);
    }
    printf("--- Pre-calculation finished. Starting main simulation loop... ---\n\n");

    // =====================================================================================
    // --- 4. 模擬主迴圈 ---
    // =====================================================================================
    long *total_bit_err_cnt = (long *)calloc(NUM_SNR_POINTS, sizeof(long));
    long *total_blk_err_cnt = (long *)calloc(NUM_SNR_POINTS, sizeof(long));
    long *total_simu_cnt = (long *)calloc(NUM_SNR_POINTS, sizeof(long));
    if (!total_bit_err_cnt || !total_blk_err_cnt || !total_simu_cnt)
        return 1;

    int rv_sequence_full[N_MAX_HARQ_TX];
    if (HARQ_MODE_TO_USE == HARQ_MODE_IR)
    {
        const int ir_sequence[] = {0, 2, 3, 1}; // 3GPP 常用 RV 序列
        for (int i = 0; i < N_MAX_HARQ_TX; ++i)
            rv_sequence_full[i] = ir_sequence[i % 4];
    }
    else
    { // CC-HARQ
        for (int i = 0; i < N_MAX_HARQ_TX; ++i)
            rv_sequence_full[i] = 0;
    }

    // --- 為每幀模擬循環使用的緩衝區 ---
    int *random_info_bits = (int *)malloc((size_t)K_INFO * sizeof(int));
    int *info_with_tb_crc = (int *)malloc(B * sizeof(int));
    CodeBlock *code_blocks = (CodeBlock *)calloc(C, sizeof(CodeBlock));
    if (!random_info_bits || !info_with_tb_crc || !code_blocks)
        return 1;

    for (long n_simu = 1; n_simu <= N_MAX_SIMU; n_simu++)
    {
        // --- 4a. 為當前幀生成隨機數據並進行預處理 (碼塊分割) ---
        for (int i = 0; i < K_INFO; ++i)
        {
            random_info_bits[i] = (uniform_rand() < 0.5) ? 0 : 1;
        }

        // 附加 TB CRC
        memcpy(info_with_tb_crc, random_info_bits, (size_t)K_INFO * sizeof(int));
        uint32_t tb_crc_val = (tb_crc_len == 24) ? calculate_crc24a(info_with_tb_crc, K_INFO) : calculate_crc16(info_with_tb_crc, K_INFO);
        for (int i = 0; i < tb_crc_len; ++i)
        {
            info_with_tb_crc[K_INFO + i] = (tb_crc_val >> (tb_crc_len - 1 - i)) & 1;
        }

        // 執行碼塊分割並填充 CodeBlock 結構
        size_t bits_from_tb_processed = 0;
        size_t original_info_bits_processed = 0;
        for (int i = 0; i < C; ++i)
        {
            size_t segment_len = (C > 1) ? (K_max_cb - L_cb_crc) : B;
            if (B - bits_from_tb_processed < segment_len)
            {
                segment_len = B - bits_from_tb_processed;
            }

            code_blocks[i].data = (int *)calloc(K_prime_per_cb, sizeof(int));
            memcpy(code_blocks[i].data, info_with_tb_crc + bits_from_tb_processed, segment_len * sizeof(int));
            code_blocks[i].len = segment_len;
            bits_from_tb_processed += segment_len;

            // 準確計算每個碼塊包含的原始資訊位元長度，用於 BER 統計
            size_t original_len_in_cb = 0;
            if (original_info_bits_processed < (size_t)K_INFO)
            {
                original_len_in_cb = ((size_t)K_INFO - original_info_bits_processed > segment_len) ? segment_len : ((size_t)K_INFO - original_info_bits_processed);
            }
            code_blocks[i].original_info_len = original_len_in_cb;
            code_blocks[i].original_info_bits = (int *)malloc(original_len_in_cb * sizeof(int));
            memcpy(code_blocks[i].original_info_bits, random_info_bits + original_info_bits_processed, original_len_in_cb * sizeof(int));
            original_info_bits_processed += original_len_in_cb;

            // 如果進行了分割，則為每個碼塊附加 CB CRC
            if (C > 1)
            {
                code_blocks[i].crc = calculate_crc24b(code_blocks[i].data, code_blocks[i].len);
                for (int j = 0; j < L_cb_crc; ++j)
                {
                    code_blocks[i].data[code_blocks[i].len + j] = (code_blocks[i].crc >> (L_cb_crc - 1 - j)) & 1;
                }
                code_blocks[i].len += L_cb_crc;
            }
            else
            {
                code_blocks[i].crc = tb_crc_val;
            }
        }

        // --- 4b. 遍歷所有SNR點進行模擬 ---
        bool all_snr_done = true;
        for (int snr_idx = 0; snr_idx < NUM_SNR_POINTS; snr_idx++)
        {
            if (total_blk_err_cnt[snr_idx] < MIN_ERR_BLOCKS)
            {
                all_snr_done = false;
                total_simu_cnt[snr_idx]++;

                bool tb_success_in_harq = false;
                long last_bit_error_count = K_INFO; // 預設為全部錯誤

                // HARQ LLR 軟合併緩衝區
                double **combined_llr_cbs = (double **)calloc(C, sizeof(double *));
                for (int i = 0; i < C; ++i)
                    combined_llr_cbs[i] = (double *)calloc(alist_array[i].n, sizeof(double));

                // --- 4c. HARQ 重傳迴圈 ---
                for (int harq_tx = 0; harq_tx < N_MAX_HARQ_TX; ++harq_tx)
                {
                    const int rv_id = rv_sequence_full[harq_tx];
                    int num_tx_symbols = E_TOTAL_TRANS / MOD_ORDER;
                    Complex *tx_symbols = (Complex *)calloc(num_tx_symbols, sizeof(Complex));
                    Complex *rx_symbols = (Complex *)calloc(num_tx_symbols, sizeof(Complex));

                    // 發送端鏈路
                    run_transmitter_chain(alist_array, code_blocks, C, rv_id, (double)B_prime, E_TOTAL_TRANS, MOD_ORDER, tx_symbols, N_ref_per_cb);

                    // AWGN 通道模擬
                    double x_val_linear = pow(10.0, x_axis_values_dB_array[snr_idx] / 10.0);
                    // 根據模式，將 dB 值轉換為每符號 SNR (Es/N0)
                    double snr_symbol = (NOISE_MEASUREMENT_MODE == MODE_EBN0) ? x_val_linear * code_rate_tb * MOD_ORDER : x_val_linear;
                    // 計算單維度噪聲方差 (σ^2)，因為 Es/N0 = 1/(2σ^2)
                    double sigma_squared = 1.0 / (2.0 * snr_symbol);

                    for (int i = 0; i < num_tx_symbols; ++i)
                    {
                        Complex noise = {gaussian() * sqrt(sigma_squared), gaussian() * sqrt(sigma_squared)};
                        rx_symbols[i].i = tx_symbols[i].i + noise.i;
                        rx_symbols[i].q = tx_symbols[i].q + noise.q;
                    }

                    // 接收端鏈路 (包含解調、解匹配、合併、解碼)
                    tb_success_in_harq = run_receiver_chain_single_tx(alist_array, code_blocks, C, rx_symbols, sigma_squared,
                                                                      (double)B_prime, E_TOTAL_TRANS, MOD_ORDER,
                                                                      rv_id, combined_llr_cbs,
                                                                      &last_bit_error_count, DECODER_TO_USE, K_INFO, N_ref_per_cb);
                    free(tx_symbols);
                    free(rx_symbols);
                    if (tb_success_in_harq)
                        break; // 若解碼成功，則提前跳出HARQ迴圈
                }

                // --- 4d. 統計錯誤 ---
                // 只有當所有HARQ嘗試都失敗後，才記錄塊錯誤和位元錯誤
                if (!tb_success_in_harq)
                {
                    total_blk_err_cnt[snr_idx]++;
                    total_bit_err_cnt[snr_idx] += last_bit_error_count;
                }

                for (int i = 0; i < C; ++i)
                    free(combined_llr_cbs[i]);
                free(combined_llr_cbs);
            }
        }

        // 釋放當前幀為 CodeBlock 分配的內部記憶體
        for (int i = 0; i < C; ++i)
        {
            free(code_blocks[i].data);
            free(code_blocks[i].original_info_bits);
        }

        // --- 4e. 定期打印進度 ---
        if (n_simu % 100 == 0 || n_simu == 1 || n_simu == N_MAX_SIMU || all_snr_done)
        {
            printf("\n--- Progress: Frame %ld / %ld ---\n", n_simu, (long)N_MAX_SIMU);
            printf(" %-10s | %-12s | %-13s | %-13s | %-13s | %-13s |\n", (NOISE_MEASUREMENT_MODE == MODE_EBN0) ? "Eb/N0(dB)" : "SNR(dB)", "Frames", "BER", "BLER", "Block Errors", "Total Blocks");
            printf("------------------------------------------------------------------------------------------------\n");
            for (int i = 0; i < NUM_SNR_POINTS; i++)
            {
                if (total_simu_cnt[i] > 0)
                {
                    double ber = (total_simu_cnt[i] * K_INFO > 0) ? (double)total_bit_err_cnt[i] / ((double)total_simu_cnt[i] * K_INFO) : 0.0;
                    double bler = (double)total_blk_err_cnt[i] / (double)total_simu_cnt[i];
                    printf(" %-10.2f | %-12ld | %-13.2e | %-13.2e | %-13ld | %-13ld |\n", x_axis_values_dB_array[i], total_simu_cnt[i], ber, bler, total_blk_err_cnt[i], total_simu_cnt[i]);
                }
            }
            printf("\nTime elapsed: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
        }

        if (all_snr_done)
            break; // 若所有SNR點都已達到錯誤塊數要求，提前結束模擬
    }

    // =====================================================================================
    // --- 5. 結果輸出與記憶體釋放 ---
    // =====================================================================================
    char sim_name_with_params[FILENAME_BUFFER_SIZE];
    snprintf(sim_name_with_params, sizeof(sim_name_with_params), "%s BG%d K%d E%d Mod%d %s Tx%d %s %s",
             decoder_name, bg_choice, K_INFO, E_TOTAL_TRANS, MOD_ORDER,
             harq_mode_name, N_MAX_HARQ_TX, (NOISE_MEASUREMENT_MODE == MODE_EBN0) ? "EbN0" : "SNR",
             I_LBRM ? "_LBRM" : "");

    double ber_final[NUM_SNR_POINTS], bler_final[NUM_SNR_POINTS];
    for (int i = 0; i < NUM_SNR_POINTS; ++i)
    {
        ber_final[i] = (total_simu_cnt[i] > 0 && K_INFO > 0) ? (double)total_bit_err_cnt[i] / ((double)total_simu_cnt[i] * K_INFO) : 0.0;
        bler_final[i] = (total_simu_cnt[i] > 0) ? (double)total_blk_err_cnt[i] / (double)total_simu_cnt[i] : 0.0;
    }
    save_BER(sim_name_with_params, x_axis_values_dB_array, ber_final, NOISE_MEASUREMENT_MODE);
    save_BLER(sim_name_with_params, x_axis_values_dB_array, bler_final, NOISE_MEASUREMENT_MODE);
    plot_BER(sim_name_with_params, NOISE_MEASUREMENT_MODE);
    plot_BLER(sim_name_with_params, NOISE_MEASUREMENT_MODE);

    // --- 釋放所有動態分配的記憶體 ---
    free(total_bit_err_cnt);
    free(total_blk_err_cnt);
    free(total_simu_cnt);
    free(x_axis_values_dB_array);
    free(code_blocks);

    if (alist_array)
    {
        for (int i = 0; i < C; i++)
            free_alist_memory(&alist_array[i]);
        free(alist_array);
    }
    free(random_info_bits);
    free(info_with_tb_crc);

    printf("\nSimulation finished.\n");
    return 0;
}