#ifndef CRC_H
#define CRC_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <stdio.h>

// =====================================================================================
// --- 3GPP TS 38.212 Section 5.1 中定義的 CRC 生成多項式 ---
// CRC (Cyclic Redundancy Check) 是一種基於多項式模2除法的錯誤檢測碼。
// 注意: 多項式的十六進制表示法省略了最高位的 D^N 項 (例如 D^24)，這是CRC實現中的標準做法。
// 比特順序: 所有計算採用 MSB-first (大端優先)，即最高有效位先輸入，這符合 3GPP NR 標準。
// =====================================================================================

// g_CRC24A(D) = D^24 + D^23 + D^18 + D^17 + D^14 + D^11 + D^10 + D^7 + D^6 + D^5 + D^4 + D^3 + D + 1
#define CRC24A_POLY 0x864CFB // 用於 Transport Block (TB) 大小 > 3824 bits 的情況。

// g_CRC24B(D) = D^24 + D^23 + D^6 + D^5 + D + 1
#define CRC24B_POLY 0x800063 // 專用於碼塊分割 (Code Block Segmentation, 當 C > 1) 後的每個碼塊 (Code Block)。

// g_CRC16(D) = D^16 + D^12 + D^5 + 1
#define CRC16_POLY 0x1021 // 用於 Transport Block (TB) 大小 <= 3824 bits 的情況。

// --- 內部狀態與查找表 ---
// 查找表 (Lookup Table) 是一種空間換取時間的優化策略，用於加速CRC計算。
static uint32_t crc24a_lookup_table[256];     // 預計算 CRC24A 對於所有 256 種可能位元組的餘數。
static uint32_t crc24b_lookup_table[256];     // 預計算 CRC24B 對於所有 256 種可能位元組的餘數。
static uint16_t crc16_lookup_table[256];      // 預計算 CRC16 對於所有 256 種可能位元組的餘數。
static bool is_crc_table_initialized = false; // 全域初始化標誌，確保查找表只生成一次，避免重複工作。

// =====================================================================================
// --- 函式宣告 (Function Declarations) ---
// =====================================================================================

void init_crc_lookup_tables(void);
uint32_t calculate_crc24a(const int *data, size_t num_bits);
uint32_t calculate_crc24b(const int *data, size_t num_bits);
uint16_t calculate_crc16(const int *data, size_t num_bits);
void append_crc_to_data(const int *data, size_t num_bits, int *output, uint32_t crc_value, size_t crc_length);

// =====================================================================================
// --- 內部輔助函式實現 (Internal Helper Function Implementations) ---
// =====================================================================================

/**
 * @brief (內部函式) 生成用於 CRC-24A 高效計算的查找表。
 */
static inline void generate_crc24a_table(void)
{
    const uint32_t poly = CRC24A_POLY;
    for (int i = 0; i < 256; ++i)
    {
        uint32_t crc = (uint32_t)i << 16;
        for (int j = 0; j < 8; ++j)
        {
            if (crc & 0x800000)
            {
                crc = ((crc << 1) & 0xFFFFFF) ^ poly;
            }
            else
            {
                crc = (crc << 1) & 0xFFFFFF;
            }
        }
        crc24a_lookup_table[i] = crc;
    }
}

/**
 * @brief (內部函式) 生成用於 CRC-24B 高效計算的查找表。
 * @details 這個函數根據 CRC24B_POLY 多項式，為 0 到 255 的所有可能位元組值預計算出餘數。
 *          採用 MSB-first (大端優先) 模型，此為通訊領域的標準實作。
 *          此函數被設計為內部使用，由 init_crc_lookup_tables() 呼叫。
 */
static inline void generate_crc24b_table(void)
{
    const uint32_t poly = CRC24B_POLY;
    // 遍歷所有可能的8位元值 (0x00 到 0xFF)
    for (int i = 0; i < 256; ++i)
    {
        // 將 8 位元的數據對齊到 24 位元 CRC 暫存器的最高有效位 (MSB)。
        uint32_t crc = (uint32_t)i << 16;
        // 對這個 8 位元的數據進行 8 次模2除法運算。
        for (int j = 0; j < 8; ++j)
        {
            // 檢查 CRC 暫存器的最高位 (MSB of the 24-bit part) 是否為 1。
            if (crc & 0x800000)
            {
                // 如果是，暫存器左移一位並與多項式進行異或 (XOR)，模擬模2除法中的減法操作。
                crc = ((crc << 1) & 0xFFFFFF) ^ poly;
            }
            else
            {
                // 如果否，僅將暫存器左移一位。
                crc = (crc << 1) & 0xFFFFFF;
            }
        }
        // 將計算出的 24 位元餘數存入查找表。
        crc24b_lookup_table[i] = crc;
    }
}

/**
 * @brief (內部函式) 生成用於 CRC-16 高效計算的查找表。
 */
static inline void generate_crc16_table(void)
{
    const uint16_t poly = CRC16_POLY;
    for (int i = 0; i < 256; ++i)
    {
        uint16_t crc = (uint16_t)i << 8;
        for (int j = 0; j < 8; ++j)
        {
            if (crc & 0x8000)
            {
                crc = (crc << 1) ^ poly;
            }
            else
            {
                crc <<= 1;
            }
        }
        crc16_lookup_table[i] = crc;
    }
}

// =====================================================================================
// --- 公共函式實現 (Public Function Implementations) ---
// =====================================================================================

/**
 * @brief 初始化本模組中所有需要的 CRC 查找表。
 * @details 程式應在開始任何 CRC 計算前呼叫此函式一次。
 *          內部使用標誌位防止重複執行，因此多次呼叫是安全的 (idempotent)。
 */
void init_crc_lookup_tables(void)
{
    // 檢查全域標誌，確保查找表的生成只執行一次，實現單例模式。
    if (!is_crc_table_initialized)
    {
        generate_crc24a_table();
        generate_crc24b_table();
        generate_crc16_table();
        is_crc_table_initialized = true;
    }
}

/**
 * @brief 使用查找表高效計算 3GPP NR 標準的 CRC-24A。
 * @details 此函式首先使用查找表按位元組(byte-wise)處理數據，
 *          然後對剩餘不足一個位元組的位元(bits)進行逐位元處理。
 *          比特順序: MSB-first。
 *
 * @param data      [輸入] 指向數據緩衝區的指標 (一個由 0 和 1 組成的 int 陣列)。
 * @param num_bits  [輸入] 要進行 CRC 計算的數據位元數量。
 * @return          計算出的 24 位元 CRC 校驗和。
 */
uint32_t calculate_crc24a(const int *data, size_t num_bits)
{
    if (data == NULL || num_bits == 0)
        return 0;

    uint32_t crc = 0x000000;           // 根據 3GPP 標準，初始值為 0。
    const uint32_t poly = CRC24A_POLY; // 使用 CRC-24A 的多項式

    // 確保表已初始化
    if (!is_crc_table_initialized)
    {
        init_crc_lookup_tables();
    }

    size_t i = 0;
    // Byte-wise 處理：每 8 bits 打包成一個 byte，並用查找表更新
    for (; i + 8 <= num_bits; i += 8)
    {
        uint8_t byte = 0;
        // 從 data 打包 8 bits 成 byte (MSB-first)
        for (size_t j = 0; j < 8; ++j)
        {
            byte = (byte << 1) | (data[i + j] & 1);
        }
        // 更新 CRC：取出 crc 的高 8 bits XOR byte，然後查表並移位
        uint8_t index = (crc >> 16) ^ byte;
        crc = ((crc << 8) & 0xFFFFFF) ^ crc24a_lookup_table[index];
    }

    // 剩餘 bits 的 bit-wise 處理
    for (; i < num_bits; ++i)
    {
        uint8_t feedback_bit = ((crc >> 23) & 1) ^ (data[i] & 1);
        crc <<= 1;
        if (feedback_bit)
        {
            crc ^= poly;
        }
        crc &= 0xFFFFFF;
    }

    return crc & 0xFFFFFF;
}

/**
 * @brief 使用查找表高效計算 3GPP NR 標準的 CRC-24B。
 * @details 此函式專為碼塊 (Code Block) 設計。它首先使用查找表按位元組(byte-wise)處理數據，
 *          然後對剩餘不足一個位元組的位元(bits)進行逐位元處理，以兼顧效率和通用性。
 *          比特順序: MSB-first。
 *
 * @param data      [輸入] 指向數據緩衝區的指標 (一個由 0 和 1 組成的 int 陣列)。
 * @param num_bits  [輸入] 要進行 CRC 計算的數據位元數量。
 * @return          計算出的 24 位元 CRC 校驗和。
 */
uint32_t calculate_crc24b(const int *data, size_t num_bits)
{
    if (data == NULL || num_bits == 0)
        return 0;

    uint32_t crc = 0x000000;           // 根據 3GPP 標準，初始值為 0。
    const uint32_t poly = CRC24B_POLY; // 使用 CRC-24B 的多項式

    // 確保表已初始化
    if (!is_crc_table_initialized)
    {
        init_crc_lookup_tables();
    }

    size_t i = 0;
    // Byte-wise 處理：每 8 bits 打包成一個 byte，並用查找表更新
    for (; i + 8 <= num_bits; i += 8)
    {
        uint8_t byte = 0;
        // 從 data 打包 8 bits 成 byte (MSB-first)
        for (size_t j = 0; j < 8; ++j)
        {
            byte = (byte << 1) | (data[i + j] & 1);
        }
        // 更新 CRC：取出 crc 的高 8 bits XOR byte，然後查表並移位
        uint8_t index = (crc >> 16) ^ byte;
        crc = ((crc << 8) & 0xFFFFFF) ^ crc24b_lookup_table[index];
    }

    // 剩餘 bits 的 bit-wise 處理
    for (; i < num_bits; ++i)
    {
        uint8_t feedback_bit = ((crc >> 23) & 1) ^ (data[i] & 1);
        crc <<= 1;
        if (feedback_bit)
        {
            crc ^= poly;
        }
        crc &= 0xFFFFFF;
    }

    return crc & 0xFFFFFF;
}

/**
 * @brief 使用查找表高效計算 3GPP NR 標準的 CRC-16 (用於 TB size <= 3824)。
 * @details 此函式首先使用查找表按位元組(byte-wise)處理數據，
 *          然後對剩餘不足一個位元組的位元(bits)進行逐位元處理。
 *          比特順序: MSB-first。
 *
 * @param data      [輸入] 指向數據緩衝區的指標 (一個由 0 和 1 組成的 int 陣列)。
 * @param num_bits  [輸入] 要計算的數據位元數量。
 * @return          16 位元的 CRC 校驗和。
 */
uint16_t calculate_crc16(const int *data, size_t num_bits)
{
    if (data == NULL || num_bits == 0)
        return 0;

    uint16_t crc = 0x0000; // 根據 3GPP 標準，初始值為 0。
    const uint16_t poly = CRC16_POLY;

    // 確保表已初始化
    if (!is_crc_table_initialized)
    {
        init_crc_lookup_tables();
    }

    size_t i = 0;
    // Byte-wise 處理：每 8 bits 打包成一個 byte，並用查找表更新
    for (; i + 8 <= num_bits; i += 8)
    {
        uint8_t byte = 0;
        // 從 data 打包 8 bits 成 byte (MSB-first)
        for (size_t j = 0; j < 8; ++j)
        {
            byte = (byte << 1) | (data[i + j] & 1);
        }
        // 更新 CRC：取出 crc 的高 8 bits XOR byte，然後查表並移位
        uint8_t index = (crc >> 8) ^ byte;
        crc = (crc << 8) ^ crc16_lookup_table[index];
    }

    // 剩餘 bits 的 bit-wise 處理
    for (; i < num_bits; ++i)
    {
        uint8_t feedback_bit = ((crc >> 15) & 1) ^ (data[i] & 1);
        crc <<= 1;
        if (feedback_bit)
        {
            crc ^= poly;
        }
        crc &= 0xFFFF; // 確保不超過 16 位
    }

    return crc;
}

/**
 * @brief 將計算出的 CRC 值附加到輸入數據的末尾 (MSB-first)。
 * @details 此函式將 CRC 比特附加到數據末尾，用於形成完整的 TB 或 Code Block。
 *          輸出緩衝區需預分配足夠空間 (num_bits + crc_length)。
 *          比特順序: CRC 比特以 MSB-first 附加。
 *
 * @param data        指向輸入數據的指標。
 * @param num_bits    輸入數據的位元長度。
 * @param output      指向輸出緩衝區的指標。
 * @param crc_value   計算出的 CRC 值 (對於 16-bit，使用低 16 bits)。
 * @param crc_length  CRC 的位元長度 (16 或 24)。
 */
void append_crc_to_data(const int *data, size_t num_bits, int *output, uint32_t crc_value, size_t crc_length)
{
    if (data == NULL || output == NULL || crc_length == 0)
        return;

    // 複製輸入數據到輸出
    for (size_t i = 0; i < num_bits; ++i)
    {
        output[i] = data[i];
    }

    // 附加 CRC 比特 (MSB-first)
    for (size_t i = 0; i < crc_length; ++i)
    {
        output[num_bits + i] = (crc_value >> (crc_length - 1 - i)) & 1;
    }
}

#endif