#include "crc.h"
#include <stdio.h>
#include <string.h>

// 輔助函式：將字串轉成 bits 陣列 (ASCII to 0/1 int array)
void string_to_bits(const char *str, int *bits)
{
    size_t len = strlen(str);
    for (size_t i = 0; i < len; ++i)
    {
        uint8_t byte = (uint8_t)str[i];
        for (int j = 7; j >= 0; --j)
        { // MSB-first
            *bits++ = (byte >> j) & 1;
        }
    }
}

int main()
{
    init_crc_lookup_tables(); // 必須先初始化

    // 測試向量0: NULL data (任意 num_bits，例如 10)
    size_t num_bits = 10;
    uint32_t crc24a = calculate_crc24a(NULL, num_bits);
    uint32_t crc24b = calculate_crc24b(NULL, num_bits);
    uint16_t crc16 = calculate_crc16(NULL, num_bits);
    printf("NULL data CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", crc24a, crc24a == 0 ? "PASS" : "FAIL");
    printf("NULL data CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", crc24b, crc24b == 0 ? "PASS" : "FAIL");
    printf("NULL data CRC-16: 0x%04X (Expected: 0x0000) - %s\n", crc16, crc16 == 0 ? "PASS" : "FAIL");

    // 測試向量1: 空資料 (0 bits)
    int empty_data[1] = {0}; // dummy
    num_bits = 0;
    crc24a = calculate_crc24a(empty_data, num_bits);
    crc24b = calculate_crc24b(empty_data, num_bits);
    crc16 = calculate_crc16(empty_data, num_bits);
    printf("Empty data CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", crc24a, crc24a == 0 ? "PASS" : "FAIL");
    printf("Empty data CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", crc24b, crc24b == 0 ? "PASS" : "FAIL");
    printf("Empty data CRC-16: 0x%04X (Expected: 0x0000) - %s\n", crc16, crc16 == 0 ? "PASS" : "FAIL");

    // Self-check for empty (append CRC and recompute should be 0)
    int output_empty[24]; // max CRC len
    append_crc_to_data(empty_data, num_bits, output_empty, crc24a, 24);
    uint32_t check24a = calculate_crc24a(output_empty, num_bits + 24);
    printf("Empty self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(empty_data, num_bits, output_empty, crc24b, 24);
    uint32_t check24b = calculate_crc24b(output_empty, num_bits + 24);
    printf("Empty self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(empty_data, num_bits, output_empty, crc16, 16);
    uint16_t check16 = calculate_crc16(output_empty, num_bits + 16);
    printf("Empty self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 測試向量2: 單 bit '1' (1 bit)
    int single_bit[1] = {1};
    num_bits = 1;
    crc24a = calculate_crc24a(single_bit, num_bits);
    crc24b = calculate_crc24b(single_bit, num_bits);
    crc16 = calculate_crc16(single_bit, num_bits);
    printf("Single '1' CRC-24A: 0x%06X (Expected: 0x864CFB) - %s\n", crc24a, crc24a == 0x864CFB ? "PASS" : "FAIL");
    printf("Single '1' CRC-24B: 0x%06X (Expected: 0x800063) - %s\n", crc24b, crc24b == 0x800063 ? "PASS" : "FAIL");
    printf("Single '1' CRC-16: 0x%04X (Expected: 0x1021) - %s\n", crc16, crc16 == 0x1021 ? "PASS" : "FAIL");

    // Self-check for single '1'
    int output_single[25]; // 1 + 24
    append_crc_to_data(single_bit, num_bits, output_single, crc24a, 24);
    check24a = calculate_crc24a(output_single, num_bits + 24);
    printf("Single '1' self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(single_bit, num_bits, output_single, crc24b, 24);
    check24b = calculate_crc24b(output_single, num_bits + 24);
    printf("Single '1' self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(single_bit, num_bits, output_single, crc16, 16);
    check16 = calculate_crc16(output_single, num_bits + 16);
    printf("Single '1' self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 測試向量3: 8 bits 全 0
    int zeros_8[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    num_bits = 8;
    crc24a = calculate_crc24a(zeros_8, num_bits);
    crc24b = calculate_crc24b(zeros_8, num_bits);
    crc16 = calculate_crc16(zeros_8, num_bits);
    printf("8 bits zeros CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", crc24a, crc24a == 0x000000 ? "PASS" : "FAIL");
    printf("8 bits zeros CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", crc24b, crc24b == 0x000000 ? "PASS" : "FAIL");
    printf("8 bits zeros CRC-16: 0x%04X (Expected: 0x0000) - %s\n", crc16, crc16 == 0x0000 ? "PASS" : "FAIL");

    // Self-check for 8 bits zeros
    int output_8[32]; // 8 + 24
    append_crc_to_data(zeros_8, num_bits, output_8, crc24a, 24);
    check24a = calculate_crc24a(output_8, num_bits + 24);
    printf("8 bits zeros self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(zeros_8, num_bits, output_8, crc24b, 24);
    check24b = calculate_crc24b(output_8, num_bits + 24);
    printf("8 bits zeros self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(zeros_8, num_bits, output_8, crc16, 16);
    check16 = calculate_crc16(output_8, num_bits + 16);
    printf("8 bits zeros self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 測試向量4: 8 bits 全 1 (0xFF)
    int ones_8[8] = {1, 1, 1, 1, 1, 1, 1, 1};
    num_bits = 8;
    crc24a = calculate_crc24a(ones_8, num_bits);
    crc24b = calculate_crc24b(ones_8, num_bits);
    crc16 = calculate_crc16(ones_8, num_bits);
    printf("8 bits ones CRC-24A: 0x%06X (Expected: 0xDD8538) - %s\n", crc24a, crc24a == 0xDD8538 ? "PASS" : "FAIL");
    printf("8 bits ones CRC-24B: 0x%06X (Expected: 0x003E3E) - %s\n", crc24b, crc24b == 0x003E3E ? "PASS" : "FAIL");
    printf("8 bits ones CRC-16: 0x%04X (Expected: 0x1EF0) - %s\n", crc16, crc16 == 0x1EF0 ? "PASS" : "FAIL");

    // Self-check for 8 bits ones
    append_crc_to_data(ones_8, num_bits, output_8, crc24a, 24);
    check24a = calculate_crc24a(output_8, num_bits + 24);
    printf("8 bits ones self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(ones_8, num_bits, output_8, crc24b, 24);
    check24b = calculate_crc24b(output_8, num_bits + 24);
    printf("8 bits ones self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(ones_8, num_bits, output_8, crc16, 16);
    check16 = calculate_crc16(output_8, num_bits + 16);
    printf("8 bits ones self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 測試向量5: 8 bits 交替 10101010
    int alt_8[8] = {1, 0, 1, 0, 1, 0, 1, 0};
    num_bits = 8;
    crc24a = calculate_crc24a(alt_8, num_bits);
    crc24b = calculate_crc24b(alt_8, num_bits);
    crc16 = calculate_crc16(alt_8, num_bits);
    printf("8 bits alt 10101010 CRC-24A: 0x%06X (Expected: 0x14C279) - %s\n", crc24a, crc24a == 0x14C279 ? "PASS" : "FAIL");
    printf("8 bits alt 10101010 CRC-24B: 0x%06X (Expected: 0x002BD4) - %s\n", crc24b, crc24b == 0x002BD4 ? "PASS" : "FAIL");
    printf("8 bits alt 10101010 CRC-16: 0x%04X (Expected: 0x14A0) - %s\n", crc16, crc16 == 0x14A0 ? "PASS" : "FAIL");

    // Self-check for alt 8
    append_crc_to_data(alt_8, num_bits, output_8, crc24a, 24);
    check24a = calculate_crc24a(output_8, num_bits + 24);
    printf("8 bits alt self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(alt_8, num_bits, output_8, crc24b, 24);
    check24b = calculate_crc24b(output_8, num_bits + 24);
    printf("8 bits alt self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(alt_8, num_bits, output_8, crc16, 16);
    check16 = calculate_crc16(output_8, num_bits + 16);
    printf("8 bits alt self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 測試向量6: 7 bits 全 1
    int ones_7[7] = {1, 1, 1, 1, 1, 1, 1};
    num_bits = 7;
    crc24a = calculate_crc24a(ones_7, num_bits);
    crc24b = calculate_crc24b(ones_7, num_bits);
    crc16 = calculate_crc16(ones_7, num_bits);
    printf("7 bits ones CRC-24A: 0x%06X (Expected: 0xEEC29C) - %s\n", crc24a, crc24a == 0xEEC29C ? "PASS" : "FAIL");
    printf("7 bits ones CRC-24B: 0x%06X (Expected: 0x801F1F) - %s\n", crc24b, crc24b == 0x801F1F ? "PASS" : "FAIL");
    printf("7 bits ones CRC-16: 0x%04X (Expected: 0x8F78) - %s\n", crc16, crc16 == 0x8F78 ? "PASS" : "FAIL");

    // Self-check for 7 bits ones
    int output_7[31]; // 7 + 24
    append_crc_to_data(ones_7, num_bits, output_7, crc24a, 24);
    check24a = calculate_crc24a(output_7, num_bits + 24);
    printf("7 bits ones self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(ones_7, num_bits, output_7, crc24b, 24);
    check24b = calculate_crc24b(output_7, num_bits + 24);
    printf("7 bits ones self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(ones_7, num_bits, output_7, crc16, 16);
    check16 = calculate_crc16(output_7, num_bits + 16);
    printf("7 bits ones self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 測試向量7: 9 bits 全 1 (測試 byte-wise + bit-wise 轉換)
    int ones_9[9] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    num_bits = 9;
    crc24a = calculate_crc24a(ones_9, num_bits);
    crc24b = calculate_crc24b(ones_9, num_bits);
    crc16 = calculate_crc16(ones_9, num_bits);
    printf("9 bits ones CRC-24A: 0x%06X (Expected: 0xBB0A70) - %s\n", crc24a, crc24a == 0xBB0A70 ? "PASS" : "FAIL");
    printf("9 bits ones CRC-24B: 0x%06X (Expected: 0x807C1F) - %s\n", crc24b, crc24b == 0x807C1F ? "PASS" : "FAIL");
    printf("9 bits ones CRC-16: 0x%04X (Expected: 0x2DC1) - %s\n", crc16, crc16 == 0x2DC1 ? "PASS" : "FAIL");

    // Self-check for 9 bits ones
    int output_9[33]; // 9 + 24
    append_crc_to_data(ones_9, num_bits, output_9, crc24a, 24);
    check24a = calculate_crc24a(output_9, num_bits + 24);
    printf("9 bits ones self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(ones_9, num_bits, output_9, crc24b, 24);
    check24b = calculate_crc24b(output_9, num_bits + 24);
    printf("9 bits ones self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(ones_9, num_bits, output_9, crc16, 16);
    check16 = calculate_crc16(output_9, num_bits + 16);
    printf("9 bits ones self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 測試向量8: 標準字串 "123456789" (72 bits)
    const char *test_str = "123456789";
    int bits_72[72]; // 9 chars * 8 bits
    string_to_bits(test_str, bits_72);
    num_bits = 72;

    crc24a = calculate_crc24a(bits_72, num_bits);
    crc24b = calculate_crc24b(bits_72, num_bits);
    crc16 = calculate_crc16(bits_72, num_bits);
    printf("\"123456789\" CRC-24A: 0x%06X (Expected: 0xCDE703) - %s\n", crc24a, crc24a == 0xCDE703 ? "PASS" : "FAIL");
    printf("\"123456789\" CRC-24B: 0x%06X (Expected: 0x23EF52) - %s\n", crc24b, crc24b == 0x23EF52 ? "PASS" : "FAIL");
    printf("\"123456789\" CRC-16: 0x%04X (Expected: 0x31C3) - %s\n", crc16, crc16 == 0x31C3 ? "PASS" : "FAIL");

    // Self-check for "123456789"
    int output_72[96]; // 72 + 24
    append_crc_to_data(bits_72, num_bits, output_72, crc24a, 24);
    check24a = calculate_crc24a(output_72, num_bits + 24);
    printf("\"123456789\" self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(bits_72, num_bits, output_72, crc24b, 24);
    check24b = calculate_crc24b(output_72, num_bits + 24);
    printf("\"123456789\" self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(bits_72, num_bits, output_72, crc16, 16);
    check16 = calculate_crc16(output_72, num_bits + 16);
    printf("\"123456789\" self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 測試向量9: 較長字串 "The quick brown fox jumps over the lazy dog." (352 bits)
    const char *long_str = "The quick brown fox jumps over the lazy dog.";
    int bits_352[352]; // 44 chars * 8 bits
    string_to_bits(long_str, bits_352);
    num_bits = 352;

    crc24a = calculate_crc24a(bits_352, num_bits);
    crc24b = calculate_crc24b(bits_352, num_bits);
    crc16 = calculate_crc16(bits_352, num_bits);
    printf("\"The quick...\" CRC-24A: 0x%06X (Expected: 0xBB6C89) - %s\n", crc24a, crc24a == 0xBB6C89 ? "PASS" : "FAIL");
    printf("\"The quick...\" CRC-24B: 0x%06X (Expected: 0xF350A2) - %s\n", crc24b, crc24b == 0xF350A2 ? "PASS" : "FAIL");
    printf("\"The quick...\" CRC-16: 0x%04X (Expected: 0xE2B3) - %s\n", crc16, crc16 == 0xE2B3 ? "PASS" : "FAIL");

    // Self-check for long string
    int output_352[376]; // 352 + 24
    append_crc_to_data(bits_352, num_bits, output_352, crc24a, 24);
    check24a = calculate_crc24a(output_352, num_bits + 24);
    printf("\"The quick...\" self-check CRC-24A: 0x%06X (Expected: 0x000000) - %s\n", check24a, check24a == 0 ? "PASS" : "FAIL");

    append_crc_to_data(bits_352, num_bits, output_352, crc24b, 24);
    check24b = calculate_crc24b(output_352, num_bits + 24);
    printf("\"The quick...\" self-check CRC-24B: 0x%06X (Expected: 0x000000) - %s\n", check24b, check24b == 0 ? "PASS" : "FAIL");

    append_crc_to_data(bits_352, num_bits, output_352, crc16, 16);
    check16 = calculate_crc16(output_352, num_bits + 16);
    printf("\"The quick...\" self-check CRC-16: 0x%04X (Expected: 0x0000) - %s\n", check16, check16 == 0 ? "PASS" : "FAIL");

    // 多次呼叫 init 以測試 idempotent
    init_crc_lookup_tables(); // 應無問題

    return 0;
}