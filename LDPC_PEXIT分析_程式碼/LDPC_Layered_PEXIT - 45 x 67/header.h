#ifndef HEADER_H
#define HEADER_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

// =====================================================================================
// --- 模擬控制宏 (Simulation Control Macros) ---
// 這些宏定義了模擬的全局行為，方便進行不同場景的測試。
// =====================================================================================

#define N_MAX_SIMU 1000          // 模擬運行的最大總幀數（傳輸塊數），作為防止無限運行的安全上限。
#define MIN_ERR_BLOCKS 500       // 每個SNR點在停止模擬前需要達到的最小塊錯誤數，用以確保BLER結果具有統計學意義。
#define N_MAX_ITE 15             // LDPC解碼器執行的最大迭代次數。3GPP LDPC通常在少數幾次迭代後即收斂。
#define NUM_SNR_POINTS 12        // 整個模擬曲線中要掃描的SNR點的數量。
#define N_MAX_HARQ_TX 1          // HARQ的最大總傳輸次數 (1次初傳 + 3次重傳)。設為1則只進行初傳測試。
#define FILENAME_BUFFER_SIZE 256 // 用於構建日誌和結果檔名的字串緩衝區大小。

#define BG1_ROWS 46              // 基礎圖 1 (Base Graph 1) 的校驗節點數 (m_bg)
#define BG1_COLS 68              // 基礎圖 1 (Base Graph 1) 的變數節點數 (n_bg)
#define BG2_ROWS 42              // 基礎圖 2 (Base Graph 2) 的校驗節點數 (m_bg)
#define BG2_COLS 52              // 基礎圖 2 (Base Graph 2) 的變數節點數 (n_bg)
#define newBG1_ROWS 45           // 基礎圖 1 (Base Graph 1) 的校驗節點數 (m_bg)
#define newBG1_COLS 67           // 基礎圖 1 (Base Graph 1) 的變數節點數 (n_bg)

// --- LBRM 控制 ---
// 根據 3GPP TS 38.212, Sec 5.4.2，控制是否啟用有限緩衝速率匹配 (Limited Buffer Rate-Matching)。
// 設為 1 來啟用 LBRM，模擬記憶體受限的UE行為。
// 設為 0 來禁用 LBRM，使用完整的環形緩衝區。
#define I_LBRM 0

// =====================================================================================
// --- 全域枚舉與核心數據結構 (Global Enums & Core Data Structures) ---
// =====================================================================================

/**
 * @brief 定義 HARQ (混合式自動重傳請求) 的模式。
 * @details 用於在模擬中選擇不同的重傳策略。
 */
typedef enum
{
    HARQ_MODE_IR, // 增量冗餘 HARQ (Incremental Redundancy HARQ): 每次重傳發送不同的冗餘版本(RV)，性能更優，為5G NR標準模式。
    HARQ_MODE_CC  // 追逐合併 HARQ (Chase Combining HARQ): 每次重傳都發送與第一次完全相同的數據 (RV=0)，實現簡單，可作為對照組。
} HARQMode;

/**
 * @brief 定義調變階數 (Modulation Order)。
 * @details 枚舉值直接對應於每個調變符號所承載的位元數 (3GPP TS 38.211 標準中的 Qm)，
 *          這使得在程式中可以直接使用枚舉值進行相關計算 (如速率匹配、LLR合併等)，既直觀又高效。
 */
typedef enum
{
    BPSK = 1,   // Binary Phase Shift Keying (每個符號 1 bit)
    QPSK = 2,   // Quadrature Phase Shift Keying (每個符號 2 bits)
    QAM16 = 4,  // 16-ary Quadrature Amplitude Modulation (每個符號 4 bits)
    QAM64 = 6,  // 64-ary Quadrature Amplitude Modulation (每個符號 6 bits)
    QAM256 = 8, // 256-ary Quadrature Amplitude Modulation (每個符號 8 bits)
} ModulationOrder;

/**
 * @brief 定義信噪比的測量模式。
 * @details Eb/N0 是標準化的能量效率指標，不受碼率和調變階數影響，便於公平比較不同通信系統的性能。
 *          SNR 是物理層的直接功率測量值，與實際的調變和碼率相關。
 */
typedef enum
{
    MODE_EBN0, // 模式：Eb/N0 (每資訊位元能量與噪聲功率譜密度之比)。學術研究和性能比較常用。
    MODE_SNR   // 模式：SNR (信號功率與噪聲功率之比)。
} NoiseMeasurementMode;

// 設置全局的信噪比測量模式。所有結果將基於此模式進行計算和繪圖。
#define NOISE_MEASUREMENT_MODE MODE_EBN0

/**
 * @brief 定義複數結構體，用於表示調變後的 I/Q 符號及通道中的信號。
 */
typedef struct
{
    double i; // 實部 (In-phase component)
    double q; // 虛部 (Quadrature component)
} Complex;

/**
 * @brief 定義碼塊(Code Block)結構體。
 * @details 在傳輸塊 (Transport Block) 經過分割後，每個碼塊的資訊都封裝在此結構中，
 *          便於在模擬鏈路中作為獨立單元進行傳遞和處理。
 */
typedef struct
{
    // --- 用於編碼的數據 ---
    // 這個指標指向一個準備好進行LDPC編碼的數據塊。
    // - 如果未分割 (C=1)，其內容為 [TB資訊位元 | TB CRC]。長度為 B。
    // - 如果已分割 (C>1)，其內容為 [CB分段 | CB CRC]。長度為 K'。
    int *data;
    // `data` 中包含的位元長度。
    size_t len;
    // 為該碼塊計算出的CRC值。對於未分割的情況，這是TB CRC；對於分割情況，這是CB CRC。
    // 這個值主要用於接收端解碼後的驗證，以判斷解碼是否成功。
    uint32_t crc;

    // --- 用於 BER 驗證的原始數據 ---
    // 為了支持隨機位元輸入的模擬並準確計算BER，需要儲存一份原始的、純粹的資訊位元。
    // 這個指標指向該碼塊對應的、不含任何CRC的原始隨機資訊位元。
    // 這樣可以確保BER統計不受CRC位元的干擾，結果更精確。
    int *original_info_bits;
    // `original_info_bits` 的長度。
    size_t original_info_len;

} CodeBlock;

/**
 * @brief 定義所有支援的 LDPC 解碼器演算法類型。
 * @details 允許在主函數中方便地切換不同的解碼演算法以進行性能比較。
 */
typedef enum
{
    DECODER_SPA,  // 和積演算法 (Sum Product Algorithm) - 採用洪水式(Flooding)調度，性能最佳但複雜度最高。
    DECODER_LSPA, // 分層和積演算法 (Layered Sum Product Algorithm) - 加速收斂的高效版本，迭代次數通常減半。
    DECODER_MSA,  // 最小和演算法 (Min-Sum Algorithm) - SPA的低複雜度近似，適合硬體實現。
    DECODER_LMSA, // 分層最小和演算法 (Layered Min-Sum Algorithm) - 結合了分層調度和最小和，是性能與效率的極佳平衡點。
} DecoderType;

/**
 * @brief 定義邊的結構，用於在 alist 中唯一標識 Tanner 圖中的一條邊。
 * @details 儲存一條邊所連接的校驗節點和變數節點的索引。
 */
typedef struct
{
    int c; // 連接的校驗節點 (Check Node) 索引 (對應 H 矩陣的行)。
    int v; // 連接的變數節點 (Variable Node) 索引 (對應 H 矩陣的列)。
} EdgeInfo;

/**
 * @brief 用於儲存單次 PEXIT 閾值分析結果的結構體。
 */
typedef struct
{
    double code_rate;         // 實際分析的碼率 R
    double threshold_sn_db;   // S/N (dB) 閾值
    double threshold_esn0_db; // 對應的 Es/N0 (dB) 閾值
    double threshold_ebn0_db; // 對應的 Eb/N0 (dB) 閾值
    int punctured_col;        // 本次分析中使用的打孔位置 (-1 表示無或多點打孔)
} PEXIT_Result;

/**
 * @brief alist 結構：描述 LDPC 碼拓撲的完整數據結構。
 * @details "alist" (adjacency list) 是一種表示稀疏矩陣/圖的標準格式。此結構預先計算並儲存了
 *          所有解碼所需的圖結構資訊，避免了在解碼迭代過程中進行耗時的查找，是高效能軟體實現的關鍵。
 */
typedef struct
{
    // --- 核心參數 (Core Parameters from 3GPP TS 38.212, Section 5.2.2 & 5.3.2) ---
    int bg_choice; // 基底圖選擇 (1 或 2)。
    int z_c;       // 提升/擴展因子 (Lifting size)。
    int iLS;       // 提升集合索引 (Lifting Set index)，用於選擇正確的移位值。
    int k_b;       // 基底圖的核心資訊塊列數 (e.g., 22 for BG1, 10 for BG2 with B>640)。
    int **H_BG;    // 指向從文件讀取的基底圖移位值(V_ij)矩陣 (Exponent Matrix from Table 5.3.2-2/3)。

    // --- 提升後(Lifted)的矩陣維度 ---
    int n; // 總列數 (變數節點總數, N = n_bg * Zc)，即碼字長度。
    int m; // 總行數 (校驗節點總數, M = m_bg * Zc)。
    int k; // 編碼器內部處理的資訊位長度 (K = Kb * Zc)，包含因縮短(shortening)而產生的<NULL>填充位元。

    // --- 圖的統計與拓撲資訊 (Graph Topology for Decoder) ---
    int total_connection;  // 圖中總邊數 (等於提升後 H 矩陣中 '1' 的總數)。
    int max_row_weight;    // H 中最大的行重 (即一個校驗節點連接的最大變數節點數)。
    int max_column_weight; // H 中最大的列重 (即一個變數節點連接的最大變數節點數)。
    int *variable_deg;     // 陣列，儲存每個變數節點的度 (degree)。長度為 n。
    int *check_deg;        // 陣列，儲存每個校驗節點的度 (degree)。長度為 m。

    // --- 鄰接表 (Adjacency Lists for Message Passing) ---
    // 從變數節點視角：v_node_connected_index[i] 是一個陣列，儲存與變數節點 i 相連的所有校驗節點的索引。
    int **v_node_connected_index;
    // 從校驗節點視角：c_node_connected_index[i] 是一個陣列，儲存與校驗節點 i 相連的所有變數節點的索引。
    int **c_node_connected_index;

    // --- 高效解碼專用查找表 (Lookup Tables for Efficient Decoding) ---
    // 儲存所有邊的資訊 (每條邊的 (c, v) 節點對)，以唯一的邊 ID (0 to total_connection-1) 進行索引。
    EdgeInfo *edge;
    // 一個 m x n 的二維查找表，可透過 (校驗節點 i, 變數節點 j) 快速定位到對應邊的唯一 ID。
    // 這在分層解碼中更新 Lr(c->v) 消息時極為高效，時間複雜度為 O(1)，是實現高性能LSPA/LMSA的關鍵。
    int **cv_to_edge;

} alist;

// --- 全局包含所有項目頭文件 ---
// 將所有模組的頭文件集中於此，任何 .c 文件只需包含 "header.h" 即可，便於管理。
#include "graph_info.h"
#include "rand_t_c.h"
#include "output_result.h"

// P-EXIT 相關模組
#include "pexit_analysis.h"
#include "pexit_utils.h"
#include "pexit_search.h"

#endif