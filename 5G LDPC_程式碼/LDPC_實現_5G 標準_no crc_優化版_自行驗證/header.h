#ifndef HEADER_H
#define HEADER_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

// =====================================================================================
// --- 模擬控制宏 (Simulation Control Macros) ---
// 這些宏定義了模擬的全局行為，方便進行不同場景的測試。
// =====================================================================================

#define N_MAX_SIMU 10000         // 模擬運行的最大總幀數（傳輸塊數），作為防止無限運行的安全上限。
#define MIN_ERR_BLOCKS 100       // 每個SNR點在停止模擬前需要達到的最小塊錯誤數，用以確保BLER結果具有統計學意義。
#define N_MAX_ITE 20             // LDPC解碼器執行的最大迭代次數。
#define NUM_SNR_POINTS 25        // 整個模擬曲線中要掃描的SNR點的數量。
#define N_MAX_HARQ_TX 1          // HARQ的最大總傳輸次數。設為1則只進行初傳測試。
#define FILENAME_BUFFER_SIZE 256 // 用於構建日誌和結果檔名的字串緩衝區大小。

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
    HARQ_MODE_IR, // 增量冗餘 HARQ (Incremental Redundancy HARQ): 每次重傳發送不同的冗餘版本(RV)。
    HARQ_MODE_CC  // 追逐合併 HARQ (Chase Combining HARQ): 每次重傳都發送與第一次完全相同的數據 (RV=0)。
} HARQMode;

/**
 * @brief 定義調變階數 (Modulation Order)。
 * @details 枚舉值直接對應於每個調變符號所承載的位元數 (Qm)。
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
 * @details 選擇模擬是以 Eb/N0 還是 SNR 為基準進行。
 */
typedef enum
{
    MODE_EBN0, // 模式：Eb/N0 (每資訊位元能量與噪聲功率譜密度之比)。
    MODE_SNR   // 模式：SNR (信號功率與噪聲功率之比)。
} NoiseMeasurementMode;

// 設置全局的信噪比測量模式。
#define NOISE_MEASUREMENT_MODE MODE_SNR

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
 * @details 在傳輸塊 (Transport Block) 經過分割後，每個碼塊的資訊都封裝在此結構中。
 *          [修改說明]: 已移除所有與 CRC 相關的欄位。
 */
typedef struct
{
    // --- 用於編碼的數據 ---
    // 這個指標指向一個準備好進行LDPC編碼的數據塊。
    // 內容為 [CB資訊位元]。長度為 K' (不含CRC)。
    int *data;
    // `data` 中包含的位元長度。
    size_t len;

    // --- 用於 BER 驗證的原始數據 ---
    // 這個指標指向該碼塊對應的原始隨機資訊位元，用於精確計算 BER。
    int *original_info_bits;
    // `original_info_bits` 的長度。
    size_t original_info_len;

} CodeBlock;

/**
 * @brief 定義所有支援的 LDPC 解碼器演算法類型。
 */
typedef enum
{
    DECODER_SPA,  // 和積演算法 (Sum Product Algorithm)
    DECODER_LSPA, // 分層和積演算法 (Layered Sum Product Algorithm)
    DECODER_MSA,  // 最小和演算法 (Min-Sum Algorithm)
    DECODER_LMSA, // 分層最小和演算法 (Layered Min-Sum Algorithm)
} DecoderType;

/**
 * @brief 定義邊的結構，用於在 alist 中唯一標識 Tanner 圖中的一條邊。
 */
typedef struct
{
    int c; // 連接的校驗節點 (Check Node) 索引。
    int v; // 連接的變數節點 (Variable Node) 索引。
} EdgeInfo;

/**
 * @brief alist 結構：描述 LDPC 碼拓撲的完整數據結構。
 */
typedef struct
{
    // --- 核心參數 ---
    int bg_choice; // 基底圖選擇 (1 或 2)。
    int z_c;       // 提升/擴展因子 (Lifting size)。
    int iLS;       // 提升集合索引 (Lifting Set index)。
    int k_b;       // 基底圖的核心資訊塊列數。
    int **H_BG;    // 基底圖移位值矩陣 (Exponent Matrix)。

    // --- 提升後(Lifted)的矩陣維度 ---
    int n; // 總列數 (變數節點總數, N = n_bg * Zc)。
    int m; // 總行數 (校驗節點總數, M = m_bg * Zc)。
    int k; // 編碼器內部處理的資訊位長度 (K = Kb * Zc)。

    // --- 圖的統計與拓撲資訊 ---
    int total_connection;  // 圖中總邊數。
    int max_row_weight;    // 最大行重。
    int max_column_weight; // 最大列重。
    int *variable_deg;     // 變數節點度數陣列。
    int *check_deg;        // 校驗節點度數陣列。

    // --- 鄰接表 ---
    int **v_node_connected_index; // 變數節點連接的校驗節點索引。
    int **c_node_connected_index; // 校驗節點連接的變數節點索引。

    // --- 高效解碼專用查找表 ---
    EdgeInfo *edge;
    int **cv_to_edge; // (校驗節點, 變數節點) -> 邊索引 的查找表。

} alist;

// --- 全局包含所有項目頭文件 ---
#include "graph_info.h"
#include "rand_t_c.h"
#include "decode.h"
#include "output_result.h"
#include "modulation.h"
#include "encoder.h"
#include "simulation_chain.h"
#include "nr_ldpc_definitions.h"

#endif