#include <stdio.h>
#include <stdlib.h>

#include "header.h"


int main()
{
    printf("--- PEXIT Utils Test Program ---\n");

    // 初始化模擬所需的基本組件
    rand_init("test_pexit_utils.c");
    init_crc_lookup_tables();
    initialize_qam_maps();

    // 執行 J-Function 的驗證與繪圖
    verify_and_plot_j_functions();

    printf("\n--- Test Program Finished ---\n");
    printf("Please check the 'results' directory for the generated data files and plots.\n");

    return 0;
}