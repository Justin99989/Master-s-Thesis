# Gnuplot script generated automatically
set terminal pngcairo size 1024,768 enhanced font 'Arial,12'
set output 'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_plot.png'
set title 'BLER Performance of LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC' noenhanced
set xlabel 'SNR (dB)'
set ylabel 'Block Error Rate (BLER)'
set grid xtics ytics mxtics mytics
set key top right
set logscale y
set format y '10^{%L}'
plot 'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:2 with linespoints title 'Iter 5', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:3 with linespoints title 'Iter 6', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:4 with linespoints title 'Iter 7', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:5 with linespoints title 'Iter 8', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:6 with linespoints title 'Iter 9', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:7 with linespoints title 'Iter 10', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:8 with linespoints title 'Iter 11', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:9 with linespoints title 'Iter 12', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:10 with linespoints title 'Iter 13', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:11 with linespoints title 'Iter 14', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:12 with linespoints title 'Iter 15', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:13 with linespoints title 'Iter 16', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:14 with linespoints title 'Iter 17', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:15 with linespoints title 'Iter 18', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:16 with linespoints title 'Iter 19', \
     'results/LSPA_BG1_K8448_E10856_Mod8_IR-HARQ_Tx1_SNR_NoCRC_BLER_data.txt' using 1:17 with linespoints title 'Iter 20'
