set terminal pngcairo size 800,600 enhanced font 'Arial,12'
set output 'results/PEXIT_ComplexStagedPuncturing_BG1_iLS0_pexit_curve_plot.png'
set title 'P-EXIT Threshold Curve vs. Shannon Limit for PEXIT_ComplexStagedPuncturing_BG1_iLS0' font ',14'
set xlabel 'Code Rate (R)'
set ylabel 'S/N (dB)'
set grid xtics ytics
set xtics 0.1
set key top left
plot 'results/shannon_limit_data.txt' using 1:2 with lines lw 2.5 lc 'black' title 'Shannon Limit', \
     'results/PEXIT_ComplexStagedPuncturing_BG1_iLS0_pexit_curve_data.txt' using 1:2 with linespoints pt 7 ps 0.4 lc 'red' title 'P-EXIT Threshold Curve'
