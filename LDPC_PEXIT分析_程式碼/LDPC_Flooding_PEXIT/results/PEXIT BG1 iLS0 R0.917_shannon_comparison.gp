set terminal pngcairo size 800,600 enhanced font 'Arial,12'
set output 'results/PEXIT BG1 iLS0 R0.917_shannon_comparison.png'
set title 'P-EXIT Threshold vs. Shannon Limit for PEXIT BG1 iLS0 R0.917' font ',14'
set xlabel 'Code Rate (R)'
set ylabel 'S/N (dB)'
set grid xtics ytics
set key top left
plot 'results/shannon_limit_data.txt' using 1:2 with lines lw 2 lc 'purple' title 'Shannon Limit (S/N vs R)', \
     'results/PEXIT BG1 iLS0 R0.917_shannon_point.txt' using 1:2 with points pt 7 ps 2 lc 'blue' title 'Theoretical Threshold at R=0.917', \
     'results/PEXIT BG1 iLS0 R0.917_pexit_point.txt' using 1:2 with points pt 7 ps 2 lc 'red' title 'P-EXIT Threshold at R=0.917'
