set terminal pngcairo size 800,800 enhanced font 'Arial,12'
set output 'results/PEXIT BG1 iLS0 R0.917_full_pexit_plot.png'
set title "P-EXIT Chart for PEXIT BG1 iLS0 R0.917\nS/N = 6.4702 dB (Es/N0 = 3.4599 dB, Eb/N0 = 3.8378 dB)" font ',14'
set xlabel 'I_{A,V}, I_{E,C}'
set ylabel 'I_{E,V}, I_{A,C}'
set xtics 0.1; set ytics 0.1
set grid; set size square; set xrange [0:1]; set yrange [0:1]; set key right bottom
plot 'results/PEXIT BG1 iLS0 R0.917_transfer_curves_fitted.txt' using 1:2 with lines lw 2.5 lc 'purple' title 'VND Curve', \
     'results/PEXIT BG1 iLS0 R0.917_transfer_curves_fitted.txt' using 4:3 with lines lw 2.5 lc 'sea-green' title 'CND Curve', \
     'results/PEXIT BG1 iLS0 R0.917_trajectory_data.txt' with steps lw 2 lc 'red' title 'Decoding Trajectory'
