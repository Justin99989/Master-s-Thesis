set terminal pngcairo size 800,600 enhanced font 'Arial,12'
set output 'Capacity/capacity_performance.png'
set title 'Channel Capacity vs. SNR' font ',16'
set xlabel 'SNR (Es/No) dB'
set ylabel 'Capacity (bits/Tx)'
set grid
set key top left
set xrange [-10:45]
set yrange [0:10]
set label 'log_2(1+SNR)' at 15, 8.5
set label 'BPSK' at 27, 1.2
set label 'QPSK' at 27, 2.2
set label '16-QAM' at 27, 4.2
set label '64-QAM' at 27, 6.2
set label '256-QAM' at 27, 8.2
plot 'Capacity/capacity_shannon.txt' with lines lw 2 lc rgb 'black' title 'log_2(1+SNR)', \
      'Capacity/capacity_bpsk.txt' with lines lw 2 lc rgb 'red' title 'BPSK', \
      'Capacity/capacity_qpsk.txt' with lines lw 2 lc rgb 'blue' title 'QPSK', \
      'Capacity/capacity_16qam.txt' with lines lw 2 lc rgb 'orange' title '16-QAM', \
      'Capacity/capacity_64qam.txt' with lines lw 2 lc rgb 'yellow' title '64-QAM', \
      'Capacity/capacity_256qam.txt' with lines lw 2 lc rgb 'purple' title '256-QAM'
