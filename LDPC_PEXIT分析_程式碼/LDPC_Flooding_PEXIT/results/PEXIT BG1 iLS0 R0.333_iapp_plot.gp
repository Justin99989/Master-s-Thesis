set terminal pngcairo size 800,600 enhanced font 'Arial,12'
set output 'results/PEXIT BG1 iLS0 R0.333_iapp_plot.png'
set title 'Convergence of E[I_{APP}] for PEXIT BG1 iLS0 R0.333' font ',14'
set xlabel 'Iteration Number'
set ylabel 'Average A-Posteriori MI (E[I_{APP}])'
set grid xtics ytics; set yrange [0:1.05]; set key top left
set arrow from 0,0.999999 to 50,0.999999 nohead dashtype 2 lc 'red' lw 1.5
plot 'results/PEXIT BG1 iLS0 R0.333_iapp_convergence.txt' using 1:2 with linespoints pt 7 ps 1.2 lw 2 title 'E[I_{APP}]'
