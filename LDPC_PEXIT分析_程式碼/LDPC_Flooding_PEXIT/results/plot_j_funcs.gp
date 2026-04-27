set term pngcairo size 1200,500 enhanced font 'Arial,10'
set output 'results/j_functions_plot.png'
set multiplot layout 1,2 title 'J-Function and Inverse (Approximation)'
set grid
set key left top
set xlabel 'sigma'
set ylabel 'I = J(sigma)'
plot 'results/j_function_data.txt' using 1:2 with lines title 'J(sigma)'
set xlabel 'I'
set ylabel 'sigma = J^{-1}(I)'
plot 'results/j_inv_function_data.txt' using 1:2 with lines title 'J^{-1}(I)'
unset multiplot
