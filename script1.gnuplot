

set terminal png
set output 'solutions_plot.png'

plot 'lagrange_data.txt' with linespoints title 'lagrange' , 'int_lagr2_data.txt' with linespoints title 'int_lagr2', 'newton_data.txt' with linespoints title 'newton_data','moindre_carre_data.txt' with linespoints title 'moindre_carre'

