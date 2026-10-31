# Reproducible event-count view for the common 0.6 nG library baseline.
# Invoke with: gnuplot -e "input='.../scan-s4-n200.csv'; output='scan-events.png'" tools/plot_common_0p6ng.gp
if (!exists("input")) input = "docs/validation/common-0p6ng/scan-s4-n200.csv"
if (!exists("output")) output = "docs/validation/common-0p6ng/scan-events.png"
set datafile separator comma
set terminal pngcairo size 1100,700 enhanced font "DejaVu Sans,11"
set output output
set title "Independent library baseline: events over 1 ms at ne = 0.6 nG"
set xlabel "Ip (MA)"
set ylabel "Accumulated events (m^{-3})"
set xrange [0.45:1.05]
set logscale y
set grid xtics ytics
set key outside right top
set datafile missing ""
# The generator emits each setting in the fixed order pb, dd, dhe3, dt.
# Select those four rows with a stride so the lines are not broken by NaNs.
plot input every 4::1 using 2:14 with linespoints lw 2 pt 7 title "p-B11", \
     input every 4::2 using 2:14 with linespoints lw 2 pt 5 title "D-D", \
     input every 4::3 using 2:14 with linespoints lw 2 pt 9 title "D-He3", \
     input every 4::4 using 2:14 with linespoints lw 2 pt 13 title "D-T"
unset output
