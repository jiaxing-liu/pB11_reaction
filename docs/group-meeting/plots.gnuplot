# Run from the repository root: gnuplot docs/group-meeting/plots.gnuplot
set terminal svg size 1280,1180 dynamic enhanced font 'Noto Sans CJK SC,16'
set output 'docs/group-meeting/assets/rates.svg'
set datafile separator ','
set border 3 linewidth 1 lc rgb '#9ca3af'
set tics nomirror
set grid back lc rgb '#e5e7eb'
set key top right opaque nobox
set lmargin 12
set rmargin 4
set multiplot layout 3,1 margins 0.12,0.97,0.07,0.94 spacing 0.14
set title 'pB 总截面    质心相对能量 0.001–2 MeV' font ',19'
set xrange [0:2]
set yrange [0:*]
set xlabel 'E_{rel} (MeV)'
set ylabel 'σ (barn)'
set label 1 '148 keV 窄共振' at 0.25,0.55 tc rgb '#374151'
set arrow 1 from 0.26,0.50 to 0.148,0.10 lc rgb '#6b7280' head
plot 'docs/group-meeting/data/energy.csv' every ::1 using 1:3 with lines lw 2.4 lc rgb '#185b80' title 'Tentori–Belloni 模型'
unset label 1
unset arrow 1
set title 'Maxwellian 反应率    原始标量接口' font ',19'
set key bottom right opaque nobox
set xrange [10:500]
set yrange [1e-28:1e-21]
set logscale y
set format y '10^{%L}'
set xlabel 'kT (keV)'
set ylabel '〈σv〉 (m^3/s)'
plot 'docs/group-meeting/data/reactivity.csv' every ::1 using 1:2 with lines lw 2.5 lc rgb '#185b80' title '直接积分', \
     '' every ::1 using 1:3 with lines lw 2 dt 2 lc rgb '#d0712c' title '快速近似'
unset logscale y
set format y '%g'
set title '两条计算路径的差异    不是实验误差' font ',19'
set yrange [-2.4:2.2]
set ylabel '(快速 / 积分 − 1) (%)'
set key off
set arrow 2 from 70,graph 0 to 70,graph 1 nohead dt 2 lc rgb '#9ca3af'
set label 2 '70 keV 分支切换' at 85,1.6 tc rgb '#374151'
plot 'docs/group-meeting/data/reactivity.csv' every ::1 using 1:($4*100) with lines lw 2.4 lc rgb '#185b80', \
     0 with lines lw 1 lc rgb '#9ca3af'
unset multiplot
