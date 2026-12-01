# CEF.jl point-charge model: Yb3+
# View with:  gnuplot -persist /Users/ahernandez/Documents/GitHub/CEF.jl/examples/hexagonal_yb_pcm.gp   or, inside gnuplot:  load '/Users/ahernandez/Documents/GitHub/CEF.jl/examples/hexagonal_yb_pcm.gp'
$ion << EOD
0 0 0
EOD
$charges << EOD
0.0 0.0 4.0 -0.2
0.0 0.0 -4.0 -0.2
3.46 0.0 0.0 0.1
1.7300000000000004 2.9964478970941575 0.0 0.1
-1.7299999999999993 2.996447897094158 0.0 0.1
-3.46 4.237277925049842e-16 0.0 0.1
-1.7300000000000015 -2.996447897094157 0.0 0.1
1.7300000000000004 -2.9964478970941575 0.0 0.1
EOD
$lattice << EOD
0 0 0 1.0 0.0 0.0
0 0 0 0.0 1.0 0.0
0 0 0 0.0 0.0 1.0
EOD
set title 'Point-charge model: Yb3+'
set xlabel 'x (Å)'; set ylabel 'y (Å)'; set zlabel 'z (Å)'
set view equal xyz
set ticslevel 0
set palette defined (-1 'blue', 0 'grey90', 1 'red')
set cbrange [-0.2:0.2]
set cblabel 'Z (|e|)'
splot $charges using (0):(0):(0):1:2:3 with vectors nohead dt 3 lc rgb 'grey50' notitle, \
      $lattice every ::0::0 using 1:2:3:4:5:6 with vectors head filled lw 2 lc rgb 'red' title 'a', \
      $lattice every ::1::1 using 1:2:3:4:5:6 with vectors head filled lw 2 lc rgb 'dark-green' title 'b', \
      $lattice every ::2::2 using 1:2:3:4:5:6 with vectors head filled lw 2 lc rgb 'blue' title 'c', \
      $charges using 1:2:3:4 with points pt 7 ps 2 lc palette title 'point charges', \
      $ion using 1:2:3 with points pt 7 ps 3 lc rgb 'purple' title 'Yb3+'
