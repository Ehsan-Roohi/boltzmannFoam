# Case F with hard spheres: argon, U 1000 m/s, 100 K, over a flat-nosed cylinder; axisymmetric
seed            90211
dimension       2
global          gridcut 0.0 nrho 1.0e21 fnum ${fnum}
boundary        o ao p
create_box      0.0 0.04 0.0 0.03 -0.5 0.5
create_grid     200 150 1
global          weight cell radius
species         ar.species Ar
mixture         gas Ar nrho 1.0e21 vstream 1000 0 0 temp 100.0
read_surf       body.surf type
surf_collide    1 diffuse 300.0 1.0
surf_modify     all collide 1
collide         vss gas ar.vss
collide_modify  nearcp yes 16 vremax 0 no
fix             in emit/face gas xlo xhi yhi
create_particles gas n 0
timestep        5.0e-8
stats           1000
stats_style     step cpu np ncoll nscoll
run             ${trans}
write_restart   start.restart
compute         g grid all all n nrho u v w
compute         t thermal/grid all all temp
compute         s surf all all n press shx shy fx fy etot
fix             g ave/grid all 1 ${samp} ${samp} c_g[*] c_t[*] ave running
fix             s ave/surf all 1 ${samp} ${samp} c_s[*] ave running
dump            g grid all ${samp} grid.*.dat id xc yc f_g[*]
dump            s surf all ${samp} surf.*.dat id type v1x v1y v2x v2y f_s[*]
run             ${total}
