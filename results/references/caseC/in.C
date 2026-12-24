# The plate is a body of 1e-6 m on the reflecting boundary y = 0: SPARTA emits no
# molecules into cells that touch a surface, so none may lie at the inlet.
# Case C with hard spheres: cold nitrogen jet over a flat plate, non-uniform inflow
seed            71283
dimension       2
global          gridcut 0.0 nrho 7.0e21 fnum ${fnum}
boundary        o ro p
create_box      -0.002 0.018 0.0 0.008 -0.5 0.5
create_grid     200 80 1
species         n2.species N2
mixture         gas N2 nrho 7.0e21 vstream 725 60 0 temp 9.0
mixture         top N2 nrho 7.3063e21 vstream 719.5 166.4 0 temp 9.2473
read_surf       plate.surf type
group           strip surf type 1
group           wall surf type 2
surf_collide    1 specular
surf_collide    2 diffuse 300.0 1.0
surf_modify     strip collide 1
surf_modify     wall collide 2
collide         vss gas n2.vss
collide_modify  nearcp yes 16 vremax 0 no
fix             in emit/face/file gas xlo inflow.txt IN
fix             in2 emit/face top yhi
create_particles gas n 0
timestep        5.0e-8
stats           1000
stats_style     step cpu np ncoll nscoll
run             ${trans}
compute         g grid all all n nrho u v w
compute         t thermal/grid all all temp
compute         s surf wall all n shx shy etot press
fix             g ave/grid all 1 ${samp} ${samp} c_g[*] c_t[*] ave running
fix             s ave/surf wall 1 ${samp} ${samp} c_s[*] ave running
dump            g grid all ${samp} grid.*.dat id xc yc f_g[*]
dump            s surf wall ${samp} surf.*.dat id v1x v2x f_s[*]
run             ${total}
