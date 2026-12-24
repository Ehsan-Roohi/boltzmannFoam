# Case B with hard spheres on fine cells: Ma 4 nitrogen over a flat plate at 500 K
# The plate is a body of 1e-5 m on the reflecting boundary y = 0.
seed            90317
dimension       2
global          gridcut 0.0 nrho 1.0e20 fnum ${fnum}
boundary        o ro p
create_box      0.0 1.0 0.0 0.6 -0.5 0.5
create_grid     ${nx} ${ny} 1
species         n2.species N2
mixture         gas N2 nrho 1.0e20 vstream 1412.54 0 0 temp 300.0
read_surf       plate.surf type
group           front surf type 1
group           wall surf type 2
surf_collide    1 diffuse 500.0 1.0
surf_modify     all collide 1
collide         vss gas n2.vss
collide_modify  nearcp yes 16 vremax 1000 yes
fix             in emit/face gas xlo xhi yhi
create_particles gas n 0
timestep        ${dt}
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
