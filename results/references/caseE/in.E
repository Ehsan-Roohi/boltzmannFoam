# The walls are a body of 1e-5 m on the reflecting boundaries y = 0 and z = 0:
# SPARTA emits no molecules into cells that touch a surface, so none may lie at the inlet.
# Case E of Scanlon et al. 2010 with hard spheres: 3-D hypersonic corner, N2 without rotation
seed            48271
dimension       3
global          gridcut 0.0 nrho 1.0e20 fnum ${fnum} temp 300.0
boundary        o ro ro
create_box      0 0.3 0.0 0.18 0.0 0.18
create_grid     60 36 36
species         n2.species N2
mixture         gas N2 nrho 1.0e20 vstream 2118.8 0 0 temp 300.0
read_surf       walls.surf type
group           strip surf type 1
group           wall surf type 2
surf_collide    1 diffuse 1000.0 1.0
surf_collide    2 diffuse 1000.0 1.0
surf_modify     strip collide 1
surf_modify     wall collide 2
collide         vss gas n2.vss
collide_modify  nearcp yes 16 vremax 1000 yes
fix             in emit/face gas xlo xhi yhi zhi
create_particles gas n 0
timestep        1.0e-6
stats           200
stats_style     step cpu np ncoll nscoll
run             ${trans}
write_restart   start.restart
compute         g grid all all n nrho u v w
compute         t thermal/grid all all temp
compute         s surf wall all n shx shy shz etot press
fix             g ave/grid all 1 ${samp} ${samp} c_g[*] c_t[*] ave running
fix             s ave/surf wall 1 ${samp} ${samp} c_s[*] ave running
dump            g grid all ${samp} grid.*.dat id xc yc zc f_g[*]
dump            s surf wall ${samp} surf.*.dat id v1x v1y v1z v2x v2y v2z v3x v3y v3z f_s[*]
run             ${total}
