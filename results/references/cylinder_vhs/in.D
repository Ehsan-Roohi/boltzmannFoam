# Cylinder with variable hard spheres: argon, Ma 10, over a half cylinder; particles per cell about proportional to the density
seed            55117
dimension       2
global          gridcut 0.0 nrho ${n} fnum ${fnum}
boundary        o ro p
create_box      ${xlo} ${xhi} 0.0 ${yhi} -0.5 0.5
region          r2 cylinder z 0 0 ${r2} INF INF
region          r3 cylinder z 0 0 ${r3} INF INF
create_grid     ${nx} ${ny} 1 levels 3 region 2 r2 2 2 1 region 3 r3 2 2 1
balance_grid    rcb cell
species         ar.species Ar
mixture         gas Ar nrho ${n} vstream 2624.0 0 0 temp 200.0
read_surf       cyl.surf
surf_collide    1 diffuse 500.0 1.0
surf_modify     all collide 1
collide         vss gas ar.vss
collide_modify  nearcp yes 16 vremax 0 no
fix             in emit/face gas xlo xhi yhi
create_particles gas n 0
balance_grid    rcb part
stats           500
stats_style     step cpu np ncoll nscoll
timestep        ${dt1}
run             ${trans}
timestep        ${dt2}
compute         g grid all all n nrho u v w
compute         t thermal/grid all all temp
compute         s surf all all n press shx shy fx fy etot
fix             g ave/grid all 1 ${samp} ${samp} c_g[*] c_t[*] ave running
fix             s ave/surf all 1 ${samp} ${samp} c_s[*] ave running
dump            g grid all ${samp} grid.*.dat id xlo ylo xhi yhi f_g[*]
dump            s surf all ${samp} surf.*.dat id v1x v1y v2x v2y f_s[*]
run             ${total}
