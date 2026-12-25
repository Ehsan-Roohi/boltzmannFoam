seed 8123
dimension 2
global gridcut 0.0 nrho 1.69985e+19 fnum 5.43952e+13 comm/sort yes
boundary o ro p
create_box -0.6 1.304 0.0 1 -0.5 0.5
create_grid 238 125 1
species ar.species Ar
mixture gas Ar nrho 1.69985e+19 vstream 2624.0 0 0 temp 200.0
read_surf wedge.surf
surf_collide 1 diffuse 500.0 1.0
surf_modify all collide 1
collide vss gas ar.vss
collide_modify vremax 1000 yes
fix in emit/face gas xlo xhi yhi
create_particles gas n 0
stats 500
stats_style step cpu np ncoll nscoll
timestep 2e-06
run 2500
compute s surf all all n press shx shy fx fy etot
fix s ave/surf all 1 3000 3000 c_s[*]
dump s surf all 3000 surf.*.dat id v1x v1y v2x v2y f_s[*]
run 12000
