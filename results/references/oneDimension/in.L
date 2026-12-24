seed            ${seed}
dimension       2
global          gridcut 0.0 nrho 2.5351e22 fnum ${fnum}
boundary        p s p
create_box      0 0.1 0.0 0.008 -0.5 0.5
create_grid     ${nx} ${ny} 1
species         ar.species Ar
mixture         gas Ar nrho 2.5351e22 vstream 0 0 0 temp 500.0
surf_collide    1 diffuse 500.0 1.0
surf_collide    2 diffuse 5000.0 1.0
bound_modify    ylo collide 1
bound_modify    yhi collide 2
collide         vss gas ar.vss
collide_modify  nearcp yes 16 vremax 0 no
variable        y internal 0
variable        t equal "(1+(31.6228-1)*v_y/0.008)^0.6666667"
variable        d equal "1/(1+(31.6228-1)*v_y/0.008)^0.6666667"
create_particles gas n 0 density d NULL y NULL temperature t NULL y NULL
timestep        ${dt}
run             ${trans}
compute         b boundary all press etot
fix             b ave/time 1 ${every} ${every} c_b[1] c_b[2] mode vector file wall.txt
stats           ${every}
run             ${total}
