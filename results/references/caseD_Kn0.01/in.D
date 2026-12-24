# Case D with hard spheres: argon, Ma 10, over a half cylinder; particles per cell about proportional to the density
seed            55117
dimension       2
global          gridcut 0.0 nrho ${n} fnum ${fnum}
boundary        o ro p
create_box      ${xlo} ${xhi} 0.0 ${yhi} -0.5 0.5
region          r2 cylinder z 0 0 ${r2} INF INF
region          r3 cylinder z 0 0 ${r3} INF INF
region          r4a cylinder z 0 0 ${r4} INF INF
region          front block -1.0 0.06 INF INF INF INF
region          r4 intersect 2 r4a front
region          r5a cylinder z 0 0 ${r5} INF INF
region          r5 intersect 2 r5a front
create_grid     ${nx} ${ny} 1 levels ${lev} region 2 r2 2 2 1 region 3 r3 2 2 1 region 4 r4 2 2 1 region 5 r5 2 2 1
species         ar.species Ar
mixture         gas Ar nrho ${n} vstream 2634.6 0 0 temp 200.0
read_surf       cyl.surf
surf_collide    1 diffuse 500.0 1.0
surf_modify     all collide 1
collide         vss gas ar.vss
collide_modify  nearcp yes 16 vremax 0 no
fix             in emit/face gas xlo xhi yhi
# The wake fills very slowly from nothing: start with the density, temperature and velocity that
# boltzmannFoam gives on the axis behind the cylinder, as smooth functions
variable        x internal 0
variable        y internal 0
variable        r equal "sqrt(v_x*v_x+v_y*v_y)/0.1524"
variable        in equal "(v_x>0)*(v_y<0.13)*(v_r>1)"
variable        d equal "1-v_in+v_in*(0.34+0.35*exp(-(v_r-1)/0.07)+0.035*(v_r-1))"
variable        t equal "1-v_in+v_in*(3+9.7*(1-exp(-(v_r-1)/0.7)))"
variable        u equal "2634.6*(1-v_in)+v_in*(v_r>1.5)*330*(v_r-1.5)"
variable        v equal 0
create_particles gas n 0 density d x y NULL temperature t x y NULL vstream u v v x y NULL
stats           500
stats_style     step cpu np ncoll nscoll
timestep        ${dt1}
run             ${trans}
write_restart   start.restart
timestep        ${dt2}
compute         g grid all all n nrho u v w
compute         t thermal/grid all all temp
compute         s surf all all n press shx shy fx fy etot
fix             g ave/grid all 1 ${samp} ${samp} c_g[*] c_t[*] ave running
fix             s ave/surf all 1 ${samp} ${samp} c_s[*] ave running
dump            g grid all ${samp} grid.*.dat id xlo ylo xhi yhi f_g[*]
dump            s surf all ${samp} surf.*.dat id v1x v1y v2x v2y f_s[*]
run             ${total}
