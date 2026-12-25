Water at rest beside land, non-hydrostatic (NHMG)
=================================================

A closed square basin with a round island, 200 m cells, uniform water of 16 C.
The bed slopes gently from 10 m at the island to 60 m, and the basin wall is a
step from 60 m of water to land cells of 10 m. The water level is +0.5 m
everywhere and nothing drives the water, so it must stay at rest. Land cells keep
zeta=0, as in every masked run: that is what the former formula took for a slope of
the water level at the shore.

  make COMPILER=gnu          (needs the NHMG library, see NHMG/)
  python check.py            (numpy and netCDF4; six hours on 2x2 tiles, a minute)

                          largest speed in six hours, m/s
                          island     wall
nh_land_closed=.true.     1e-12      3e-12     PASS   (allowed 1e-10)
nh_land_closed=.false.    0.5        0.6       FAIL

To see the former formula, copy src/nh_land_faces.opt here, set .false. in it and
compile again.

ini_slosh=.true. in param.opt starts stratified water with a tilted surface
instead. It is not a check with a known answer; use it to compare two runs which
differ only in land_depth: the depth of the land cells must not matter.
