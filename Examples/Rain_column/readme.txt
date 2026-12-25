Rain on a water column
======================

A horizontally uniform column, 200 m deep, at 14 N, with a wind of 4 m/s and
some heat loss, mixed by KPP for two days. It tests the surface buoyancy flux
and the nonlocal transport of KPP when fresh water enters as volume (swflx).

Five runs: rain of 3 cm/day, no water, evaporation of 3 cm/day, and the rain
and the evaporation once more without water, replaced by the salt flux -S*W and
the heat flux W*(Tair-T), which change the top cell in the same way. Mixing must
not depend on which of the two forms is used, rain must make the KPP layer
shallower and evaporation must make it deeper.

  make COMPILER=gnu
  python check.py            (numpy and netCDF4; writes run_*/, half a minute)

It writes the forcing files, runs the cases and ends with PASS or FAIL. The two
forms may differ by twice the depth of the water added times the largest salinity
gradient, because the water lifts the levels and the fluxes do not.

                          KPP depth, mean of day 2       largest difference
                          rain   no water  evaporation   rain     evaporation
kpp_fresh_water=.true.     9.6 m   39.8 m    56.1 m      0.0005     0.0003    PASS
kpp_fresh_water=.false.    3.4 m   39.6 m    52.6 m      0.0088     0.0163    FAIL
allowed                                                  0.0018     0.0007

In the rain case the former formula mixes the upper 10 m more strongly (4 m below
the surface Akt is 3.8e-3 instead of 2.2e-3 m2/s) although its KPP depth is smaller.

To see the former formula, copy src/kpp_fresh_water.opt here, set .false. in it
and compile again.

thermocline=.true. in param.opt starts from a 40 m mixed layer over a sharp
thermocline. The former formula then mixes the rain down to 41.6 m instead of
11.4 m. In that case the check of the evaporation fails also with the fix
(0.013, allowed 0.005): the layer reaches the next level 2 h later when water
leaves than when salt enters.
