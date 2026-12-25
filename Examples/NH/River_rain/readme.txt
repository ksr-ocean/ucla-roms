A river, a pipe and rain fill a closed basin, non-hydrostatic (NHMG)
====================================================================

Basin of 10 km, 5 to 100 m deep, with a river channel in the south. For 40
minutes it receives 500 m3/s from a river, 200 m3/s from a pipe at the bed and
rain of 1.e-5 m/s. All water has the same temperature; river and pipe have the
salinity of the basin. So the volume must grow by exactly the water supplied,
and the salt by exactly what river and pipe bring.

  make COMPILER=gnu          (needs the NHMG library, see NHMG/)
  python check.py            (numpy and netCDF4; 2x2 tiles, less than a minute)

                               water gained     salinity off by
NH_IMPLICIT_FS                 exact            rain only       PASS
fast barotropic steps          exact            rain only       PASS
NH_IMPLICIT_FS as first added  nothing          up to 37        FAIL

With rain = 0. in param.opt temperature and salinity must stay uniform; the
check then asks for 1e-9. Remove NH_IMPLICIT_FS in cppdefs.opt to run with the
fast barotropic steps.
