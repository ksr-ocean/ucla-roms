
      ! A round island in a closed square basin, both of land cells.
      ! The bed slopes gently (0.02) from 10 m at the island to 60 m, so
      ! the basin wall is a step from 60 m of water to land_depth.

      real, parameter :: dx = 200.          ! grid spacing [m]
      real, parameter :: r_isl = 1200.      ! radius of the island [m]
      integer, parameter :: nwall = 4       ! width of the wall in cells
      integer :: i,j,ig,jg
      real    :: r

      do j=1-bf,ny+bf
        do i=1-bf,nx+bf
          ig = i + iSW_corn
          jg = j + jSW_corn
          xr(i,j) = dx*( ig-0.5-0.5*gnx )
          yr(i,j) = dx*( jg-0.5-0.5*gny )
          pm(i,j) = 1./dx
          pn(i,j) = 1./dx
          f(i,j)  = 8.e-5

          r = sqrt( xr(i,j)**2 + yr(i,j)**2 )
          if (r > r_isl .and. ig > nwall .and. ig <= gnx-nwall
     &                  .and. jg > nwall .and. jg <= gny-nwall) then
            rmask(i,j) = 1.
            h(i,j) = min( 60., 10.+0.02*(r-r_isl) )
          else
            rmask(i,j) = 0.
            h(i,j) = land_depth
          endif
        enddo
      enddo
