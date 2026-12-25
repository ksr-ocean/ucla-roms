
      ! Warm fresh water over colder salty water, at rest

      integer :: i,j,k
      real    :: deep

#ifdef EXACT_RESTART
      forw_start=ntstart
#endif

      zeta = 0.
      ubar = 0.
      vbar = 0.
      u = 0.
      v = 0.
      do k=1,nz
        do j=1-bf,ny+bf
          do i=1-bf,nx+bf
            if (thermocline) then   ! 40 m mixed layer above it
              deep = min( 1., max( 0., (-40.-z_r(i,j,k))/60. ) )
              t(i,j,k,:,itemp) = 28.5-8.*deep
              t(i,j,k,:,isalt) = 33.+1.8*deep
            else                    ! weak stratification below 10 m
              deep = min( 1., max( 0., (-10.-z_r(i,j,k))/190. ) )
              t(i,j,k,:,itemp) = 28.5-deep
              t(i,j,k,:,isalt) = 33.+0.1*deep
            endif
          enddo
        enddo
      enddo
