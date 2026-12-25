
      real, parameter :: dx = 2000.         ! grid spacing [m]
      integer :: i,j

      do j=1-bf,ny+bf
        do i=1-bf,nx+bf
          xr(i,j) = dx*( i+iSW_corn-0.5 )
          yr(i,j) = dx*( j+jSW_corn-0.5 )
          pm(i,j) = 1./dx
          pn(i,j) = 1./dx
          f(i,j)  = 3.5e-5                  ! 14 N
          h(i,j)  = 200.
          rmask(i,j) = 1.
        enddo
      enddo
