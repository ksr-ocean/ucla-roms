      ! Everything after the implicit none

      integer :: i,j
      real,parameter :: dx=1000.  ! grid size [m]

      do j=1-bf,ny+bf
        do i=1-bf,nx+bf
          xr(i,j)=dx*(iSW_corn+i-0.5)
          yr(i,j)=dx*(jSW_corn+j-0.5)
          pm(i,j)=1./dx
          pn(i,j)=1./dx
          h(i,j)=100.
          rmask(i,j)=1.
          f(i,j)=0.
          if (trim(adjustl(title))=='rotating') f(i,j)=1.0E-4
        enddo
      enddo
