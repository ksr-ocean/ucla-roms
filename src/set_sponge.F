#include "cppdefs.opt"

      subroutine set_sponge

!     Set sponge values near the open boundaries to reduce wave
!     trapping and provide a cleaner transition to the boundary data. 
!     The ramp is linear, or a cosine if sponge_cosine is set, and can be
!     limited where the grid spacing is small (see sponge.opt)
!     Extended ranges (filling the full buffer) are used to avoid mpi exchanges

      use dimensions
      use roms_mpi
      use mixing
      use scalars
      use grid, only: pm,pn
      use clm_nudge, only: do_clm_nudge,sponge_dif

      implicit none

#include "sponge.opt"

      integer :: i,j,isp,dist
      real :: courant
      real,dimension(:,:),allocatable  :: mult

      if (sponge_anomaly.and..not.(do_clm_nudge.and.bry_sponge))
     &  error stop 'sponge_anomaly needs do_clm_nudge and SPONGE'
      if (sponge_limit_anomaly.and..not.sponge_anomaly)
     &  error stop 'sponge_limit_anomaly needs sponge_anomaly'

      if (.not.bry_sponge) return

      sponge_size = sponge_width     ! Number of interior points in sponge layer (excludes buffer)

      isp = sponge_size+1

      if (mynode.eq.0) write(*,'(/1x,A,I3,A)')
     &  'Sponge layer = ',sponge_size,' interior grid points.'

      allocate(mult(1-bf:nx+bf,1-bf:ny+bf))

      ! find minimum distance to physical boundary
      do j=1-bf,ny+bf
        do i=1-bf,nx+bf
          dist = isp
          if (obc_west)  dist = min(dist,i+iSW_corn)
          if (obc_east)  dist = min(dist,gnx+1-i-iSW_corn)
          if (obc_south) dist = min(dist,j+jSW_corn)
          if (obc_north) dist = min(dist,gny+1-j-jSW_corn)
          mult(i,j) = float(isp-dist)/float(isp)
          if (sponge_cosine)
     &      mult(i,j) = 0.5+0.5*cos(pi*float(dist)/float(isp))
          if (sponge_max_courant > 0.) then
            courant = dt*v_sponge*(pm(i,j)**2+pn(i,j)**2)
            if (courant*mult(i,j) > sponge_max_courant)
     &        mult(i,j) = sponge_max_courant/courant
          endif
        enddo
      enddo

      do j=1-bf,ny+bf
        do i=1-bf,nx+bf
# ifdef UV_VIS2
          visc2_r(i,j)=visc2_r(i,j)+v_sponge*mult(i,j)
# endif
# ifdef TS_DIF2
          if (sponge_anomaly) then      ! T and S are mixed in clm_nudge
            diff2(i,j,isalt+1:)=diff2(i,j,isalt+1:)+v_sponge*mult(i,j)
          else
            diff2(i,j,:)=diff2(i,j,:)+v_sponge*mult(i,j)
          endif
# endif
        enddo
      enddo
      if (sponge_anomaly) then
        allocate(sponge_dif(1-bf:nx+bf,1-bf:ny+bf))
        sponge_dif=v_sponge*mult
      endif
      deallocate(mult)

# ifdef UV_VIS2
      ! viscosity at psi points
      do j=1,ny+1
        do i=1,nx+1
          visc2_p(i,j)= 0.25*(visc2_r(i,j)+visc2_r(i-1,j)
     &                      + visc2_r(i,j-1)+visc2_r(i-1,j-1))
        enddo
      enddo
# endif

      end subroutine set_sponge
