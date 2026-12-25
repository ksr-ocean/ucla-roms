      module uv_up5

      ! Horizontal advective fluxes of u and v from six points.
      ! Between q(i) and q(i+1) the advected velocity is
      !   ( 37*(q(i)+q(i+1)) -8*(q(i-1)+q(i+2)) +q(i-2)+q(i+3) )/60
      ! which is centered and 6th order (upw=0.). With upw=1. the 5th
      ! difference is taken off on the upstream side. That leaves
      ! ( 2*q(i-2)-13*q(i-1)+47*q(i)+27*q(i+1)-3*q(i+2) )/60 (flux>0).
      ! As in uv_hadv_up3, the advecting flux is the arithmetic mean of
      ! the two adjacent face fluxes, and land points enter as zeros.
      !
      ! Predictor and corrector need the same centered part: a 4th-order
      ! predictor undoes part of the 5th-order dissipation.
      !
      ! Only fluxes with all six points inside the domain are set.
      ! Those next to an open or closed boundary (the first two on each
      ! side) keep the 4th/3rd-order values they come in with.

#include "cppdefs.opt"

      use dimensions
      use ocean_vars
      use scalars

      implicit none

      private

#include "uv_up5.opt"

      real,parameter :: r60 = 1./60.

      public :: uv_adv_up5
      public :: u_flux_up5
      public :: v_flux_up5

      contains

!----------------------------------------------------------------
      subroutine u_flux_up5(UFx,UFe,k,upw) ![
      ! Advective fluxes of u for 1 level

      ! Import/export
      real,dimension(GLOBAL_2D_ARRAY),intent(inout) :: UFx,UFe
      integer,intent(in) :: k
      real,   intent(in) :: upw   ! 1.: upstream-biased, 0.: centered
      ! local
      integer :: i,j,imin,imax,jmin,jmax
      real    :: cff

      ! UFx(i,j) is between u(i,j) and u(i+1,j)
      imin = 0; imax = nx
      if (west_bnd) imin = 3
      if (east_bnd) imax = nx-2

      do j=1,ny
        do i=imin,imax
          cff=FlxU(i,j,k)+FlxU(i+1,j,k)
          UFx(i,j)=0.5*cff*r60*(
     &                 37.*(u(i  ,j,k,nrhs)+u(i+1,j,k,nrhs))
     &                 -8.*(u(i-1,j,k,nrhs)+u(i+2,j,k,nrhs))
     &                    +(u(i-2,j,k,nrhs)+u(i+3,j,k,nrhs)) )
     &         -upw*0.5*abs(cff)*r60*(
     &                    (u(i+3,j,k,nrhs)-u(i-2,j,k,nrhs))
     &                -5.*(u(i+2,j,k,nrhs)-u(i-1,j,k,nrhs))
     &               +10.*(u(i+1,j,k,nrhs)-u(i  ,j,k,nrhs)) )
        enddo
      enddo

      ! UFe(i,j) is between u(i,j-1) and u(i,j)
      jmin = 1; jmax = ny+1
      if (south_bnd) jmin = 3
      if (north_bnd) jmax = ny-1

      do j=jmin,jmax
        do i=1,nx
          cff=FlxV(i,j,k)+FlxV(i-1,j,k)
          UFe(i,j)=0.5*cff*r60*(
     &                 37.*(u(i,j-1,k,nrhs)+u(i,j  ,k,nrhs))
     &                 -8.*(u(i,j-2,k,nrhs)+u(i,j+1,k,nrhs))
     &                    +(u(i,j-3,k,nrhs)+u(i,j+2,k,nrhs)) )
     &         -upw*0.5*abs(cff)*r60*(
     &                    (u(i,j+2,k,nrhs)-u(i,j-3,k,nrhs))
     &                -5.*(u(i,j+1,k,nrhs)-u(i,j-2,k,nrhs))
     &               +10.*(u(i,j  ,k,nrhs)-u(i,j-1,k,nrhs)) )
        enddo
      enddo

      end subroutine u_flux_up5 !]
!----------------------------------------------------------------
      subroutine v_flux_up5(VFx,VFe,k,upw) ![
      ! Advective fluxes of v for 1 level

      ! Import/export
      real,dimension(GLOBAL_2D_ARRAY),intent(inout) :: VFx,VFe
      integer,intent(in) :: k
      real,   intent(in) :: upw   ! 1.: upstream-biased, 0.: centered
      ! local
      integer :: i,j,imin,imax,jmin,jmax
      real    :: cff

      ! VFx(i,j) is between v(i-1,j) and v(i,j)
      imin = 1; imax = nx+1
      if (west_bnd) imin = 3
      if (east_bnd) imax = nx-1

      do j=1,ny
        do i=imin,imax
          cff=FlxU(i,j,k)+FlxU(i,j-1,k)
          VFx(i,j)=0.5*cff*r60*(
     &                 37.*(v(i-1,j,k,nrhs)+v(i  ,j,k,nrhs))
     &                 -8.*(v(i-2,j,k,nrhs)+v(i+1,j,k,nrhs))
     &                    +(v(i-3,j,k,nrhs)+v(i+2,j,k,nrhs)) )
     &         -upw*0.5*abs(cff)*r60*(
     &                    (v(i+2,j,k,nrhs)-v(i-3,j,k,nrhs))
     &                -5.*(v(i+1,j,k,nrhs)-v(i-2,j,k,nrhs))
     &               +10.*(v(i  ,j,k,nrhs)-v(i-1,j,k,nrhs)) )
        enddo
      enddo

      ! VFe(i,j) is between v(i,j) and v(i,j+1)
      jmin = 0; jmax = ny
      if (south_bnd) jmin = 3
      if (north_bnd) jmax = ny-2

      do j=jmin,jmax
        do i=1,nx
          cff=FlxV(i,j,k)+FlxV(i,j+1,k)
          VFe(i,j)=0.5*cff*r60*(
     &                 37.*(v(i,j  ,k,nrhs)+v(i,j+1,k,nrhs))
     &                 -8.*(v(i,j-1,k,nrhs)+v(i,j+2,k,nrhs))
     &                    +(v(i,j-2,k,nrhs)+v(i,j+3,k,nrhs)) )
     &         -upw*0.5*abs(cff)*r60*(
     &                    (v(i,j+3,k,nrhs)-v(i,j-2,k,nrhs))
     &                -5.*(v(i,j+2,k,nrhs)-v(i,j-1,k,nrhs))
     &               +10.*(v(i,j+1,k,nrhs)-v(i,j  ,k,nrhs)) )
        enddo
      enddo

      end subroutine v_flux_up5 !]
!----------------------------------------------------------------
      end module uv_up5
