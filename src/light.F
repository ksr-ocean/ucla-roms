#include "cppdefs.opt"

      module light

      ! Fraction of the shortwave radiation that reaches a depth.
      ! The same for KPP and k-epsilon, see light.opt:
      !
      ! light_type : Paulson and Simpson (1977), one Jerlov type
      ! light_blend: the same, turbid on shelves and clear offshore
      ! light_chl  : two bands of Ohlmann (2003, J. Climate 16, Table 1a;
      !              above 3 mg/m3 as in the ocean model POP), from the
      !              surface chlorophyll in the forcing files. They hold
      !              74 to 92 % of the flux. The rest is infrared,
      !              absorbed with a length of 0.35 m.
      !
      ! output: swr_frac (in "mixing")

      use param
      use dimensions
      use mixing
      use gls_mixing, only: gls_on,gls_jwt
      use ocean_vars
      use grid, only: h
      use roms_mpi
      use roms_read_write
      use scalars

      implicit none
      private

      integer,parameter :: light_type=1, light_blend=2, light_chl=3
#include "light.opt"

      real,allocatable,dimension(:,:) :: chl        ! [mg/m3]
      real,allocatable,dimension(:)   :: swdk1,swdk2,swdk3
      real,allocatable,dimension(:)   :: attn1,attn2
      logical :: init_done=.false.
      real,parameter :: attn3=-1./0.35              ! infrared

      ! Jerlov types I, IA, IB, II, III
      real,parameter,dimension(5) :: mu1=(/ 0.35,0.6,1.0,1.5,1.4 /)
      real,parameter,dimension(5) :: mu2=(/ 23.0,20.0,17.0,14.0,7.9 /)
      real,parameter,dimension(5) :: r1 =(/ 0.58,0.62,0.67,0.77,0.78 /)

      ! Chlorophyll [mg/m3], fractions and attenuation [1/m] of two bands
      integer,parameter :: nchl=31
      real,parameter,dimension(nchl) :: chl_t = (/
     &  0.001,0.005,0.01,0.02,0.03,0.05,0.10,
     &  0.15,0.20,0.25,0.30,0.35,0.40,0.45,
     &  0.50,0.60,0.70,0.80,0.90,1.00,1.50,
     &  2.00,2.50,3.00,4.00,5.00,6.00,7.00,
     &  8.00,9.00,10.00 /)
      real,parameter,dimension(nchl) :: a1_t = (/
     &  0.4421,0.4451,0.4488,0.4563,0.4622,0.4715,0.4877,
     &  0.4993,0.5084,0.5159,0.5223,0.5278,0.5326,0.5369,
     &  0.5408,0.5474,0.5529,0.5576,0.5615,0.5649,0.5757,
     &  0.5802,0.5808,0.5788,0.56965,0.55638,0.54091,0.52442,
     &  0.50766,0.49110,0.47505 /)
      real,parameter,dimension(nchl) :: a2_t = (/
     &  0.2981,0.2963,0.2940,0.2894,0.2858,0.2800,0.2703,
     &  0.2628,0.2571,0.2523,0.2481,0.2444,0.2411,0.2382,
     &  0.2356,0.2309,0.2269,0.2235,0.2206,0.2181,0.2106,
     &  0.2089,0.2113,0.2167,0.23357,0.25504,0.27829,0.30274,
     &  0.32698,0.35056,0.37303 /)
      real,parameter,dimension(nchl) :: b1_t = (/
     &  0.0287,0.0301,0.0319,0.0355,0.0384,0.0434,0.0532,
     &  0.0612,0.0681,0.0743,0.0800,0.0853,0.0902,0.0949,
     &  0.0993,0.1077,0.1154,0.1227,0.1294,0.1359,0.1640,
     &  0.1876,0.2082,0.2264,0.25808,0.28498,0.30844,0.32932,
     &  0.34817,0.36540,0.38132 /)
      real,parameter,dimension(nchl) :: b2_t = (/
     &  0.3192,0.3243,0.3306,0.3433,0.3537,0.3705,0.4031,
     &  0.4262,0.4456,0.4621,0.4763,0.4889,0.4999,0.5100,
     &  0.5191,0.5347,0.5477,0.5588,0.5682,0.5764,0.6042,
     &  0.6206,0.6324,0.6425,0.66172,0.68144,0.70086,0.72144,
     &  0.74178,0.76190,0.78155 /)

      public light_fraction

      contains

! ----------------------------------------------------------------------
      subroutine light_fraction(first)  ![
      implicit none
      logical,intent(in) :: first     ! .true.: at the start of the run

      ! local
      integer :: i,j,k,n,jwt
      real    :: wj,c,w

      if (light_scheme==light_type.and..not.first) return
      if (.not.init_done) call init_light
      if (light_scheme==light_chl) then
        if (first) return                      ! no forcing data yet
        call set_frc_data(nc_chl,chl,'r')
      endif

      do j=1,ny
        swdk3=0.
        if (light_scheme==light_type) then
          jwt=light_jwt
          if (gls_on) jwt=gls_jwt
          swdk1=r1(jwt)
          swdk2=1.-r1(jwt)
          attn1=-1./mu1(jwt)
          attn2=-1./mu2(jwt)
        elseif (light_scheme==light_blend) then
          do i=1,nx
            wj=(h(i,j)-light_hcoast)/(light_hopen-light_hcoast)
            wj=min(1.,max(0.,wj))
            swdk1(i)=wj*r1(1)+(1.-wj)*r1(5)
            swdk2(i)=1.-swdk1(i)
            attn1(i)=-1./(wj*mu1(1)+(1.-wj)*mu1(5))
            attn2(i)=-1./(wj*mu2(1)+(1.-wj)*mu2(5))
          enddo
        else
          do i=1,nx
            c=min(chl_t(nchl),max(chl_t(1),chl(i,j)))
            n=1
            do while (n<nchl-1.and.c>chl_t(n+1))
              n=n+1
            enddo
            w=(c-chl_t(n))/(chl_t(n+1)-chl_t(n))
            swdk1(i)=(1.-w)*a1_t(n)+w*a1_t(n+1)
            swdk2(i)=(1.-w)*a2_t(n)+w*a2_t(n+1)
            attn1(i)=-((1.-w)*b1_t(n)+w*b1_t(n+1))
            attn2(i)=-((1.-w)*b2_t(n)+w*b2_t(n+1))
            swdk3(i)=1.-swdk1(i)-swdk2(i)
          enddo
        endif

        swr_frac(1:nx,j,nz)=1.
        do k=nz,1,-1
          do i=1,nx
            swdk1(i)=swdk1(i)*decay(attn1(i)*Hz(i,j,k))
            swdk2(i)=swdk2(i)*decay(attn2(i)*Hz(i,j,k))
          enddo
          if (light_scheme==light_chl) then
            do i=1,nx
              swdk3(i)=swdk3(i)*decay(attn3*Hz(i,j,k))
            enddo
          endif
          do i=1,nx
            swr_frac(i,j,k-1)=swdk1(i)+swdk2(i)+swdk3(i)
          enddo
        enddo
      enddo

      call exchange_xxx(swr_frac)

      end subroutine light_fraction  !]
! ----------------------------------------------------------------------
      function decay(x)  ![
      implicit none
      real,intent(in) :: x
      real :: decay

      if (x > -20.) then               ! this logic to avoid computing
        decay=exp(x)                   ! exponent for a very large
      else                             ! argument
        decay=0.
      endif

      end function decay  !]
! ----------------------------------------------------------------------
      subroutine init_light  ![
      implicit none

      allocate( swdk1(nx),swdk2(nx),swdk3(nx),attn1(nx),attn2(nx) )
      if (light_scheme==light_chl) then
        allocate( chl(GLOBAL_2D_ARRAY) )
        chl=0.
        allocate( nc_chl%vdata(GLOBAL_2D_ARRAY,2) )
      endif
      if (mynode==0) then
        if (light_scheme==light_blend) write(*,'(/1x,A,2F7.1,A)')
     &    'light: Jerlov type III to I between',light_hcoast,
     &     light_hopen,' m depth'
        if (light_scheme==light_chl) write(*,'(/1x,A)')
     &    'light: Ohlmann (2003), from chlorophyll'
        if (light_scheme==light_type) write(*,'(/1x,A,I2)')
     &    'light: Jerlov type',merge(gls_jwt,light_jwt,gls_on)
      endif
      init_done=.true.

      end subroutine init_light  !]
! ----------------------------------------------------------------------
      end module light
