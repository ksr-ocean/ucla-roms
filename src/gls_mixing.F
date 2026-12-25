      module gls_mixing

      ! Vertical mixing from two prognostic equations, one for turbulent
      ! kinetic energy k ("tke") and one for its dissipation rate epsilon
      ! ("gls"), with the stability functions A of Canuto et al. (2001).
      !
      ! INFO:  ![
      ! tke and gls live at w-points, k=0 (bed) and k=nz (surface)
      ! included. There is one step of size dt per baroclinic step, after
      ! the last call to omega and before step3d_t:
      !   - shear        from u,v at n+1/2 (nrhs) and Hz at n+1
      !   - bvf          at n+1/2
      !   - fluxes       FlxU,FlxV,We,Wi at n+1/2, first-order upwind;
      !                  We explicit, Wi implicit
      !   - bed stress   from u,v at n+1 (nnew) and r_D of pre_step3d
      !   - Akv,Akt      of the previous step in production, buoyancy
      !                  flux and turbulent transport
      ! The tracer corrector uses the new Akt. Momentum uses the new Akv
      ! in the next baroclinic step.
      !
      ! Sinks are linear in the new value (Patankar), so tke and gls stay
      ! positive for any dt.
      !
      ! Switch and output choices are in gls_mixing.opt
      !]

#include "cppdefs.opt"

      use param
      use dimensions
      use scalars
      use grid
      use ocean_vars
      use coupling,       only: r_D
      use surf_flux,      only: sustr, svstr
      use mixing
      use nc_read_write
      use roms_read_write
      use roms_mpi
      use netcdf
      use mpi

      implicit none
      private

#include "gls_mixing.opt"

      real,public,allocatable,dimension(:,:,:) :: tke      ! k       [m^2/s^2]
      real,public,allocatable,dimension(:,:,:) :: gls      ! epsilon [m^2/s^3]

      real,allocatable,dimension(:,:,:) :: tke_new,gls_new
      real,allocatable,dimension(:,:)   :: shear2          ! (du/dz)^2+(dv/dz)^2
      real,allocatable,dimension(:,:)   :: src,loss        ! source, and sink rate [1/s]
      real,allocatable,dimension(:,:)   :: FC,WC,CF,DC     ! tri-diagonal system
      real,allocatable,dimension(:)     :: strs,fsrf,fbot  ! surface stress, wall fluxes

      ! Lower limits
      real,parameter :: tke_min = 1.0D-10
      real,parameter :: eps_min = 1.0D-12
      real,parameter :: Akv_min = 1.0D-4
      real,parameter :: Akt_min = 1.0D-5

      ! k-epsilon coefficients
      real,parameter :: ceps1 = 1.44D0                     ! shear production
      real,parameter :: ceps2 = 1.92D0                     ! dissipation
      real,parameter :: ceps3m=-0.62D0                     ! buoyancy, stable
      real,parameter :: ceps3p= 1.0D0                      ! buoyancy, unstable
      real,parameter :: sig_k = 1.0D0                      ! 1/Schmidt number of k
      real,parameter :: sig_e = 0.7692D0                   ! 1/Schmidt number of epsilon

      ! Galperin limit of the length scale. The value is 0.53 rounded to
      ! single precision, with which the scheme was validated.
      real,parameter :: galp  = 0.52999997138977051D0

      real,parameter :: zsrf_min = 0.01D0                  ! min. surface roughness [m]
      real,parameter :: zbot_min = 0.0001D0                ! min. bed roughness [m]
      real,parameter :: charnok  = 1400.D0                 ! roughness = charnok*ustar^2/g

      ! Canuto et al. (2001), model A
      real,parameter :: c1 =5.0D0,  c2 =0.8D0,  c3 =1.968D0
      real,parameter :: c4 =1.136D0,c6 =0.4D0
      real,parameter :: cb1=5.95D0, cb2=0.6D0,  cb3=1.0D0
      real,parameter :: cb4=0.0D0,  cb5=0.3333D0,cbb=0.72D0

      real,parameter :: a1 = 0.66666666667D0 - 0.5D0*c2
      real,parameter :: a2 = 1.0D0 - 0.5D0*c3
      real,parameter :: a3 = 1.0D0 - 0.5D0*c4
      real,parameter :: a5 = 0.5D0 - 0.5D0*c6
      real,parameter :: ab1= 1.0D0 - cb2
      real,parameter :: ab2= 1.0D0 - cb3
      real,parameter :: ab3= 2.0D0*(1.0D0 - cb4)
      real,parameter :: ab5= 2.0D0*cbb*(1.0D0 - cb5)
      real,parameter :: an = 0.5D0*c1
      real,parameter :: ant= cb1

      ! common denominator of both stability functions
      real,parameter :: d0 = 36.D0*an*an*an*ant*ant
      real,parameter :: d1 = 84.D0*a5*ab3*an*an*ant
     &                     + 36.D0*ab5*an*an*an*ant
      real,parameter :: d2 = 9.D0*(ab2*ab2-ab1*ab1)*an*an*an
     &                     - 12.D0*(a2*a2-3.D0*a3*a3)*an*ant*ant
      real,parameter :: d3 = 12.D0*a5*ab3*(a2*ab1-3.D0*a3*ab2)*an
     &                     + 12.D0*a5*ab3*(a3*a3-a2*a2)*ant
     &                     + 12.D0*ab5*(3.D0*a3*a3-a2*a2)*an*ant
      real,parameter :: d4 = 48.D0*a5*a5*ab3*ab3*an
     &                     + 36.D0*a5*ab3*ab5*an*an
      real,parameter :: d5 = 3.D0*(a2*a2-3.D0*a3*a3)
     &                           *(ab1*ab1-ab2*ab2)*an

      ! numerator, momentum
      real,parameter :: n0 = 36.D0*a1*an*an*ant*ant
      real,parameter :: n1 =-12.D0*a5*ab3*(ab1+ab2)*an*an
     &                     + 8.D0*a5*ab3*(6.D0*a1-a2-3.D0*a3)*an*ant
     &                     + 36.D0*a1*ab5*an*an*ant
      real,parameter :: n2 = 9.D0*a1*(ab2*ab2-ab1*ab1)*an*an

      ! numerator, tracers
      real,parameter :: nt0= 12.D0*ab3*an*an*an*ant
      real,parameter :: nt1= 12.D0*a5*ab3*ab3*an*an
      real,parameter :: nt2= 9.D0*a1*ab3*(ab1-ab2)*an*an
     &                     + (6.D0*a1*(a2-3.D0*a3)
     &                       -4.D0*(a2*a2-3.D0*a3*a3))*ab3*an*ant

      ! upper limit of the shear number as a function of alpha_n
      real,parameter :: lm0= d0*n0
      real,parameter :: lm1= d0*n1 + d1*n0
      real,parameter :: lm2= d1*n1 + d4*n0
      real,parameter :: lm3= d4*n1
      real,parameter :: lm4= d2*n0
      real,parameter :: lm5= d2*n1 + d3*n0
      real,parameter :: lm6= d3*n1

      ! stability function of momentum in the log layer, to the power 1/4
      real,parameter :: cm0=( (a2*a2-3.D0*a3*a3+3.D0*a1*an)
     &                       /(3.D0*an*an) )**0.25D0

      ! limits of alpha_n = (k/epsilon)^2*bvf
      real,parameter :: an_min=0.73D0*( 0.5D0*(-(d1+nt0)
     &        +sqrt((d1+nt0)**2-4.D0*d0*(d4+nt1)))/(d4+nt1) )
      real,parameter :: an_max=1.0D10

      public :: init_arrays_gls
      public :: gls_step
      public :: gls_columns
      public :: get_init_gls
      public :: def_rst_gls
      public :: wrt_rst_gls
      public :: def_his_gls
      public :: wrt_his_gls

      contains

! ----------------------------------------------------------------------
      subroutine init_arrays_gls  ![
      implicit none

      if (nz<3) call gls_stop('needs at least 3 layers')
#ifdef WEC
      call gls_stop('is not coupled to WEC')
#endif
#ifdef ANA_VMIX
      call gls_stop('replaces ANA_VMIX, please undefine that key')
#endif

      allocate( tke(GLOBAL_2D_ARRAY,0:nz) ); tke=tke_min
      allocate( gls(GLOBAL_2D_ARRAY,0:nz) ); gls=eps_min
      allocate( tke_new(nx,ny,0:nz) ); tke_new=tke_min
      allocate( gls_new(nx,ny,0:nz) ); gls_new=eps_min

      allocate( shear2(nx,0:nz) )
      allocate( src(nx,0:nz) )
      allocate( loss(nx,0:nz) )
      allocate( FC(nx,0:nz) )
      allocate( WC(nx,0:nz) )
      allocate( CF(nx,0:nz) )
      allocate( DC(nx,0:nz) )
      allocate( strs(nx) )
      allocate( fsrf(nx) )
      allocate( fbot(nx) )

      ! No constant background: k-epsilon has its own lower limits
      Akv=0.
      Akt=0.

      end subroutine init_arrays_gls  !]
! ----------------------------------------------------------------------
      subroutine gls_stop(text)  ![
      implicit none
      character(len=*),intent(in) :: text

      if (mynode==0) write(*,'(/1x,2A/)')
     &     '### ERROR: gls_mixing: k-epsilon ', text
      error stop

      end subroutine gls_stop  !]
! ----------------------------------------------------------------------
      subroutine gls_step  ![
      ! Advance tke and gls from n to n+1 and renew Akv,Akt
      implicit none

      ! pre_step3d computes r_D for 0:nx,0:ny only. The far side comes
      ! from the neighbor; outside the physical domain there is no drag.
      r_D(nx+1:nx+bf,:)=0.
      r_D(:,ny+1:ny+bf)=0.
# ifdef EXCHANGE
      call exchange_xxx(r_D)
# endif

      call gls_columns
      call gls_exchange
      call gls_check_state

      end subroutine gls_step  !]
! ----------------------------------------------------------------------
      subroutine gls_columns  ![
      ! All computations at the interior points, 1:nx,1:ny
      implicit none

      ! local
      integer :: i,j,k
      real :: cff,du,dv,bx,by,prod,buoy,invk,diss,km,lw,zbot

      zbot=max(Zob,zbot_min)

      do j=1,ny

        do k=1,nz-1
          do i=1,nx
            cff=1./(Hz(i,j,k)+Hz(i,j,k+1))
            du=cff*( u(i,j,k+1,nrhs)+u(i+1,j,k+1,nrhs)
     &              -u(i,j,k  ,nrhs)-u(i+1,j,k  ,nrhs) )
            dv=cff*( v(i,j,k+1,nrhs)+v(i,j+1,k+1,nrhs)
     &              -v(i,j,k  ,nrhs)-v(i,j+1,k  ,nrhs) )
            shear2(i,k)=du*du+dv*dv
          enddo
        enddo

        do i=1,nx
          strs(i)=sqrt( (0.5*(sustr(i,j)+sustr(i+1,j)))**2
     &                 +(0.5*(svstr(i,j)+svstr(i,j+1)))**2 )
        enddo

        ! Turbulent kinetic energy ----------------------------

        call gls_adv(j,tke,tke_new)

        do k=1,nz-1
          do i=1,nx
            prod= Akv(i,j,k)*shear2(i,k)
            buoy=-Akt(i,j,k)*bvf(i,j,k)
            invk=1./tke(i,j,k)
            loss(i,k)=max(gls(i,j,k),eps_min)*invk
            call patankar(prod,buoy,invk,src(i,k),loss(i,k))
          enddo
        enddo

        do i=1,nx
          bx=0.25*( (r_D(i-1,j)+r_D(i,j))*u(i  ,j,1,nnew)
     &             +(r_D(i,j)+r_D(i+1,j))*u(i+1,j,1,nnew) )
          by=0.25*( (r_D(i,j-1)+r_D(i,j))*v(i,j  ,1,nnew)
     &             +(r_D(i,j)+r_D(i,j+1))*v(i,j+1,1,nnew) )
          tke_new(i,j,0 )=max(tke_min,sqrt(bx**2+by**2)*(1./(cm0*cm0)))
          tke_new(i,j,nz)=max(tke_min,strs(i)*(1./(cm0*cm0)))
          fsrf(i)=0.
          fbot(i)=0.
        enddo

        call gls_solve(j,sig_k,tke_min,tke,tke_new)

        ! Dissipation rate ------------------------------------

        call gls_adv(j,gls,gls_new)

        do k=1,nz-1
          do i=1,nx
            invk=1./tke(i,j,k)
            cff=invk*gls(i,j,k)
            prod=(ceps1*cff)*Akv(i,j,k)*shear2(i,k)
            buoy=-Akt(i,j,k)*( (ceps3m*cff)*max(bvf(i,j,k),0.)
     &                        +(ceps3p*cff)*min(bvf(i,j,k),0.) )
            diss=max(gls(i,j,k),eps_min)
            loss(i,k)=ceps2*invk*diss
            call patankar(prod,buoy,1./gls(i,j,k),src(i,k),loss(i,k))
          enddo
        enddo

        ! Flux of epsilon through the two outermost rho-points from the
        ! log layer, where epsilon = cm0^3*k^1.5/(vonKar*distance)
        do i=1,nx
          km=0.5*(tke_new(i,j,nz-1)+tke_new(i,j,nz))
          lw=1./( vonKar*( 0.5*Hz(i,j,nz)
     &                    +max(zsrf_min,(charnok/g)*strs(i)) ) )
          gls_new(i,j,nz)=max(eps_min,cm0**3*lw*km**1.5)
          fsrf(i)=dt*(cm0**4*vonKar*sig_e*km**2*lw)

          km=0.5*(tke_new(i,j,1)+tke_new(i,j,0))
          lw=1./( vonKar*(0.5*Hz(i,j,1)+zbot) )
          gls_new(i,j,0)=max(eps_min,cm0**3*lw*tke_new(i,j,0)**1.5)
          fbot(i)=dt*(cm0**4*vonKar*sig_e*km**2*lw)
        enddo

        call gls_solve(j,sig_e,eps_min,gls,gls_new)

        call gls_diffusivity(j)   ! from here on Akv,Akt in row j are new

      enddo   ! <-- j

      ! Row j+1 needed the old values in row j, hence the copy
      do k=0,nz
        do j=1,ny
          do i=1,nx
            tke(i,j,k)=tke_new(i,j,k)
            gls(i,j,k)=gls_new(i,j,k)
          enddo
        enddo
      enddo

      end subroutine gls_columns  !]
! ----------------------------------------------------------------------
      elemental subroutine patankar(prod,buoy,invq,src,loss)  ![
      ! Explicit source when the sum is positive. Otherwise the buoyancy
      ! term is a sink and goes to the implicit side.
      implicit none
      real,intent(in)    :: prod,buoy,invq
      real,intent(out)   :: src
      real,intent(inout) :: loss

      if (prod+buoy>0.) then
        src=buoy+prod
      else
        src=prod
        loss=loss-invq*buoy
      endif

      end subroutine patankar  !]
! ----------------------------------------------------------------------
      subroutine gls_adv(j,q,qn)  ![
      ! Explicit first-order upwind advection of q in row j. The volume
      ! divergence is taken out, a constant q therefore stays constant.
      implicit none

      ! input/output
      integer,intent(in) :: j
      real,intent(in)    :: q(GLOBAL_2D_ARRAY,0:nz)
      real,intent(inout) :: qn(nx,ny,0:nz)
      ! local
      integer :: i,k
      real :: cff,xw,xe,ys,yn,wb,wt,fw,fe,fs,fn,fb,ft,q0

      do k=1,nz-1
        do i=1,nx
          q0=q(i,j,k)
          xw=0.5*(FlxU(i  ,j,k)+FlxU(i  ,j,k+1))
          xe=0.5*(FlxU(i+1,j,k)+FlxU(i+1,j,k+1))
          ys=0.5*(FlxV(i,j  ,k)+FlxV(i,j  ,k+1))
          yn=0.5*(FlxV(i,j+1,k)+FlxV(i,j+1,k+1))
# ifdef MASKING
          xw=xw*umask(i  ,j)
          xe=xe*umask(i+1,j)
          ys=ys*vmask(i,j  )
          yn=yn*vmask(i,j+1)
# endif
          fw=q(i-1,j,k)*max(xw,0.)+q0*min(xw,0.)
          fe=q0*max(xe,0.)+q(i+1,j,k)*min(xe,0.)
          fs=q(i,j-1,k)*max(ys,0.)+q0*min(ys,0.)
          fn=q0*max(yn,0.)+q(i,j+1,k)*min(yn,0.)

          wb=0.5*(We(i,j,k  )+We(i,j,k-1))
          wt=0.5*(We(i,j,k+1)+We(i,j,k  ))
          fb=q(i,j,k-1)*max(wb,0.)+q0*min(wb,0.)
          ft=q0*max(wt,0.)+q(i,j,k+1)*min(wt,0.)

          cff=dt*(2./(Hz(i,j,k)+Hz(i,j,k+1)))*pm(i,j)*pn(i,j)
          qn(i,j,k)=q0 -cff*(fe-fw+fn-fs)
     &                 +cff*q0*(xe-xw+yn-ys)
     &                 -cff*(ft-fb)
     &                 +cff*q0*0.5*(We(i,j,k+1)-We(i,j,k-1))
     &                 +cff*q0*0.5*(Wi(i,j,k+1)-Wi(i,j,k-1))
        enddo
      enddo

      end subroutine gls_adv  !]
! ----------------------------------------------------------------------
      subroutine gls_solve(j,sigma,qmin,q,qn)  ![
      ! Implicit turbulent transport, advection by Wi and sinks in row j.
      ! On input qn has the advected values at 1:nz-1 and the new wall
      ! values at 0 and nz.
      implicit none

      ! input/output
      integer,intent(in) :: j
      real,intent(in)    :: sigma,qmin
      real,intent(in)    :: q(GLOBAL_2D_ARRAY,0:nz)
      real,intent(inout) :: qn(nx,ny,0:nz)
      ! local
      integer :: i,k
      real :: cff,dual,diag,cup

      ! No turbulent transport through the outermost rho-points other
      ! than the wall fluxes fsrf,fbot
      do i=1,nx
        FC(i,1 )=0.
        FC(i,nz)=0.
      enddo
      do k=2,nz-1
        do i=1,nx
          FC(i,k)=0.5*dt*sigma*(Akv(i,j,k)+Akv(i,j,k-1))/Hz(i,j,k)
        enddo
      enddo
      do k=1,nz
        do i=1,nx
          WC(i,k)=0.5*dt*pm(i,j)*pn(i,j)*(Wi(i,j,k)+Wi(i,j,k-1))
        enddo
      enddo

      do k=1,nz-1
        do i=1,nx
          dual=0.5*(Hz(i,j,k)+Hz(i,j,k+1))
          DC(i,k)=dual*(qn(i,j,k)+dt*src(i,k))
        enddo
      enddo
      do i=1,nx                      ! inflow by Wi brings the old wall value
        DC(i,nz-1)=DC(i,nz-1)+fsrf(i)
        DC(i,nz-1)=DC(i,nz-1)-min(WC(i,nz),0.)*q(i,j,nz)
        DC(i,1   )=DC(i,1   )+fbot(i)
        DC(i,1   )=DC(i,1   )+max(WC(i,1 ),0.)*q(i,j,0 )
        CF(i,nz)=0.
        DC(i,nz)=0.
      enddo

      do k=nz-1,1,-1
        do i=1,nx
          dual=0.5*(Hz(i,j,k)+Hz(i,j,k+1))
          diag=dual*(1.+dt*loss(i,k)) +FC(i,k)+FC(i,k+1)
     &                    +max(WC(i,k+1),0.)-min(WC(i,k),0.)
          cup=FC(i,k+1)-min(WC(i,k+1),0.)
          cff=1./(diag-CF(i,k+1)*cup)
          CF(i,k)=cff*(FC(i,k)+max(WC(i,k),0.))
          DC(i,k)=cff*(DC(i,k)+cup*DC(i,k+1))
        enddo
      enddo

      ! The lower limit is not fed back into the substitution
      do i=1,nx
        qn(i,j,1)=max(DC(i,1),qmin)
      enddo
      do k=2,nz-1
        do i=1,nx
          DC(i,k)=DC(i,k)+CF(i,k)*DC(i,k-1)
          qn(i,j,k)=max(DC(i,k),qmin)
        enddo
      enddo

      end subroutine gls_solve  !]
! ----------------------------------------------------------------------
      subroutine gls_diffusivity(j)  ![
      ! Limit epsilon in stable stratification and compute Akv,Akt from
      ! the stability functions, row j
      implicit none

      ! input
      integer,intent(in) :: j
      ! local
      integer :: i,k
      real :: cff,cap,q0,e0,an2,am2,den

      do k=1,nz-1
        do i=1,nx
          q0=tke_new(i,j,k)
          cap=galp*sqrt(2.*q0)/sqrt(max(1.0D-14,bvf(i,j,k)))
          e0=max(gls_new(i,j,k),cm0**3*(1./cap)*q0**1.5)
          gls_new(i,j,k)=e0
          e0=max(e0,eps_min)

          cff=(q0/e0)**2
          an2=min(max(an_min,cff*bvf(i,j,k)),an_max)
          am2=min( cff*shear2(i,k),
     &             (lm0+lm1*an2+lm2*an2**2+lm3*an2**3)
     &            /(lm4+lm5*an2+lm6*an2**2) )
          den=d0+d1*an2+d2*am2+d3*an2*am2+d4*an2**2+d5*am2**2

          cff=q0**2/e0
          Akv(i,j,k)=max(cff*((n0 +n1 *an2+n2 *am2)/den),Akv_min)
          Akt(i,j,k)=max(cff*((nt0+nt1*an2+nt2*am2)/den),Akt_min)
# ifdef MASKING
          Akv(i,j,k)=Akv(i,j,k)*rmask(i,j)
          Akt(i,j,k)=Akt(i,j,k)*rmask(i,j)
# endif
        enddo
      enddo
      do i=1,nx
        Akv(i,j,nz)=max(1.5*Akv(i,j,nz-1)-0.5*Akv(i,j,nz-2),Akv_min)
        Akv(i,j,0 )=max(1.5*Akv(i,j,1   )-0.5*Akv(i,j,2   ),Akv_min)
        Akt(i,j,nz)=max(1.5*Akt(i,j,nz-1)-0.5*Akt(i,j,nz-2),Akt_min)
        Akt(i,j,0 )=max(1.5*Akt(i,j,1   )-0.5*Akt(i,j,2   ),Akt_min)
      enddo

      end subroutine gls_diffusivity  !]
! ----------------------------------------------------------------------
      subroutine gls_exchange  ![
      ! Zero gradient across the edges of the physical domain
      implicit none

      ! local
      integer :: i,j,k,ii,jj

      do k=0,nz
        do j=j0,j1
          jj=max(1,min(j,ny))
          do i=i0,i1
            ii=max(1,min(i,nx))
            if (i/=ii .or. j/=jj) then
              tke(i,j,k)=tke(ii,jj,k)
              gls(i,j,k)=gls(ii,jj,k)
              Akv(i,j,k)=Akv(ii,jj,k)
              Akt(i,j,k)=Akt(ii,jj,k)
            endif
          enddo
        enddo
      enddo
# ifdef EXCHANGE
      call exchange_xxx(tke,gls,Akv,Akt)
# endif

      end subroutine gls_exchange  !]
! ----------------------------------------------------------------------
      subroutine gls_check_state  ![
      ! End the run on all ranks when tke or gls is not positive and
      ! finite, or Akv or Akt is negative or not finite. "diag" does not
      ! look at these fields.
      implicit none

      ! local
      integer :: i,j,k,ierr,rank,first
      integer :: bad(3)

      bad=0
      do k=0,nz
        do j=1,ny
          do i=1,nx
            if ( bad(1)==0 .and.
# ifdef MASKING
     &           rmask(i,j)>0. .and.
# endif
     &           .not.( ispos(tke(i,j,k),1) .and. ispos(gls(i,j,k),1)
     &            .and. ispos(Akv(i,j,k),0) .and. ispos(Akt(i,j,k),0) )
     &         ) bad=(/i,j,k/)
          enddo
        enddo
      enddo

      rank=nsize
      if (bad(1)>0) rank=mynode
      call MPI_Allreduce(rank,first,1,MPI_INTEGER,MPI_MIN,
     &                   ocean_grid_comm,ierr)

      if (first<nsize) then
        if (mynode==first) then
          i=bad(1) ; j=bad(2) ; k=bad(3)
          write(*,'(/1x,A,I8,A,I5,A,2I6,I5)')
     &      '### ERROR: gls_mixing: invalid value at step',iic,
     &      ', rank',mynode,', global i,j and k:',
     &      iSW_corn+i,jSW_corn+j,k
          write(*,'(1x,A,4ES14.5/)') 'tke,gls,Akv,Akt =',
     &      tke(i,j,k),gls(i,j,k),Akv(i,j,k),Akt(i,j,k)
        endif
        may_day_flag=1
        diag_sync=.true.         ! all ranks know about may_day_flag
      endif

      end subroutine gls_check_state  !]
! ----------------------------------------------------------------------
      logical function ispos(q,least)  ![
      ! True for finite q>0 (least=1) or finite q>=0 (least=0). Works on
      ! the bits, because compilers may drop tests for NaN at -fp-model
      ! fast. Bits of positive reals increase with their value.
      implicit none
      real,intent(in)    :: q
      integer,intent(in) :: least
      integer(kind=8)    :: n

      n=transfer(q,n)
      ispos = n>=least .and. n<=transfer(huge(q),n)

      end function ispos  !]
! ----------------------------------------------------------------------
      subroutine get_init_gls(ncid,record)  ![
      ! Read the turbulent state from an initial or restart file.
      ! tke,gls missing:  start from the lower limits
      ! Akv,Akt missing:  start from zero
      ! An exact restart needs all four.
      implicit none

      ! inputs
      integer,intent(in) :: ncid,record
      ! local
      character(len=3),parameter :: vars(4)=(/'tke','gls','Akv','Akt'/)
      logical :: has(4)
      integer :: i,j,k,m,varid
      integer :: start(4)

      ! The boundary layer depths of an earlier KPP run must not act in
      ! the slope limits of the isoneutral advection
      if (allocated(hbls)) hbls=0.
      if (allocated(hbbl)) hbbl=0.

      do m=1,4
        has(m)=nf90_inq_varid(ncid,vars(m),varid)==nf90_noerr
      enddo
      if (has(1).neqv.has(2)) call gls_stop(
     &    'needs both tke and gls in the initial file, or none')
      if (has(3).neqv.has(4)) call gls_stop(
     &    'needs both Akv and Akt in the initial file, or none')

      if (mynode==0) then
        if (.not.has(1)) write(*,'(1x,2A)') 'WARNING: get_init_gls: ',
     &    'no tke,gls in the initial file, start from lower limits'
        if (.not.has(3)) write(*,'(1x,2A)') 'WARNING: get_init_gls: ',
     &    'no Akv,Akt in the initial file, start from zero'
      endif
#ifdef EXACT_RESTART
      if (forw_start==1 .and. .not.all(has)) then
        if (mynode==0) write(*,'(1x,2A)') 'WARNING: get_init_gls: ',
     &    'NOT an exact restart, proceeding with forward step'
        forw_start=ntstart
        iic=0                  ! see get_init
      endif
#endif

      start=(/1,1,1,record/)
      if (has(1)) then
        call ncread(ncid,'tke',tke(i0:i1,j0:j1,:),start)
        call ncread(ncid,'gls',gls(i0:i1,j0:j1,:),start)
# ifdef MASKING
        ! Land is part of the column solver, which divides by tke,gls
        do k=0,nz
          do j=j0,j1
            do i=i0,i1
              if (rmask(i,j)<=0.) then
                if (.not.ispos(tke(i,j,k),1)) tke(i,j,k)=tke_min
                if (.not.ispos(gls(i,j,k),1)) gls(i,j,k)=eps_min
              endif
            enddo
          enddo
        enddo
# endif
      endif
      if (has(3)) then
        call ncread(ncid,'Akv',Akv(i0:i1,j0:j1,:),start)
        call ncread(ncid,'Akt',Akt(i0:i1,j0:j1,:),start)
      endif
# ifdef EXCHANGE
      call exchange_xxx(tke,gls,Akv,Akt)
# endif
      call gls_check_state

      end subroutine get_init_gls  !]
! ----------------------------------------------------------------------
      subroutine def_rst_gls(ncid)  ![
      ! Define the variables of the restart file
      implicit none
      integer,intent(in) :: ncid

      call def_w(ncid,'tke','turbulent kinetic energy',
     &                      'meter2 second-2',nf90_double)
      call def_w(ncid,'gls','dissipation rate of tke',
     &                      'meter2 second-3',nf90_double)
      call def_w(ncid,'Akv','vertical viscosity coefficient',
     &                      'meter2 second-1',nf90_double)
      call def_w(ncid,'Akt','vertical tracer conductivity coefficient',
     &                      'meter2 second-1',nf90_double)

      end subroutine def_rst_gls  !]
! ----------------------------------------------------------------------
      subroutine def_w(ncid,name,long_name,units,prec)  ![
      ! Define one variable at w-points
      implicit none
      integer,intent(in)          :: ncid
      character(len=*),intent(in) :: name,long_name,units
      integer,intent(in),optional :: prec      ! default as in nccreate
      ! local
      integer :: varid,ierr

      varid=nccreate(ncid,name,(/dn_xr,dn_yr,dn_zw,dn_tm/),
     &                         (/xi_rho,eta_rho,nz+1,0/),prec)
      ierr=nf90_put_att(ncid,varid,'long_name',long_name)
      ierr=nf90_put_att(ncid,varid,'units',units)

      end subroutine def_w  !]
! ----------------------------------------------------------------------
      subroutine wrt_rst_gls(ncid,record)  ![
      implicit none
      integer,intent(in) :: ncid,record
      ! local
      integer :: start(4)

      start=(/1,1,1,record/)
      call ncwrite(ncid,'tke',tke(i0:i1,j0:j1,:),start)
      call ncwrite(ncid,'gls',gls(i0:i1,j0:j1,:),start)
      call ncwrite(ncid,'Akv',Akv(i0:i1,j0:j1,:),start)
      call ncwrite(ncid,'Akt',Akt(i0:i1,j0:j1,:),start)

      end subroutine wrt_rst_gls  !]
! ----------------------------------------------------------------------
      subroutine def_his_gls(ncid)  ![
      ! Define the variables of the history file
      implicit none
      integer,intent(in) :: ncid

      if (wrt_tke) call def_w(ncid,'tke','turbulent kinetic energy',
     &                                   'meter2 second-2')
      if (wrt_gls) call def_w(ncid,'gls','dissipation rate of tke',
     &                                   'meter2 second-3')
      if (wrt_Lscale) call def_w(ncid,'Lscale',
     &                      'turbulent length scale','meter')

      end subroutine def_his_gls  !]
! ----------------------------------------------------------------------
      subroutine wrt_his_gls(ncid,start)  ![
      implicit none
      integer,intent(in)              :: ncid
      integer,dimension(:),intent(in) :: start
      ! local
      integer :: k
      real,dimension(:,:,:),allocatable :: Lscale

      if (wrt_tke) call ncwrite(ncid,'tke',tke(i0:i1,j0:j1,:),start)
      if (wrt_gls) call ncwrite(ncid,'gls',gls(i0:i1,j0:j1,:),start)
      if (wrt_Lscale) then
        allocate( Lscale(i0:i1,j0:j1,0:nz) )
        Lscale(:,:,0 )=0.
        Lscale(:,:,nz)=0.
        do k=1,nz-1
          Lscale(:,:,k)=cm0**3*tke(i0:i1,j0:j1,k)**1.5
     &                        /max(gls(i0:i1,j0:j1,k),eps_min)
# ifdef MASKING
     &                        *rmask(i0:i1,j0:j1)
# endif
        enddo
        call ncwrite(ncid,'Lscale',Lscale,start)
        deallocate( Lscale )
      endif

      end subroutine wrt_his_gls  !]
! ----------------------------------------------------------------------
      end module gls_mixing
