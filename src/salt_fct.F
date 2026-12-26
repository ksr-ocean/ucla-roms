      module salt_fct

      ! Flux-corrected transport of salinity in the corrector step
      ! (Zalesak 1979). The third-order fluxes overshoot at the edge of a
      ! river plume, down to negative salinity. Here they are cut back
      ! towards first-order upwind fluxes, only where and as much as needed
      ! to make no new extremes:
      !
      !   A    = high-order flux - upwind flux of S at step n
      !   S_td = salinity after the upwind fluxes alone
      !   S_td is between the values of S(n) around it, and
      !   0<=C<=1 on every face is chosen such that the fluxes C*A keep S
      !   between the largest and smallest S(n) and S_td of the cell and
      !   its six neighbours.
      !
      ! The step has been done with the high-order fluxes already. What is
      ! added is the divergence of (1-C)*A, which is exactly 0 where nothing
      ! is limited. Both cells of a face use the same C, so salt is conserved.
      ! River water has its own salinity and is part of S_td.
      ! The upward flux by Wi follows in the implicit step, hence
      ! the thickness Hz_e=Hz+dt*pm*pn*(Wi(k)-Wi(k-1)) for S_td.

#include "cppdefs.opt"

      use param
      use advection, only: t_vadv_cor
      use diagnostics
      use dimensions
      use grid
      use mpi
      use ocean_vars
      use pipe_frc
      use river_frc
      use roms_mpi
      use scalars
      use tracers

      implicit none
      private

#include "salt_fct.opt"

      ! With salt_fct_box there is nothing to limit in a run without rivers
#ifdef ADV_ISONEUTRAL
      logical,parameter,public :: salt_fct_on=.false.
#else
      logical,parameter,public :: salt_fct_on=
     &              do_salt_fct.and.(river_source.or..not.salt_fct_box)
#endif

      real,allocatable,dimension(:,:,:) :: Ax,Ay,Az   ! high-order less upwind flux
      real,allocatable,dimension(:,:,:) :: Std        ! S after the upwind fluxes
      real,allocatable,dimension(:,:,:) :: Rp,Rm      ! part of the in- and outflow that fits the bounds
      real,allocatable,dimension(:,:)   :: act        ! 1 in the columns to limit
      real    :: nlimited=0.                          ! cells changed by more than 1e-6 since the last message
      integer :: nsteps=0
      logical :: init_done=.false.

      public store_salt_flux
      public limit_salt_flux
      public limit_salt_vflux

      contains

! ----------------------------------------------------------------------
      subroutine init_salt_fct  ![
      implicit none

      allocate( Ax(GLOBAL_2D_ARRAY,nz) )
      allocate( Ay(GLOBAL_2D_ARRAY,nz) )
      allocate( Az(GLOBAL_2D_ARRAY,0:nz) )
      allocate( Std(GLOBAL_2D_ARRAY,nz) )
      allocate( Rp(GLOBAL_2D_ARRAY,nz) )
      allocate( Rm(GLOBAL_2D_ARRAY,nz) )
      allocate( act(GLOBAL_2D_ARRAY) )
      Ax=0.
      Ay=0.
      Az=0.
      act=1.
      if (salt_fct_box) call set_boxes

      init_done=.true.

      end subroutine init_salt_fct  !]
! ----------------------------------------------------------------------
      subroutine set_boxes  ![
      ! act=1 within the radius of a river mouth
      implicit none

      ! local
      integer :: i,j,m,n,nall,ierr
      real    :: ig,jg
      real,dimension(nriv)            :: peak
      real,dimension(2)               :: lcount,gcount
      real,allocatable,dimension(:,:) :: mouth,all_mouths    ! x, y, radius
      integer,dimension(0:nnodes-1)   :: counts,offset

      call river_peak_flow(peak)
      n=count(ridx(i0:i1,j0:j1)>0)
      allocate( mouth(3,n) )
      n=0
      do j=j0,j1
        do i=i0,i1
          if (ridx(i,j)>0) then
            n=n+1
            mouth(1,n)=i+iSW_corn
            mouth(2,n)=j+jSW_corn
            mouth(3,n)=min(salt_fct_rmax,max(salt_fct_rmin,
     &             salt_fct_qscale*sqrt(max(peak(ridx(i,j)),0.))))
          endif
        enddo
      enddo

      ! A mouth reaches into the subdomains around it
      call MPI_Allgather(3*n,1,MPI_INTEGER,counts,1,MPI_INTEGER,
     &                   ocean_grid_comm,ierr)
      offset(0)=0
      do m=1,nnodes-1
        offset(m)=offset(m-1)+counts(m-1)
      enddo
      nall=sum(counts)/3
      allocate( all_mouths(3,nall) )
      call MPI_Allgatherv(mouth,3*n,MPI_DOUBLE_PRECISION,all_mouths,
     &                    counts,offset,MPI_DOUBLE_PRECISION,
     &                    ocean_grid_comm,ierr)

      act=0.
      do m=1,nall
        do j=1,ny
          jg=j+jSW_corn-all_mouths(2,m)
          do i=1,nx
            ig=i+iSW_corn-all_mouths(1,m)
            if (ig**2+jg**2<=all_mouths(3,m)**2) act(i,j)=1.
          enddo
        enddo
      enddo
      lcount(1)=sum(act(1:nx,1:ny)*rmask(1:nx,1:ny))
      lcount(2)=sum(rmask(1:nx,1:ny))
      call MPI_Reduce(lcount,gcount,2,MPI_DOUBLE_PRECISION,MPI_SUM,0,
     &                ocean_grid_comm,ierr)
      if (mynode==0) write(*,'(7x,A,I10,A,F7.3,A,I7,A)')
     &  'salt_fct: ',nint(gcount(1)),' columns, ',
     &  100.*gcount(1)/max(gcount(2),1.),' % of the sea, around',
     &  nall,' river mouth cells'

      ! The rows beyond a physical edge count as the cells next to them
      call exchange_xxx(act)
      if (west_bnd)  act(0,:)=act(1,:)
      if (east_bnd)  act(nx+1,:)=act(nx,:)
      if (south_bnd) act(:,0)=act(:,1)
      if (north_bnd) act(:,ny+1)=act(:,ny)

      end subroutine set_boxes  !]
! ----------------------------------------------------------------------
      subroutine store_salt_flux(FX,FE,k)  ![
      ! FX,FE: the horizontal high-order fluxes of level k. River fluxes
      ! are at faces to land. They are not limited.
      implicit none
      real,dimension(GLOBAL_2D_ARRAY),intent(in) :: FX,FE
      integer,intent(in) :: k

      ! local
      integer :: i,j

      if (.not.init_done) call init_salt_fct

      do j=1,ny
        do i=1,nx+1
          Ax(i,j,k)=umask(i,j)*(FX(i,j)
     &              -max(FlxU(i,j,k),0.)*t(i-1,j,k,nstp,isalt)
     &              -min(FlxU(i,j,k),0.)*t(i  ,j,k,nstp,isalt))
        enddo
      enddo
      do j=1,ny+1
        do i=1,nx
          Ay(i,j,k)=vmask(i,j)*(FE(i,j)
     &              -max(FlxV(i,j,k),0.)*t(i,j-1,k,nstp,isalt)
     &              -min(FlxV(i,j,k),0.)*t(i,j  ,k,nstp,isalt))
        enddo
      enddo

      end subroutine store_salt_flux  !]
! ----------------------------------------------------------------------
      subroutine limit_salt_flux  ![
      ! On entry t(nnew) is Hz*S after the horizontal high-order fluxes
      implicit none

      ! local
      integer :: i,j,k,p,ierr
      real :: dtA,Hze,upw,Smax,Smin,inflow,outflow,total
      real :: cw,ce,cs,cn
      real,dimension(1-bf:nx+bf,0:nz) :: FC

      do j=1,ny
        call t_vadv_cor(FC,j,isalt)
        do k=1,nz-1
          do i=1,nx
            Az(i,j,k)=rmask(i,j)*(FC(i,k)
     &                -max(We(i,j,k),0.)*t(i,j,k  ,nstp,isalt)
     &                -min(We(i,j,k),0.)*t(i,j,k+1,nstp,isalt))
          enddo
        enddo
      enddo

      ! S(n) where S_td is not needed: there it does not change the bounds
      do k=1,nz
        do j=1-bf,ny+bf
          do i=1-bf,nx+bf
            Std(i,j,k)=t(i,j,k,nstp,isalt)
          enddo
        enddo
        do j=1,ny
          do i=1,nx
            if (act(i,j)*rmask(i,j)>0.) then
              dtA=dt*pm(i,j)*pn(i,j)
              upw=0.
              if (k<nz) upw=max(We(i,j,k),0.)*t(i,j,k  ,nstp,isalt)
     &                     +min(We(i,j,k),0.)*t(i,j,k+1,nstp,isalt)
              if (k>1) upw=upw
     &               -max(We(i,j,k-1),0.)*t(i,j,k-1,nstp,isalt)
     &               -min(We(i,j,k-1),0.)*t(i,j,k  ,nstp,isalt)
              Std(i,j,k)=t(i,j,k,nnew,isalt)+dtA*(
     &              Ax(i+1,j,k)-Ax(i,j,k)+Ay(i,j+1,k)-Ay(i,j,k)-upw)
              if (pipe_source) then
                p=pipe_idx(i,j)
                if (p>0) Std(i,j,k)=Std(i,j,k)
     &              +dtA*pipe_flx(i,j)*pipe_prf(p,k)*pipe_trc(p,isalt)
              endif
              Std(i,j,k)=Std(i,j,k)/thickness(i,j,k,dtA)
            endif
          enddo
        enddo
      enddo
      call exchange_xxx(Std)

      Rp=1.
      Rm=1.
      do k=1,nz
        do j=1,ny
          do i=1,nx
            if (act(i,j)*rmask(i,j)>0.) then
              Smax=max(t(i,j,k,nstp,isalt),Std(i,j,k))
              Smin=min(t(i,j,k,nstp,isalt),Std(i,j,k))
              call widen(i-1,j,k)
              call widen(i+1,j,k)
              call widen(i,j-1,k)
              call widen(i,j+1,k)
              if (k>1)  call widen(i,j,k-1)
              if (k<nz) call widen(i,j,k+1)

              dtA=dt*pm(i,j)*pn(i,j)
              Hze=thickness(i,j,k,dtA)
              inflow =dtA*( max(Ax(i,j,k),0.)  -min(Ax(i+1,j,k),0.)
     &                     +max(Ay(i,j,k),0.)  -min(Ay(i,j+1,k),0.)
     &                     +max(Az(i,j,k-1),0.)-min(Az(i,j,k),0.) )
              outflow=dtA*( max(Ax(i+1,j,k),0.)-min(Ax(i,j,k),0.)
     &                     +max(Ay(i,j+1,k),0.)-min(Ay(i,j,k),0.)
     &                     +max(Az(i,j,k),0.)  -min(Az(i,j,k-1),0.) )
              if (inflow >0.) Rp(i,j,k)=min(1.,
     &                                 (Smax-Std(i,j,k))*Hze/inflow)
              if (outflow>0.) Rm(i,j,k)=min(1.,
     &                                 (Std(i,j,k)-Smin)*Hze/outflow)
            endif
          enddo
        enddo
      enddo
      call exchange_xxx(Rp,Rm)

      ! From here on A is the part to take out: (1-C)*A
      do k=1,nz
        do j=1,ny
          do i=1,nx+1
            Ax(i,j,k)=Ax(i,j,k)*act(i-1,j)*act(i,j)*(1.-ratio(
     &                 Ax(i,j,k),Rp(i-1,j,k),Rm(i-1,j,k),
     &                           Rp(i  ,j,k),Rm(i  ,j,k)))
          enddo
        enddo
        do j=1,ny+1
          do i=1,nx
            Ay(i,j,k)=Ay(i,j,k)*act(i,j-1)*act(i,j)*(1.-ratio(
     &                 Ay(i,j,k),Rp(i,j-1,k),Rm(i,j-1,k),
     &                           Rp(i,j  ,k),Rm(i,j  ,k)))
          enddo
        enddo
        if (k<nz) then
          do j=1,ny
            do i=1,nx
              Az(i,j,k)=Az(i,j,k)*act(i,j)*(1.-ratio(
     &                   Az(i,j,k),Rp(i,j,k  ),Rm(i,j,k  ),
     &                             Rp(i,j,k+1),Rm(i,j,k+1)))
            enddo
          enddo
        endif
      enddo

      do k=1,nz
        do j=1,ny
          do i=1,nx
            t(i,j,k,nnew,isalt)=t(i,j,k,nnew,isalt)
     &             +dt*pm(i,j)*pn(i,j)*( Ax(i+1,j,k)-Ax(i,j,k)
     &                                  +Ay(i,j+1,k)-Ay(i,j,k) )
            if (dt*pm(i,j)*pn(i,j)*( abs(Ax(i,j,k))+abs(Ax(i+1,j,k))
     &          +abs(Ay(i,j,k))+abs(Ay(i,j+1,k))+abs(Az(i,j,k-1))
     &          +abs(Az(i,j,k)) )>1.E-6*Hz(i,j,k)) nlimited=nlimited+1.
          enddo
        enddo
      enddo

      if (diag_trc.and.wrt_t_dia(isalt)) then
        do k=1,nz
          Tdiag(1:nx+1,1:ny,k,tmixx,td(isalt))=
     &      Tdiag(1:nx+1,1:ny,k,tmixx,td(isalt))-Ax(1:nx+1,1:ny,k)
          Tdiag(1:nx,1:ny+1,k,tmixy,td(isalt))=
     &      Tdiag(1:nx,1:ny+1,k,tmixy,td(isalt))-Ay(1:nx,1:ny+1,k)
        enddo
      endif

      nsteps=nsteps+1
      if (iic==ntstart.or.nsteps*dt>=86400.) then
        call MPI_Reduce(nlimited,total,1,MPI_DOUBLE_PRECISION,MPI_SUM,
     &                  0,ocean_grid_comm,ierr)
        if (mynode==0) write(*,'(7x,A,F12.1,A,I7,A)')
     &    'salt_fct: limited',total/nsteps,
     &    ' cells per step in',nsteps,' steps'
        nsteps=0
        nlimited=0.
      endif

      contains

        subroutine widen(ii,jj,kk)
        ! take a sea cell next to i,j,k into the bounds
        integer,intent(in) :: ii,jj,kk
        if (rmask(ii,jj)>0.) then
          Smax=max(Smax,t(ii,jj,kk,nstp,isalt),Std(ii,jj,kk))
          Smin=min(Smin,t(ii,jj,kk,nstp,isalt),Std(ii,jj,kk))
        endif
        end subroutine widen

      end subroutine limit_salt_flux  !]
! ----------------------------------------------------------------------
      real function thickness(i,j,k,dtA)  ![
      ! thickness before the implicit part of the vertical transport
      implicit none
      integer,intent(in) :: i,j,k
      real   ,intent(in) :: dtA

      thickness=max(0.2*Hz(i,j,k),
     &              Hz(i,j,k)+dtA*(Wi(i,j,k)-Wi(i,j,k-1)))

      end function thickness  !]
! ----------------------------------------------------------------------
      real function ratio(A,Rp1,Rm1,Rp2,Rm2)  ![
      ! C of the face between cells 1 and 2, A>0 is towards cell 2
      implicit none
      real,intent(in) :: A,Rp1,Rm1,Rp2,Rm2

      if (A>=0.) then
        ratio=min(Rm1,Rp2)
      else
        ratio=min(Rp1,Rm2)
      endif

      end function ratio  !]
! ----------------------------------------------------------------------
      subroutine limit_salt_vflux(FC,j)  ![
      ! take (1-C)*A out of the vertical high-order flux
      implicit none
      real,dimension(1-bf:nx+bf,0:nz),intent(inout) :: FC
      integer,intent(in) :: j

      ! local
      integer :: i,k

      do k=1,nz-1
        do i=1,nx
          FC(i,k)=FC(i,k)-Az(i,j,k)
        enddo
      enddo

      end subroutine limit_salt_vflux  !]
! ----------------------------------------------------------------------

      end module salt_fct
