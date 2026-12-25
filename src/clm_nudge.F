      module clm_nudge

      ! Relaxes temperature and salinity to a climatology at the end of the
      ! tracer step:
      !
      !      t = (t + dt*rate*t_clm)/(1 + dt*rate)
      !
      ! This form is stable for every rate. t_clm is linear in time between
      ! two records of the input file.
      !
      ! Input: one file per subdomain, partitioned as the initial state, with
      !   clm_time(time)                             [s], origin as ocean_time
      !   nudg_rate(s_rho,eta_rho,xi_rho)            [1/s], 0: no relaxation
      !   temp,salt(time,s_rho,eta_rho,xi_rho)
      ! The model stops if it needs a time outside the records.
      !
      ! With sponge_anomaly (sponge.opt) the sponge at open edges mixes the
      ! departures of T and S from the same climatology.

#include "cppdefs.opt"

      use param
      use diagnostics
      use dimensions
      use grid
      use nc_read_write
      use mpi
      use netcdf
      use ocean_vars
      use roms_mpi
      use roms_read_write, only: insert_nodes
      use scalars
      use tracers, only: t,wrt_t_dia

      implicit none
      private

#include "clm_nudge.opt"
#include "sponge.opt"

      real,allocatable,dimension(:)         :: clm_time
      real,allocatable,dimension(:,:,:)     :: nudg_rate
      real,allocatable,dimension(:,:,:,:,:) :: t_clm    ! last index: record before and after
      integer            :: ncid,nrec
      integer            :: irec=0                      ! record in t_clm(:,:,:,:,1)
      real               :: wgt                         ! weight of record irec+1
      character(len=256) :: fname
      real,public,allocatable,dimension(:,:) :: sponge_dif  ! added mixing coefficient of T,S

      public init_clm_nudge
      public apply_clm_nudge

      contains

! ----------------------------------------------------------------------
      subroutine init_clm_nudge  ![
      implicit none

      ! local
      integer :: ierr,varid
      real,dimension(2) :: lrate,grate

      fname = clm_file
      call insert_nodes(fname)
      ierr=nf90_open(fname,nf90_nowrite,ncid)        ! stays open for later records
      if (ierr/=0) call handle_ierr(ierr,'clm_nudge: opening ',fname)

      if (dimlen('xi_rho')/=i1-i0+1 .or. dimlen('eta_rho')/=j1-j0+1
     &                              .or. dimlen('s_rho')/=nz) then
        print *, 'clm_nudge: ',trim(fname),
     &           ' does not have the size of this subdomain'
        call roms_abort('clm_nudge: dimensions')
      endif
      nrec=dimlen('time')
      if (nrec<2) call roms_abort('clm_nudge: need 2 records or more')

      allocate( clm_time(nrec) )
      allocate( nudg_rate(GLOBAL_2D_ARRAY,nz) )
      allocate( t_clm(GLOBAL_2D_ARRAY,nz,itemp:isalt,2) )
      nudg_rate=0.
      t_clm=0.

      call ncread(ncid,'clm_time',clm_time)
      if (.not.all(clm_time(2:nrec)>clm_time(1:nrec-1)))
     &  call roms_abort('clm_nudge: clm_time must increase')

      call ncread(ncid,'nudg_rate',nudg_rate(i0:i1,j0:j1,:))
      if (.not.all(nudg_rate>=0. .and. nudg_rate<1.))
     &  call roms_abort('clm_nudge: nudg_rate must be in the range 0 to 1')

      lrate(1)= maxval(nudg_rate(i0:i1,j0:j1,:))
      lrate(2)=-minval(nudg_rate(i0:i1,j0:j1,:))
      call MPI_Reduce(lrate,grate,2,MPI_DOUBLE_PRECISION,MPI_MAX,0,
     &                ocean_grid_comm,ierr)
      if (mynode==0) write(*,'(/7x,2A,I5,A/7x,A,2ES11.3)')
     &  'clm_nudge: ',clm_file,nrec,' records',
     &  'smallest and largest rate [1/s]:',-grate(2),grate(1)

      end subroutine init_clm_nudge  !]
! ----------------------------------------------------------------------
      integer function dimlen(dname)  ![
      implicit none
      character(len=*),intent(in) :: dname
      ! local
      integer :: ierr,dimid

      ierr=nf90_inq_dimid(ncid,dname,dimid)
      if (ierr/=0) call handle_ierr(ierr,'clm_nudge: dimension ',dname)
      ierr=nf90_inquire_dimension(ncid,dimid,len=dimlen)

      end function dimlen  !]
! ----------------------------------------------------------------------
      subroutine set_clm_records(tneed)  ![
      ! make irec and irec+1 the records around the time tneed
      implicit none
      real,intent(in) :: tneed

      ! local
      integer :: r,s

      if (tneed<clm_time(1).or.tneed>clm_time(nrec)) then
        if (mynode==0) print *, 'clm_nudge: time ',tneed,
     &    ' is outside clm_time ',clm_time(1),clm_time(nrec)
        call roms_abort('clm_nudge: no data for this time')
      endif

      r=max(irec,1)
      do while (tneed>clm_time(r+1))
        r=r+1
      enddo

      if (r/=irec) then
        do s=1,2
          if (s==1.and.r==irec+1.and.irec>0) then
            t_clm(:,:,:,:,1)=t_clm(:,:,:,:,2)
          else
            call ncread(ncid,'temp',t_clm(i0:i1,j0:j1,:,itemp,s),
     &                                              (/1,1,1,r+s-1/))
            call ncread(ncid,'salt',t_clm(i0:i1,j0:j1,:,isalt,s),
     &                                              (/1,1,1,r+s-1/))
            if (sponge_anomaly) call exchange_xxx(
     &                  t_clm(:,:,:,itemp,s),t_clm(:,:,:,isalt,s))
          endif
        enddo
        irec=r
        if (mynode==0) write(*,'(7x,A,2I6)')
     &    'clm_nudge: records',irec,irec+1
      endif

      wgt=(tneed-clm_time(irec))/(clm_time(irec+1)-clm_time(irec))

      end subroutine set_clm_records  !]
! ----------------------------------------------------------------------
      subroutine apply_clm_nudge  ![
      ! t(nnew) is at step n+1, the clock (time) still at step n
      implicit none

      ! local
      integer :: i,j,k,itrc
      real :: dtr,goal

      call set_clm_records(time+dt)

      do itrc=itemp,isalt
        if (sponge_anomaly) call mix_anomaly(itrc)
        if (itrc==itemp.and..not.nudge_temp) cycle
        if (itrc==isalt.and..not.nudge_salt) cycle
        do k=1,nz
          do j=j0,j1
            do i=i0,i1
              dtr=dt*nudg_rate(i,j,k)*rmask(i,j)
              if (dtr>0.) then
                goal=(1.-wgt)*t_clm(i,j,k,itrc,1)
     &                  +wgt *t_clm(i,j,k,itrc,2)
                t(i,j,k,nnew,itrc)=(t(i,j,k,nnew,itrc)+dtr*goal)
     &                                               /(1.+dtr)
              endif
            enddo
          enddo
        enddo
      enddo

      call exchange_xxx(t(:,:,:,nnew,itemp),t(:,:,:,nnew,isalt))

      end subroutine apply_clm_nudge  !]
! ----------------------------------------------------------------------
      subroutine mix_anomaly(itrc)  ![
      ! As t3dmix_dif2_s, for the departure from the climatology
      implicit none
      integer,intent(in) :: itrc

      ! local
      integer :: i,j,k
      real,dimension(GLOBAL_2D_ARRAY) :: q,SX,SE,FX,FE,mu,mv
      real :: jump

      ! Faces that carry a flux. The climatology has a gradient across a
      ! closed side even if the grid has no land there.
      mu=umask
      mv=vmask
      if (west_bnd)  mu(0,:)=0.
      if (east_bnd)  mu(nx+2,:)=0.
      if (south_bnd) mv(:,0)=0.
      if (north_bnd) mv(:,ny+2)=0.
      if (west_bnd .and..not.obc_west)  mu(1,:)=0.
      if (east_bnd .and..not.obc_east)  mu(nx+1,:)=0.
      if (south_bnd.and..not.obc_south) mv(:,1)=0.
      if (north_bnd.and..not.obc_north) mv(:,ny+1)=0.

      do k=1,nz
        q=t(:,:,k,nrhs,itrc)-( (1.-wgt)*t_clm(:,:,k,itrc,1)
     &                             +wgt *t_clm(:,:,k,itrc,2) )

        if (sponge_limit_anomaly) then
          do j=1,ny
            do i=0,nx+2
              SX(i,j)=0.
              if (mu(i,j)>0.) SX(i,j)=(q(i,j)-q(i-1,j))
     &                               *0.5*(pm(i,j)+pm(i-1,j))
            enddo
          enddo
          do j=0,ny+2
            do i=1,nx
              SE(i,j)=0.
              if (mv(i,j)>0.) SE(i,j)=(q(i,j)-q(i,j-1))
     &                               *0.5*(pn(i,j)+pn(i,j-1))
            enddo
          enddo
        endif

        do j=1,ny
          do i=1,nx+1
            FX(i,j)=0.
            if (mu(i,j)>0.) then      ! the climatology may be unset on land
              jump=q(i,j)-q(i-1,j)
              if (sponge_limit_anomaly) jump=(SX(i,j)-common_slope(
     &          SX(i,j),SX(i-1,j),SX(i+1,j),mu(i-1,j),mu(i+1,j)))
     &                                 /(0.5*(pm(i,j)+pm(i-1,j)))
              FX(i,j)=0.25*(sponge_dif(i,j)+sponge_dif(i-1,j))
     &                 *pmon_u(i,j)*(Hz(i,j,k)+Hz(i-1,j,k))*jump
            endif
          enddo
        enddo
        do j=1,ny+1
          do i=1,nx
            FE(i,j)=0.
            if (mv(i,j)>0.) then
              jump=q(i,j)-q(i,j-1)
              if (sponge_limit_anomaly) jump=(SE(i,j)-common_slope(
     &          SE(i,j),SE(i,j-1),SE(i,j+1),mv(i,j-1),mv(i,j+1)))
     &                                 /(0.5*(pn(i,j)+pn(i,j-1)))
              FE(i,j)=0.25*(sponge_dif(i,j)+sponge_dif(i,j-1))
     &                 *pnom_v(i,j)*(Hz(i,j,k)+Hz(i,j-1,k))*jump
            endif
          enddo
        enddo

        if (diag_trc .and. wrt_t_dia(itrc) .and. calc_diag) then
          Tdiag(1:nx+1,1:ny,k,tmixx,td(itrc))=
     &      Tdiag(1:nx+1,1:ny,k,tmixx,td(itrc))-FX(1:nx+1,1:ny)
          Tdiag(1:nx,1:ny+1,k,tmixy,td(itrc))=
     &      Tdiag(1:nx,1:ny+1,k,tmixy,td(itrc))-FE(1:nx,1:ny+1)
        endif

        do j=1,ny
          do i=1,nx
            t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)+dt*pm(i,j)*pn(i,j)
     &                         *(FX(i+1,j)-FX(i,j)+FE(i,j+1)-FE(i,j))
     &                                                     /Hz(i,j,k)
          enddo
        enddo
      enddo

      end subroutine mix_anomaly  !]
! ----------------------------------------------------------------------
      real function common_slope(s,s1,s2,wet1,wet2)  ![
      ! The smallest of the slope s of a face and the slopes s1,s2 of its
      ! neighbours, or 0 if one has the other sign. A neighbour with
      ! wet=0 (land or outside) does not count.
      implicit none
      real,intent(in) :: s,s1,s2,wet1,wet2

      ! local
      real :: orient

      orient=sign(1.,s)
      common_slope=abs(s)
      if (wet1>0.) common_slope=min(common_slope,orient*s1)
      if (wet2>0.) common_slope=min(common_slope,orient*s2)
      common_slope=orient*max(0.,common_slope)

      end function common_slope  !]
! ----------------------------------------------------------------------

      end module clm_nudge
