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

#include "cppdefs.opt"

      use param
      use dimensions
      use grid, only: rmask
      use nc_read_write
      use mpi
      use netcdf
      use roms_mpi
      use roms_read_write, only: insert_nodes
      use scalars
      use tracers, only: t

      implicit none
      private

#include "clm_nudge.opt"

      real,allocatable,dimension(:)         :: clm_time
      real,allocatable,dimension(:,:,:)     :: nudg_rate
      real,allocatable,dimension(:,:,:,:,:) :: t_clm    ! last index: record before and after
      integer            :: ncid,nrec
      integer            :: irec=0                      ! record in t_clm(:,:,:,:,1)
      real               :: wgt                         ! weight of record irec+1
      character(len=256) :: fname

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
        error stop 'clm_nudge: dimensions'
      endif
      nrec=dimlen('time')
      if (nrec<2) error stop 'clm_nudge: need 2 records or more'

      allocate( clm_time(nrec) )
      allocate( nudg_rate(GLOBAL_2D_ARRAY,nz) )
      allocate( t_clm(GLOBAL_2D_ARRAY,nz,itemp:isalt,2) )
      nudg_rate=0.
      t_clm=0.

      call ncread(ncid,'clm_time',clm_time)
      if (.not.all(clm_time(2:nrec)>clm_time(1:nrec-1)))
     &  error stop 'clm_nudge: clm_time must increase'

      call ncread(ncid,'nudg_rate',nudg_rate(i0:i1,j0:j1,:))
      if (.not.all(nudg_rate>=0. .and. nudg_rate<1.))
     &  error stop 'clm_nudge: nudg_rate must be in the range 0 to 1'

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
        error stop 'clm_nudge: no data for this time'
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

      end module clm_nudge
