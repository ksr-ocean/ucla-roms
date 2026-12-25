      module nh_restart

#include "cppdefs.opt"

      ! Restart of non-hydrostatic runs (NHMG): what the pressure solve
      ! carries from step to step and the hydrostatic restart lacks.
      !   w, w_bak           new and previous step
      !   nh_pres            pressure, the first guess of the next solve
      !   nhdu,nhdv,nhdw     pressure trends of the last two steps
      !   nh_trends          number of steps with trends, 2 at most
      !   nh_zeta            sea level for which the matrix was built
      !   nh_zflt            sea level of the last two steps (zeta*)
      !   nh_DU,nh_DV        transports for the next predictor
      !                      (NH_IMPLICIT_FS)

      use param
      use dimensions
      use scalars
      use roms_mpi
      use nc_read_write
      use roms_read_write
      use netcdf
#ifdef NHMG
      use ocean_vars
      use zstar_geom
      use mg_grids, only: mggrid => grid
      use mg_mpi_exchange, only: fill_halo
      use nhmg, only: iprec1,iprec2
#ifdef NH_IMPLICIT_FS
      use implicit_fs, only: DU_half,DV_half
#endif
#endif

      implicit none
      private

      ! steps with stored pressure trends: from 2 on the predictor uses
      ! them, before that it projects
      integer,public :: nh_trends=0
#ifdef NHMG
      logical :: exact=.false.               ! complete record was read
      real,allocatable,dimension(:,:),public :: nh_zeta
      real,allocatable,dimension(:,:,:) :: pres
      real,allocatable,dimension(:,:)   :: zf,zfb
#ifdef NH_IMPLICIT_FS
      real,allocatable,dimension(:,:)   :: DUh,DVh
#endif

      public :: def_rst_nh,wrt_rst_nh,get_init_nh
      public :: nh_restart_matrix,nh_restart_state

      contains
!----------------------------------------------------------------------
      subroutine def_rst_nh(ncid)  ![
      implicit none
      integer,intent(in) :: ncid
      integer :: varid,ierr

      call def3('w','vertical velocity','meter second-1',.false.)
      call def3('w_bak','w of the step before','meter second-1',.false.)
      call def3('nh_pres','non-hydrostatic pressure of the solver',
     &                                   'meter4 second-1',.true.)
      call def3('nhdw1','trend of w, last step','meter3 second-2',.true.)
      call def3('nhdw2','trend of w, step before','meter3 second-2',.true.)
      varid=nccreate(ncid,'nhdu1',(/dn_xu,dn_yr,dn_zr,dn_tm/),
     &                            (/xi_u,eta_rho,nz,0/),nf90_double)
      varid=nccreate(ncid,'nhdu2',(/dn_xu,dn_yr,dn_zr,dn_tm/),
     &                            (/xi_u,eta_rho,nz,0/),nf90_double)
      varid=nccreate(ncid,'nhdv1',(/dn_xr,dn_yv,dn_zr,dn_tm/),
     &                            (/xi_rho,eta_v,nz,0/),nf90_double)
      varid=nccreate(ncid,'nhdv2',(/dn_xr,dn_yv,dn_zr,dn_tm/),
     &                            (/xi_rho,eta_v,nz,0/),nf90_double)
      varid=nccreate(ncid,'nh_trends',(/dn_tm/),(/0/),nf90_double)
      varid=nccreate(ncid,'nh_zeta',(/dn_xr,dn_yr,dn_tm/),
     &                            (/xi_rho,eta_rho,0/),nf90_double)
      ierr=nf90_put_att(ncid,varid,'long_name',
     &                 'sea level for which the matrix was built')
      varid=nccreate(ncid,'nh_zflt1',(/dn_xr,dn_yr,dn_tm/),
     &                            (/xi_rho,eta_rho,0/),nf90_double)
      varid=nccreate(ncid,'nh_zflt2',(/dn_xr,dn_yr,dn_tm/),
     &                            (/xi_rho,eta_rho,0/),nf90_double)
#ifdef NH_IMPLICIT_FS
      varid=nccreate(ncid,'nh_DU',(/dn_xu,dn_yr,dn_tm/),
     &                            (/xi_u,eta_rho,0/),nf90_double)
      varid=nccreate(ncid,'nh_DV',(/dn_xr,dn_yv,dn_tm/),
     &                            (/xi_rho,eta_v,0/),nf90_double)
#endif

      contains
      subroutine def3(vname,lname,units,level0)
      character(len=*),intent(in) :: vname,lname,units
      logical,intent(in) :: level0
      if (level0) then
        varid=nccreate(ncid,vname,(/dn_xr,dn_yr,dn_zw,dn_tm/),
     &                       (/xi_rho,eta_rho,nz+1,0/),nf90_double)
      else
        varid=nccreate(ncid,vname,(/dn_xr,dn_yr,dn_zr,dn_tm/),
     &                       (/xi_rho,eta_rho,nz,0/),nf90_double)
      endif
      ierr=nf90_put_att(ncid,varid,'long_name',lname)
      ierr=nf90_put_att(ncid,varid,'units',units)
      end subroutine def3
      end subroutine def_rst_nh  !]
!----------------------------------------------------------------------
      subroutine wrt_rst_nh(ncid,record)  ![
      ! At the end of a step: w(nnew) is the new w, the last trend sits
      ! in slot iprec2 (step3d_uv1 has swapped the slots)
      implicit none
      integer,intent(in) :: ncid,record
      integer,dimension(4) :: s4
      integer,dimension(3) :: s3
      integer :: i,j,k
      real,dimension(1) :: rt

      s4=(/1,1,1,record/) ; s3=(/1,1,record/)
      call ncwrite(ncid,'w',w(i0:i1,j0:j1,1:nz,nnew),s4)
      call ncwrite(ncid,'w_bak',w(i0:i1,j0:j1,1:nz,nstp),s4)
      if (.not.allocated(pres)) allocate(pres(i0:i1,j0:j1,0:nz))
      do k=0,nz
        do j=j0,j1
          do i=i0,i1
            pres(i,j,k)=mggrid(1)%p(k,j,i)
          enddo
        enddo
      enddo
      call ncwrite(ncid,'nh_pres',pres,s4)
      deallocate(pres)
      call ncwrite(ncid,'nhdu1',nhdu(1:i1,j0:j1,:,iprec2),s4)
      call ncwrite(ncid,'nhdu2',nhdu(1:i1,j0:j1,:,iprec1),s4)
      call ncwrite(ncid,'nhdv1',nhdv(i0:i1,1:j1,:,iprec2),s4)
      call ncwrite(ncid,'nhdv2',nhdv(i0:i1,1:j1,:,iprec1),s4)
      call ncwrite(ncid,'nhdw1',nhdw(i0:i1,j0:j1,:,iprec2),s4)
      call ncwrite(ncid,'nhdw2',nhdw(i0:i1,j0:j1,:,iprec1),s4)
      rt(1)=nh_trends
      call ncwrite(ncid,'nh_trends',rt,(/record/))
      call ncwrite(ncid,'nh_zeta',nh_zeta(i0:i1,j0:j1),s3)
      call ncwrite(ncid,'nh_zflt1',zflt(i0:i1,j0:j1),s3)
      call ncwrite(ncid,'nh_zflt2',zflt_bak(i0:i1,j0:j1),s3)
#ifdef NH_IMPLICIT_FS
      call ncwrite(ncid,'nh_DU',DU_half(1:i1,j0:j1),s3)
      call ncwrite(ncid,'nh_DV',DV_half(i0:i1,1:j1),s3)
#endif
      end subroutine wrt_rst_nh  !]
!----------------------------------------------------------------------
      subroutine get_init_nh(ncid,record,tindx,is_exact)  ![
      ! Record of an exact restart: w for both time levels, the rest
      ! with the latest. Files without them start the pressure anew.
      implicit none
      integer,intent(in) :: ncid,record,tindx
      logical,intent(in) :: is_exact
      integer,dimension(4) :: s4
      integer,dimension(3) :: s3
      integer :: varid,ierr,m
      real,dimension(1) :: rt
      character(len=9),parameter :: vars(9)=(/'w        ',
     &  'nh_pres  ','nhdu1    ','nhdv1    ','nhdw1    ','nh_trends',
     &  'nh_zeta  ','nh_zflt1 ','nh_zflt2 '/)

      exact=.false.
      if (.not.is_exact) then                ! started from one record
        if (tindx==1) call get_w_only
        return
      endif
      do m=1,size(vars)
        ierr=nf90_inq_varid(ncid,trim(vars(m)),varid)
        if (ierr/=nf90_noerr) then
          if (mynode==0) write(*,'(1x,3A)') 'WARNING: get_init_nh: ',
     &     trim(vars(m)),' not in the restart file, pressure starts anew'
          if (tindx==1) call get_w_only
          return
        endif
      enddo
#ifdef NH_IMPLICIT_FS
      ierr=nf90_inq_varid(ncid,'nh_DU',varid)
      if (ierr/=nf90_noerr) then
        if (mynode==0) write(*,'(1x,2A)') 'WARNING: get_init_nh: ',
     &   'file of a run without NH_IMPLICIT_FS, pressure starts anew'
        if (tindx==1) call get_w_only
        return
      endif
#endif

      s4=(/1,1,1,record/) ; s3=(/1,1,record/)
      call ncread(ncid,'w',w(i0:i1,j0:j1,1:nz,tindx),s4)
      call exchange_xxx(w(:,:,:,tindx))
      if (tindx/=1) return
      ! w_retilt may have changed the older w since its own record
      ierr=nf90_inq_varid(ncid,'w_bak',varid)
      if (ierr==nf90_noerr) then
        call ncread(ncid,'w_bak',w(i0:i1,j0:j1,1:nz,2),s4)
        call exchange_xxx(w(:,:,:,2))
      endif

      allocate(pres(i0:i1,j0:j1,0:nz))
      call ncread(ncid,'nh_pres',pres,s4)
      call ncread(ncid,'nhdu1',nhdu(1:i1,j0:j1,:,iprec2),s4)
      call ncread(ncid,'nhdu2',nhdu(1:i1,j0:j1,:,iprec1),s4)
      call ncread(ncid,'nhdv1',nhdv(i0:i1,1:j1,:,iprec2),s4)
      call ncread(ncid,'nhdv2',nhdv(i0:i1,1:j1,:,iprec1),s4)
      call ncread(ncid,'nhdw1',nhdw(i0:i1,j0:j1,:,iprec2),s4)
      call ncread(ncid,'nhdw2',nhdw(i0:i1,j0:j1,:,iprec1),s4)
      call ncread(ncid,'nh_trends',rt,(/record/))
      nh_trends=nint(rt(1))
      if (.not.allocated(nh_zeta)) allocate(nh_zeta(GLOBAL_2D_ARRAY))
      allocate(zf(GLOBAL_2D_ARRAY),zfb(GLOBAL_2D_ARRAY))
      nh_zeta=0. ; zf=0. ; zfb=0.
      call ncread(ncid,'nh_zeta',nh_zeta(i0:i1,j0:j1),s3)
      call ncread(ncid,'nh_zflt1',zf(i0:i1,j0:j1),s3)
      call ncread(ncid,'nh_zflt2',zfb(i0:i1,j0:j1),s3)
      call exchange_xxx(nh_zeta,zf,zfb)
#ifdef NH_IMPLICIT_FS
      allocate(DUh(GLOBAL_2D_ARRAY),DVh(GLOBAL_2D_ARRAY))
      DUh=0. ; DVh=0.
      call ncread(ncid,'nh_DU',DUh(1:i1,j0:j1),s3)
      call ncread(ncid,'nh_DV',DVh(i0:i1,1:j1),s3)
      call exchange_xxx(DUh,DVh)
#endif
      exact=.true.
      if (mynode==0) write(*,'(1x,A,I2)')
     &   'get_init_nh: exact restart of the pressure, trends:',nh_trends

      contains
      subroutine get_w_only
      ! Pressure and trends start anew, w goes on, if the file is a
      ! non-hydrostatic restart file (w of a history file is another one)
      if (nf90_inq_varid(ncid,'nh_pres',varid)/=nf90_noerr) return
      s4=(/1,1,1,record/)
      call ncread(ncid,'w',w(i0:i1,j0:j1,1:nz,1),s4)
      call exchange_xxx(w(:,:,:,1))
      w(:,:,:,2)=w(:,:,:,1)
      if (mynode==0) write(*,'(1x,A)')
     &   'get_init_nh: w is read, pressure and its trends start anew'
      end subroutine get_w_only
      end subroutine get_init_nh  !]
!----------------------------------------------------------------------
      logical function nh_restart_matrix(before)  ![
      ! before=.true. : levels for the sea level the matrix was built
      ! with; .false.: levels of the present sea level again
      implicit none
      logical,intent(in) :: before
      real,allocatable,dimension(:,:),save :: ztmp

      if (.not.allocated(nh_zeta)) then
        allocate(nh_zeta(GLOBAL_2D_ARRAY)) ; nh_zeta=0.
      endif
      nh_restart_matrix=exact
      if (.not.exact) then
        if (before) nh_zeta=zeta(:,:,knew)
        return
      endif
      if (before) then
        allocate(ztmp(GLOBAL_2D_ARRAY))
        ztmp=zeta(:,:,knew) ; zeta(:,:,knew)=nh_zeta
      else
        zeta(:,:,knew)=ztmp
        deallocate(ztmp)
      endif
      call set_depth
      end function nh_restart_matrix  !]
!----------------------------------------------------------------------
      subroutine nh_restart_state  ![
      ! After the first matrix: first guess, transports, zeta* history
      implicit none
      integer :: i,j,k

      if (.not.exact) return
      do k=0,nz
        do j=j0,j1
          do i=i0,i1
            mggrid(1)%p(k,j,i)=pres(i,j,k)
          enddo
        enddo
      enddo
      call fill_halo(1,mggrid(1)%p)
      zflt=zf ; zflt_bak=zfb
      deallocate(pres,zf,zfb)
#ifdef NH_IMPLICIT_FS
      DU_half=DUh ; DV_half=DVh
      deallocate(DUh,DVh)
#endif
      exact=.false.
      end subroutine nh_restart_state  !]
#endif /* NHMG */
      end module nh_restart
