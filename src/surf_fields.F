      module surf_fields
      ! Frequent snapshots of surface fields, in files of their own
      ! (_srf): the free surface and the top level of u, v, temp, salt;
      ! optionally barotropic velocity, surface fluxes and KPP depths.

#include "cppdefs.opt"

      use param
      use dimensions
      use roms_read_write
      use nc_read_write
      use netcdf
      use scalars
      use ocean_vars
      use surf_flux, only: sustr, svstr, stflx, srflx
      use tracers,   only: t
      use mixing
      implicit none

      private

#include "surf_fields.opt"
#include "surf_derived.opt"

      real    :: output_time = 0
      integer :: record = nrpf ! to trigger the first file creation

      ! Public functions
      public wrt_surf_fields,init_surf_fields

      contains

!----------------------------------------------------------------------
      subroutine init_surf_fields ![
      implicit none

      if (mynode==0) write(*,'(7x,A,F9.1,2x,A,I5)')
     &  'surf_fields :: output_period (s) =', output_period,
     &  'recs/file =', nrpf

      end subroutine init_surf_fields  !]
!----------------------------------------------------------------------
      subroutine def_vars_surf_fields(ncid)  ![
      implicit none

      ! input
      integer,intent(in) :: ncid
      ! local
      integer                        :: ierr, varid

      varid = nccreate(ncid,'zeta',(/dn_xr,dn_yr,dn_tm/),
     &                 (/xi_rho,eta_rho,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',
     &                    'sea surface height')
      ierr = nf90_put_att(ncid,varid,'units','m')

      varid = nccreate(ncid,'u_surf',(/dn_xu,dn_yr,dn_tm/),
     &                 (/xi_u,eta_rho,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',
     &                    'surface x velocity')
      ierr = nf90_put_att(ncid,varid,'units','m/s')

      varid = nccreate(ncid,'v_surf',(/dn_xr,dn_yv,dn_tm/),
     &                 (/xi_rho,eta_v,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',
     &                    'surface y velocity')
      ierr = nf90_put_att(ncid,varid,'units','m/s')

      varid = nccreate(ncid,'temp_surf',(/dn_xr,dn_yr,dn_tm/),
     &                 (/xi_rho,eta_rho,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',
     &                    'surface potential temperature')
      ierr = nf90_put_att(ncid,varid,'units','Celsius')

# ifdef SALINITY
      varid = nccreate(ncid,'salt_surf',(/dn_xr,dn_yr,dn_tm/),
     &                 (/xi_rho,eta_rho,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',
     &                    'surface salinity')
      ierr = nf90_put_att(ncid,varid,'units','PSU')
# endif

      if (srf_fluxes) then
        varid = nccreate(ncid,'ubar',(/dn_xu,dn_yr,dn_tm/),
     &                 (/xi_u,eta_rho,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                      'vertically averaged u-momentum component')
        ierr = nf90_put_att(ncid,varid,'units','m/s')

        varid = nccreate(ncid,'vbar',(/dn_xr,dn_yv,dn_tm/),
     &                 (/xi_rho,eta_v,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                      'vertically averaged v-momentum component')
        ierr = nf90_put_att(ncid,varid,'units','m/s')

        varid = nccreate(ncid,'sustr',(/dn_xu,dn_yr,dn_tm/),
     &                 (/xi_u,eta_rho,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                    'surface x stress')
        ierr = nf90_put_att(ncid,varid,'units','m^2/s^2')

        varid = nccreate(ncid,'svstr',(/dn_xr,dn_yv,dn_tm/),
     &                 (/xi_rho,eta_v,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                    'surface y stress')
        ierr = nf90_put_att(ncid,varid,'units','m^2/s^2')

        varid = nccreate(ncid,'shflx',(/dn_xr,dn_yr,dn_tm/),
     &                 (/xi_rho,eta_rho,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                    'surface heat flux')
        ierr = nf90_put_att(ncid,varid,'units','degC m/s')

# ifdef SALINITY
        varid = nccreate(ncid,'ssflx',(/dn_xr,dn_yr,dn_tm/),
     &                 (/xi_rho,eta_rho,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                      'surface salinity flux')
        ierr = nf90_put_att(ncid,varid,'units','PSU m/s')
# endif

        varid = nccreate(ncid,'srflx',(/dn_xr,dn_yr,dn_tm/),
     &                 (/xi_rho,eta_rho,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                      'surface shortwave radiation flux')
        ierr = nf90_put_att(ncid,varid,'units','degC m/s')

# ifdef LMD_KPP
        varid = nccreate(ncid,'hbls',(/dn_xr,dn_yr,dn_tm/),
     &                 (/xi_rho,eta_rho,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                      'thickness of KPP surface boundary layer')
        ierr = nf90_put_att(ncid,varid,'units','m')
# endif

# ifdef LMD_BKPP
        varid = nccreate(ncid,'hbbl',(/dn_xr,dn_yr,dn_tm/),
     &                 (/xi_rho,eta_rho,0/))
        ierr = nf90_put_att(ncid,varid,'long_name',
     &                      'thickness of KPP bottom boundary layer')
        ierr = nf90_put_att(ncid,varid,'units','m')
# endif
      endif

      ierr = nf90_put_att(ncid,nf90_global,'type',
     &                    'ROMS surface file')

      end subroutine def_vars_surf_fields  !]
!----------------------------------------------------------------------
      subroutine wrt_surf_fields  ![
      ! Call wrt_surf_fields after completion of the time-step
      ! (After step3d_uv2)
      implicit none

      ! local
      character(len=99),save :: fname
      integer,dimension(3)   :: start
      integer                :: ncid,ierr

      output_time = output_time + dt

      if (output_time>=output_period) then

        if (record==nrpf) then
          call create_file('_srf',fname)
          ierr=nf90_open(fname,nf90_write,ncid)
          call def_vars_surf_fields(ncid)
          ierr = nf90_close(ncid)
          record = 0
        endif

        record = record+1

        ierr=nf90_open(fname,nf90_write,ncid)
        if (ierr/=nf90_noerr) 
     &      call handle_ierr(ierr,'wrt_surf_fields, opening: ',fname)

        ! always add time
        call ncwrite(ncid,'ocean_time',(/time/),(/record/))

        ! the same time indices as in the history file
        start = (/1,1,record/)
        call ncwrite(ncid,'zeta'     ,zeta(i0:i1,j0:j1,knew),start)
        call ncwrite(ncid,'u_surf'   ,u( 1:i1,j0:j1,nz,nnew),start)
        call ncwrite(ncid,'v_surf'   ,v(i0:i1, 1:j1,nz,nnew),start)
        call ncwrite(ncid,'temp_surf',
     &                    t(i0:i1,j0:j1,nz,nnew,itemp),start)
# ifdef SALINITY
        call ncwrite(ncid,'salt_surf',
     &                    t(i0:i1,j0:j1,nz,nnew,isalt),start)
# endif
        if (srf_fluxes) then
          call ncwrite(ncid,'ubar' ,ubar( 1:i1,j0:j1,knew),start)
          call ncwrite(ncid,'vbar' ,vbar(i0:i1, 1:j1,knew),start)
          call ncwrite(ncid,'sustr',sustr( 1:i1,j0:j1),start)
          call ncwrite(ncid,'svstr',svstr(i0:i1, 1:j1),start)
          call ncwrite(ncid,'shflx',stflx(i0:i1,j0:j1,itemp),start)
# ifdef SALINITY
          call ncwrite(ncid,'ssflx',stflx(i0:i1,j0:j1,isalt),start)
# endif
          call ncwrite(ncid,'srflx',srflx(i0:i1,j0:j1),start)
# ifdef LMD_KPP
          call ncwrite(ncid,'hbls' ,hbls(i0:i1,j0:j1),start)
# endif
# ifdef LMD_BKPP
          call ncwrite(ncid,'hbbl' ,hbbl(i0:i1,j0:j1),start)
# endif
        endif

        ierr=nf90_close (ncid)
        if (ierr/=nf90_noerr)
     &      call handle_ierr(ierr,'wrt_surf_fields, closing: ',fname)

        if (mynode == 0) then
          write(*,'(7x,A,1x,F11.4,2x,A,I7,1x,A,I4,A,I4,1x,A,I3)')
     &     'surf_fields :: wrote surface fields, tdays =', tdays,
     &     'step =', iic, 'rec =', record
        endif

        output_time=0
      endif

      end subroutine wrt_surf_fields !]
!----------------------------------------------------------------------

      end module surf_fields
