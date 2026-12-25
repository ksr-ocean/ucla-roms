      module surf_fields
      ! Frequent snapshots of surface fields, in files of their own
      ! (_srf): the free surface and the top level of u, v, temp, salt;
      ! optionally barotropic velocity, surface fluxes and KPP depths,
      ! mixed layer depth (mld) and steric height (steric).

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
      use grid
      use eos_vars
      use coupling,  only: rhoA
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

      if (srf_mld .and. (mld_drho<=0. .or. mld_ref_depth<0.))
     &  error stop 'surf_fields: mld_drho>0, mld_ref_depth>=0 needed'

      if (mynode==0) write(*,'(7x,A,F9.1,2x,A,I5)')
     &  'surf_fields :: output_period (s) =', output_period,
     &  'recs/file =', nrpf

      end subroutine init_surf_fields  !]
!----------------------------------------------------------------------
      subroutine calc_mld(mld)  ![
      ! Mixed layer depth, m below the free surface, positive: where the
      ! density referred to the surface first exceeds its value at
      ! mld_ref_depth by mld_drho; the water depth if it never does.
      ! For every mixing scheme; not the KPP boundary layer depth hbls.
      ! Linear between level centres, uniform above the top one.
      implicit none

      ! output
      real,dimension(i0:i1,j0:j1),intent(out) :: mld
      ! local
      integer :: i,j,k,kr
      real    :: bot,rref,du,ru
      real,dimension(nz) :: r,d        ! at the level centres
# ifdef NONTRAD_COR
      real    :: cff

      cff=0.5*rho0/g                   ! rho_eos adds this to rho1
# endif

      do j=j0,j1
        do i=i0,i1
          mld(i,j)=0.
          if (rmask(i,j)<0.5) cycle
          bot=z_w(i,j,nz)-z_w(i,j,0)
          mld(i,j)=bot
          if (bot<=mld_ref_depth) cycle

          do k=1,nz
            d(k)=z_w(i,j,nz)-z_r(i,j,k)
# ifdef SPLIT_EOS
            r(k)=rho1(i,j,k)           ! without the pressure part
#  ifdef NONTRAD_COR
     &       -cff*( f_XI(i,j)*(v(i,j,k,nnew)+v(i,j+1,k,nnew))
     &            -f_ETA(i,j)*(u(i,j,k,nnew)+u(i+1,j,k,nnew)))
#  endif
# else
            r(k)=rho(i,j,k)
# endif
          enddo

          kr=nz              ! first centre at or below mld_ref_depth
          do while (kr>0)
            if (d(kr)>=mld_ref_depth) exit
            kr=kr-1
          enddo
          if (kr==0) cycle
          rref=r(kr)
          if (kr<nz) rref=r(kr+1)+(r(kr)-r(kr+1))
     &                 *(mld_ref_depth-d(kr+1))/(d(kr)-d(kr+1))

          du=mld_ref_depth ; ru=rref
          do k=kr,1,-1
            if (r(k)-rref>mld_drho) then
              mld(i,j)=du+(d(k)-du)*(rref+mld_drho-ru)/(r(k)-ru)
              exit
            endif
            du=d(k) ; ru=r(k)
          enddo
        enddo
      enddo

      end subroutine calc_mld  !]
!----------------------------------------------------------------------
      subroutine calc_steric(steric)  ![
      ! Steric height [m]: -1/rho0 times the integral of rho-rho0 from
      ! the bottom to the free surface. zeta-steric is the bottom
      ! pressure anomaly in metres of water (hydrostatic).
      ! rho_eos has the vertical mean of (rho-rho0)/rho0 in rhoA, with
      ! the density of the pressure gradient, rho1+qp1*|z|*(1-qp2*|z|),
      ! |z| from the resting level. That density leaves out the part of
      ! the compressibility that depends on depth only, so use changes
      ! of steric in time, not its absolute value.
      implicit none

      ! output
      real,dimension(i0:i1,j0:j1),intent(out) :: steric
      ! local
      integer :: i,j

      do j=j0,j1
        do i=i0,i1
          steric(i,j)=0.
          if (rmask(i,j)>0.5) steric(i,j)=
     &              -rhoA(i,j)*(z_w(i,j,nz)-z_w(i,j,0))
        enddo
      enddo

      end subroutine calc_steric  !]
!----------------------------------------------------------------------
      subroutine def_vars_surf_fields(ncid)  ![
      implicit none

      ! input
      integer,intent(in) :: ncid
      ! local
      integer                        :: ierr, varid
      character(len=160)             :: text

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

      if (srf_mld) then
        varid = nccreate(ncid,'mld',(/dn_xr,dn_yr,dn_tm/),
     &                   (/xi_rho,eta_rho,0/))
        write(text,'(A,F6.3,A,F5.1,A)')
     &    'mixed layer depth below the free surface: density ',
     &    mld_drho,' kg/m3 above its value at ',mld_ref_depth,' m'
        ierr = nf90_put_att(ncid,varid,'long_name',trim(text))
        ierr = nf90_put_att(ncid,varid,'units','meter')
      endif

      if (srf_steric) then
        varid = nccreate(ncid,'steric',(/dn_xr,dn_yr,dn_tm/),
     &                   (/xi_rho,eta_rho,0/))
        write(text,'(2A,F7.2,A)')
     &    'steric height: -1/rho0 * integral of (rho - rho0) from ',
     &    'the bottom to the free surface, rho0 = ',rho0,' kg/m3'
        ierr = nf90_put_att(ncid,varid,'long_name',trim(text))
        ierr = nf90_put_att(ncid,varid,'units','meter')
        ierr = nf90_put_att(ncid,varid,'note',
     &    'bottom pressure anomaly in metres of water = zeta - steric')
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
      real,dimension(i0:i1,j0:j1) :: wrk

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

        ! density and depths are those of the new time step here
        if (srf_mld) then
          call calc_mld(wrk)
          call ncwrite(ncid,'mld',wrk,start)
        endif
        if (srf_steric) then
          call calc_steric(wrk)
          call ncwrite(ncid,'steric',wrk,start)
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
