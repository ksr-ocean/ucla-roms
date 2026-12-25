      program replay

      ! Test of the k-epsilon scheme alone. Reads the complete input of one
      ! call for one subdomain (halo included) from a file, does one step
      ! with gls_columns of the unchanged module gls_mixing and writes the
      ! result. See replay.py for the comparison.
      ! usage: roms INPUT OUTPUT dt Zob

#include "cppdefs.opt"

      use param
      use dimensions
      use scalars
      use grid
      use ocean_vars
      use coupling
      use surf_flux
      use mixing
      use gls_mixing

      implicit none

      character(len=256) :: fin,fout,token
      integer :: dims(5),un

      call get_command_argument(1,fin)
      call get_command_argument(2,fout)
      call get_command_argument(3,token) ; read(token,*) dt
      call get_command_argument(4,token) ; read(token,*) Zob

      open(newunit=un,file=trim(fin),access='stream',
     &     form='unformatted',status='old')
      read(un) dims
      if (dims(3)/=nz) error stop 'param.opt has another N'
      nx=dims(1) ; ny=dims(2) ; iSW_corn=dims(4) ; jSW_corn=dims(5)
      i0=1 ; i1=nx ; j0=1 ; j1=ny
      mynode=0 ; init=0.

      call init_arrays_ocean
      call init_arrays_coupling
      call init_arrays_grid
      call init_arrays_surf_flx
      call init_arrays_mixing
      call init_arrays_gls

      call get2(pm)    ; call get2(pn)    ; call get2(rmask)
      call get2(umask) ; call get2(vmask) ; call get2(r_D)
      call get2(sustr) ; call get2(svstr)
      nrhs=3 ; nnew=2
      call get3(Hz,1)
      call get3(u(:,:,:,nrhs),1) ; call get3(v(:,:,:,nrhs),1)
      call get3(u(:,:,:,nnew),1) ; call get3(v(:,:,:,nnew),1)
      call get3(bvf,0)
      call get3(FlxU,1) ; call get3(FlxV,1)
      call get3(We,0)   ; call get3(Wi,0)
      call get3(tke,0)  ; call get3(gls,0)
      call get3(Akv,0)  ; call get3(Akt,0)
      close(un)

      call gls_columns

      open(newunit=un,file=trim(fout),access='stream',
     &     form='unformatted',status='replace')
      write(un) tke(1:nx,1:ny,:),gls(1:nx,1:ny,:),
     &          Akv(1:nx,1:ny,:),Akt(1:nx,1:ny,:)
      close(un)

      contains

      subroutine get2(a)  ![
      implicit none
      real,intent(inout) :: a(GLOBAL_2D_ARRAY)
      read(un) a(0:nx+1,0:ny+1)
      end subroutine get2  !]

      subroutine get3(a,k0)  ![
      implicit none
      integer,intent(in) :: k0
      real,intent(inout) :: a(GLOBAL_2D_ARRAY,k0:nz)
      read(un) a(0:nx+1,0:ny+1,:)
      end subroutine get3  !]

      end program replay
