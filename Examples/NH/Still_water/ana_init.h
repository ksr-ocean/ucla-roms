
      ! Uniform water at rest with a level surface away from zero, or
      ! (ini_slosh) stratified water with a surface tilted along x.
      ! Land cells keep zeta=0, as in every masked ROMS run.

      integer :: i,j,k
      real    :: z

#ifdef EXACT_RESTART
      forw_start=ntstart
#endif

      do j=1-bf,ny+bf
        do i=1-bf,nx+bf
          if (ini_slosh) then
            zeta(i,j,:) = 0.5*sin(pi*xr(i,j)/8000.)*rmask(i,j)
          else
            zeta(i,j,:) = ini_level*rmask(i,j)
          endif
        enddo
      enddo
      ubar = 0.
      vbar = 0.
      u = 0.
      v = 0.
      w = 0.
      t(:,:,:,:,itemp) = 16.
      t(:,:,:,:,isalt) = 34.5
      if (ini_slosh) then         ! z_r was computed with zeta=0
        do k=1,nz
          do j=1-bf,ny+bf
            do i=1-bf,nx+bf
              z = zeta(i,j,1)+(1.+zeta(i,j,1)/h(i,j))*z_r(i,j,k)
              t(i,j,k,:,itemp) = 16.+0.05*max(z,-60.)
            enddo
          enddo
        enddo
      endif
