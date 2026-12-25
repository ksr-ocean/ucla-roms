      ! Everything after the implicit none

      integer :: k,iter
      real :: prof(nz)

#ifdef EXACT_RESTART
      forw_start=ntstart
#endif

      zeta=0. ; ubar=0. ; vbar=0.
      u=0.    ; v=0.
      t(:,:,:,:,isalt)=35.
      Akv=1.0E-4 ; Akt=1.0E-5   ! the lower limits of k-epsilon

      if (trim(adjustl(title))=='bottom') then

        ! Unstratified current that decays by bed drag
        u=0.2 ; ubar=0.2
        t(:,:,:,:,itemp)=15.

      else

        ! 18 degrees at the surface and N^2=1e-4 1/s^2 everywhere. The
        ! iteration finds temperatures that give this N^2 exactly in
        ! the equation of state of the model.
        do k=1,nz
          t(:,:,k,1,itemp)=18.+0.045*z_r(1,1,k)
        enddo
        do iter=1,14
          call rho_eos(1)
          prof(nz)=18.
          do k=nz-1,1,-1
            prof(k)=prof(k+1)-1.0E-4/bvf(1,1,k)
     &             *(t(1,1,k+1,1,itemp)-t(1,1,k,1,itemp))
          enddo
          do k=1,nz
            t(:,:,k,1,itemp)=prof(k)
          enddo
        enddo
        t(:,:,:,2,itemp)=t(:,:,:,1,itemp)

      endif
