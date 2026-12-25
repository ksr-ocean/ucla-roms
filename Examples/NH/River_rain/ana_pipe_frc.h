      implicit none

      pipe_vol(1)   = 200. ! m3/s
      pipe_trc(1,1) = t_all
      pipe_trc(1,2) = s_all
      pipe_prf(1,:) = 0.   ! enters in the two lowest layers
      pipe_prf(1,1) = 0.5
      pipe_prf(1,2) = 0.5
      pipe_flx = pipe_fraction*pipe_vol(1)
