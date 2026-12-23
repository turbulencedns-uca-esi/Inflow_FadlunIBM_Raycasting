!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CalcLocalDivergence.F90                        !
!    CONTAINS: subroutine CalcLocalDivergence             !
!                                                         ! 
!    PURPOSE: Calculates the local divergence of the      !
!     intermediate velocity field for the correction step !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CalcLocalDivergence
      use param
      use local_arrays, only: vx,vy,vz,dph
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,jp,kc,kp,ic,ip
      real(dp)    :: usdtal,dqcap   

      usdtal = 1.d0/(dt*al)

      do kc=kstart,kend
        kp=kc+1
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,ic,jp,ip,dqcap)
        do jc=1,nym
          jp=jc+1
            do ic=1,nxm
              ip=ipv(ic)
              dqcap= (vx(ip,jc,kc)-vx(ic,jc,kc))*dx1 &
                    +(vy(ic,jp,kc)-vy(ic,jc,kc))*udx2m(jc) &
                    +(vz(ic,jc,kp)-vz(ic,jc,kc))*udx3m(kc)
              dph(ic,jc,kc)=dqcap*usdtal
            enddo
         enddo
!$OMP  END PARALLEL DO
      enddo

      return
      end
