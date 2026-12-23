!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CheckDivergence.F90                            !
!    CONTAINS: subroutine CheckDivergence                 !
!                                                         ! 
!    PURPOSE: Check the maximum divergence of velocity    !
!     in the domain                                       !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CheckDivergence(qmax)
      use param
      use local_arrays, only: vx,vy,vz
      use mpih
      use mpi_param, only: kstart,kend
      implicit none
      real(dp),intent(out) :: qmax
      integer :: jc,kc,kp,jp,ic,ip
      real(dp)    :: dqcap
        
      qmax=0.d0                                                     
      do kc=kstart,kend
        kp=kc+1
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,ic,jp,ip,dqcap) &
!$OMP  REDUCTION(max:qmax)
        do jc=1,nym
          jp=jc+1
            do ic=1,nxm
              ip=ipv(ic)
              dqcap= (vx(ip,jc,kc)-vx(ic,jc,kc))*dx1 & 
                    +(vy(ic,jp,kc)-vy(ic,jc,kc))*udx2m(jc) & 
                    +(vz(ic,jc,kp)-vz(ic,jc,kc))*udx3m(kc)
              qmax = max(abs(dqcap),qmax)          
      enddo
      enddo
!$OMP  END PARALLEL DO
      enddo
     
      call MpiAllMaxRealScalar(qmax)
      
      return     
      end         
