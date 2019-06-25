      subroutine SolveImpVYZ_X
!EP   Solves tridiagonal system in i direction
      use param
      use local_arrays, only : rhs
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,kc,ic
      real :: betadx
      real, dimension(n1):: amil,apil,acil,fil

      betadx=beta*al*dx1q

      do ic=1,n1m
       apil(ic)=-betadx
       acil(ic)=1.0+2.0*betadx
       amil(ic)=-betadx
      end do

      do kc=kstart,kend
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP& PRIVATE(jc,ic,fil)
        do jc=1,n2m
         do ic=1,n1m
          fil(ic)=rhs(ic,jc,kc)
         enddo
          call PerTridiagSolve(amil,acil,apil,fil,1,n1m,n1)
         do ic=1,n1m
          rhs(ic,jc,kc) = fil(ic)  
         enddo
        end do
!$OMP  END PARALLEL DO
      end do 

      return
      end
