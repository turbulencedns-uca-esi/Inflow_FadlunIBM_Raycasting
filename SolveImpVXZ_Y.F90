!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpVXZ_Y.F90                              !
!    CONTAINS: subroutine SolveImpVXZ_Y                   !
!                                                         ! 
!    PURPOSE: Inverts the implicit equation for           !
!     vx/vz in the y-direction                            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      subroutine SolveImpVXZ_Y

!RO   Solves tridiagonal system in j direction
      use param
      use local_arrays, only : rhs
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,kc,ic,jpiv(nym),info
      real :: betadx
      real, dimension(ny):: amjl,apjl,acjl,fjl
      real :: amjT(nym-1),acjT(nym),apjT(nym-1),appj(ny-3)

      betadx=beta*al

      do jc=1,nym
       apjl(jc)=-ap3j(jc)*betadx
       acjl(jc)=1.0-ac3j(jc)*betadx
       amjl(jc)=-am3j(jc)*betadx
      end do

      amjT=amjl(2:nym)
      apjT=apjl(1:(nym-1))
      acjT=acjl(1:nym)
      
      call dgttrf(nym,amjT,acjT,apjT,appj,jpiv,info)

      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc,ic,fjl)
       do ic=1,nxm
        do jc=1,nym
         fjl(jc)=rhs(ic,jc,kc)
        enddo

        call dgttrs('N',nym,1,amjT,acjT,apjT,appj,jpiv,fjl,nym,info)

        do jc=1,nym
         rhs(ic,jc,kc) = fjl(jc)  
        enddo
       end do
!$OMP  END PARALLEL DO
      end do 

      return
      end
