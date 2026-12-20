!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpVY_Y.F90                               !
!    CONTAINS: subroutine SolveImpVY_Y                    !
!                                                         ! 
!    PURPOSE: Inverts the implicit equation for           !
!     vy in the y-direction                               !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpVY_Y
!EP   Solves tridiagonal system in j direction
      use param
      use local_arrays, only : rhs
      use mpi_param
      use mpih
      use ibm_mask
      implicit none
      integer :: jc,kc,ic,info,jpiv(ny)
      real :: betadx
      real, dimension(ny):: amjl,apjl,acjl,fjl
      real :: amjT(ny-1),acjT(ny),apjT(ny-1),appj(ny-2)

      betadx=beta*al
      
      do jc=1,nym
       apjl(jc)=-ap2j(jc)*betadx
       acjl(jc)=1.0-ac2j(jc)*betadx
       amjl(jc)=-am2j(jc)*betadx
      end do

      apjl(1)=0.0d0
      acjl(1)=1.0d0
      amjl(1)=0.0d0
      apjl(ny)=0.0d0
      acjl(ny)=1.0d0
      amjl(ny)=0.0d0

      amjT=amjl(2:ny)
      apjT=apjl(1:(ny-1))
      acjT=acjl(1:ny)
      
      call dgttrf(ny,amjT,acjT,apjT,appj,jpiv,info)

      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(NONE)
!$OMP& PRIVATE(jc,ic,fjl,info)
!$OMP& SHARED(rhs,q2,amjT,acjT,apjT,appj)
!$OMP& SHARED(jpiv,ny)
          do ic=1,nxm

           fjl(1) = 0.0d0
           do jc=2,nym
            fjl(jc)=rhs(ic,jc,kc)
           enddo
           fjl(ny) = 0.0d0

           if(lmy(ic,kc,2)) then
            call TriMaskSolve(ny,amjl,acjl,apjl,ibmk(ic,1:ny,kc,2),fjl)
           else
            call dgttrs('N',ny,1,amjT,acjT,apjT,appj,jpiv,fjl,ny,info)
           end if

           do jc=1,ny
            rhs(ic,jc,kc) = fjl(jc)  
           enddo
          end do
!$OMP  END PARALLEL DO
      end do 

      return
      end
