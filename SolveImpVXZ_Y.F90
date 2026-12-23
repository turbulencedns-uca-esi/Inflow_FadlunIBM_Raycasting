!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpVXZ_Y.F90                              !
!    CONTAINS: subroutine SolveImpVXZ_Y                   !
!                                                         ! 
!    PURPOSE: Inverts the implicit equation for           !
!     vx/vz in the y-direction                            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      subroutine SolveImpVXZ_Y(l)

!RO   Solves tridiagonal system in j direction
!     l = component (1=vx, 3=vz, 4=dens) for the IBM mask
      use param
      use local_arrays, only : rhs
      use mpi_param, only: kstart,kend
      use ibm_mask
      implicit none
      integer, intent(in) :: l
      integer :: jc,kc,ic,jpiv(nym),info
      real(dp) :: betadx
      real(dp), dimension(ny):: amjl,apjl,acjl,fjl
      real(dp) :: amjT(nym-1),acjT(nym),apjT(nym-1),appj(ny-3)

      if(l.eq.4) then
!      scalar: diffusivity 1/pec and adiabatic-wall coefficients,
!      consistent with the explicit term in ImplicitAndUpdateTemp
       betadx=betasc*al
       do jc=1,nym
        apjl(jc)=-apscj(jc)*betadx
        acjl(jc)=1.0d0-acscj(jc)*betadx
        amjl(jc)=-amscj(jc)*betadx
       end do
      else
       betadx=beta*al
       do jc=1,nym
        apjl(jc)=-ap3j(jc)*betadx
        acjl(jc)=1.0d0-ac3j(jc)*betadx
        amjl(jc)=-am3j(jc)*betadx
       end do
      end if

      amjT=amjl(2:nym)
      apjT=apjl(1:(nym-1))
      acjT=acjl(1:nym)
      
      call dgttrf(nym,amjT,acjT,apjT,appj,jpiv,info)

      do kc=kstart,kend
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,ic,fjl,info)
       do ic=1,nxm
        do jc=1,nym
         fjl(jc)=rhs(ic,jc,kc)
        enddo

        if(lmy(ic,kc,l)) then
         call TriMaskSolve(nym,amjl,acjl,apjl,ibmk(ic,1:nym,kc,l),fjl)
        else
         call dgttrs('N',nym,1,amjT,acjT,apjT,appj,jpiv,fjl,nym,info)
        end if

        do jc=1,nym
         rhs(ic,jc,kc) = fjl(jc)  
        enddo
       end do
!$OMP  END PARALLEL DO
      end do 

      return
      end
