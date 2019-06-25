      subroutine SolveImpVXZ_Y

!RO   Solves tridiagonal system in j direction
      use param
      use local_arrays, only : rhs
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,kc,ic,jpiv(n2m),info
      real :: betadx
      real, dimension(n2):: amjl,apjl,acjl,fjl
      real :: amjT(n2m-1),acjT(n2m),apjT(n2m-1),appj(n2-3)

      betadx=beta*al

      do jc=1,n2m
       apjl(jc)=-ap3j(jc)*betadx
       acjl(jc)=1.0-ac3j(jc)*betadx
       amjl(jc)=-am3j(jc)*betadx
      end do

      amjT=amjl(2:n2m)
      apjT=apjl(1:(n2m-1))
      acjT=acjl(1:n2m)
      
      call dgttrf(n2m,amjT,acjT,apjT,appj,jpiv,info)

      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc,ic,fjl)
       do ic=1,n1m
        do jc=1,n2m
         fjl(jc)=rhs(ic,jc,kc)
        enddo

        call dgttrs('N',n2m,1,amjT,acjT,apjT,appj,jpiv,fjl,n2m,info)

        do jc=1,n2m
         rhs(ic,jc,kc) = fjl(jc)  
        enddo
       end do
!$OMP  END PARALLEL DO
      end do 

      return
      end
