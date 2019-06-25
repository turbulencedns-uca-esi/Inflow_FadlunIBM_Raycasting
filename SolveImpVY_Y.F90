      subroutine SolveImpVY_Y
!EP   Solves tridiagonal system in j direction
      use param
      use local_arrays, only : rhs
      use mpi_param
      use mpih
      implicit none
      integer :: jc,kc,ic,info,jpiv(n2)
      real :: betadx
      real, dimension(n2):: amjl,apjl,acjl,fjl
      real :: amjT(n2-1),acjT(n2),apjT(n2-1),appj(n2-2)

      betadx=beta*al
      
      do jc=1,n2m
       apjl(jc)=-ap2j(jc)*betadx
       acjl(jc)=1.0-ac2j(jc)*betadx
       amjl(jc)=-am2j(jc)*betadx
      end do

      apjl(1)=0.0d0
      acjl(1)=1.0d0
      amjl(1)=0.0d0
      apjl(n2)=0.0d0
      acjl(n2)=1.0d0
      amjl(n2)=0.0d0

      amjT=amjl(2:n2)
      apjT=apjl(1:(n2-1))
      acjT=acjl(1:n2)
      
      call dgttrf(n2,amjT,acjT,apjT,appj,jpiv,info)

      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(NONE)
!$OMP& PRIVATE(jc,ic,fjl,info)
!$OMP& SHARED(rhs,q2,amjT,acjT,apjT,appj)
!$OMP& SHARED(jpiv,n2)
          do ic=1,n1m

           fjl(1) = 0.0d0
           do jc=2,n2m
            fjl(jc)=rhs(ic,jc,kc)
           enddo
           fjl(n2) = 0.0d0

           call dgttrs('N',n2,1,amjT,acjT,apjT,appj,jpiv,fjl,n2,info)

           do jc=1,n2
            rhs(ic,jc,kc) = fjl(jc)  
           enddo
          end do
!$OMP  END PARALLEL DO
      end do 

      return
      end
