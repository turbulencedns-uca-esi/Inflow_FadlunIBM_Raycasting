!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ImplicitAndUpdateScalar.F90                    !
!    CONTAINS: subroutine ImplicitAndUpdateScalar         !
!                                                         ! 
!    PURPOSE: Compute the linear terms associated to      !
!     a scalar and call the implicit solver.              !
!     After this routine, the temperature has been        !
!     updated to the new timestep                         !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateScalar(s,hs,rus,qs,qn,dqs,dqn, &
                                         neumann,sbody)
!
!     RK substep of a cell-centred scalar s (temperature or age of
!     air): diffusivity 1/pec, explicit terms hs (rus: previous
!     substep), inflow/outflow values qs/qn and their increments
!     dqs/dqn. IBM: neumann=.false. imposes sbody on the body surface
!     (Fadlun interpolation); neumann=.true. imposes zero normal
!     gradient (the forcing point takes its neighbour's value). Inside
!     points are set to sbody in both cases.
!
      use param
      use local_arrays, only: rhs
      use mpi_param, only: kstart,kend
      use ibm_param
      implicit none
      real(dp), intent(inout) :: s(1:nx,1:ny,kstart-1:kend+1)
      real(dp), intent(in) :: hs(1:nx,1:ny,kstart:kend)
      real(dp), intent(inout) :: rus(1:nx,1:ny,kstart:kend)
      real(dp), intent(in) :: qs(nx,ny), qn(nx,ny)
      real(dp), intent(in) :: dqs(nx,ny), dqn(nx,ny), sbody
      logical, intent(in) :: neumann
      integer :: jc,kc,km,kp,jp,jm,ic,ip,im
      real(dp)    :: udx3
      real(dp)    :: ddnx,ddny,ddnz,dcdn
      real(dp)    :: app,acc,amm,codea,codeb
      real(dp)    :: appj,accj,ammj,dne
      real(dp)    :: alre,udx1q, checksum
      integer :: kstartp,kendp

      integer :: ie,je,ke,n
      real(dp) :: q3e

      if(kstart.eq.1) then
       kstartp=2
      else
       kstartp=kstart
      endif

      if (kend.eq.nzm) then
       kendp=nzm-1
      else
       kendp=kend
      end if

      alre=al/pec
      udx1q=dx1q
        
      do kc=kstartp,kendp
       km=kmv(kc)
       kp=kpv(kc)
       amm=am3ssk(kc)
       acc=ac3ssk(kc)
       app=ap3ssk(kc)
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,jm,jp,ic,ip,im,ammj,accj,appj) &
!$OMP  PRIVATE(ddnx,ddny,ddnz,dcdn)
       do jc=1,nym
        jm=jmv(jc)
        jp=jpv(jc)
        ammj=amscj(jc)
        accj=acscj(jc)
        appj=apscj(jc)

        do ic=1,nxm
         im=imv(ic)
         ip=ipv(ic)
 
!   diffusion terms
 
        ddnx=(s(im,jc,kc)-2.0d0*s(ic,jc,kc)+s(ip,jc,kc))*udx1q
        ddny=s(ic,jp,kc)*appj+s(ic,jc,kc)*accj+s(ic,jm,kc)*ammj
        ddnz=s(ic,jc,kp)*app+s(ic,jc,kc)*acc+s(ic,jc,km)*amm
        dcdn=ddny+ddnz+ddnx

        rhs(ic,jc,kc)=(ga*hs(ic,jc,kc)+ro*rus(ic,jc,kc) &
                          +alre*dcdn)*dt 

        rus(ic,jc,kc)=hs(ic,jc,kc)

         enddo
        enddo
!$OMP  END PARALLEL DO
       enddo

!RO    Outflow special conditions
!RO    LOWER WALL

        if (kstart.eq.1) then
        kc=1
        kp=kc+1
        codea = dx3q/(g3zc(kp)*g3zm(kc))
        codeb = dx3q/(g3zc(kc)*g3zm(kc))

        do jc=1,nym
         jp=jpv(jc)
         jm=jmv(jc)
         do ic=1,nxm
          ip=ipv(ic)
          im=imv(ic)
 
!  conduction terms
 
          ddnx=(s(ip,jc,kc)-s(ic,jc,kc)*2.d0+s(im,jc,kc))*udx1q

          ddny=s(ic,jp,kc)*apscj(jc) &
               +s(ic,jc,kc)*acscj(jc) &
               +s(ic,jm,kc)*amscj(jc)

          ddnz=((s(ic,jc,kp)-s(ic,jc,kc))*codea   -  &
                 (s(ic,jc,kc)-qs(ic,jc) )*codeb*2.d0 )
 
          dcdn=ddny+ddnz+ddnx

        rhs(ic,jc,kc)=(ga*hs(ic,jc,kc)+ro*rus(ic,jc,kc)+alre*dcdn)*dt
        rus(ic,jc,kc)=hs(ic,jc,kc)

        end do
        end do
        end if

!RO    UPPER WALL

       if (kend.eq.nzm) then
        
        kc=nzm
        kp=kc+1
        km=kc-1
        codea = dx3q/(g3zc(kp)*g3zm(kc))
        codeb = dx3q/(g3zc(kc)*g3zm(kc))

        do jc=1,nym
         jp=jpv(jc)
         jm=jmv(jc)
         do ic=1,nxm
          ip=ipv(ic)
          im=imv(ic)
!
!   second deriv
!
         ddnx=(s(ip,jc,kc)-s(ic,jc,kc)*2.d0+s(im,jc,kc))*udx1q

         ddny=s(ic,jp,kc)*apscj(jc) &
              +s(ic,jc,kc)*acscj(jc) &
              +s(ic,jm,kc)*amscj(jc)

         ddnz=((qn(ic,jc)-s(ic,jc,kc))*codea*2.d0 - &
               (s(ic,jc,kc)-s(ic,jc,km))*codeb ) 
 
          dcdn=ddny+ddnz+ddnx

         rhs(ic,jc,kc)=(ga*hs(ic,jc,kc)+ro*rus(ic,jc,kc)+alre*dcdn)*dt
         rus(ic,jc,kc)=hs(ic,jc,kc)

          end do
         end do 
        end if
      

       
         do n=1,npunfx(4)
           ic=indgeo(4,n,1)
           jc=indgeo(4,n,2)
           kc=indgeo(4,n,3)
           ie=indgeoe(4,n,1)
           je=indgeoe(4,n,2)
           ke=indgeoe(4,n,3)
!          target from the current value at the interpolation point
           dne=s(ie,je,ke)
!
!      External boundaries
!
           rhs(ic,jc,kc) = -s(ic,jc,kc) + dne*distb(4,n) &
             +(1.d0-distb(4,n))*sbody
           if(neumann) rhs(ic,jc,kc) = -s(ic,jc,kc) + dne
         end do

!        inside points take the body value
         do n=1,npunifx(4)
           ic=indgeoee(4,n,1)
           jc=indgeoee(4,n,2)
           kc=indgeoee(4,n,3)
           rhs(ic,jc,kc) = -s(ic,jc,kc) + sbody
         end do


      call SolveImpX(4,betasc)
      call SolveImpVXZ_Y(4)
      call SolveImpScalar_Z(s,dqs,dqn)

      return
      end
