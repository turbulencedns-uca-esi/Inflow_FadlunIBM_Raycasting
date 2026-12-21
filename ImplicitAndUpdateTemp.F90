!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ImplicitAndUpdateTemp.F90                      !
!    CONTAINS: subroutine ImplicitAndUpdateTemp           !
!                                                         ! 
!    PURPOSE: Compute the linear terms associated to      !
!     the temperature and call the implicit solver.       !
!     After this routine, the temperature has been        !
!     updated to the new timestep                         !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateTemp
      use param
      use local_arrays, only: dens,ruro,hro,rhs
      use mpi_param, only: kstart,kend
      use ibm_param
      use outflow_vars, only: qbdn, qbds
      implicit none
      integer :: jc,kc,km,kp,jp,jm,ic,ip,im
      real    :: udx3
      real    :: ddnx,ddny,ddnz,dcdn
      real    :: app,acc,amm,codea,codeb
      real    :: appj,accj,ammj,dne
      real    :: alre,udx1q, checksum
      integer :: kstartp,kendp

      integer :: ie,je,ke,n
      real :: q3e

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
 
        ddnx=(dens(im,jc,kc)-2.0*dens(ic,jc,kc)+dens(ip,jc,kc))*udx1q
        ddny=dens(ic,jp,kc)*appj+dens(ic,jc,kc)*accj+dens(ic,jm,kc)*ammj
        ddnz=dens(ic,jc,kp)*app+dens(ic,jc,kc)*acc+dens(ic,jc,km)*amm
        dcdn=ddny+ddnz+ddnx

        rhs(ic,jc,kc)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc) &
                          +alre*dcdn)*dt 

        ruro(ic,jc,kc)=hro(ic,jc,kc)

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
 
          ddnx=(dens(ip,jc,kc)-dens(ic,jc,kc)*2.+dens(im,jc,kc))*udx1q

          ddny=dens(ic,jp,kc)*apscj(jc) &
               +dens(ic,jc,kc)*acscj(jc) &
               +dens(ic,jm,kc)*amscj(jc)

          ddnz=((dens(ic,jc,kp)-dens(ic,jc,kc))*codea   -  &
                 (dens(ic,jc,kc)-qbds(ic,jc) )*codeb*2. )
 
          dcdn=ddny+ddnz+ddnx

        rhs(ic,jc,kc)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc)+alre*dcdn)*dt
        ruro(ic,jc,kc)=hro(ic,jc,kc)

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
         ddnx=(dens(ip,jc,kc)-dens(ic,jc,kc)*2.+dens(im,jc,kc))*udx1q

         ddny=dens(ic,jp,kc)*apscj(jc) &
              +dens(ic,jc,kc)*acscj(jc) &
              +dens(ic,jm,kc)*amscj(jc)

         ddnz=((qbdn(ic,jc)-dens(ic,jc,kc))*codea*2. - &
               (dens(ic,jc,kc)-dens(ic,jc,km))*codeb ) 
 
          dcdn=ddny+ddnz+ddnx

         rhs(ic,jc,kc)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc)+alre*dcdn)*dt
         ruro(ic,jc,kc)=hro(ic,jc,kc)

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
           dne=dens(ie,je,ke)
!
!      External boundaries
!
           rhs(ic,jc,kc) = -dens(ic,jc,kc) + dne*distb(4,n) &
             +(1.-distb(4,n))*temb
         end do

!        inside points take the body value
         do n=1,npunifx(4)
           ic=indgeoee(4,n,1)
           jc=indgeoee(4,n,2)
           kc=indgeoee(4,n,3)
           rhs(ic,jc,kc) = -dens(ic,jc,kc) + temb
         end do


      call SolveImpX(4,betasc)
      call SolveImpVXZ_Y(4)
      call SolveImpTemp_Z

      return
      end
