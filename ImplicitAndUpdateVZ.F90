!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ImplicitAndUpdateVZ.F90                        !
!    CONTAINS: subroutine ImplicitAndUpdateVZ             !
!                                                         ! 
!    PURPOSE: Compute the linear terms associated to      !
!     the velocity in the z (inflow-outflow) dimension    !
!     and call the implicit solver.                       !
!     After this routine, the velocity field in z has     !
!     been updated to the new timestep                    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateVZ
      use param
      use local_arrays, only: vz,qcap, pr,ru3,rhs
      use mpi_param, only: kstart,kend
      use ibm_param
      implicit none
      integer :: jc,kc,km,kp,jp,jm,ic,ip,im
      real(dp)    :: udx3
      real(dp)    :: dvz2,dvz3,dcvz,dpx33,dvz1
      real(dp)    :: app,acc,amm
      real(dp)    :: appj,accj,ammj
      real(dp)    :: alre,udx1q, checksum
      integer :: kstartp

      integer :: ie,je,ke,n
      real(dp) :: vze

      if(kstart.eq.1) then
       kstartp=2
      else
       kstartp=kstart
      endif

      alre=al/ren
      udx1q=dx1q

      do kc=kstartp,kend
        km=kc-1
        kp=kc+1
        udx3 = al*udx3c(kc)
        amm=am3ck(kc)
        acc=ac3ck(kc)
        app=ap3ck(kc)
        
!RO    Moving lower wall

        jc=1
        jp=jc+1
        ammj=am3j(jc)
        accj=ac3j(jc)
        appj=ap3j(jc)
        do ic=1,nxm
         im=imv(ic)
         ip=ipv(ic)

!   viscous terms
         dvz1=(vz(im,jc,kc) -2.0d0*vz(ic,jc,kc) +vz(ip,jc,kc))*udx1q
         dvz2=vz(ic,jp,kc)*appj+vz(ic,jc,kc)*accj+vel3lw*ammj
         dvz3=vz(ic,jc,kp)*app+vz(ic,jc,kc)*acc+vz(ic,jc,km)*amm
         dcvz=dvz2+dvz3+dvz1

!  component of grad(pr) along x3 direction
 
         dpx33=(pr(ic,jc,kc)-pr(ic,jc,km))*udx3

         rhs(ic,jc,kc)=(ga*qcap(ic,jc,kc)+ro*ru3(ic,jc,kc) &
                           +alre*dcvz-dpx33)*dt 

         ru3(ic,jc,kc)=qcap(ic,jc,kc)

        end do !ic loop

!RO    Inner points
        
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,jm,jp,ic,ip,im,ammj,accj,appj) &
!$OMP  PRIVATE(dvz1,dvz2,dvz3,dcvz,dpx33)
        do jc=2,nym-1
          jm=jmv(jc)
          jp=jpv(jc)
          ammj=am3j(jc)
          accj=ac3j(jc)
          appj=ap3j(jc)
            do ic=1,nxm
             im=imv(ic)
             ip=ipv(ic)
             dvz1=(vz(im,jc,kc)-2.0d0*vz(ic,jc,kc)+vz(ip,jc,kc))*udx1q
             dvz2=vz(ic,jp,kc)*appj+vz(ic,jc,kc)*accj+vz(ic,jm,kc)*ammj
             dvz3=vz(ic,jc,kp)*app+vz(ic,jc,kc)*acc+vz(ic,jc,km)*amm
             dcvz=dvz2+dvz3+dvz1

             dpx33=(pr(ic,jc,kc)-pr(ic,jc,km))*udx3

             rhs(ic,jc,kc)=(ga*qcap(ic,jc,kc)+ro*ru3(ic,jc,kc) &
                          +alre*dcvz-dpx33)*dt 
             ru3(ic,jc,kc)=qcap(ic,jc,kc)

         enddo
       enddo
!$OMP  END PARALLEL DO
       
!RO   Upper wall

      jc=nym
      jm=jc-1
      ammj=am3j(jc)
      accj=ac3j(jc)
      appj=ap3j(jc)
      do ic=1,nxm
       im=imv(ic)
       ip=ipv(ic)
       dvz1=(vz(im,jc,kc)-2.0d0*vz(ic,jc,kc)+vz(ip,jc,kc))*udx1q
       dvz2=vel3uw*appj+vz(ic,jc,kc)*accj+vz(ic,jm,kc)*ammj
       dvz3=vz(ic,jc,kp)*app+vz(ic,jc,kc)*acc+vz(ic,jc,km)*amm
       dcvz=dvz2+dvz3+dvz1

       dpx33=(pr(ic,jc,kc)-pr(ic,jc,km))*udx3
       rhs(ic,jc,kc)=(ga*qcap(ic,jc,kc)+ro*ru3(ic,jc,kc) &
                          +alre*dcvz-dpx33)*dt 
       ru3(ic,jc,kc)=qcap(ic,jc,kc)

       end do !ic loop

      enddo


         do n=1,npunfx(3)
           ic=indgeo(3,n,1)
           jc=indgeo(3,n,2)
           kc=indgeo(3,n,3)
           ie=indgeoe(3,n,1)
           je=indgeoe(3,n,2)
           ke=indgeoe(3,n,3)
!          target from the current value at the interpolation point
           vze=vz(ie,je,ke)
!
!      External boundaries
!
           rhs(ic,jc,kc) = -vz(ic,jc,kc) + vze*distb(3,n)
         end do

        do n=1,npunifx(3)
         ic=indgeoee(3,n,1)
         jc=indgeoee(3,n,2)
         kc=indgeoee(3,n,3)
         rhs(ic,jc,kc) = -vz(ic,jc,kc) 
        end do


      call SolveImpX(3,beta)
      call SolveImpVXZ_Y(3)
      call SolveImpVZ_Z

      return
      end
