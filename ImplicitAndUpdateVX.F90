!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ImplicitAndUpdateVX.F90                        !
!    CONTAINS: subroutine ImplicitAndUpdateVX             !
!                                                         ! 
!    PURPOSE: Compute the linear terms associated to      !
!     the velocity in the X (periodic) direction and call !
!     the implicit solver. After this routine, the        !
!     vertical velocity has been updated to the new       !
!     timestep                                            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateVX
      use param
      use local_arrays, only: pr,rhs,ru1,vx,dq
      use mpi_param, only: kstart,kend
      use ibm_param
      use outflow_vars

      implicit none
      integer :: jc,kc,km,kp,jp,jm,ic,im,ip
      integer :: kstartp, kendp
      real(dp)    :: udx1,amm,acc,app
      real(dp)    :: dcvx,dpx11
      real(dp)    :: d22vx,d33vx,d11vx
      real(dp)    :: alre,udx1q
      real(dp)    :: ammj,accj,appj
      real(dp)    :: codea, codeb

      integer :: ie,je,ke,n
      real(dp) :: vxe

      alre=al/ren

      udx1=dx1*al
      udx1q=dx1q


!
!  compute the rhs of the factored equation
!  everything at i,j+1/2,k+1/2
!
!    points inside the flowfield
!
      if (kstart.eq.1) then
       kstartp=2
      else
       kstartp=kstart
      end if

      if (kend.eq.nzm) then
       kendp=nzm-1
      else
       kendp=kend
      end if

      do kc=kstartp,kendp
       km=kmv(kc)
       kp=kpv(kc)
       amm=am3sk(kc)
       acc=ac3sk(kc)
       app=ap3sk(kc)

!RO    Moving lower wall 
       jc=1
       jp=jc+1
       ammj=am3j(jc)
       accj=ac3j(jc)
       appj=ap3j(jc)
       do ic=1,nxm
        im=imv(ic)
        ip=ipv(ic)

!   x-second derivative of vx

        d11vx=(vx(ip,jc,kc)-2.0d0*vx(ic,jc,kc)+vx(im,jc,kc))*udx1q

!   y-second derivative of vx

        d22vx=vx(ic,jp,kc)*appj+vx(ic,jc,kc)*accj+vel1lw*ammj

!   z-second derivative of vx

        d33vx=vx(ic,jc,kp)*app+vx(ic,jc,kc)*acc+vx(ic,jc,km)*amm

!    viscid terms

        dcvx=d11vx+d22vx+d33vx

!   component of grad(pr) along 2 direction

        dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1

        rhs(ic,jc,kc)=(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                          +alre*dcvx-dpx11)*dt

        ru1(ic,jc,kc)=dq(ic,jc,kc)
       enddo

!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,jm,jp,ic,ip,im,ammj,accj,appj) &
!$OMP  PRIVATE(d11vx,d22vx,d33vx,dcvx,dpx11)
       do jc=2,nym-1
        jm=jmv(jc)
        jp=jpv(jc)
        ammj=am3j(jc)
        accj=ac3j(jc)
        appj=ap3j(jc)
         do ic=1,nxm
         im=imv(ic)
         ip=ipv(ic)

!    viscid terms
          d11vx=(vx(ip,jc,kc)-2.0d0*vx(ic,jc,kc)+vx(im,jc,kc))*udx1q
          d22vx=vx(ic,jp,kc)*appj+vx(ic,jc,kc)*accj+vx(ic,jm,kc)*ammj
          d33vx=vx(ic,jc,kp)*app+vx(ic,jc,kc)*acc+vx(ic,jc,km)*amm
          dcvx=d11vx+d22vx+d33vx

!   component of grad(pr) along 2 direction

          dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1

          rhs(ic,jc,kc)=(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                          +alre*dcvx-dpx11)*dt

          ru1(ic,jc,kc)=dq(ic,jc,kc)
         enddo
       enddo
!$OMP  END PARALLEL DO
       jc=nym
       jm=jc-1
       ammj=am3j(jc)
       accj=ac3j(jc)
       appj=ap3j(jc)
       do ic=1,nxm
        im=imv(ic)
        ip=ipv(ic)

!   viscous terms

         d11vx=(vx(ip,jc,kc)-2.0d0*vx(ic,jc,kc)+vx(im,jc,kc))*udx1q
         d22vx=vel1uw*appj+vx(ic,jc,kc)*accj+vx(ic,jm,kc)*ammj
         d33vx=vx(ic,jc,kp)*app+vx(ic,jc,kc)*acc+vx(ic,jc,km)*amm
         dcvx=d11vx+d22vx+d33vx

!   component of grad(pr) along 2 direction
         dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1

         rhs(ic,jc,kc)=(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                          +alre*dcvx-dpx11)*dt

         ru1(ic,jc,kc)=dq(ic,jc,kc)
       enddo
      enddo


!RO    Inflow special conditions

        if (kstart.eq.1) then
        kc=1
        kp=kc+1
        codea = dx3q/(g3zc(kp)*g3zm(kc))
        codeb = dx3q/(g3zc(kc)*g3zm(kc))
       
!RO    LOWER WALL
        jc=1
        jp=jc+1
        do ic=1,nxm
         ip=ipv(ic)
         im=imv(ic)

         d11vx=(vx(ip,jc,kc)-vx(ic,jc,kc)*2.d0+vx(im,jc,kc))*udx1q
         d22vx=vx(ic,jp,kc)*ap3j(jc)+vx(ic,jc,kc)*ac3j(jc)+vel1lw*am3j(jc)
         d33vx=((vx(ic,jc,kp)-vx(ic,jc,kc))*codea   -  &
                    (vx(ic,jc,kc)-qb1s(ic,jc) )*codeb*2.d0 )
         dcvx = d11vx + d22vx + d33vx

         dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1

         rhs(ic,jc,kc)=+(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                          +alre*dcvx-dpx11)*dt

         ru1(ic,jc,kc)=dq(ic,jc,kc)

        end do


        do jc=2,nym-1
         jp=jpv(jc)
         jm=jmv(jc)
         do ic=1,nxm
          ip=ipv(ic)
          im=imv(ic)

          d11vx=(vx(ip,jc,kc)-vx(ic,jc,kc)*2.d0+vx(im,jc,kc))*udx1q
          d22vx=vx(ic,jp,kc)*ap3j(jc)+vx(ic,jc,kc)*ac3j(jc)+vx(ic,jm,kc)*am3j(jc)
          d33vx=((vx(ic,jc,kp)-vx(ic,jc,kc))*codea   -  &
                    (vx(ic,jc,kc)-qb1s(ic,jc) )*codeb*2.d0 )
          dcvx = d11vx + d22vx + d33vx
          dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1

          rhs(ic,jc,kc)=+(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                          +alre*dcvx-dpx11)*dt

           ru1(ic,jc,kc)=dq(ic,jc,kc)

         end do
        end do

!RO     Upper Wall
        jc=nym
        jm=jc-1
        do ic=1,nxm

          ip=ipv(ic)
          im=imv(ic)
          d11vx=(vx(ip,jc,kc)-vx(ic,jc,kc)*2.d0+vx(im,jc,kc))*udx1q
          d22vx=vel1uw*ap3j(jc)+vx(ic,jc,kc)*ac3j(jc)+vx(ic,jm,kc)*am3j(jc)
          d33vx=((vx(ic,jc,kp)-vx(ic,jc,kc))*codea   -  &
             (vx(ic,jc,kc)-qb1s(ic,jc) )*codeb*2.d0 )
          dcvx = d11vx + d22vx + d33vx
          dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1
          rhs(ic,jc,kc)=+(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                          +alre*dcvx-dpx11)*dt

          ru1(ic,jc,kc)=dq(ic,jc,kc)

        end do

       end if !kstart.eq.1


!RO    OUTFLOW

       if (kend.eq.nzm) then
        
        kc=nzm
        kp=kc+1
        km=kc-1
        codea = dx3q/(g3zc(kp)*g3zm(kc))
        codeb = dx3q/(g3zc(kc)*g3zm(kc))
      
         jc=1
         jp=jc+1
         do ic=1,nxm
          ip=ipv(ic)
          im=imv(ic)
          d11vx=(vx(ip,jc,kc)-vx(ic,jc,kc)*2.d0+vx(im,jc,kc))*udx1q
          d22vx=vx(ic,jp,kc)*ap3j(jc)+vx(ic,jc,kc)*ac3j(jc) &
                 +vel1lw*am3j(jc)
          d33vx=((qb1n(ic,jc)-vx(ic,jc,kc))*codea*2.d0 - &
                 (vx(ic,jc,kc)-vx(ic,jc,km))*codeb ) 
          dcvx = d11vx + d22vx + d33vx
          dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1
          rhs(ic,jc,kc)=+(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                     +alre*dcvx-dpx11)*dt
          ru1(ic,jc,kc)=dq(ic,jc,kc)
        end do

        do jc=2,nym-1
           jp=jpv(jc)
           jm=jmv(jc)
           do ic=1,nxm
              ip=ipv(ic)
              im=imv(ic)
              d11vx=(vx(ip,jc,kc)-vx(ic,jc,kc)*2.d0+vx(im,jc,kc))*udx1q
              d22vx=vx(ic,jp,kc)*ap3j(jc)+vx(ic,jc,kc)*ac3j(jc) &
                    +vx(ic,jm,kc)*am3j(jc)
             d33vx=((qb1n(ic,jc)-vx(ic,jc,kc))*codea*2.d0 - &
                    (vx(ic,jc,kc)-vx(ic,jc,km))*codeb ) 
            dcvx = d11vx + d22vx + d33vx

            dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1
 
            rhs(ic,jc,kc)=+(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                       +alre*dcvx-dpx11)*dt
 
            ru1(ic,jc,kc)=dq(ic,jc,kc)
          end do
         end do 
      
         jc=nym
         jm=jc-1
           do ic=1,nxm
              ip=ipv(ic)
              im=imv(ic)

             d11vx=(vx(ip,jc,kc)-vx(ic,jc,kc)*2.d0+vx(im,jc,kc))* udx1q
             d22vx=vel1uw*ap3j(jc)+vx(ic,jc,kc)*ac3j(jc) &
                    +vx(ic,jm,kc)*am3j(jc)
             d33vx=((qb1n(ic,jc)-vx(ic,jc,kc))*codea*2.d0 - &
                    (vx(ic,jc,kc)-vx(ic,jc,km))*codeb ) 
 
            dcvx = d11vx + d22vx + d33vx

            dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1

            rhs(ic,jc,kc)=+(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                       +alre*dcvx-dpx11)*dt
 
            ru1(ic,jc,kc)=dq(ic,jc,kc)
          end do

        end if     ! kend.eq.nzm

!
!      External boundaries
!
        do n=1,npunfx(1)
         ic=indgeo(1,n,1)
         jc=indgeo(1,n,2)
         kc=indgeo(1,n,3)
         ie=indgeoe(1,n,1)
         je=indgeoe(1,n,2)
         ke=indgeoe(1,n,3)
!        target from the current value at the interpolation point (the
!        linear-in-time extrapolation that was here is unstable)
         vxe=vx(ie,je,ke)
         rhs(ic,jc,kc) = -vx(ic,jc,kc) + vxe*distb(1,n)
        end do

        do n=1,npunifx(1)
         ic=indgeoee(1,n,1)
         jc=indgeoee(1,n,2)
         kc=indgeoee(1,n,3)
         rhs(ic,jc,kc) = -vx(ic,jc,kc) 
        end do



      call SolveImpX(1,beta)
      call SolveImpVXZ_Y(1)
      call SolveImpVX_Z
      
      vx(nx,:,:) = vx(1,:,:)
     
      return
      end
