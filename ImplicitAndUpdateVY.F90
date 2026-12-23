!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ImplicitAndUpdateVY.F90                        !
!    CONTAINS: subroutine ImplicitAndUpdateVY             !
!                                                         ! 
!    PURPOSE: Compute the linear terms associated to      !
!     the velocity in the y (wall-bounded) dimension      !
!     and call the implicit solver                        !
!     After this routine, the velocity field in y has     !
!     been updated to the new timestep                    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateVY
      use param
      use local_arrays, only: vy,pr,rhs,dph,ru2
      use mpi_param, only: kstart,kend
      use ibm_param
      use outflow_vars

      implicit none
      integer :: jc,kc,km,kp,jp,jm,ic,im,ip
      integer :: kstartp, kendp
      real(dp)    :: amm,app,acc
      real(dp)    :: ammj,appj,accj
      real(dp)    :: dcvy,dpx22
      real(dp)    :: d22vy,d33vy,d11vy
      real(dp)    :: alre,udx1q,udx2
      real(dp)    :: checksum
      real(dp)    :: codea, codeb

      integer :: ie,je,ke,n
      real(dp) :: vye

      alre=al/ren
      udx1q=dx1q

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
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,jm,jp,ic,ip,im,ammj,accj,appj,udx2) &
!$OMP  PRIVATE(d11vy,d22vy,d33vy,dcvy,dpx22)
          do jc=2,nym
           jm=jc-1
           jp=jc+1
           ammj=am2j(jc)
           accj=ac2j(jc)
           appj=ap2j(jc)
           udx2=al*udx2c(jc)
            do ic=1,nxm
            im=imv(ic)
            ip=ipv(ic)

!    viscid terms

            d11vy=(vy(ip,jc,kc)-2.0d0*vy(ic,jc,kc)+vy(im,jc,kc))*udx1q
            d22vy=vy(ic,jp,kc)*appj+vy(ic,jc,kc)*accj+vy(ic,jm,kc)*ammj
            d33vy=vy(ic,jc,kp)*app+vy(ic,jc,kc)*acc+vy(ic,jc,km)*amm
            dcvy=d22vy+d33vy+d11vy

!   component of grad(pr) along 2 direction

            dpx22=(pr(ic,jc,kc)-pr(ic,jm,kc))*udx2


            rhs(ic,jc,kc)=(ga*dph(ic,jc,kc)+ro*ru2(ic,jc,kc) &
                          +alre*dcvy-dpx22)*dt
            ru2(ic,jc,kc)=dph(ic,jc,kc)

         enddo
       enddo
!$OMP  END PARALLEL DO
      enddo


!RO    Take into account inflow / outflow conditions

!
!       INFLOW
!

          if(kstart.eq.1) then
          kc=1
          kp=kc+1
          codea = dx3q/(g3zc(kp)*g3zm(kc))
          codeb = dx3q/(g3zc(kc)*g3zm(kc))
          do jc=2,nym
           jp=jc+1
           jm=jc-1
           ammj=am2j(jc)
           accj=ac2j(jc)
           appj=ap2j(jc)
            do ic=1,nxm
             im=imv(ic)
             ip=ipv(ic)
             d11vy=(vy(ip,jc,kc)-2.d0*vy(ic,jc,kc)+vy(im,jc,kc))*udx1q
             d22vy=vy(ic,jp,kc)*appj+vy(ic,jc,kc)*accj+vy(ic,jm,kc)*ammj
             d33vy=((vy(ic,jc,kp)-vy(ic,jc,kc))*codea -  &
                    (vy(ic,jc,kc)-qb2s(ic,jc) )*codeb*2.d0 )
 
            dcvy = d11vy + d22vy + d33vy

            dpx22=(pr(ic,jc,kc)-pr(ic,jm,kc))*udx2c(jc)*al
 
              rhs(ic,jc,kc)=+(ga*dph(ic,jc,kc)+ro*ru2(ic,jc,kc) &
                          +alre*dcvy-dpx22)*dt
 
              ru2(ic,jc,kc)=dph(ic,jc,kc)
           end do
          end do
         end if
!
!       UPPER WALL
!
          if (kend.eq.nzm) then
          kc=nzm
          km=kc-1
          kp=kc+1
          codea = dx3q/(g3zc(kp)*g3zm(kc))
          codeb = dx3q/(g3zc(kc)*g3zm(kc))
            do jc=2,nym
             jm=jc-1
             jp=jc+1
             ammj=am2j(jc)
             accj=ac2j(jc)
             appj=ap2j(jc)
              do ic=1,nxm
                 im=imv(ic)
                 ip=ipv(ic)
              d11vy=(vy(ip,jc,kc)-2.d0*vy(ic,jc,kc)+vy(im,jc,kc))*udx1q
            d22vy=vy(ic,jp,kc)*appj+vy(ic,jc,kc)*accj+vy(ic,jm,kc)*ammj
             d33vy=((qb2n(ic,jc)-vy(ic,jc,kc))*codea*2.d0 - &
                    (vy(ic,jc,kc)-vy(ic,jc,km))*codeb ) 
 
            dcvy = d11vy + d22vy + d33vy
 
            dpx22=(pr(ic,jc,kc)-pr(ic,jm,kc))*udx2c(jc)*al

              rhs(ic,jc,kc)=+(ga*dph(ic,jc,kc)+ro*ru2(ic,jc,kc) &
                          +alre*dcvy-dpx22)*dt

              ru2(ic,jc,kc)=dph(ic,jc,kc)
             end do
            end do
           end if

         do n=1,npunfx(2)
             ic=indgeo(2,n,1)
             jc=indgeo(2,n,2)
             kc=indgeo(2,n,3)
             ie=indgeoe(2,n,1)
             je=indgeoe(2,n,2)
             ke=indgeoe(2,n,3)
!            target from the current value at the interpolation point
             vye=vy(ie,je,ke)
!
!     External boundaries
!
             rhs(ic,jc,kc) = -vy(ic,jc,kc) + vye*distb(2,n)

         end do

        do n=1,npunifx(2)
         ic=indgeoee(2,n,1)
         jc=indgeoee(2,n,2)
         kc=indgeoee(2,n,3)
         rhs(ic,jc,kc) = -vy(ic,jc,kc) 
        end do


      call SolveImpX(2,beta)
      call SolveImpVY_Y
      call SolveImpVY_Z

      vy(:,ny,:) = 0.0d0
      vy(:,1,:) = 0.0d0

     
      return
      end
