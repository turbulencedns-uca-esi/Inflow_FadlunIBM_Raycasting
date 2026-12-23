!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: um_ib.f90                                      !
!    CONTAINS: subroutine ibgrid3d and more               !
!                                                         ! 
!    PURPOSE: Raycasting routines to read in .stl and     !
!         calculate appropriate matrices for IBM          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

          subroutine ibgrid3d (ni,nj,nk,th,rr,zz,mpugeo,nb,xyzb,kfirst,klast)
          use precision_mod, only: dp
!
!         Tags the grid of each component against the STL and builds the
!         IBM point lists for cells k=kfirst..klast only (the caller's
!         slab). The tag arrays cover that range plus one ghost plane on
!         each side. Points are appended to the ibm_param lists, which
!         grow as needed; the order is the same as a whole-domain pass
!         restricted to these planes (k, then j, then i).
!
          use ibm_param, only: indgeo,indgeoe,indgeoee,distb, &
                               npunfx,npunifx,ibm_reserve
          implicit none
          integer ni,nj,nk,nb,mpugeo,kfirst,klast
          real(dp) :: th(ni),rr(nj),zz(nk),xyzb(mpugeo,9)
          real(dp),    dimension(:,:  ), allocatable :: xp,yp
          real(dp),    dimension(:    ), allocatable :: zp
          integer, dimension(:,:,:), allocatable :: ibpoint
          integer nx,ny,nz,isclive3d
          integer i,j,k,loop,itmp,ie,je,ke,ntrp,n,k1,k2,kl,ku
          real(dp) :: wp,xm,ym,zm

          npunifx=0
          npunfx=0

          do loop=1,4
           write(*,*)'Loop: ',loop
!          loop 1: vx (xc,ym,zm); 2: vy (xm,yc,zm); 3: vz (xm,ym,zz);
!          4: scalar (xm,ym,zm)
           nx=ni-1
           ny=nj-1
           nz=nk-1
           if (loop.eq.2) ny=nj
           if (loop.eq.3) nz=nk
           allocate(xp(nx,ny),yp(nx,ny),zp(nz))
           if (loop.eq.3) then
            zp=zz
           else
            do k=1,nz
             zp(k)=0.5d0*(zz(k)+zz(k+1))
            enddo
           endif
           do j=1,ny
            do i=1,nx
             if (loop.eq.1) then
              xp(i,j)=th(i)
             else
              xp(i,j)=0.5d0*(th(i)+th(i+1))
             endif
             if (loop.eq.2) then
              yp(i,j)=rr(j)
             else
              yp(i,j)=0.5d0*(rr(j)+rr(j+1))
             endif
            enddo
           enddo

           k1=max(1,kfirst)
           k2=min(nz,klast)
           if (k1.le.k2) then
            kl=max(1,k1-1)
            ku=min(nz,k2+1)
            allocate(ibpoint(nx,ny,kl:ku))
            ibpoint=1

            call tag3d(xp,yp,zp,nx,ny,nz,mpugeo,nb,xyzb,ibpoint,1,nx,1,ny,kl,ku)

            do k=k1,k2
             do j=1,ny
              do i=1,nx
               itmp = isclive3d(i,j,k,nx,ny,nz,kl,ku,ibpoint)
               if (itmp.eq. 0) then
                n = npunfx(loop) + 1
                call ibm_reserve(n,0)
                call int3d(i,j,k,nx,ny,nz,kl,ku,xp,yp,zp,mpugeo,nb,xyzb,ibpoint,ie,je,ke,wp,xm,ym,zm,ntrp)
                npunfx(loop) = n
                indgeo (loop,n,1)=i
                indgeo (loop,n,2)=j
                indgeo (loop,n,3)=k
                indgeoe(loop,n,1)=ie
                indgeoe(loop,n,2)=je
                indgeoe(loop,n,3)=ke
                distb(loop,n)=wp
               end if
               if (itmp.eq.-1) then
                n = npunifx(loop) + 1
                call ibm_reserve(0,n)
                npunifx(loop) = n
                indgeoee(loop,n,1)=i
                indgeoee(loop,n,2)=j
                indgeoee(loop,n,3)=k
               end if
              enddo
             enddo
            enddo
            deallocate(ibpoint)
           endif

           deallocate(xp,yp,zp)
          enddo   ! loop over components

          return
          end subroutine ibgrid3d
!...................................................................................
!***********************************************************************************
          subroutine intersect_triangle(orig,dir,vert0,vert1,vert2,t,u,v,intersect)
          use precision_mod, only: dp

          implicit none
          integer intersect
          real(dp) :: u,v,t,det,inv_det
          real(dp), dimension (3) ::  edge1,edge2,tvec,pvec,qvec,orig,dir,vert0,vert1,vert2
          real(dp) :: epsilon

          epsilon = 1.0d-12

            t = 0.d0
            u = 0.d0
            v = 0.d0

!.....find vectors for two edges sharing vert0 
            call sub(edge1, vert1, vert0)
            call sub(edge2, vert2, vert0)

!.....begin calculating determinant - also used to calculate U parameter 
            call cross(pvec, dir, edge2)

!.....if determinant is near zero, ray lies in plane of triangle 
            call dot(det, edge1, pvec)

            if (det.gt.-epsilon.and.det.lt.epsilon) then
               intersect = 2
               return
            endif
            inv_det = 1.0d0 / det

!......calculate distance from vert0 to ray origin 
            call sub(tvec, orig, vert0)

!.....calculate U parameter and test bounds 
            call dot(u, tvec, pvec)
            u = u * inv_det

            if (u.lt.0.0d0.or.u.gt.1.0d0) then
               intersect = 3
               return
            endif

!.....prepare to test V parameter 
            call cross(qvec, tvec, edge1)

!.....calculate V parameter and test bounds 
            call dot(v, dir, qvec)
            v = v * inv_det

            if (v.lt.0.0d0.or.(u+v).gt.1.0d0) then
               intersect = 3
               return
            endif

!.....calculate t, ray intersects triangle 
            call dot(t, edge2, qvec)
            t = t * inv_det

            intersect = 1

            return
          end subroutine intersect_triangle
!...................................................................................
!***********************************************************************************
          subroutine dot(xy,x,y)
          use precision_mod, only: dp

          implicit none
          real(dp) :: x(3),y(3),xy

          xy = x(1)*y(1)+x(2)*y(2)+x(3)*y(3)
          return
          end subroutine dot
!...................................................................................
!***********************************************************************************
          subroutine  sub(xmy,x,y)
          use precision_mod, only: dp

          implicit none
          real(dp) :: x(3),y(3),xmy(3)

          xmy = x-y
          return
          end subroutine sub
!...................................................................................
!***********************************************************************************
          subroutine  cross(xcy,x,y)
          use precision_mod, only: dp
          implicit none
          real(dp) :: x(3),y(3),xcy(3)

          xcy(1) = x(2)*y(3)-y(2)*x(3)
          xcy(2) = x(3)*y(1)-y(3)*x(1)
          xcy(3) = x(1)*y(2)-y(1)*x(2)
          return
          end subroutine cross
!...................................................................................
!***********************************************************************************
          subroutine segtriint(x1,y1,z1,x2,y2,z2,xa,ya,za,xb,yb,zb,xc,yc,zc,xm,ym,zm,iflag)
          use precision_mod, only: dp
          implicit none
          real(dp) :: x1,y1,z1,x2,y2,z2,xa,ya,za,xb,yb,zb,xc,yc,zc,xm,ym,zm
          real(dp) :: q(3),r(3),va(3),vb(3),vc(3),t,u,v
          integer iflag,code
!
!...redefine ray as origin plus lenght vector
!
          q(1) = x1
          q(2) = y1
          q(3) = z1
          r(1) = x2-x1
          r(2) = y2-y1
          r(3) = z2-z1
          va(1) = xa
          va(2) = ya
          va(3) = za
          vb(1) = xb
          vb(2) = yb
          vb(3) = zb
          vc(1) = xc
          vc(2) = yc
          vc(3) = zc

          iflag = 0
          call intersect_triangle(q,r,va,vb,vc,t,u,v,code)
          if (code.eq.2) call intersect_triangle(q,r,va,vc,vb,t,u,v,code)
           
          xm = q(1)+t*r(1)
          ym = q(2)+t*r(2)
          zm = q(3)+t*r(3)

          if (code.eq.1) iflag = 1
          return
          end subroutine segtriint
!...................................................................................
!***********************************************************************************
          integer function isclive3d(i,j,k,ni,nj,nk,kl,ku,ibcc)

          implicit none
          integer i,j,k,ni,nj,nk,kl,ku,ibcc(ni,nj,kl:ku)
          integer ibv0,ibv1,ibv2,ibv3,ibv4,ibv5,ibv6,ibsum
          integer im,ip,jm,jp,km,kp

          im = max(1 ,i-1)
          ip = min(ni,i+1)
          jm = max(1 ,j-1)
          jp = min(nj,j+1)
          km = max(1 ,k-1)
          kp = min(nk,k+1)
          if (i.eq.1 ) im = ni !---periodicità su X
          if (i.eq.ni) ip = 1    !---periodicità su X
!         y is wall-bounded: no periodic wrap (jm/jp are clamped above)


          ibv0  = ibcc (i ,j ,k )
          ibv1  = ibcc (im,j ,k )
          ibv2  = ibcc (ip,j ,k )
          ibv3  = ibcc (i ,jm,k )
          ibv4  = ibcc (i ,jp,k )
          ibv5  = ibcc (i ,j ,km)
          ibv6  = ibcc (i ,j ,kp)
          ibsum = 0
          ibsum = ibv1+ibv2+ibv3+ibv4+ibv5+ibv6

          if(abs(ibsum).eq.0) goto 123
          if(abs(ibsum).eq.2) goto 123
          if(abs(ibsum).eq.4) goto 123
          if(abs(ibsum).eq.6) goto 123
          write(*,*) 'RAELLY WARNING',ibsum
!          pause
123       continue

          if ((ibv0.eq.-1).and.(ibsum.ge.-6)) isclive3d = -1  ! ins
          if ((ibv0.eq.1).and.(ibsum.eq. 6)) isclive3d =  1  ! ext                
          if ((ibv0.eq.1).and.(ibsum.lt. 6)) isclive3d =  0  ! int            

          if (isclive3d.eq.0) then
!             if (i.eq.1.or.i.eq.ni) isclive3d = -1
!             if (j.eq.1.or.j.eq.nj) isclive3d = -1
!             if (k.eq.1.or.k.eq.nk) isclive3d = -1
          endif

          return
          end function isclive3d
!...................................................................................
!***********************************************************************************
          subroutine int3d(i,j,k,nx,ny,nz,kl,ku,xp,yp,zp,mpugeo,nb,xyzb,ibcc,ie,je,ke,wp,xm,ym,zm,ntrp)
          use precision_mod, only: dp

          implicit none
          integer i,j,k,nx,ny,nz,nb,id,n,mpugeo,ntr1,ntr2,ntr3,ntrp
          integer im,ip,jm,jp,km,kp,ie,je,ke
          real(dp) :: xp(nx,ny),yp(nx,ny),zp(nz),w(7),wi(7),wp,wpi
          real(dp) :: xyzb(mpugeo,9),norm(6),normp
          real(dp) :: xcc,xccm,xccp,ycc,yccm,yccp,zcc,zccp,zccm
          real(dp) :: di,dj,dk,dm,wmax,wmin
          real(dp) :: d,wfip,wfjp,wfim,wfjm,wsum,wwal
          real(dp) :: xm,ym,zm,xmt,ymt,zmt,xm1,ym1,zm1,xm2,ym2,zm2,xm3,ym3,zm3
          real(dp) :: dist1,dist2p,dist2m,distmp,distmt,distpt
          integer iflag,jflag,kflag,iflagt,nsh,ish
          real(dp) :: period,xc0
          integer kl,ku
          integer ibcc(nx,ny,kl:ku),ibv0,ibv1,ibv2,ibv3,ibv4,ibv5,ibv6,ibsum
          real(dp) :: xa,ya,za,xb,yb,zb,xc,yc,zc
          real(dp) :: minxaxbxc,minyaybyc,minzazbzc
          real(dp) :: maxxaxbxc,maxyaybyc,maxzazbzc
          real(dp) :: ycen,zcen,omegat,erre,theta,pig,vty
          real(dp) :: vyi,vzi,vri,vthi
          real(dp) :: vyj,vzj,vrj,vthj
          real(dp) :: vyk,vzk,vrk,vthk

          w=0.d0
          wmax=0.d0
          wmin=0.d0

          im = max(1 ,i-1)
          ip = min(nx,i+1)
          jm = max(1 ,j-1)
          jp = min(ny,j+1)
          km = max(1 ,k-1)
          kp = min(nz,k+1)
          if (i.eq.1 ) im = nx   !---periodicità su X    
          if (i.eq.nx) ip = 1
!         y is wall-bounded: no periodic wrap (jm/jp are clamped above)


          ibv0  = ibcc (i ,j ,k )
          ibv1  = ibcc (im,j ,k )
          ibv2  = ibcc (ip,j ,k )
          ibv3  = ibcc (i ,jm,k )
          ibv4  = ibcc (i ,jp,k )
          ibv5  = ibcc (i ,j ,km)
          ibv6  = ibcc (i ,j ,kp)
          ibsum = ibv1+ibv2+ibv3+ibv4+ibv5+ibv6

          if (ibv0 .ne. 1) write(*,*)'WARNING IBV0 ',ibv0
          if (abs(ibsum) .eq. 6) write(*,*)'WARNING IBVSUM ',ibsum

          zcc  = zp(k)
          ycc  = yp(i,j)
          xcc  = xp(i,j)

          if (ibv1.ne.ibv2) then
!            x is periodic and uniform. At i=1 and i=nx the neighbour
!            across the boundary is shifted by one period so the segment
!            spans only the two adjacent cells; the copy shifted the other
!            way is also tested so a body crossing x=0 is found from both
!            sides of the domain.
             period = real(nx,dp)*(xp(2,j)-xp(1,j))
             nsh = 1
             if (i.eq.1 .or. i.eq.nx) nsh = 2
             do ish=1,nsh
             yccm = yp(im,j)
             yccp = yp(ip,j)
             xccm = xp(im,j)
             xccp = xp(ip,j)
             xc0  = xcc
             if (i.eq.1) then
                if (ish.eq.1) then
                   xccm = xccm-period
                else
                   xccp = xccp+period
                   xc0  = xcc+period
                endif
             endif
             if (i.eq.nx) then
                if (ish.eq.1) then
                   xccp = xccp+period
                else
                   xccm = xccm-period
                   xc0  = xcc-period
                endif
             endif
             do n=1,nb
                xa = xyzb(n,1)
                ya = xyzb(n,2)
                za = xyzb(n,3)
                xb = xyzb(n,4)
                yb = xyzb(n,5)
                zb = xyzb(n,6)
                xc = xyzb(n,7)
                yc = xyzb(n,8)
                zc = xyzb(n,9)

                minxaxbxc = min(xa,xb,xc)
                minyaybyc = min(ya,yb,yc)
                minzazbzc = min(za,zb,zc)
                maxxaxbxc = max(xa,xb,xc)
                maxyaybyc = max(ya,yb,yc)
                maxzazbzc = max(za,zb,zc)

                if (zcc.ge.minzazbzc.and.zcc.le.maxzazbzc) then
                   call segtriint(xccm,yccm,zcc,xccp,yccp,zcc,xa,ya,za,xb,yb,zb,xc,yc,zc,xmt,ymt,zmt,iflagt)
                   if (iflagt.eq.1) then
                      distmp=sqrt((yccm-yccp)**2+(xccm-xccp)**2)
                      distmt=sqrt((yccm-ymt )**2+(xccm-xmt )**2)
                      distpt=sqrt((yccp-ymt )**2+(xccp-xmt )**2)
                      if (1.001d0*distmp.ge.(distmt+distpt))then
                         xm1 = xmt
                         ym1 = ymt
                         zm1 = zmt
                         dist1 =sqrt((ycc -ym1)**2+(xc0 -xm1)**2)
                         dist2p=sqrt((yccp-ym1)**2+(xccp-xm1)**2)
                         dist2m=sqrt((yccm-ym1)**2+(xccm-xm1)**2)
                         if (ibv1.eq.1) w(1) = dist1/dist2m
                         if (ibv2.eq.1) w(2) = dist1/dist2p
                         if (w(1).ne.0.0d0.and.w(2).ne.0.0d0) write(*,*) 'REALLY WARNING:iflag'
                         ntr1=n
!                        crossing point in the unshifted frame
                         xm1 = xm1-(xc0-xcc)
                      endif
                   endif
                endif
               enddo
             enddo   ! ish
            endif
!'
            if (ibv3.ne.ibv4) then
               yccm = yp(i,jm)
               yccp = yp(i,jp)
               xccm = xp(i,jm)
               xccp = xp(i,jp)
               do n=1,nb
                  xa = xyzb(n,1)
                  ya = xyzb(n,2)
                  za = xyzb(n,3)
                  xb = xyzb(n,4)
                  yb = xyzb(n,5)
                  zb = xyzb(n,6)
                  xc = xyzb(n,7)
                  yc = xyzb(n,8)
                  zc = xyzb(n,9)
!                  
                  minxaxbxc = min(xa,xb,xc)
                  minyaybyc = min(ya,yb,yc)
                  minzazbzc = min(za,zb,zc)
                  maxxaxbxc = max(xa,xb,xc)
                  maxyaybyc = max(ya,yb,yc)
                  maxzazbzc = max(za,zb,zc)

                  if (zcc.ge.minzazbzc.and.zcc.le.maxzazbzc) then
                     call segtriint(xccm,yccm,zcc,xccp,yccp,zcc,xa,ya,za,xb,yb,zb,xc,yc,zc,xmt,ymt,zmt,iflagt)

                     if (iflagt.eq.1) then
                        distmp=sqrt((yccm-yccp)**2+(xccm-xccp)**2)
                        distmt=sqrt((yccm-ymt )**2+(xccm-xmt )**2)
                        distpt=sqrt((yccp-ymt )**2+(xccp-xmt )**2)

                        if (1.001d0*distmp.ge.(distmt+distpt))then
                           xm2 = xmt
                           ym2 = ymt
                           zm2 = zmt
                           dist1 =sqrt((ycc -ym2)**2+(xcc -xm2)**2)
                           dist2p=sqrt((yccp-ym2)**2+(xccp-xm2)**2)
                           dist2m=sqrt((yccm-ym2)**2+(xccm-xm2)**2)
                           if (ibv3.eq.1) w(3) = dist1/dist2m
                           if (ibv4.eq.1) w(4) = dist1/dist2p
                           if (w(3).ne.0.0d0.and.w(4).ne.0.0d0) write(*,*) 'REALLY WARNING:jflag'
                           ntr2=n
                        endif
                     endif
                  endif
               enddo
            endif
!'
            if (ibv5.ne.ibv6) then
               zccm = zp(km)
               zccp = zp(kp)
               do n=1,nb
                  xa = xyzb(n,1)
                  ya = xyzb(n,2)
                  za = xyzb(n,3)
                  xb = xyzb(n,4)
                  yb = xyzb(n,5)
                  zb = xyzb(n,6)
                  xc = xyzb(n,7)
                  yc = xyzb(n,8)
                  zc = xyzb(n,9)
                  
                  minxaxbxc = min(xa,xb,xc)
                  minyaybyc = min(ya,yb,yc)
                  minzazbzc = min(za,zb,zc)
                  maxxaxbxc = max(xa,xb,xc)
                  maxyaybyc = max(ya,yb,yc)
                  maxzazbzc = max(za,zb,zc)

                  if ((ycc.ge.minyaybyc.and.ycc.le.maxyaybyc).and.(xcc.ge.minxaxbxc.and.xcc.le.maxxaxbxc)) then
                     call segtriint(xcc,ycc,zccm,xcc,ycc,zccp,xa,ya,za,xb,yb,zb,xc,yc,zc,xmt,ymt,zmt,iflagt)

                     if (iflagt.eq.1) then
                        if (zmt.ge.zccm.and.zmt.le.zccp) then
                           xm3 = xmt
                           ym3 = ymt
                           zm3 = zmt
                           if (ibv5.eq.1) w (5) = (zcc -zm3)/(zccm-zm3)
                           if (ibv6.eq.1) w (6) = (zcc -zm3)/(zccp-zm3)
                           if (w(5).ne.0.0d0.and.w(6).ne.0.0d0) write(*,*) 'REALLY WARNING:kflag'
                           ntr3=n
                        endif
                     endif
                  endif
               enddo
            endif
!'
            wmax = maxval(w)
            wmin = minval(w)
            if (wmax.gt.1.0d0) write(*,*) 'REALLY WARNING:w>1.0',wmax
            if ((xcc.ne.xmt).and.(ycc.ne.ymt).and.(zcc.ne.zmt)) write(*,*) 'REALLY WARNING:w=0.0'

            if (wmin.lt.0.0d0) write(*,*) 'REALLY WARNING:w<0.0',wmin

            ie=i
            je=j
            ke=k
            id=0
            wp=1.0d0

            do n=1,6
               if (w(n).gt.0.000001d0.and.w(n).lt.wp) then
                  wp = w(n)
                  id=n
               endif
7382        enddo

!         No valid wall crossing was found along any grid line. Do not
!         keep a self-referencing target (ie=i, distb=1): force the point
!         to the body value instead (distb=0).
          if (id.eq.0) then
             wp = 0.0d0
             ntrp = 0
          endif

          if (id.eq.1)ie=im
          if (id.eq.2)ie=ip
          if (id.eq.3)je=jm
          if (id.eq.4)je=jp
          if (id.eq.5)ke=km
          if (id.eq.6)ke=kp
          if (id.eq.1.or.id.eq.2)then
             xm = xm1
             ym = ym1
             zm = zm1
             ntrp=ntr1
          endif
          if (id.eq.3.or.id.eq.4)then
             xm = xm2
             ym = ym2
             zm = zm2
             ntrp=ntr2
          endif
          if (id.eq.5.or.id.eq.6)then
             xm = xm3
             ym = ym3
             zm = zm3
             ntrp=ntr3
          endif

          return
          end subroutine int3d
!...................................................................................
!***********************************************************************************
          subroutine tag3d(x,y,z,ni,nj,nk,mpugeo,nb,xyzb,ibs,nii,nif,nji,njf,nki,nkf)
          use precision_mod, only: dp

          implicit none
          integer nb,ni,nj,nk,iflag,icross,ncross,i1,i2,isave,n,nins,next,mpugeo,found
          integer nii,nif,nji,njf,nki,nkf
          integer ibs(ni,nj,nki:nkf),i,j,k,ica
          real(dp) :: xyzb(mpugeo,9),x(ni,nj),y(ni,nj),z(nk)
          integer, parameter :: mcross=1000
          real(dp) :: xcc,ycc,zcc,xm,ym,zm,zcross(mcross),zcrosso(mcross),ztmin
          real(dp) :: xa,ya,za,xb,yb,zb,xc,yc,zc
          real(dp) :: jitx,jity,zlo,zhi
          integer itry

          nins=0
          next=0

!         ray offsets (a millionth of the grid spacing) and ray extent
          jitx = 1.0d-6*sqrt(2.0d0)*abs(x(min(2,ni),1)-x(1,1))
          jity = 1.0d-6*sqrt(3.0d0)*abs(y(1,nj)-y(1,1))/real(max(nj-1,1),dp)
          zlo  = min(-100.0d0, z(1)-1.0d0)
          zhi  = max( 100.0d0, z(nk)+1.0d0)

          do i=nii,nif
             do j=nji,njf
!               Cast the ray through a point offset from the grid line by a
!               tiny amount with an irrational x:y ratio, so it cannot pass
!               exactly through a mesh edge or vertex (grid-aligned STLs
!               would otherwise give double or grazing hits and flip the
!               parity of the whole column). Every hit is then a real
!               crossing and no deduplication is needed. If the count is
!               still odd (open mesh or bad luck), retry with another offset.
                do itry=1,4
                xcc = x(i,j) + jitx*real(itry,dp)
                ycc = y(i,j) + jity*real(itry,dp)
                icross = 0
                do n=1,nb
                   xa = xyzb(n,1)
                   ya = xyzb(n,2)
                   za = xyzb(n,3)
                   xb = xyzb(n,4)
                   yb = xyzb(n,5)
                   zb = xyzb(n,6)
                   xc = xyzb(n,7)
                   yc = xyzb(n,8)
                   zc = xyzb(n,9)

                   if ((ycc.ge.min(ya,yb,yc).and.ycc.le.max(ya,yb,yc)).and.       &
                       (xcc.ge.min(xa,xb,xc).and.xcc.le.max(xa,xb,xc))) then
                      call segtriint(xcc,ycc,zlo,xcc,ycc,zhi,xa,ya,za,xb,yb,zb,xc,yc,zc,xm,ym,zm,iflag)
                      if (iflag.eq.1) then
                         icross = icross+1
                         if (icross.gt.mcross) then
                            write(*,*) 'tag3d: more than ',mcross, &
                                       ' ray crossings; increase mcross'
                            stop
                         endif
                         zcross(icross) = zm
                      endif
                   endif
                enddo
                ncross = icross
                if (mod(ncross,2).eq.0) exit
                enddo   ! itry
                if (mod(ncross,2).ne.0) then
                   write(*,*) 'tag3d: odd number of ray crossings at i,j=', &
                              i,j,'; is the STL watertight?'
                endif

                do i1=1,ncross
                   ztmin = 1.0d10
                   do i2=1,ncross
                      if (zcross(i2).le.ztmin) then
                         ztmin = zcross(i2)
                         isave = i2;
                      endif
                   enddo
                   zcrosso(i1) = ztmin
                   zcross (isave) = 2.0d10
                enddo

                do k=nki,nkf
                   zcc = z(k)
                   do icross=1,ncross
                      if (zcrosso(icross) .le. zcc) ibs(i,j,k) = -ibs(i,j,k)
                   enddo
                   if(ibs(i,j,k).eq.-1) nins=nins+1
                   if(ibs(i,j,k).eq.1)  next=next+1
                enddo

               enddo
            enddo

          return
          end subroutine tag3d
!...................................................................................
!***********************************************************************************
          subroutine ReadSTL(namefile)
          use precision_mod, only: dp
!
!         Reads an STL file, binary or ASCII, into xyzbfx(nbfx,9)
!         (ibm_param) and sets stlsum, the sum of all vertex coordinates.
!         The format is detected from the file size: a binary STL is an
!         80-byte header, a 4-byte triangle count n and 50 bytes per
!         triangle, so its size is exactly 84+50n (binary STL is
!         little-endian, as on x86). Otherwise the file is read as ASCII:
!         every "vertex x y z" line is taken, in any case and across any
!         number of solids, and other lines are ignored. Normals are not
!         read (they are not used).
!
          use ibm_param, only: nbfx, xyzbfx, stlsum
          implicit none
          character(*), intent(in) :: namefile
          logical :: ex, binary
          integer :: u, ios, n, nv, t
          integer(kind=4) :: n32
          integer(kind=2) :: attr
          integer(kind=8) :: fsize
          real(kind=4) :: rn(3), rv(9)
          character(len=80) :: header
          character(len=512) :: line, word
          real(dp) :: v(3)

          inquire(file=trim(namefile), exist=ex)
          if (.not.ex) then
             write(*,*) 'ReadSTL: STL file not found: ', trim(namefile)
             call MpiAbort
          endif

          binary = .false.
          open(newunit=u, file=trim(namefile), access='stream', &
               form='unformatted', status='old', action='read')
          inquire(unit=u, size=fsize)
          if (fsize.ge.84) then
             read(u, pos=1) header
             read(u) n32
             if (n32.gt.0 .and. fsize.eq.84_8+50_8*int(n32,8)) binary = .true.
          endif

          if (binary) then
             nbfx = n32
             if (allocated(xyzbfx)) deallocate(xyzbfx)
             allocate(xyzbfx(nbfx,9))
             do t=1,nbfx
                read(u, iostat=ios) rn, rv, attr
                if (ios.ne.0) then
                   write(*,*) 'ReadSTL: binary STL ends early at triangle ',t
                   call MpiAbort
                endif
                xyzbfx(t,1:9) = real(rv,kind(v))
             enddo
             close(u)
          else
             close(u)
!            ASCII: first count the vertex lines, then read them
             nv = 0
             do n=1,2
                open(newunit=u, file=trim(namefile), status='old', &
                     action='read', form='formatted')
                nv = 0
                do
                   read(u, '(a)', iostat=ios) line
                   if (ios.ne.0) exit
                   line = adjustl(line)
                   word = line(1:6)
                   call lowercase(word)
                   if (word(1:6).eq.'vertex') then
                      nv = nv+1
                      if (n.eq.2) then
                         read(line(7:), *, iostat=ios) v
                         if (ios.ne.0) then
                            write(*,*) 'ReadSTL: bad vertex line: ', trim(line)
                            call MpiAbort
                         endif
                         t = (nv-1)/3+1
                         xyzbfx(t, 3*mod(nv-1,3)+1:3*mod(nv-1,3)+3) = v
                      endif
                   endif
                enddo
                close(u)
                if (n.eq.1) then
                   if (nv.eq.0 .or. mod(nv,3).ne.0) then
                      write(*,*) 'ReadSTL: ', trim(namefile), &
                         ' is not a valid STL (', nv, ' vertex lines)'
                      call MpiAbort
                   endif
                   nbfx = nv/3
                   if (allocated(xyzbfx)) deallocate(xyzbfx)
                   allocate(xyzbfx(nbfx,9))
                endif
             enddo
          endif

          stlsum = sum(xyzbfx)
          if (binary) then
             write(*,*) ' binary STL with ',nbfx,' surface triangles'
          else
             write(*,*) ' ASCII STL with ',nbfx,' surface triangles'
          endif

          contains

          subroutine lowercase(s)
          character(*), intent(inout) :: s
          integer :: i
          do i=1,len(s)
             if (s(i:i).ge.'A' .and. s(i:i).le.'Z') &
                s(i:i) = achar(iachar(s(i:i))+32)
          enddo
          end subroutine lowercase

          end subroutine ReadSTL
!...................................................................................
