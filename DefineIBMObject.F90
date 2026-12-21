!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: DefineIBMObject.F90                            !
!    CONTAINS: subroutine DefineIBMObject                 !
!                                                         ! 
!    PURPOSE: Compute the matrices for immersing a fixed  !
!      object into the flow which is defined by equations !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


      subroutine DefineIBMObject
      use param
      use ibm_param
      use mpi_param, only: kstart,kend

      implicit none
      integer :: i,j,k,l,n,kstartp
      integer :: km,kp,jm,jp,im,ip

      real, allocatable, dimension(:,:) :: strct
      integer :: sy, sz,xtr

      real    :: xe, xem, xep
      real    :: ye, yem, yep
      real    :: ze, zem, zep, c1, c2
      real    :: delta1x, delta2x
      real    :: objst, slope, sqhw

      objst = 0.1
      slope = 4.0

      npunt=0
      npunr=0
      npunz=0
!
!     IDENTIFICATION OF THE GRID POINTS IN THE BODY
!     (BOUNDARY + INNER PART)
!
!
      allocate(forclo(1:nx,1:ny,kstart:kend))

      sqhw = 0.05

      do l = 1,4 !{ velocity components and scalar (l=4, cell centres)
      n=0
      forclo = 0.0d0

!     l = 1   Q_1 vel. component
!     l = 2   Q_2 vel. component
!     l = 3   Q_3 vel. component

      do k=kstart,kend
       do j=1,nym
        do i=1,nxm
         km=kmv(k)
         kp=kpv(k)
         xe=xm(i)
         ye=ym(j)-ylen/2.0  ! Center object in y
         ze=zm(k)-zlen/2.0  ! Center object in z
         if(l.eq.1) xe=xc(i)
         if(l.eq.2) ye=yc(j)-ylen/2.0
         if(l.eq.3) then
           ze=zz(k)-zlen/2.0
           zem=zz(km)-zlen/2.0
           zep=zz(kp)-zlen/2.0
         end if
         c1 = ye+ze
         c2 = ye-ze
!
!    Flue definition through three lines. Tag objects inside
!
          if((c1.lt.sqhw).and.(c1.gt.-sqhw).and.(c2.lt.sqhw) &
            .and.(c2.gt.-sqhw)) then
!          if((ye.lt.sqhw).and.(ye.gt.-sqhw).and.(ze.lt.sqhw) &
!            .and.(ze.gt.-sqhw)) then
           n=n+1
           if(n.gt.mpun) then
            write(*,*) "DefineIBMObject: too many points for", &
                       " component ",l,"; increase mpun"
            call MpiAbort
           end if
           indgeo(l,n,1)=i
           indgeo(l,n,2)=j
           indgeo(l,n,3)=k
           indgeoe(l,n,1)=i
           indgeoe(l,n,2)=j
           indgeoe(l,n,3)=k
           distb(l,n)= 0.
           forclo(i,j,k) = 1.
          end if

          end do
        end do
      end do

      if(l.eq.1) then
        if(n.gt.mpun) &
        write(*,*) 'Dim max di indgeot e'' stata superata n=',n
        npunfx(1)= n
        write(6,332)npunfx(1)
 332  format(5x,'For Vx N ='i7)
      end if
      if(l.eq.2) then
        if(n.gt.mpun) &
        write(*,*) 'Dim max di indgeor e'' stata superata n=',n
        npunfx(2)= n
        write(6,331)npunfx(2)
 331  format(5x,'For Vy N ='i7)
      end if
      if(l.eq.3) then
        if(n.gt.mpun) &
        write(*,*) 'Dim max di indgeoz e'' stata superata n=',n
        npunfx(3)= n
        write(6,330)npunfx(3)
 330  format(5x,'For Vz N ='i7)
      end if
      if(l.eq.4) then
        if(n.gt.mpun) &
        write(*,*) 'Dim max di indgeoz e'' stata superata n=',n
        npunfx(4)= n
        write(6,333)npunfx(4)
 333  format(5x,'For Dens N ='i7)
      end if
      end do   !} end do over the 3 velocity components and scalar

      npunifx=0


      return
      end

