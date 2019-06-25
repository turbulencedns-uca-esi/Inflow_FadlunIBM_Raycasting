!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CreateGrid.F90                                 !
!    CONTAINS: subroutine CreateGrid                      !
!                                                         ! 
!    PURPOSE: Compute the indices, grid, grid metrics     !
!     and coefficients for differentiation                !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CreateGrid
      use param
      implicit none
      integer :: jc,kc,ic,km,kp,jm,jp
      integer  :: j,k,n2mo,n3mo,nclip,i
      real, dimension(1:n2) :: etay
      real, dimension(1:n2+500) :: etaym
      real, dimension(1:n3) :: etaz
      real, dimension(1:n3+500) :: etazm
      real :: tstr, y2dp, tstr3, z2dp
      real :: x1,x2,x3,etain,delet
      real:: a33,a33m,a33p
      real:: a22,a22m,a22p

      dx1=real(n1m)/rext
      dx2=real(n2m)/rext2
      dx3=real(n3m)/alx3

      dx1q=dx1*dx1                                                      
      dx2q=dx2*dx2                                                      
      dx3q=dx3*dx3                                                      

!
!!  X direction (periodic) 
!
      do ic=1,n1m
        imv(ic)=ic-1
        ipv(ic)=ic+1
        if(ic.eq.1) imv(ic)=n1m
        if(ic.eq.n1m) ipv(ic)=1
      enddo

!
!!    For fftw 
!

      do ic = 1,n1+1
       imhv(ic) = mod(ic,n1m/2+1)
       if(imhv(ic).eq.0) imhv(ic) = n1m/2 + 1
      enddo

!
!   Y direction (Walls)
!

!EP   Threaded for CPU affinity

!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc)
      do jc=1,n2
        jmv(jc)=jc-1
        jpv(jc)=jc+1
        if(jc.eq.1) jmv(jc)=jc
        if(jc.eq.n2m) jpv(jc)=jc
        if(jc.eq.n2) jpv(jc)=jc
      enddo
!$OMP  END PARALLEL DO


      do jc=1,n2m
        jpc(jc)=jpv(jc)-jc
        jmc(jc)=jc-jmv(jc)
      enddo



!
!     Z direction 
!

      do kc=1,n3m
        kmv(kc)=kc-1
        kpv(kc)=kc+1
        if(kc.eq.1) kmv(kc)=kc
        if(kc.eq.n3m) kpv(kc)=kc
      end do

      do kc=1,n3m
        kpc(kc)=kpv(kc)-kc
        kmc(kc)=kc-kmv(kc)
        kup(kc)=1-kpc(kc)
        kum(kc)=1-kmc(kc)
      enddo

!    ------ COORDINATE DEFINITIONS ------
!
!     X COORDINATE DEFINITION
!
!     UNIFORM GRID
!
        do  i=1,n1
         x1=real(i-1)/real(n1m)
         xc(i)= rext*x1
        end do
      do i=1,n1m
        xm(i)=(xc(i)+xc(i+1))*0.5d0
      end do

!
!     Y COORDINATE DEFINITION
!


      if (istr.eq.0) then
        do j=1,n2
          x2=real(j-1)/real(n2m)
          yc(j)=rext2*x2
        enddo
      endif

      tstr=tanh(strr)

       if (istr.eq.4) then
        yc(1)=0.0d0
        do j=2,n2
         y2dp=float(2*j-n2-1)/float(n2m)
         yc(k)=(1+tanh(strr*y2dp)/tstr)*0.5*rext2
        end do
       end if


      if(istr.eq.6) then
       nclip = int(strr)
       n2mo = n2+nclip+nclip
       do j=1,n2mo
        etaym(j)=+cos(pi*(float(j)-0.5)/float(n2mo))
       end do
      do j=1,n2
        etay(j)=etaym(j+nclip)
      end do
      delet = etay(1)-etay(n2)
      etain = etay(1)
      do j=1,n2
        etay(j)=etay(j)/(0.5*delet)
      end do

      yc(1) = 0.
      do j=2,n2m
        yc(j) = rext2*(1.-etay(j))*0.5
      end do
      yc(n2) = rext2
      endif

!m=======================================
!     STAGGERED COORDINATES AND
!     METRIC QUANTITIES
!
      do j=1,n2m
        ym(j)=(yc(j)+yc(j+1))*0.5d0
        g2ym(j)=(yc(j+1)-yc(j))*dx2
      end do
      do j=2,n2m
        g2yc(j)=(yc(j+1)-yc(j-1))*dx2*0.5d0
      end do
      g2yc(1)=(yc(2)-yc(1))*dx2
      g2yc(n2)=(yc(n2)-yc(n2m))*dx2

      do j=1,n2m
       udx2m(j) = dx2/g2ym(j)
       udx2c(j) = dx2/g2yc(j)
      end do
      udx2c(n2) = dx2/g2yc(n2)

!
!!    Z COORDINATE DEFINITION
!

!
!!    UNIFORM GRID
!

      if (istr3.eq.0) then
        do k=1,n3
          x3=real(k-1)/real(n3m)
          etaz(k)=alx3*x3
          zz(k)=etaz(k)
        enddo
      endif


!!      
!!     CLUSTERING AT THE EXTERNAL RADIAL WALL 
!!                      and  
!!            CLUSTERING AT THE AXIS 
!!     

      tstr3=tanh(str3)

        if (istr3.eq.4) then
         zz(1)=0.0d0
         do k=2,n3
          z2dp=float(2*k-n3-1)/float(n3m)
          zz(k)=(1+tanh(str3*z2dp)/tstr3)*0.5*alx3
          if(zz(k).lt.0.or.zz(k).gt.alx3)then
           write(*,*)'Forza la griglia: ','zc(',k,')=',zz(k)
           stop
          endif
         end do
        end if



      if(istr3.eq.6) then
      nclip = int(str3)
      n3mo = n3+nclip+nclip
      do k=1,n3mo
        etazm(k)=+cos(pi*(float(k)-0.5)/float(n3mo))
      end do
      do k=1,n3
        etaz(k)=etazm(k+nclip)
      end do
      delet = etaz(1)-etaz(n3)
      etain = etaz(1)
      do k=1,n3
        etaz(k)=etaz(k)/(0.5*delet)
      end do
      zz(1) = 0.
      do k=2,n3m
        zz(k) = alx3*(1.-etaz(k))*0.5
      end do
      zz(n3) = alx3
      endif
      
!m-----------------------------------------
!
!     STAGGERED COORDINATES AND
!     METRIC QUANTITIES
!
      do k=1,n3m
        zm(k)=(zz(k)+zz(k+1))*0.5d0
        g3zm(k)=(zz(k+1)-zz(k))*dx3
      enddo
      do k=2,n3m
        g3zc(k)=(zz(k+1)-zz(k-1))*dx3*0.5d0
      enddo
      g3zc(1)=(zz(2)-zz(1))*dx3
      g3zc(n3)= (zz(n3)-zz(n3m))*dx3


      do k=1,n3m
        udx3m(k) = dx3/g3zm(k)
        udx3c(k) = dx3/g3zc(k)
      end do
      udx3c(n3) = dx3/g3zc(n3)

!
!
! ---------  WRITE GRID INFORMATION  ----------
!

      if(ismaster) then

      open(unit=78,file='xcor.out',status='unknown')
      do i=1,n1
        write(78,345) i,xc(i),xm(i)
      end do
      close(78)
      open(unit=78,file='ycor.out',status='unknown')
      do j=1,n2
        write(78,345) j,yc(j),ym(j),g2yc(j),g2ym(j)
      end do
      close(78)
      open(unit=78,file='zcor.out',status='unknown')
      do k=1,n3
        write(78,345) k,zz(k),zm(k),g3zc(k),g3zm(k)
      end do
      close(78)
 345  format(i4,4(2x,e23.15))

      endif
!
!
! ---------  DERIVATIVE INFORMATION (old coetar.F) ------
!

      am2j(1)=0.0d0
      ap2j(1)=0.0d0
      ac2j(1)=1.0d0
      do jc=2,n2m
       jm=jc-1
       jp=jc+1
       a22=dx2q/g2yc(jc)
       a22p=1.d0/g2ym(jc)
       a22m=1.d0/g2ym(jm)
       ap2j(jc)=a22*a22p
       am2j(jc)=a22*a22m
       ac2j(jc)=-(a22*a22p+a22*a22m)
      enddo
      am2j(n2)=0.0d0
      ap2j(n2)=0.0d0
      ac2j(n2)=1.0d0


!     dens sidewall adiabatic

      do jc=2,n2m-1
       jp=jpv(jc)
       a22=dx2q/g2ym(jc)
       a22p= a22/g2yc(jp)
       a22m= a22/g2yc(jc)
       ap3j(jc)=a22p
       am3j(jc)=a22m
       ac3j(jc)=-(a22p+a22m)
       apscj(jc)=a22p
       amscj(jc)=a22m
       acscj(jc)=-(a22p+a22m)
      enddo


      jc=n2m
      jp=jc+1
      jm=jc-1
      a22=dx2q/g2ym(jc)
      a22p=+a22/g2yc(jp)
      a22m=+a22/g2yc(jc)
      apscj(jc)=0.d0
      amscj(jc)=a22m
      acscj(jc)=-a22m
      am3j(jc)=a22m
      ap3j(jc)=2.0d0*inslwn*a22p
      ac3j(jc)= -(a22m+inslwn*a22p*2.0d0)

      jc=1
      jp=jc+1
      jm=jc-1
      a22=dx2q/g2ym(jc)
      a22p= +a22/g2yc(jp)
      a22m= +a22/g2yc(jc)
      apscj(jc)=a22p
      amscj(jc)=0.d0
      acscj(jc)=-a22p
      ap3j(jc)=a22p
      am3j(jc)=2.0d0*a22m*inslws
      ac3j(jc)=-(a22p+2.0d0*inslws*a22m)

!
!
!  ***********  coefficients for q3   for x3 differentation
!  c means centered that is at k location
!
      am3ck(1)=0.d0
      ap3ck(1)=0.d0
      ac3ck(1)=1.d0
      do kc=2,n3m
      km=kc-1
      kp=kc+1
      a33=dx3q/g3zc(kc)
      a33p=1.d0/g3zm(kc)
      a33m=1.d0/g3zm(km)
      ap3ck(kc)=a33*a33p
      am3ck(kc)=a33*a33m
      ac3ck(kc)=-(ap3ck(kc)+am3ck(kc))
      enddo
      am3ck(n3)=0.d0
      ap3ck(n3)=0.d0
      ac3ck(n3)=1.d0
!
!
!  **coefficients for q1, q2 ap3sk,am3sk,ac3sk
!   for x3 differentation, s means staggered that is at k+1/2 location
!
      do kc=2,n3m-1
      kp=kc+1
      km=kc-1
      a33=dx3q/g3zm(kc)
      a33p= +a33/g3zc(kp)
      a33m= +a33/g3zc(kc)
      ap3sk(kc)=a33p
      am3sk(kc)=a33m
      ac3sk(kc)=-(ap3sk(kc)+am3sk(kc))
      ap3ssk(kc)=a33p
      am3ssk(kc)=a33m
      ac3ssk(kc)=-(ap3sk(kc)+am3sk(kc))
      enddo
!    
!    lower wall  bound. conditions  indicated by inslws
!    differemtiation of sec. derivative at 1+1/2
!    
      kc=1
      kp=kc+1
      a33=dx3q/g3zm(kc)
      a33p= +a33/g3zc(kp)
      a33m= +a33/g3zc(kc)
      ap3sk(kc)=a33p
      am3sk(kc)=0.d0
      ac3sk(kc)=-(a33p+a33m*2.d0)
      ap3ssk(kc)=a33p
      am3ssk(kc)=0.d0
      ac3ssk(kc)=-(a33p+a33m*2.d0)
!    
!    upper wall  bound. conditions  indicated by inslws
!    differentiation of sec. derivative at n3-1/2
!    
      kc=n3m
      kp=kc+1
      a33=dx3q/g3zm(kc)
      a33p= +a33/g3zc(kp)
      a33m= +a33/g3zc(kc)
      am3sk(kc)=a33m
      ap3sk(kc)=0.d0
      ac3sk(kc)=-(a33m+a33p*2.d0)
      am3ssk(kc)=a33m
      ap3ssk(kc)=0.d0
      ac3ssk(kc)=-(a33m+a33p*2.d0)

      return                                                            
      end                                                               
