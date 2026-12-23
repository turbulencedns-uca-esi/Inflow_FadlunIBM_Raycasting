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
      integer  :: j,k,nymo,nzmo,nclip,i
      real(dp), dimension(1:ny) :: etay
      real(dp), dimension(1:ny+500) :: etaym
      real(dp), dimension(1:nz) :: etaz
      real(dp), dimension(1:nz+500) :: etazm
      real(dp) :: tstr, y2dp, tstr3, z2dp
      real(dp) :: x1,x2,x3,etain,delet
      real(dp):: a33,a33m,a33p
      real(dp):: a22,a22m,a22p

      dx1=real(nxm,dp)/xlen
      dx2=real(nym,dp)/ylen
      dx3=real(nzm,dp)/zlen

      dx1q=dx1*dx1                                                      
      dx2q=dx2*dx2                                                      
      dx3q=dx3*dx3                                                      

!
!!  X direction (periodic) 
!
      do ic=1,nxm
        imv(ic)=ic-1
        ipv(ic)=ic+1
        if(ic.eq.1) imv(ic)=nxm
        if(ic.eq.nxm) ipv(ic)=1
      enddo

!
!!    For fftw 
!

      do ic = 1,nx+1
       imhv(ic) = mod(ic,nxm/2+1)
       if(imhv(ic).eq.0) imhv(ic) = nxm/2 + 1
      enddo

!
!   Y direction (Walls)
!

!EP   Threaded for CPU affinity

!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc)
      do jc=1,ny
        jmv(jc)=jc-1
        jpv(jc)=jc+1
        if(jc.eq.1) jmv(jc)=jc
        if(jc.eq.nym) jpv(jc)=jc
        if(jc.eq.ny) jpv(jc)=jc
      enddo
!$OMP  END PARALLEL DO


      do jc=1,nym
        jpc(jc)=jpv(jc)-jc
        jmc(jc)=jc-jmv(jc)
      enddo



!
!     Z direction 
!

      do kc=1,nzm
        kmv(kc)=kc-1
        kpv(kc)=kc+1
        if(kc.eq.1) kmv(kc)=kc
        if(kc.eq.nzm) kpv(kc)=kc
      end do

      do kc=1,nzm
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
        do  i=1,nx
         x1=real(i-1,dp)/real(nxm,dp)
         xc(i)= xlen*x1
        end do
      do i=1,nxm
        xm(i)=(xc(i)+xc(i+1))*0.5d0
      end do

!
!     Y COORDINATE DEFINITION
!


      if (istr.ne.0.and.istr.ne.4.and.istr.ne.6) then
        if(ismaster) write(6,*) 'CreateGrid: unsupported istr = ',istr, &
                                ' (use 0, 4 or 6)'
        call MpiAbort
      endif

      if (istr.eq.0) then
        do j=1,ny
          x2=real(j-1,dp)/real(nym,dp)
          yc(j)=ylen*x2
        enddo
      endif

      tstr=tanh(strr)

       if (istr.eq.4) then
        yc(1)=0.0d0
        do j=2,ny
         y2dp=real(2*j-ny-1,dp)/real(nym,dp)
         yc(j)=(1+tanh(strr*y2dp)/tstr)*0.5d0*ylen
        end do
       end if


      if(istr.eq.6) then
       nclip = int(strr)
       nymo = ny+nclip+nclip
       do j=1,nymo
        etaym(j)=+cos(pi*(real(j,dp)-0.5d0)/real(nymo,dp))
       end do
      do j=1,ny
        etay(j)=etaym(j+nclip)
      end do
      delet = etay(1)-etay(ny)
      etain = etay(1)
      do j=1,ny
        etay(j)=etay(j)/(0.5d0*delet)
      end do

      yc(1) = 0.d0
      do j=2,nym
        yc(j) = ylen*(1.d0-etay(j))*0.5d0
      end do
      yc(ny) = ylen
      endif

!m=======================================
!     STAGGERED COORDINATES AND
!     METRIC QUANTITIES
!
      do j=1,nym
        ym(j)=(yc(j)+yc(j+1))*0.5d0
        g2ym(j)=(yc(j+1)-yc(j))*dx2
      end do
      do j=2,nym
        g2yc(j)=(yc(j+1)-yc(j-1))*dx2*0.5d0
      end do
      g2yc(1)=(yc(2)-yc(1))*dx2
      g2yc(ny)=(yc(ny)-yc(nym))*dx2

      do j=1,nym
       udx2m(j) = dx2/g2ym(j)
       udx2c(j) = dx2/g2yc(j)
      end do
      udx2c(ny) = dx2/g2yc(ny)

!
!!    Z COORDINATE DEFINITION
!

!
!!    UNIFORM GRID
!

      if (istr3.eq.0) then
        do k=1,nz
          x3=real(k-1,dp)/real(nzm,dp)
          etaz(k)=zlen*x3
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
         do k=2,nz
          z2dp=real(2*k-nz-1,dp)/real(nzm,dp)
          zz(k)=(1+tanh(str3*z2dp)/tstr3)*0.5d0*zlen
          if(zz(k).lt.0.or.zz(k).gt.zlen)then
           write(*,*)'Forza la griglia: ','zc(',k,')=',zz(k)
           stop
          endif
         end do
        end if



      if(istr3.eq.6) then
      nclip = int(str3)
      nzmo = nz+nclip+nclip
      do k=1,nzmo
        etazm(k)=+cos(pi*(real(k,dp)-0.5d0)/real(nzmo,dp))
      end do
      do k=1,nz
        etaz(k)=etazm(k+nclip)
      end do
      delet = etaz(1)-etaz(nz)
      etain = etaz(1)
      do k=1,nz
        etaz(k)=etaz(k)/(0.5d0*delet)
      end do
      zz(1) = 0.d0
      do k=2,nzm
        zz(k) = zlen*(1.d0-etaz(k))*0.5d0
      end do
      zz(nz) = zlen
      endif
      
!m-----------------------------------------
!
!     STAGGERED COORDINATES AND
!     METRIC QUANTITIES
!
      do k=1,nzm
        zm(k)=(zz(k)+zz(k+1))*0.5d0
        g3zm(k)=(zz(k+1)-zz(k))*dx3
      enddo
      do k=2,nzm
        g3zc(k)=(zz(k+1)-zz(k-1))*dx3*0.5d0
      enddo
      g3zc(1)=(zz(2)-zz(1))*dx3
      g3zc(nz)= (zz(nz)-zz(nzm))*dx3


      do k=1,nzm
        udx3m(k) = dx3/g3zm(k)
        udx3c(k) = dx3/g3zc(k)
      end do
      udx3c(nz) = dx3/g3zc(nz)

!
!
! ---------  WRITE GRID INFORMATION  ----------
!

      if(ismaster) then

      open(unit=78,file='xcor.out',status='unknown')
      do i=1,nx
        write(78,345) i,xc(i),xm(i)
      end do
      close(78)
      open(unit=78,file='ycor.out',status='unknown')
      do j=1,ny
        write(78,345) j,yc(j),ym(j),g2yc(j),g2ym(j)
      end do
      close(78)
      open(unit=78,file='zcor.out',status='unknown')
      do k=1,nz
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
      do jc=2,nym
       jm=jc-1
       jp=jc+1
       a22=dx2q/g2yc(jc)
       a22p=1.d0/g2ym(jc)
       a22m=1.d0/g2ym(jm)
       ap2j(jc)=a22*a22p
       am2j(jc)=a22*a22m
       ac2j(jc)=-(a22*a22p+a22*a22m)
      enddo
      am2j(ny)=0.0d0
      ap2j(ny)=0.0d0
      ac2j(ny)=1.0d0


!     dens sidewall adiabatic

      do jc=2,nym-1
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


      jc=nym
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
      do kc=2,nzm
      km=kc-1
      kp=kc+1
      a33=dx3q/g3zc(kc)
      a33p=1.d0/g3zm(kc)
      a33m=1.d0/g3zm(km)
      ap3ck(kc)=a33*a33p
      am3ck(kc)=a33*a33m
      ac3ck(kc)=-(ap3ck(kc)+am3ck(kc))
      enddo
      am3ck(nz)=0.d0
      ap3ck(nz)=0.d0
      ac3ck(nz)=1.d0
!
!
!  **coefficients for q1, q2 ap3sk,am3sk,ac3sk
!   for x3 differentation, s means staggered that is at k+1/2 location
!
      do kc=2,nzm-1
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
!    differentiation of sec. derivative at nz-1/2
!    
      kc=nzm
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
