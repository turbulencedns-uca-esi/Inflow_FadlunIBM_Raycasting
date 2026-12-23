      subroutine interp(arrold,arrnew,nxo,nyo,nzo, &
       istro3,stro3,istroy,stroy,intvar,kstarto,kendo)
! Trilinear interpolation to new grid for MPI
! continua.dat files.
! Old and new grids are compared in coordinates normalised to [0,1]
! in each direction: the old y and z grids are rebuilt from their
! stretching parameters (as in CreateGrid), the new ones are taken from
! the model's coordinate arrays. A change of xlen, ylen or zlen therefore
! stretches the field. x is periodic; y is wall-bounded (no wrap, values
! beyond the outermost data point are clamped).
!
! E.P. van der Poel 2012
      use param
      use mpih
      use mpi_param, only: kstart,kend
      implicit none
      integer :: istro3,istroy,reqi(16)
      real(dp) :: stro3,stroy
      integer,intent(in) :: intvar,nyo,nzo,nxo
      integer,intent(in) :: kstarto,kendo

      real(dp),intent(out),dimension(1:nx,1:ny,kstart:kend) :: arrnew
      real(dp),dimension(1:nxo,1:nyo,kstarto-1:kendo+1) :: arrold
      real(dp),dimension(0:nxo+1) :: tcold,tmold
      real(dp),dimension(1:nx) :: tcnew,tmnew
      real(dp),dimension(0:nyo+1) :: rcold,rmold
      real(dp),dimension(1:ny) :: rcnew,rmnew
      real(dp),dimension(0:nzo+1) :: zzold,zmold
      real(dp),dimension(1:nz) :: zznew,zmnew

      real(dp), dimension(0:nxo+1) :: xold
      real(dp), dimension(0:nyo+1) :: yold
      real(dp), dimension(0:nzo+1) :: zold
      real(dp), dimension(1:nx) :: xnew
      real(dp), dimension(1:ny) :: ynew
      real(dp), dimension(1:nz) :: znew

      real(dp) :: bn(6),an(8)

      real(dp) :: rloc,zloc,tloc
      real(dp) :: bix1,bix2,biy1,biy2,biz1,biz2,bix,biy,biz
      integer :: j,k,i,l,jhi
      real(dp) :: sfcf,sfff,sccf,scff,sfcc,sffc,sccc,scfc
      integer :: bici,bifi,bicj,bifj,bick,bifk

!EP   Create old grid (normalised lengths)
      call gridnew(nxo,1.0d0,0,1.0d0,tcold(1:nxo),tmold(1:nxo))
      call gridnew(nyo,1.0d0,istroy,stroy,rcold(1:nyo),rmold(1:nyo))
      call gridnew(nzo,1.0d0,istro3,stro3,zzold(1:nzo),zmold(1:nzo))

!EP   2nd order extrapolation of grid
      tcold(0) = 2*tcold(1)-tcold(2)
      tcold(nxo+1) = 2*tcold(nxo)-tcold(nxo-1)
      tmold(0) = 2*tmold(1)-tmold(2)
      tmold(nxo+1) = 2*tmold(nxo)-tmold(nxo-1)

      rcold(0) = 2*rcold(1)-rcold(2)
      rcold(nyo+1) = 2*rcold(nyo)-rcold(nyo-1)
      rmold(0) = 2*rmold(1)-rmold(2)
      rmold(nyo+1) = 2*rmold(nyo)-rmold(nyo-1)

      zzold(0) = 2*zzold(1)-zzold(2)
      zzold(nzo+1) = 2*zzold(nzo)-zzold(nzo-1)
      zmold(0) = 2*zmold(1)-zmold(2)
      zmold(nzo+1) = 2*zmold(nzo)-zmold(nzo-1)

!EP   New grid: the model's own coordinates, normalised
      tcnew(1:nx)  = xc(1:nx)/xlen
      tmnew(1:nxm) = xm(1:nxm)/xlen
      tmnew(nx)    = 2*tcnew(nx)-tmnew(nxm)
      rcnew(1:ny)  = yc(1:ny)/ylen
      rmnew(1:nym) = ym(1:nym)/ylen
      rmnew(ny)    = 2*rcnew(ny)-rmnew(nym)
      zznew(1:nz)  = zz(1:nz)/zlen
      zmnew(1:nzm) = zm(1:nzm)/zlen
      zmnew(nz)    = 2*zznew(nz)-zmnew(nzm)

!     x is periodic: plane nxo is the copy of plane 1
      arrold(nxo,:,:) = arrold(1,:,:)
      select case (intvar)
          case (1)
             xold=tcold
             yold=rmold
             zold=zmold
             xnew=tcnew
             ynew=rmnew
             znew=zmnew
          case (2)
             xold=tmold
             yold=rcold
             zold=zmold
             xnew=tmnew
             ynew=rcnew
             znew=zmnew
          case (3)
             xold=tmold
             yold=rmold
             zold=zzold
             xnew=tmnew
             ynew=rmnew
             znew=zznew
          case (4)
             xold=tmold
             yold=rmold
             zold=zmold
             xnew=tmnew
             ynew=rmnew
             znew=zmnew
      end select

!EP   Fill top and bottom slab


       if(kstarto.le.1) then
        do i=1,nxo
          do j=1,nyo
            arrold(i,j,0)=2.0d0*arrold(i,j,1)-arrold(i,j,2)
          enddo
        enddo
       endif

!     (kendo is at most nzo-1: the outflow plane nzo is not in the
!      restart file, so it is extrapolated wherever it is needed)
       if(kendo.ge.nzo-1) then
        do i=1,nxo
          do j=1,nyo
            arrold(i,j,nzo)=2.0d0*arrold(i,j,nzo-1)-arrold(i,j,nzo-2)
          enddo
        enddo
       endif

!EP   INTERP
      do k=kstart,kend
       do j=1,ny
        do i=1,nx
!c   Find nearest grid value
      bix=xnew(i)
      biy=ynew(j)
      biz=znew(k)

      bifi=nxo-1
      bici=nxo
      do l=1,nxo
      if(xold(l).ge.bix) then
      bifi=l-1
      bici=l
      goto 10
      endif
      enddo
10    continue

!     y is wall-bounded: data exist at j=1..nyo-1 for cell-centred
!     variables and j=1..nyo for vy; clamp to that range (no wrap)
      jhi = nyo-1
      if(intvar.eq.2) jhi = nyo
      biy = min(max(biy,yold(1)),yold(jhi))
      bifj=jhi-1
      do l=1,jhi-1
      if(yold(l+1).ge.biy) then
      bifj=l
      goto 20
      endif
      enddo
20    continue
      bicj=bifj+1

      bifk=nzo-1
      bick=nzo
      do l=1,nzo
      if(zold(l).ge.biz) then
      bifk=l-1
      bick=l
      goto 30
      endif
      enddo
30    continue

      if(myid.eq.numtasks-1) then
      if(bifk.lt.kstarto-1) then
      write(*,*) "ERROR: too few ghost planes in ReadFlowField &
            for myid: ",myid
      write(*,*) "INCREASE BY: ",kstarto-bifk
      call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      endif
      elseif(myid.eq.0) then
      if(bick.gt.kendo+1) then
      write(*,*) "ERROR: too few ghost planes in ReadFlowField &
            for myid: ",myid
      write(*,*) "INCREASE BY: ",bick-kendo
      call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      endif
      else
      if(bifk.lt.kstarto-1.or.bick.gt.kendo+1) then
      write(*,*) "ERROR: too few ghost planes in ReadFlowField &
            for myid: ",myid
      write(*,*) "INCREASE BY: ",max(kstarto-bifk,bick-kendo)
      call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      endif
      endif

!cc   Define
      bix1 = xold(bifi)
      bix2 = xold(bici)
      biy1 = yold(bifj)
      biy2 = yold(bicj)
      biz1 = zold(bifk)
      biz2 = zold(bick)

      if(bifi.eq.0) bifi = nxo-1

!EP   Send data
       sfcf = arrold(bifi,bicj,bifk)
       sfff = arrold(bifi,bifj,bifk)
       sccf = arrold(bici,bicj,bifk)
       scff = arrold(bici,bifj,bifk)

       sfcc = arrold(bifi,bicj,bick)
       sffc = arrold(bifi,bifj,bick)
       sccc = arrold(bici,bicj,bick)
       scfc = arrold(bici,bifj,bick)

          an(1) = sfcf
          an(2) = sfff
          an(3) = sccf
          an(4) = scff
          an(5) = sfcc
          an(6) = sffc
          an(7) = sccc
          an(8) = scfc
          bn(1) = bix1
          bn(2) = bix2
          bn(3) = biy1
          bn(4) = biy2
          bn(5) = biz1
          bn(6) = biz2
          call interptrilin(bix,biy,biz,an,bn,arrnew(i,j,k))

        enddo
       enddo
      enddo

      end

      subroutine interptrilin(bix,biy,biz,an,bn,ans)
      use precision_mod, only: dp
      implicit none

      real(dp), intent(in) :: bix,biy,biz
      real(dp),intent(in) :: bn(6),an(8)
      real(dp), intent(out) :: ans

      real(dp) :: bix1,bix2,biy1,biy2,biz1,biz2
      real(dp) :: afifjck,acifjck,aficjck,acicjck
      real(dp) :: afifjfk,acifjfk,aficjfk,acicjfk,dxdydz


      aficjfk = an(1)
      afifjfk = an(2)
      acicjfk = an(3)
      acifjfk = an(4)
      aficjck = an(5)
      afifjck = an(6)
      acicjck = an(7)
      acifjck = an(8)

      bix1 = bn(1)
      bix2 = bn(2)
      biy1 = bn(3)
      biy2 = bn(4)
      biz1 = bn(5)
      biz2 = bn(6)

      dxdydz = 1.0d0/((bix2-bix1)*(biy2-biy1)*(biz2-biz1))

      ans = (aficjfk*(bix2-bix)*(biy-biy1)*(biz2-biz) &
            +afifjfk*(bix2-bix)*(biy2-biy)*(biz2-biz) &
            +acicjfk*(bix-bix1)*(biy-biy1)*(biz2-biz) &
            +acifjfk*(bix-bix1)*(biy2-biy)*(biz2-biz) &
            +aficjck*(bix2-bix)*(biy-biy1)*(biz-biz1) &
            +afifjck*(bix2-bix)*(biy2-biy)*(biz-biz1) &
            +acicjck*(bix-bix1)*(biy-biy1)*(biz-biz1) &
            +acifjck*(bix-bix1)*(biy2-biy)*(biz-biz1) &
            )*dxdydz

      end

      subroutine gridnew(n,xlen,istr,str,rc,rm)
      use precision_mod, only: dp
      implicit none
      real(dp),intent(in) :: xlen,str
      real(dp),dimension(1:n),intent(out) :: rc,rm
      real(dp),dimension(1:n) :: etaz
      real(dp),dimension(1:n+400) :: etazm
      real(dp) :: x3,tstr,z2dp,etain,delet,pi
      integer,intent(in) :: n,istr
      integer :: i,nzmo,nclip

      if (istr.ne.0.and.istr.ne.4.and.istr.ne.6) then
        write(*,*) 'gridnew: unsupported stretching istr = ',istr
        call MpiAbort
      endif

      if (istr.eq.0) then
        do i=1,n
          x3=real(i-1,dp)/real(n-1,dp)
          rc(i)=xlen*x3
        enddo
       endif

!     tanh clustering, as in CreateGrid
      if (istr.eq.4) then
        tstr=tanh(str)
        rc(1)=0.0d0
        do i=2,n
          z2dp=real(2*i-n-1,dp)/real(n-1,dp)
          rc(i)=(1.0d0+tanh(str*z2dp)/tstr)*0.5d0*xlen
        enddo
      endif

      if(istr.eq.6) then
      pi=2.0d0*asin(1.0d0)
      nclip = int(str)
      nzmo = n+nclip+nclip
      do i=1,nzmo
        etazm(i)=+cos(pi*(real(i,dp)-0.5d0)/real(nzmo,dp))
      end do
      do i=1,n
        etaz(i)=etazm(i+nclip)
      end do
      delet = etaz(1)-etaz(n)
      etain = etaz(1)
      do i=1,n
        etaz(i)=etaz(i)/(0.5d0*delet)
      end do
      rc(1) = 0.0d0
      do i=2,n-1
        rc(i) = xlen*(1.d0-etaz(i))*0.5d0
      end do
      rc(n) = xlen
      endif


      do i=1,n-1
        rm(i)=(rc(i)+rc(i+1))*0.5d0
      enddo
      rm(n) = 2*rc(n)-rm(n-1)

      return
      end

