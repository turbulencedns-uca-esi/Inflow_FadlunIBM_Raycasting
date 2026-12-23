!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: StatRoutines.F90                               !
!    CONTAINS: subroutines InitStats, UpdateStats,        !
!     WriteStats, WriteLiveMonitor                        !
!                                                         !
!    PURPOSE: 3D time statistics (istat=1) and the        !
!     the volume monitors nusse.out and rms_vel.out       !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!     The statistics are sums over timeint_cdsp samples, one sample
!     every tout once time > tsta. All quantities are at cell centres
!     (xm,ym,zm), velocities interpolated linearly from the faces, so
!     e.g. <u'v'> = vxvy_me/N - (Vx_mean/N)*(Vy_mean/N). "_rms" datasets
!     hold sums of squares. h31/h32/h33_me: the x/y/z parts of the
!     advective flux divergence of dens, discretised as in
!     ExplicitTermsScalar. The age-of-air datasets (do_*, v*do_me)
!     exist only with iage=1.
!
!     stafield_data.h5  : the summed fields, nxm x nym x nzm each
!     stafield_master.h5: averaging_time (= number of samples N), Re,
!                         Pr, fconv, tsta and the cell-centre coordinates

!==============================================================================
      subroutine InitStats
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use stat_arrays
      implicit none
      integer :: n
      logical :: ex, ok

      if(istat.ne.1) return

      nstat = 18
      if(iage.eq.1) nstat = 23
      allocate(statname(nstat))
      statname(1:18) = (/ 'Vx_mean ','Vy_mean ','Vz_mean ','pr_mean ', &
                          'dn_mean ','Vx_rms  ','Vy_rms  ','Vz_rms  ', &
                          'dn_rms  ','vxvy_me ','vxvz_me ','vyvz_me ', &
                          'vxdn_me ','vydn_me ','vzdn_me ','h31_me  ', &
                          'h32_me  ','h33_me  ' /)
      if(iage.eq.1) statname(19:23) = (/ 'do_mean ','do_rms  ', &
                          'vxdo_me ','vydo_me ','vzdo_me ' /)

      allocate(stat(1:nxm,1:nym,kstart:kend,nstat), stat=n)
      if(n.ne.0) then
       if(ismaster) write(6,*) 'InitStats: cannot allocate the ', &
                               'statistics arrays (set ISTAT=0)'
       call MpiAbort
      endif
      stat = 0.0d0
      timeint_cdsp = 0

      if(starea.ne.1) return

      inquire(file='stafield_data.h5',exist=ex)
      if(ex) inquire(file='stafield_master.h5',exist=ex)
      if(.not.ex) then
       if(ismaster) write(6,*) 'STAREAD=1 but no stafield files: ', &
                               'statistics start from zero'
       return
      endif

      do n=1,nstat
       call HdfReadSlab3D('stafield_data.h5',trim(statname(n)), &
                          stat(:,:,:,n),nxm,nym,kstart,kend,nzm,ok)
       if(.not.ok) then
        if(ismaster) write(6,*) 'stafield_data.h5 has no ', &
           trim(statname(n)),' of size ',nxm,nym,nzm, &
           ' (grid or IAGE changed?). Set STAREAD=0.'
        call MpiAbort
       endif
      enddo
      call ReadStatCount
      if(ismaster) write(6,*) 'Statistics continued from ', &
                              timeint_cdsp,' samples'

      end subroutine InitStats

!==============================================================================
      subroutine ReadStatCount
      use param
      use stat_arrays
      use hdf5
      implicit none
      integer :: hdf_error
      integer(HID_T) :: file_id, dset
      integer(HSIZE_T) :: d1(1)

      d1(1) = 1
      call h5fopen_f('stafield_master.h5', H5F_ACC_RDONLY_F, file_id, &
                     hdf_error)
      call h5dopen_f(file_id, 'averaging_time', dset, hdf_error)
      call h5dread_f(dset, H5T_NATIVE_INTEGER, timeint_cdsp, d1, &
                     hdf_error)
      call h5dclose_f(dset, hdf_error)
      call h5fclose_f(file_id, hdf_error)

      end subroutine ReadStatCount

!==============================================================================
      subroutine UpdateStats
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: vx,vy,vz,pr,dens,dage
      use outflow_vars, only: qbds,qbdn,qb3s,qb3n
      use stat_arrays
      implicit none
      integer :: i,j,k,ip,im,jp,jm
      real(dp) :: vxc,vyc,vzc,d,a,h31,h32,h33,ftop,fbot

      if(istat.ne.1) return
      timeint_cdsp = timeint_cdsp + 1

      do k=kstart,kend
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(i,j,ip,im,jp,jm,vxc,vyc,vzc,d,a,h31,h32,h33,ftop,fbot)
       do j=1,nym
        jp=jpv(j)
        jm=jmv(j)
        do i=1,nxm
         ip=ipv(i)
         im=imv(i)
         vxc=0.5d0*(vx(i,j,k)+vx(ip,j,k))
         vyc=0.5d0*(vy(i,j,k)+vy(i,j+1,k))
         vzc=0.5d0*(vz(i,j,k)+vz(i,j,k+1))
         d=dens(i,j,k)

         h31=(vx(ip,j,k)*(dens(ip,j,k)+d)-vx(i,j,k)*(d+dens(im,j,k))) &
             *dx1*0.5d0
         h32=(vy(i,j+1,k)*(dens(i,jp,k)+d)-vy(i,j,k)*(d+dens(i,jm,k))) &
             *udx2m(j)*0.5d0
         if(k.eq.nzm) then
          ftop=qbdn(i,j)*qb3n(i,j)
         else
          ftop=vz(i,j,k+1)*(dens(i,j,k+1)+d)*0.5d0
         endif
         if(k.eq.1) then
          fbot=qbds(i,j)*qb3s(i,j)
         else
          fbot=vz(i,j,k)*(d+dens(i,j,k-1))*0.5d0
         endif
         h33=(ftop-fbot)*udx3m(k)

         stat(i,j,k,1) =stat(i,j,k,1) +vxc
         stat(i,j,k,2) =stat(i,j,k,2) +vyc
         stat(i,j,k,3) =stat(i,j,k,3) +vzc
         stat(i,j,k,4) =stat(i,j,k,4) +pr(i,j,k)
         stat(i,j,k,5) =stat(i,j,k,5) +d
         stat(i,j,k,6) =stat(i,j,k,6) +vxc*vxc
         stat(i,j,k,7) =stat(i,j,k,7) +vyc*vyc
         stat(i,j,k,8) =stat(i,j,k,8) +vzc*vzc
         stat(i,j,k,9) =stat(i,j,k,9) +d*d
         stat(i,j,k,10)=stat(i,j,k,10)+vxc*vyc
         stat(i,j,k,11)=stat(i,j,k,11)+vxc*vzc
         stat(i,j,k,12)=stat(i,j,k,12)+vyc*vzc
         stat(i,j,k,13)=stat(i,j,k,13)+vxc*d
         stat(i,j,k,14)=stat(i,j,k,14)+vyc*d
         stat(i,j,k,15)=stat(i,j,k,15)+vzc*d
         stat(i,j,k,16)=stat(i,j,k,16)+h31
         stat(i,j,k,17)=stat(i,j,k,17)+h32
         stat(i,j,k,18)=stat(i,j,k,18)+h33
         if(iage.eq.1) then
          a=dage(i,j,k)
          stat(i,j,k,19)=stat(i,j,k,19)+a
          stat(i,j,k,20)=stat(i,j,k,20)+a*a
          stat(i,j,k,21)=stat(i,j,k,21)+vxc*a
          stat(i,j,k,22)=stat(i,j,k,22)+vyc*a
          stat(i,j,k,23)=stat(i,j,k,23)+vzc*a
         endif
        enddo
       enddo
!$OMP  END PARALLEL DO
      enddo

      end subroutine UpdateStats

!==============================================================================
      subroutine WriteStats
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use stat_arrays
      use hdf5
      implicit none
      integer :: n, hdf_error
      integer(HID_T) :: file_id
      real(dp) :: rbuf(1)

      if(istat.ne.1) return

      do n=1,nstat
       call HdfWriteSlab3D('stafield_data.h5',trim(statname(n)), &
                           stat(:,:,:,n),nxm,nym,kstart,kend,nzm,n.eq.1)
      enddo

      if(myid.eq.0) then
       call h5fcreate_f('stafield_master.h5', H5F_ACC_TRUNC_F, file_id, &
                        hdf_error)
       call WriteInt1(file_id,'averaging_time',timeint_cdsp)
       rbuf(1)=ren
       call WriteReal1D(file_id,'Re',rbuf,1)
       rbuf(1)=pra
       call WriteReal1D(file_id,'Pr',rbuf,1)
       rbuf(1)=fconv
       call WriteReal1D(file_id,'fconv',rbuf,1)
       rbuf(1)=tsta
       call WriteReal1D(file_id,'tsta',rbuf,1)
       call WriteReal1D(file_id,'X_Cordin',xm(1:nxm),nxm)
       call WriteReal1D(file_id,'Y_cordin',ym(1:nym),nym)
       call WriteReal1D(file_id,'Z_cordin',zm(1:nzm),nzm)
       call h5fclose_f(file_id, hdf_error)
       write(6,*) 'Statistics written: ',timeint_cdsp,' samples'
      endif

      contains

      subroutine WriteReal1D(fid,name,buf,nn)
      integer(HID_T), intent(in) :: fid
      character(*), intent(in) :: name
      integer, intent(in) :: nn
      real(dp), intent(in) :: buf(nn)
      integer(HID_T) :: sp, ds
      integer(HSIZE_T) :: d1(1)
      integer :: err
      d1(1)=nn
      call h5screate_simple_f(1, d1, sp, err)
      call h5dcreate_f(fid, name, H5T_NATIVE_DOUBLE, sp, ds, err)
      call h5dwrite_f(ds, H5T_NATIVE_DOUBLE, buf, d1, err)
      call h5dclose_f(ds, err)
      call h5sclose_f(sp, err)
      end subroutine WriteReal1D

      subroutine WriteInt1(fid,name,ival)
      integer(HID_T), intent(in) :: fid
      character(*), intent(in) :: name
      integer, intent(in) :: ival
      integer(HID_T) :: sp, ds
      integer(HSIZE_T) :: d1(1)
      integer :: err
      d1(1)=1
      call h5screate_simple_f(1, d1, sp, err)
      call h5dcreate_f(fid, name, H5T_NATIVE_INTEGER, sp, ds, err)
      call h5dwrite_f(ds, H5T_NATIVE_INTEGER, ival, d1, err)
      call h5dclose_f(ds, err)
      call h5sclose_f(sp, err)
      end subroutine WriteInt1

      end subroutine WriteStats

!==============================================================================
!     Volume monitors, written every tout by rank 0:
!
!     nusse.out  : time, <dens>, dens_out, <age>, qinf, qout,
!                  vx_rms, vy_rms, vz_rms, dt, age_out
!     rms_vel.out: time, vx_rms, vy_rms, vz_rms, |u|_rms
!
!     <.> is the volume mean over the whole box (body cells included);
!     *_out is the flux-weighted mean over the outflow plane,
!     sum(qb3n*q)/sum(qb3n). In nusse.out the rms values use the face
!     velocities, in rms_vel.out the cell-centred ones (as for |u|).
!     Age columns are 0 when iage=0.

      subroutine WriteLiveMonitor
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: vx,vy,vz,dens,dage
      use outflow_vars, only: qinf,qout,qb3n,qbdn,qban
      use mpih
      implicit none
      integer :: i,j,k,ip
      real(dp) :: dvol,darea,s(9),vxc,vyc,vzc
      real(dp) :: qo,tbulk,abulk

      s = 0.0d0
      do k=kstart,kend
       do j=1,nym
        dvol = (1.0d0/dx1)*(g2ym(j)/dx2)*(g3zm(k)/dx3)
        do i=1,nxm
         ip=ipv(i)
         vxc=0.5d0*(vx(i,j,k)+vx(ip,j,k))
         vyc=0.5d0*(vy(i,j,k)+vy(i,j+1,k))
         vzc=0.5d0*(vz(i,j,k)+vz(i,j,k+1))
         s(1) = s(1) + dvol
         s(2) = s(2) + dens(i,j,k)*dvol
         if(iage.eq.1) s(3) = s(3) + dage(i,j,k)*dvol
         s(4) = s(4) + vx(i,j,k)**2*dvol
         s(5) = s(5) + vy(i,j,k)**2*dvol
         s(6) = s(6) + vz(i,j,k)**2*dvol
         s(7) = s(7) + vxc**2*dvol
         s(8) = s(8) + vyc**2*dvol
         s(9) = s(9) + vzc**2*dvol
        enddo
       enddo
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE,s,9,MDP,MPI_SUM,MPI_COMM_WORLD,ierr)
      s(2:9) = s(2:9)/s(1)

      if(ismaster) then
       qo = 0.0d0
       tbulk = 0.0d0
       abulk = 0.0d0
       do j=1,nym
        darea = g2ym(j)/dx2/dx1
        do i=1,nxm
         qo = qo + qb3n(i,j)*darea
         tbulk = tbulk + qb3n(i,j)*qbdn(i,j)*darea
         if(iage.eq.1) abulk = abulk + qb3n(i,j)*qban(i,j)*darea
        enddo
       enddo
       if(abs(qo).gt.1.0d-30) then
        tbulk = tbulk/qo
        abulk = abulk/qo
       endif
       write(95,'(11es18.8)') time,s(2),tbulk,s(3),qinf,qout, &
                              sqrt(s(4)),sqrt(s(5)),sqrt(s(6)),dt,abulk
       write(94,'(5es18.8)') time,sqrt(s(7)),sqrt(s(8)),sqrt(s(9)), &
                             sqrt(s(7)+s(8)+s(9))
       flush(95)
       flush(94)
      endif

      end subroutine WriteLiveMonitor
