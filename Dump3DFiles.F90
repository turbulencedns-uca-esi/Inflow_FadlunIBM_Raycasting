!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: Dump3DFiles.F90                                !
!    CONTAINS: subroutine Dump3DFiles                     !
!                                                         ! 
!    PURPOSE: Write full 3D files to harddisk             !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


      subroutine Dump3DFiles
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: dens, vx, vy, vz, dage
      use hdf5
      implicit none

      integer hdf_error

      integer(HID_T) :: file_id
      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace

      integer(HID_T) :: dset_id

      integer(HSIZE_T) :: dims(3)

      integer(HID_T) :: plist_id
      integer(HSIZE_T), dimension(3) :: data_count  
      integer(HSSIZE_T), dimension(3) :: data_offset 

      integer :: comm, info
      integer :: ndims
      integer :: mydata
      integer :: my_down, my_up,tag

      integer :: itime
      real(dp) :: tprfi
      character*30 filnam1,filnam2,filnam3,filnam4
      character*30 filnam5,filnam6,filnam7
      character*8 ipfi
 

!RO   Form name

!     frame number (restart-safe, unique for any tframe>0)
      tprfi = 1.0d0/tframe
      itime=nint(time*tprfi)
      write(ipfi,82)itime
   82 format(i8.8)

!RO   Update vorticity, Q, KE

!      call vortcen 
!      call calculateQ_KE

!RO   Sort out MPI definitions

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

!RO   Form the name of the file

      filnam1 = 'movie/dn_'//ipfi//'.h5'
      filnam2 = 'movie/qv_'//ipfi//'.h5'
      filnam3 = 'movie/pr_'//ipfi//'.h5'
      filnam4 = 'movie/ke_'//ipfi//'.h5'
      filnam5 = 'movie/vx_'//ipfi//'.h5'
      filnam6 = 'movie/vy_'//ipfi//'.h5'
      filnam7 = 'movie/vz_'//ipfi//'.h5'

!RO   Set offsets and element counts
   
      ndims = 3

      dims(1)=nxm
      dims(2)=nym
      dims(3)=nzm

      call h5screate_simple_f(ndims, dims, filespace, hdf_error)

      data_count(1) = nxm
      data_count(2) = nym
      data_count(3) = kend-kstart+1

      data_offset(1) = 0
      data_offset(2) = 0
      data_offset(3) = kstart-1

!RO   Write out vx

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info, hdf_error)

      call h5fcreate_f(filnam5, H5F_ACC_TRUNC_F, file_id, &
       hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'vx', H5T_NATIVE_DOUBLE, &
                      filespace, dset_id,hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error)

      call h5dget_space_f(dset_id, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F, &
                            data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error)
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, &
                              hdf_error)
      call h5dwrite_f(dset_id,H5T_NATIVE_DOUBLE, & 
       vx(1:nxm,1:nym,kstart:kend), dims, & 
       hdf_error, file_space_id = slabspace, mem_space_id = memspace, & 
       xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_id, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!RO   Write out vy

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info, hdf_error)

      call h5fcreate_f(filnam6, H5F_ACC_TRUNC_F, file_id, &
       hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'vy', H5T_NATIVE_DOUBLE, &
                      filespace, dset_id,hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error)

      call h5dget_space_f(dset_id, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F, &
                            data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error)
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, &
                              hdf_error)
      call h5dwrite_f(dset_id,H5T_NATIVE_DOUBLE, & 
       vy(1:nxm,1:nym,kstart:kend), dims, & 
       hdf_error, file_space_id = slabspace, mem_space_id = memspace, & 
       xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_id, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!RO   Write out vz

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info, hdf_error)

      call h5fcreate_f(filnam7, H5F_ACC_TRUNC_F, file_id, &
       hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'vz', H5T_NATIVE_DOUBLE, &
                      filespace, dset_id,hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error)

      call h5dget_space_f(dset_id, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F, &
                            data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error)
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, &
                              hdf_error)
      call h5dwrite_f(dset_id,H5T_NATIVE_DOUBLE, & 
       vz(1:nxm,1:nym,kstart:kend), dims, & 
       hdf_error, file_space_id = slabspace, mem_space_id = memspace, & 
       xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_id, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!RO   Write out scalar

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info, hdf_error)

      call h5fcreate_f(filnam1, H5F_ACC_TRUNC_F, file_id, &
       hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'dens', H5T_NATIVE_DOUBLE, &
                      filespace, dset_id,hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error)

      call h5dget_space_f(dset_id, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F, &
                            data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error)
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, &
                              hdf_error)
      call h5dwrite_f(dset_id,H5T_NATIVE_DOUBLE, & 
       dens(1:nxm,1:nym,kstart:kend), dims, & 
       hdf_error, file_space_id = slabspace, mem_space_id = memspace, & 
       xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_id, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!Final close
      call h5sclose_f(filespace,hdf_error)

!     age of air
      if(iage.eq.1) call HdfWriteSlab3D('movie/aa_'//ipfi//'.h5','aa', &
         dage(1:nxm,1:nym,kstart:kend),nxm,nym,kstart,kend,nzm,.true.)

      end subroutine Dump3DFiles
      
