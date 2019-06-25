      subroutine Dump3DFiles
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: dens, vx, vy, vz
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
      real :: tprfi
      character*30 filnam1,filnam2,filnam3,filnam4
      character*30 filnam5,filnam6,filnam7
      character*5 ipfi
 

!RO   Form name

      tprfi = 1000.
      itime=nint(time*tprfi)
      write(ipfi,82)itime
   82 format(i5.5)

!RO   Update vorticity, Q, KE

!      call vortcen 
!      call calculateQ_KE

!RO   Sort out MPI definitions

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

!RO   Form the name of the file

      filnam1 = 'dati/dn_'//ipfi//'.h5'
      filnam2 = 'dati/qv_'//ipfi//'.h5'
      filnam3 = 'dati/pr_'//ipfi//'.h5'
      filnam4 = 'dati/ke_'//ipfi//'.h5'
      filnam5 = 'dati/vx_'//ipfi//'.h5'
      filnam6 = 'dati/vy_'//ipfi//'.h5'
      filnam7 = 'dati/vz_'//ipfi//'.h5'

!RO   Set offsets and element counts
   
      ndims = 3

      dims(1)=n1m
      dims(2)=n2m
      dims(3)=n3m

      call h5screate_simple_f(ndims, dims, filespace, hdf_error)

      data_count(1) = n1m
      data_count(2) = n2m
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
       vx(1:n1m,1:n2m,kstart:kend), dims, & 
       hdf_error, file_space_id = slabspace, mem_space_id = memspace, & 
       xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_id, hdf_error)

      call h5sclose_f(memspace, hdf_error)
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
       vy(1:n1m,1:n2m,kstart:kend), dims, & 
       hdf_error, file_space_id = slabspace, mem_space_id = memspace, & 
       xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_id, hdf_error)

      call h5sclose_f(memspace, hdf_error)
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
       vz(1:n1m,1:n2m,kstart:kend), dims, & 
       hdf_error, file_space_id = slabspace, mem_space_id = memspace, & 
       xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_id, hdf_error)

      call h5sclose_f(memspace, hdf_error)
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
       dens(1:n1m,1:n2m,kstart:kend), dims, & 
       hdf_error, file_space_id = slabspace, mem_space_id = memspace, & 
       xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_id, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!Final close
      call h5sclose_f(filespace,hdf_error)

      end subroutine Dump3DFiles
      
