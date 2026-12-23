!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: HdfSlabIO.F90                                  !
!    CONTAINS: subroutines HdfWriteSlab3D, HdfReadSlab3D, !
!     HdfDsetExists                                       !
!                                                         !
!    PURPOSE: Collective HDF5 I/O of a 3D array split in  !
!     z slabs (each rank holds planes ks..ke)             !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     Write var(1:n1,1:n2,ks:ke) as planes ks..ke of dataset dsetname
!     (n1 x n2 x n3) in file filnam. newfile=.true. creates (truncates)
!     the file, otherwise the dataset is added to an existing file.
!     Collective: every rank must call it.

      subroutine HdfWriteSlab3D(filnam,dsetname,var,n1,n2,ks,ke,n3, &
                                newfile)
                                use precision_mod, only: dp
      use mpih
      use hdf5
      implicit none
      character(*), intent(in) :: filnam, dsetname
      integer, intent(in) :: n1,n2,ks,ke,n3
      real(dp), intent(in) :: var(n1,n2,ks:ke)
      logical, intent(in) :: newfile
      integer :: hdf_error
      integer(HID_T) :: file_id, filespace, slabspace, memspace
      integer(HID_T) :: dset, plist_id
      integer(HSIZE_T) :: dims(3), cnt(3)
      integer(HSSIZE_T) :: off(3)

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, hdf_error)
      call h5pset_fapl_mpio_f(plist_id, MPI_COMM_WORLD, MPI_INFO_NULL, &
                              hdf_error)
      if(newfile) then
       call h5fcreate_f(filnam, H5F_ACC_TRUNC_F, file_id, hdf_error, &
                        access_prp=plist_id)
      else
       call h5fopen_f(filnam, H5F_ACC_RDWR_F, file_id, hdf_error, &
                      access_prp=plist_id)
      endif
      call h5pclose_f(plist_id, hdf_error)

      dims = (/ n1, n2, n3 /)
      cnt  = (/ n1, n2, ke-ks+1 /)
      off  = (/ 0, 0, ks-1 /)

      call h5screate_simple_f(3, dims, filespace, hdf_error)
      call h5dcreate_f(file_id, dsetname, H5T_NATIVE_DOUBLE, &
                       filespace, dset, hdf_error)
      call h5sclose_f(filespace, hdf_error)

      call h5screate_simple_f(3, cnt, memspace, hdf_error)
      call h5dget_space_f(dset, slabspace, hdf_error)
      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F, off, cnt, &
                                 hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error)
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, hdf_error)
      call h5dwrite_f(dset, H5T_NATIVE_DOUBLE, var, cnt, hdf_error, &
                      file_space_id=slabspace, mem_space_id=memspace, &
                      xfer_prp=plist_id)
      call h5pclose_f(plist_id, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5sclose_f(memspace, hdf_error)
      call h5dclose_f(dset, hdf_error)
      call h5fclose_f(file_id, hdf_error)

      end subroutine HdfWriteSlab3D

!==============================================================================
!     Read planes ks..ke of dataset dsetname (n1 x n2 x n3) of filnam into
!     var(1:n1,1:n2,ks:ke). ok=.false. (and var untouched) if the
!     dataset is missing or has other dimensions. Collective.

      subroutine HdfReadSlab3D(filnam,dsetname,var,n1,n2,ks,ke,n3,ok)
      use precision_mod, only: dp
      use mpih
      use hdf5
      implicit none
      character(*), intent(in) :: filnam, dsetname
      integer, intent(in) :: n1,n2,ks,ke,n3
      real(dp), intent(inout) :: var(n1,n2,ks:ke)
      logical, intent(out) :: ok
      integer :: hdf_error, rank
      integer(HID_T) :: file_id, slabspace, memspace, dset, plist_id
      integer(HSIZE_T) :: dims(3), maxd(3), cnt(3)
      integer(HSSIZE_T) :: off(3)
      logical :: there

      ok = .false.
      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, hdf_error)
      call h5pset_fapl_mpio_f(plist_id, MPI_COMM_WORLD, MPI_INFO_NULL, &
                              hdf_error)
      call h5fopen_f(filnam, H5F_ACC_RDONLY_F, file_id, hdf_error, &
                     access_prp=plist_id)
      call h5pclose_f(plist_id, hdf_error)
      if(hdf_error.ne.0) return

      call h5lexists_f(file_id, dsetname, there, hdf_error)
      if(.not.there) then
       call h5fclose_f(file_id, hdf_error)
       return
      endif

      call h5dopen_f(file_id, dsetname, dset, hdf_error)
      call h5dget_space_f(dset, slabspace, hdf_error)
      call h5sget_simple_extent_ndims_f(slabspace, rank, hdf_error)
      dims = 0
      if(rank.eq.3) call h5sget_simple_extent_dims_f(slabspace, dims, &
                                                     maxd, hdf_error)
      if(rank.ne.3 .or. dims(1).ne.n1 .or. dims(2).ne.n2 .or. &
         dims(3).ne.n3) then
       call h5sclose_f(slabspace, hdf_error)
       call h5dclose_f(dset, hdf_error)
       call h5fclose_f(file_id, hdf_error)
       return
      endif

      cnt = (/ n1, n2, ke-ks+1 /)
      off = (/ 0, 0, ks-1 /)
      call h5screate_simple_f(3, cnt, memspace, hdf_error)
      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F, off, cnt, &
                                 hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error)
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, hdf_error)
      call h5dread_f(dset, H5T_NATIVE_DOUBLE, var, cnt, hdf_error, &
                     file_space_id=slabspace, mem_space_id=memspace, &
                     xfer_prp=plist_id)
      call h5pclose_f(plist_id, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5sclose_f(memspace, hdf_error)
      call h5dclose_f(dset, hdf_error)
      call h5fclose_f(file_id, hdf_error)
      ok = .true.

      end subroutine HdfReadSlab3D

!==============================================================================
!     Serial check (one rank): does file filnam hold dataset dsetname?

      logical function HdfDsetExists(filnam,dsetname)
      use hdf5
      implicit none
      character(*), intent(in) :: filnam, dsetname
      integer :: hdf_error
      integer(HID_T) :: file_id
      logical :: ex

      HdfDsetExists = .false.
      inquire(file=filnam, exist=ex)
      if(.not.ex) return
      call h5fopen_f(filnam, H5F_ACC_RDONLY_F, file_id, hdf_error)
      if(hdf_error.ne.0) return
      call h5lexists_f(file_id, dsetname, HdfDsetExists, hdf_error)
      call h5fclose_f(file_id, hdf_error)

      end function HdfDsetExists
