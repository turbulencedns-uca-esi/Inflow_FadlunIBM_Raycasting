c===============================================
      subroutine block(n, p, irank, istart, iend, blcsz)
      implicit none
      integer,intent(in) :: n,p,irank
      integer,intent(out) :: istart,iend
      integer :: i
      integer,dimension(0:p-1),intent(out) :: blcsz
      
      do i=0,p-1
      blcsz(i) = floor(real((n+p-i-1)/p))
      enddo
      istart = sum(blcsz(0:irank))-blcsz(irank)+1
      iend = istart+blcsz(irank)-1

      end subroutine block
c=================================================           
      subroutine mpi_workdistribution
      use param
      use mpih 
      use mpi_param
      implicit none
      integer :: i
      
      if(.not. allocated(counti)) allocate(counti(0:numtasks-1))
      if(.not. allocated(countj)) allocate(countj(0:numtasks-1))
      if(.not. allocated(countjp)) allocate(countjp(0:numtasks-1))
      if(.not. allocated(countk)) allocate(countk(0:numtasks-1))

!EP   For PERIODIC pressure solver
      call block(ny+1, numtasks, myid, jstartp, jendp, countjp)
      djp=jendp-jstartp+1

      call block(nx+1, numtasks, myid, istart, iend, counti)
      di=iend-istart+1

      call block(nym, numtasks, myid, jstart, jend, countj)
      dj=jend-jstart+1
      
      call block(nzm, numtasks, myid, kstart, kend, countk)
      dk=kend-kstart+1

#ifdef DEBUG
      write(*,*) "jstart: ",jstart
      write(*,*) "jend: ",jend
      write(*,*) "jstartp: ",jstart
      write(*,*) "jendp: ",jend
      write(*,*) "kstart: ",kstart
      write(*,*) "kend: ",kend
#endif

      if( dj .lt. 1 ) then            
       write(6,*)'process ',myid,' has work load <1 cell in j direction'
       write(6,*)"Check grid dimensions and number of processes"
       
       call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif

      if( dk .lt. 1 ) then            
       write(6,*)'process ',myid,' has work load <1 cell in k direction'
       write(6,*)"Check grid dimensions and number of processes"
       
       call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
  
      if(.not. allocated(offseti)) allocate(offseti(0:numtasks-1))
      if(.not. allocated(offsetjp)) allocate(offsetjp(0:numtasks-1))
      if(.not. allocated(offsetj)) allocate(offsetj(0:numtasks-1))
      if(.not. allocated(offsetk)) allocate(offsetk(0:numtasks-1))
      
      offseti(:)=0
      offsetjp(:)=0
      offsetj(:)=0
      offsetk(:)=0
      do i=1,numtasks-1
        offseti(i)= offseti(i-1) + counti(i-1)
        offsetjp(i)= offsetjp(i-1) + countjp(i-1)
        offsetj(i)= offsetj(i-1) + countj(i-1)
        offsetk(i)= offsetk(i-1) + countk(i-1)
      end do
      
      !-------For MPI-IO--------------------------------
      mydata= ny*dk*nx
      mydatam = nym*dk*nxm

      if(myid .eq. numtasks-1) mydata = ny*(dk+1)*nx
      
      if(.not. allocated(countf)) allocate(countf(0:numtasks-1))
      if(.not. allocated(offsetf)) allocate(offsetf(0:numtasks-1))
       
      call MPI_ALLGATHER(mydata, 1, MPI_INTEGER, countf, 1, MPI_INTEGER,
     & MPI_COMM_WORLD,ierr)
    
      offsetf(:)=0
      do i=1,numtasks-1
        offsetf(i)= offsetf(i-1) + countf(i-1)
      end do
      
      !------------------------------------------------
      
      end subroutine mpi_workdistribution 
c===============================================
      subroutine update_both_ghosts(nx,ny,q1,ks,ke)
      use mpih
      implicit none
      integer, intent(in) :: ks,ke
      real,intent(inout) :: q1(nx,ny,ks-1:ke+1)
      integer,intent(in) :: nx,ny
      integer :: mydata
      integer :: my_down, my_up,tag
      
      mydata= nx*ny
      
      my_down=myid-1
      
      my_up=myid+1

      if(myid .eq. 0) my_down=MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up=MPI_PROC_NULL

      tag=1
      call MPI_ISEND(q1(1,1,ke), mydata, MDP,
     & my_up,tag,MPI_COMM_WORLD,req(1),ierr)
      
      call MPI_ISEND(q1(1,1,ks), mydata,  MDP,
     & my_down,tag,MPI_COMM_WORLD,req(2), ierr)
     
      call MPI_IRECV(q1(1,1,ks-1), mydata,  MDP, 
     & my_down,tag,MPI_COMM_WORLD,req(3),ierr)
     
      call MPI_IRECV(q1(1,1,ke+1), mydata,  MDP,
     & my_up, tag,MPI_COMM_WORLD,req(4),ierr)
     
      call MPI_Waitall(4,req,status,ierr)

      end subroutine update_both_ghosts
c=========================================
      subroutine update_upper_ghost(nx,ny,q1)
      use mpih
      use mpi_param, only: kstart,kend,dk
      implicit none
      real,intent(inout) :: q1(nx,ny,kstart-1:kend+1)
      integer,intent(in) :: nx,ny
      integer :: mydata
      integer :: my_down, my_up,tag
       
      mydata= nx*ny
      
      my_down= myid-1
      
      my_up= myid+1

      if(myid .eq. 0) my_down=MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up=MPI_PROC_NULL
     
      tag=1
      
      call MPI_ISEND(q1(1,1,kstart), mydata, MDP,
     & my_down, tag, MPI_COMM_WORLD, req(1), ierr)
      
      call MPI_IRECV(q1(1,1,kend+1), mydata, MDP,
     & my_up,tag, MPI_COMM_WORLD, req(2), ierr)
       
      call MPI_Waitall(2,req,status,ierr)
     
      end subroutine update_upper_ghost
c=========================================
      subroutine update_lower_ghost(nx,ny,q1)
      use mpih
      use mpi_param, only: kstart,kend,dk
      implicit none
      real,intent(inout) :: q1(nx,ny,kstart-1:kend+1)
      integer,intent(in) :: nx,ny
      integer :: mydata
      integer :: my_down, my_up,tag
       
      mydata= nx*ny
      
      my_down= myid-1
      
      my_up= myid+1

      if(myid .eq. 0) my_down=MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up=MPI_PROC_NULL
      
      
      tag=1
      
      call MPI_ISEND(q1(1,1,kend), mydata,  MDP,
     & my_up, tag, MPI_COMM_WORLD, req(1), ierr)
      
      call MPI_IRECV(q1(1,1,kstart-1), mydata,  MDP,
     & my_down,tag, MPI_COMM_WORLD, req(2), ierr)
       
      call MPI_Waitall(2,req,status,ierr)
     
      end subroutine update_lower_ghost

c==================================================      
      
      subroutine mem_dealloc
      use local_arrays
      use mpi_param
      use stat_arrays
      implicit none
      
      if(allocated(vx)) deallocate(vx)
      if(allocated(vy)) deallocate(vy)
      if(allocated(vz)) deallocate(vz)
      
      if(allocated(qcap)) deallocate(qcap)
      
      if(allocated(pr)) deallocate(pr)
      
      if(allocated(rhs)) deallocate(rhs)
      
      if(allocated(dph)) deallocate(dph)
      
      if(allocated(ru1)) deallocate(ru1)
      if(allocated(ru2)) deallocate(ru2)
      if(allocated(ru3)) deallocate(ru3)
      
      
      !---------------------------------------
      if(allocated(countj)) deallocate(countj)
      if(allocated(countk)) deallocate(countk)

      if(allocated(offseti)) deallocate(offseti)
      if(allocated(offsetj)) deallocate(offsetj)
      if(allocated(offsetk)) deallocate(offsetk)
      
      if(allocated(countf)) deallocate(countf)
      
      if(allocated(offsetf)) deallocate(offsetf)
      
#ifdef STATS
      if(allocated(vx_me)) deallocate(vx_me)
      if(allocated(vy_me)) deallocate(vy_me)
      if(allocated(vz_me)) deallocate(vz_me)
      if(allocated(vx_rms)) deallocate(vx_rms)
      if(allocated(vy_rms)) deallocate(vy_rms)
      if(allocated(vz_rms)) deallocate(vz_rms)
#endif
    
      end subroutine mem_dealloc
c================================================
      subroutine mpi_write_continua
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: vy,vz,vx,pr,dens
      use hdf5
      use ibm_param
      use AuxiliaryRoutines
      implicit none

      integer hdf_error

      integer(HID_T) :: file_id
      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace

      integer(HID_T) :: dset_vx
      integer(HID_T) :: dset_vy
      integer(HID_T) :: dset_vz
      integer(HID_T) :: dset_pr
      integer(HID_T) :: dset_dn

      integer(HSIZE_T) :: dims(3)

      integer(HID_T) :: plist_id
      integer(HSIZE_T), dimension(3) :: data_count  
      integer(HSSIZE_T), dimension(3) :: data_offset 

      integer :: comm, info
      integer :: ndims

      integer :: n,ic,jc,kc
      real, allocatable, dimension(:,:,:) :: bb

      character*30 filnam1,filnam2,filnam3,filnam4,filnam5

!RO   Sort out MPI definitions

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

      filnam1 = 'continua_pr.h5'
      filnam2 = 'continua_vx.h5'
      filnam3 = 'continua_vy.h5'
      filnam4 = 'continua_vz.h5'
      filnam5 = 'continua_dens.h5'

!RO   Set offsets and element counts
   
      ndims = 3

      dims(1)=nx
      dims(2)=ny
      dims(3)=nzm

      call h5screate_simple_f(ndims, dims, 
     &                        filespace, hdf_error)

      data_count(1) = nx
      data_count(2) = ny
      data_count(3) = kend-kstart+1

      data_offset(1) = 0
      data_offset(2) = 0
      data_offset(3) = kstart-1

!EP   pr

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam5, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'dens', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_dn, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_dn, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_dn, H5T_NATIVE_DOUBLE,
     &   dens(1:nx,1:ny,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_dn, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!EP   pr

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam1, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'Pr', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_pr, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_pr, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_pr, H5T_NATIVE_DOUBLE,
     &   pr(1:nx,1:ny,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_pr, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!EP   vx

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam2, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'Vx', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_vx, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_vx, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_vx, H5T_NATIVE_DOUBLE,
     &   vx(1:nx,1:ny,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_vx, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!EP   vy

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam3, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'Vy', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_vy, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_vy, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_vy, H5T_NATIVE_DOUBLE,
     &   vy(1:nx,1:ny,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_vy, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!EP   vz

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam4, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'Vz', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_vz, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_vz, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_vz, H5T_NATIVE_DOUBLE,
     &   vz(1:nx,1:ny,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_vz, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)
      
      if (myid .eq. 0) then
       open(13,file='continua_grid.dat',status='unknown')
       rewind(13)                                                      
       write(13,*) nx,ny,nz
       write(13,*) xlen,time
       write(13,*) istr3,str3
       close(13)
      endif

      filnam4=trim('bb.h5')
      call AllocateReal3DArray(bb,1,nx,1,ny,kstart,kend)

      do n=1,npunifx(1)
       ic=indgeoee(1,n,1)
       jc=indgeoee(1,n,2)
       kc=indgeoee(1,n,3)
       bb(ic,jc,kc)=1.0
      end do
      
!EP   vz

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam4, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'bb', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_vz, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_vz, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_vz, H5T_NATIVE_DOUBLE,
     &   bb(1:nx,1:ny,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_vz, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)
      
      end subroutine mpi_write_continua
      
c================================================
      
      subroutine mpi_read_continua(nxo,nyo,nzo,ks,ke,intvar,qua)
      use mpih
      use param
      use hdf5
      implicit none
      integer, intent(in) :: ks,ke,nyo,nxo,nzo
      real, dimension(1:nxo,1:nyo,ks-1:ke+1)::qua

      integer hdf_error

      integer(HID_T) :: file_id
      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace

      integer(HID_T) :: dset_qua

      integer(HSIZE_T) :: dims(3)

      integer(HID_T) :: plist_id
      integer(HSIZE_T), dimension(3) :: data_count  
      integer(HSSIZE_T), dimension(3) :: data_offset 

      integer :: comm, info
      integer :: ndims

      integer, intent(in) :: intvar
      character*70 :: filnam1
      character*10 :: dsetname

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

!EP   Select file and dataset based on intvar

      select case (intvar)
        case (1)
          dsetname = trim('Vx')
          filnam1 = trim('continua_vx.h5')
        case (2)
          dsetname = trim('Vy')
          filnam1 = trim('continua_vy.h5')
        case (3)
          dsetname = trim('Vz')
          filnam1 = trim('continua_vz.h5')
        case (4)
          dsetname = trim('Pr')
          filnam1 = trim('continua_pr.h5')
        case (5)
          dsetname = trim('dens')
          filnam1 = trim('continua_dens.h5')
      end select

!RO   Set offsets and element counts
   
      ndims = 3

      dims(1)=nxo
      dims(2)=nyo
      dims(3)=nzo-1


      data_count(1) = nxo
      data_count(2) = nyo
      data_count(3) = ke-ks+1

      data_offset(1) = 0
      data_offset(2) = 0
      data_offset(3) = ks-1


      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)


      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fopen_f(filnam1, H5F_ACC_RDONLY_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5dopen_f(file_id, dsetname,
     &                dset_qua, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_qua, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_qua, H5T_NATIVE_DOUBLE,
     &   qua(1:nxo,1:nyo,ks:ke), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_qua, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

      end subroutine mpi_read_continua
c================================================

      subroutine mpi_clean_ibm
      use mpih
      use param
      use hdf5
      use mpi_param, only : kstart, kend
      use ibm_param
      implicit none
      integer i, n, ntemp,m

       do i=1,4
        ntemp=0
        do n=1,npunfx(i)
         if(kstart.le.indgeo(i,n,3).and.kend.ge.indgeo(i,n,3)) then
          ntemp = ntemp + 1
          do m=1,3
           indgeo(i,ntemp,m)=indgeo(i,n,m)
           indgeoe(i,ntemp,m)=indgeoe(i,n,m)
          end do
          distb(i,ntemp)=distb(i,n)
         end if
        enddo
        npunfx(i) = ntemp

        ntemp=0
        do n=1,npunifx(i)
         if(kstart.le.indgeoee(i,n,3).and.kend.ge.indgeoee(i,n,3)) then
         ntemp = ntemp + 1
           do m=1,3
            indgeoee(i,ntemp,m)=indgeoee(i,n,m)
           enddo
         end if
        end do
        npunifx(i) = ntemp
       end do

      end subroutine mpi_clean_ibm

