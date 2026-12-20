!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpVZ_Z.F90                               !
!    CONTAINS: subroutine SolveImpVZ_Z                    !
!                                                         ! 
!    PURPOSE: Inverts the implicit equation for           !
!     vz in the z-direction and updates values of vz      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpVZ_Z
      use param
      use local_arrays, only : vz,rhs
      use mpi_param
      use outflow_vars
      use ibm_mask
      implicit none
      real, dimension(nz) :: amkl,apkl,ackl, fkl
      real :: amkT(nz-1),apkT(nz-1)
      real :: appk(nz-2)
      real :: ackT(nz)
      integer :: jc,kc,info,ic
      integer :: ipkv(nz)
      integer :: kendp
      real :: betadx
      real, allocatable, dimension(:,:,:) :: rhst

      allocate(rhst(1:nz,1:nx,jstart:jend))

      if (kend.eq.nzm) then
       kendp = nz
      else
       kendp = kend
      end if


!$OMP  PARALLEL
!$OMP  SINGLE
      call PackZ_UnpackR(rhs(:,:,kstart:kend),rhst(:,:,jstart:jend))
!$OMP  END SINGLE NOWAIT
!$OMP  SINGLE 


      betadx=beta*al

      amkl(1)=0.d0
      apkl(1)=0.d0
      ackl(1)=1.d0
      do kc=2,nzm
        amkl(kc)=-am3ck(kc)*betadx
        ackl(kc)=1.0d0-ac3ck(kc)*betadx
        apkl(kc)=-ap3ck(kc)*betadx
      enddo
      amkl(nz)=0.d0
      apkl(nz)=0.d0
      ackl(nz)=1.d0

      amkT=amkl(2:nz)
      apkT=apkl(1:(nz-1))
      ackT=ackl(1:nz)

      call dgttrf(nz,amkT,ackT,apkT,appk,ipkv,info)

!$OMP  END SINGLE
!$OMP  END PARALLEL

      do jc=jstart,jend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(ic,kc,fkl,ackl_b,info)
         do ic=1,nxm
          fkl(1)=dqb3s(ic,jc)
          do kc=2,nzm
           fkl(kc) = rhst(kc,ic,jc)
          enddo
          fkl(nz)=dqb3n(ic,jc)
          
          if(lmz(ic,jc,3)) then
           call TriMaskSolve(nz,amkl,ackl,apkl,ibmkt(1:nz,ic,jc,3),fkl)
          else
           call dgttrs('N',nz,1,amkT,ackT,apkT,appk,ipkv,fkl,nz,info)
          end if

         do kc=1,nzm
          rhst(kc,ic,jc)= fkl(kc)
         enddo

        enddo
!$OMP  END PARALLEL DO
      end do

      call PackR_UnpackZ(rhst(:,:,jstart:jend),rhs(:,:,kstart:kend)) 

      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc,ic)
      do jc=1,nym
       do ic=1,nxm
        vz(ic,jc,kc) = vz(ic,jc,kc) + rhs(ic,jc,kc)
       enddo
      enddo
!$OMP  END PARALLEL DO
      enddo

      if(kend.eq.nzm) then
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc,ic)
      do jc=1,nym
       do ic=1,nxm
        vz(ic,jc,kc) = vz(ic,jc,kc) + dqb3n(ic,jc)
       enddo
      enddo
!$OMP  END PARALLEL DO
      end if

      if(allocated(rhst)) deallocate(rhst)

      return
      end
