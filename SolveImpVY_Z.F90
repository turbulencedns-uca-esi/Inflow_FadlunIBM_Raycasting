!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpVY_Z.F90                               !
!    CONTAINS: subroutine SolveImpVY_Z                    !
!                                                         ! 
!    PURPOSE: Inverts the implicit equation for           !
!     vy in the z-direction and updates values of vy      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpVY_Z
      use param
      use local_arrays, only : rhs, vy
      use mpi_param
      use mpih
      use ibm_mask
      use outflow_vars

      implicit none
      real, dimension(nz) :: amkl,apkl,ackl,fkl
      integer :: jc,kc,info,ipkv(nzm),ic
      real :: betadx
      real :: amkT(nzm-1),ackT(nzm),apkT(nzm-1),appk(nz-3)
      real :: ugkks, ugkkn
      real,allocatable :: rhst(:,:,:)

      allocate(rhst(1:nz,1:nx,jstart:jend))

      betadx=beta*al

      ugkks = 1./(g3zm(1)*g3zc(1))*dx3q*2.*betadx
      ugkkn = 1./(g3zm(nzm)*g3zc(nz))*dx3q*2.*betadx

!$OMP  PARALLEL
!$OMP  SINGLE
      call PackZ_UnpackR(rhs(:,:,kstart:kend),rhst(:,:,jstart:jend))
!$OMP  END SINGLE NOWAIT
!$OMP  SINGLE
       
      do kc=1,nzm
       amkl(kc)=-am3sk(kc)*betadx
       ackl(kc)=1.0d0-ac3sk(kc)*betadx
       apkl(kc)=-ap3sk(kc)*betadx
      enddo

      amkT=amkl(2:nzm)
      apkT=apkl(1:(nzm-1))
      ackT=ackl(1:nzm)

      call dgttrf(nzm,amkT,ackT,apkT,appk,ipkv,info)

!$OMP  END SINGLE
!$OMP  END PARALLEL

      do jc=jstart,jend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(ic,kc,ackl_b,fkl,info)
         do ic=1,nxm
          do kc=1,nzm
           fkl(kc)=rhst(kc,ic,jc)
          end do

          if(.not.ibmkt(1,ic,jc,2)) fkl(1) = fkl(1) + dqb2s(ic,jc)*ugkks
          if(.not.ibmkt(nzm,ic,jc,2)) fkl(nzm) = fkl(nzm) + dqb2n(ic,jc)*ugkkn

          if(lmz(ic,jc,2)) then
           call TriMaskSolve(nzm,amkl,ackl,apkl,ibmkt(1:nzm,ic,jc,2),fkl)
          else
           call dgttrs('N',nzm,1,amkT,ackT,apkT,appk,ipkv,fkl,nzm,info)
          end if

          do kc=1,nzm
            rhst(kc,ic,jc)=fkl(kc)
          end do
         enddo
!$OMP  END PARALLEL DO
      end do

      call PackR_UnpackZ(rhst(:,:,jstart:jend),rhs(:,:,kstart:kend))

      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(ic,jc)
      do jc=1,nym
       do ic=1,nxm
        vy(ic,jc,kc) = vy(ic,jc,kc) + rhs(ic,jc,kc)
       enddo
      enddo
!$OMP  END PARALLEL DO
      enddo

      deallocate(rhst)

      return
      end
