!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpScalar_Z.F90                           !
!    CONTAINS: subroutine SolveImpScalar_Z                !
!                                                         ! 
!    PURPOSE: Inverts the implicit equation for           !
!     a scalar in the z-direction and updates             !
!     the values to the next time-step                    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpScalar_Z(s,dqs,dqn)
!     z solve of a scalar substep; dqs/dqn: inflow/outflow increments
      use param
      use local_arrays, only : rhs
      use mpi_param
      use mpih
      use ibm_mask
      implicit none
      real(dp), intent(inout) :: s(1:nx,1:ny,kstart-1:kend+1)
      real(dp), intent(in) :: dqs(nx,ny), dqn(nx,ny)
      real(dp), dimension(nz) :: amkl,apkl,ackl,fkl
      integer :: jc,kc,info,ipkv(nzm),ic
      real(dp) :: betadx
      real(dp) :: amkT(nzm-1),ackT(nzm),apkT(nzm-1),appk(nz-3)
      real(dp) :: ugkks, ugkkn
      real(dp),allocatable :: rhst(:,:,:)

      allocate(rhst(1:nz,1:nx,jstart:jend))
      betadx=betasc*al

      ugkks = 1.d0/(g3zm(1)*g3zc(1))*dx3q*2.d0*betadx
      ugkkn = 1.d0/(g3zm(nzm)*g3zc(nz))*dx3q*2.d0*betadx

      call PackZ_UnpackR(rhs(:,:,kstart:kend),rhst(:,:,jstart:jend))


      do kc=1,nzm
        amkl(kc)=-am3ssk(kc)*betadx
        ackl(kc)=1.0d0-ac3ssk(kc)*betadx
        apkl(kc)=-ap3ssk(kc)*betadx
      enddo

      amkT=amkl(2:nzm)
      apkT=apkl(1:(nzm-1))
      ackT=ackl(1:nzm)

      call dgttrf(nzm,amkT,ackT,apkT,appk,ipkv,info)


      do jc=jstart,jend
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(ic,kc,fkl,info)
         do ic=1,nxm
          do kc=1,nzm
            fkl(kc)=rhst(kc,ic,jc)
          end do

          if(.not.ibmkt(1,ic,jc,4)) fkl(1) = fkl(1) + dqs(ic,jc)*ugkks
          if(.not.ibmkt(nzm,ic,jc,4)) fkl(nzm) = fkl(nzm) + dqn(ic,jc)*ugkkn

          if(lmz(ic,jc,4)) then
           call TriMaskSolve(nzm,amkl,ackl,apkl,ibmkt(1:nzm,ic,jc,4),fkl)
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
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(ic,jc)
      do jc=1,nym
       do ic=1,nxm
        s(ic,jc,kc) = s(ic,jc,kc) + rhs(ic,jc,kc)
       enddo
      enddo
!$OMP  END PARALLEL DO
      enddo

      deallocate(rhst)

      return
      end
