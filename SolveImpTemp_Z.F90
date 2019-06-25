      subroutine SolveImpTemp_Z
      use param
      use local_arrays, only : rhs, dens
      use mpi_param
      use mpih
      use outflow_vars, only: dqbdn, dqbds
      implicit none
      real, dimension(n3) :: amkl,apkl,ackl,fkl
      integer :: jc,kc,info,ipkv(n3m),ic
      real :: betadx
      real :: amkT(n3m-1),ackT(n3m),apkT(n3m-1),appk(n3-3)
      real :: ugkks, ugkkn
      real,allocatable :: rhst(:,:,:)

      allocate(rhst(1:n3,1:n1,jstart:jend))
      betadx=beta*al

      ugkks = 1./(g3zm(1)*g3zc(1))*dx3q*2.*betadx
      ugkkn = 1./(g3zm(n3m)*g3zc(n3))*dx3q*2.*betadx

!$OMP  PARALLEL
!$OMP  SINGLE
      call PackZ_UnpackR(rhs(:,:,kstart:kend),rhst(:,:,jstart:jend))
!$OMP  END SINGLE NOWAIT
!$OMP  SINGLE


      do kc=1,n3m
        amkl(kc)=-am3ssk(kc)*betadx
        ackl(kc)=1.0d0-ac3ssk(kc)*betadx
        apkl(kc)=-ap3ssk(kc)*betadx
      enddo

      amkT=amkl(2:n3m)
      apkT=apkl(1:(n3m-1))
      ackT=ackl(1:n3m)

      call dgttrf(n3m,amkT,ackT,apkT,appk,ipkv,info)

!$OMP  END SINGLE
!$OMP  END PARALLEL

      do jc=jstart,jend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(ic,kc,ackl_b,fkl,info)
         do ic=1,n1m
          do kc=1,n3m
            fkl(kc)=rhst(kc,ic,jc)
          end do

          fkl(1) = fkl(1) + dqbds(ic,jc)*ugkks
          fkl(n3m) = fkl(n3m) + dqbdn(ic,jc)*ugkkn

          call dgttrs('N',n3m,1,amkT,ackT,apkT,appk,ipkv,fkl,n3m,info)

          do kc=1,n3m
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
      do jc=1,n2m
       do ic=1,n1m
        dens(ic,jc,kc) = dens(ic,jc,kc) + rhs(ic,jc,kc)
       enddo
      enddo
!$OMP  END PARALLEL DO
      enddo

      deallocate(rhst)

      return
      end
