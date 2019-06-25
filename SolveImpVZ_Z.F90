      subroutine SolveImpVZ_Z
      use param
      use local_arrays, only : vz,rhs
      use mpi_param
      use outflow_vars
      implicit none
      real, dimension(n3) :: amkl,apkl,ackl, fkl
      real :: amkT(n3-1),apkT(n3-1)
      real :: appk(n3-2)
      real :: ackT(n3)
      integer :: jc,kc,info,ic
      integer :: ipkv(n3)
      integer :: kendp
      real :: betadx
      real, allocatable, dimension(:,:,:) :: rhst

      allocate(rhst(1:n3,1:n1,jstart:jend))

      if (kend.eq.n3m) then
       kendp = n3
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
      do kc=2,n3m
        amkl(kc)=-am3ck(kc)*betadx
        ackl(kc)=1.0d0-ac3ck(kc)*betadx
        apkl(kc)=-ap3ck(kc)*betadx
      enddo
      amkl(n3)=0.d0
      apkl(n3)=0.d0
      ackl(n3)=1.d0

      amkT=amkl(2:n3)
      apkT=apkl(1:(n3-1))
      ackT=ackl(1:n3)

      call dgttrf(n3,amkT,ackT,apkT,appk,ipkv,info)

!$OMP  END SINGLE
!$OMP  END PARALLEL

      do jc=jstart,jend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(ic,kc,fkl,ackl_b,info)
         do ic=1,n1m
          fkl(1)=dqb3s(ic,jc)
          do kc=2,n3m
           fkl(kc) = rhst(kc,ic,jc)
          enddo
          fkl(n3)=dqb3n(ic,jc)
          
          call dgttrs('N',n3,1,amkT,ackT,apkT,appk,ipkv,fkl,n3,info)

         do kc=1,n3m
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
      do jc=1,n2m
       do ic=1,n1m
        vz(ic,jc,kc) = vz(ic,jc,kc) + rhs(ic,jc,kc)
       enddo
      enddo
!$OMP  END PARALLEL DO
      enddo

      if(kend.eq.n3m) then
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc,ic)
      do jc=1,n2m
       do ic=1,n1m
        vz(ic,jc,kc) = vz(ic,jc,kc) + dqb3n(ic,jc)
       enddo
      enddo
!$OMP  END PARALLEL DO
      end if

      if(allocated(rhst)) deallocate(rhst)

      return
      end
