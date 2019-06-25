!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolvePressureCorrection.F90                    !
!    CONTAINS: subroutine SolvePressureCorrection         !
!                                                         ! 
!    PURPOSE: Compute the pressure correction by solving  !
!     a Poisson equation. Tensorial product method used   !
!     due to grid non-uniformity.                         !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolvePressureCorrection
      use param
      use local_arrays, only: dph
      use mpi_param, only: istart,iend,kstart,kend
      use lapack_blas
      use AuxiliaryRoutines
      IMPLICIT NONE
      integer i,j,k,kp
      integer imh
      real check_sum
      real alf1, bet1
      real, dimension(n2m) :: apph,amph
      real, dimension(n2,n3):: hmn, yfisl
      real, dimension(n3,n2):: hmnt,vmn
      real amphT(n2m-1),apphT(n2m-1),acphT(n2m),appph(n2m-2),fphj(n2m)
      real acphT_b
      real,allocatable,dimension(:,:,:) :: dpht
      integer info,phpiv(n2m)
      real     xr(n1m)
      complex  xa(n1mh)
      real mck2

      call AllocateReal3DArray(dpht,istart,iend,1,n2,1,n3)

      dpht=0.d0

      alf1 = 1.0d0
      bet1 = 0.0d0

      do k=kstart,kend
       do j=1,n2m
        do i=1,n1m
         xr(i)=dph(i,j,k)
        end do

        call dfftw_execute_dft_r2c(fwd_plan,xr,xa)

        do i=1,n1mh
         dph(i,j,k)=real(xa(i)/n1m)
        end do

        do i=1,n1mh
         dph(i+n1mh,j,k)=aimag(xa(i)/n1m)
        end do
       end do
      end do



       call PackZ_UnpackX(n1,n2,n3, &
             dph(1:n1+1,1:n2,kstart:kend), &
             dpht(istart:iend,1:n2,1:n3))


      do i=istart,iend
!     do i=1,n1+1

       imh=imhv(i)

       do j=1,n2m
        do k=1,n3m
         yfisl(j,k)=dpht(i,j,k)
        end do
       end do

!****************************************************************
       call DGEMM('n','t',n2m,n3m,n3m,alf1,yfisl,n2,zmmt,n3,bet1,hmn,n2)

       do k = 1, n3m
        do j = 1, n2m
         acphT_b=1.0/( acphj(j)-ak1(imh) + wr(k))
         acphT(j) = 1.0d0
         apph(j)= apphj(j)*acphT_b
         amph(j)= amphj(j)*acphT_b
         fphj(j) = hmn(j,k)*acphT_b
        end do

        amphT=amph(2:n2m)
        apphT=apph(1:(n2m-1))
   
        call dgttrf(n2m, amphT, acphT, apphT, appph, phpiv, info)
        call dgttrs('N', n2m, 1, amphT, acphT, apphT, appph, phpiv, &
                     fphj, n2m, info)

        do j = 1,n2m
          vmn(k,j) = fphj(j)
        end do
       end do

       call DGEMM('n','n',n3m,n2m,n3m,alf1,zmm,n3,vmn,n3,bet1,hmnt,n3)

!****************************************************************

        do j=1,n2m
         do k=1,n3m
           dpht(i,j,k)=hmnt(k,j)
         end do
        end do

       end do

!********** Transpose back to original***************************

       call PackX_UnpackZ(n1,n2,n3, &
             dpht(istart:iend,1:n2,1:n3), &
             dph(1:n1+1,1:n2,kstart:kend))



!================================================================
!   inverse fft applied to the x1 direction
!   from wave number space to physical space

      do k=kstart,kend
       do j=1,n2m
        do i=1,n1mh
         xa(i)=cmplx(dph(i,j,k),dph(i+n1mh,j,k))
        end do
      

        call dfftw_execute_dft_c2r(bck_plan,xa,xr)

        do i=1,n1m
         dph(i,j,k)=xr(i)
        end do
       end do
      end do


      call DestroyReal3DArray(dpht)

      return
      end
