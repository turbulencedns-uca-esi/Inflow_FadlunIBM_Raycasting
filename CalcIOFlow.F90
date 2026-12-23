!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CalcIOFlow.F90                                 !
!    CONTAINS: subroutine CalcIOFlow                      !
!                                                         ! 
!    PURPOSE: Update dqb*s matrices used for the inflow   !
!      and dqb*n matrices used for the outflow            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CalcIOFlow
      use param
      use local_arrays, only: vy,vz,vx,dens,dage
      use mpi_param, only: kend
      use mpih
      use outflow_vars
      use ibm_param
      implicit none
      integer i,j
      real(dp) :: dvxx2, dvyx2, dvzx2,ddnx2,ddax2
      real(dp) :: area, darea,jwidt
      real(dp) :: qout2, qoutf, cor,areasub
      real(dp) :: velin(nx,ny),normf

!RO    B.C. for x1, x2 velocity and density at the inflow    
!RO    For time being, velocity =0

      dqb1s(:,:)=0.0d0
      dqb2s(:,:)=0.0d0
      dqbds(:,:)=0.0d0
      if(iage.eq.1) dqbas(:,:)=0.0d0

!RO   Calculate a parabolic profile to come in

      velin(:,:)=0.0d0
      jwidt=0.065d0
      normf=4.0d0/(jwidt*jwidt)


      do j=1,nym
       if((ym(j).gt.0.0d0).and.(ym(j).lt.jwidt)) then
!       if((rm(j).gt.-jwidt).and.(rm(j).lt.jwidt)) then
        do i=1,nxm
!         velin(i,j)=-v3in*(rm(j)-jwidt)*(rm(j))*normf
!         velin(i,j)=-v3in*(rm(j)-jwidt)*(rm(j)+jwidt)*normf
        end do
       end if
      end do

!RO   Uniform Profile 

         velin=v3in

!RO    B.C. for x3 (wall normal velocity) at inflow
!RO    what we calculate is the difference between the current 
!RO    velocity and the desired velocity

       do j=1,nym
        do i=1,nxm
         dqb3s(i,j)= velin(i,j)-qb3s(i,j)
        enddo   
       enddo   


!RO   Radiative B.C. at outflow (k=nzm)
!RO   A wave equation is solved to try to make the solution as
!RO   clean as possible. Courant number gives speed of waves.

      if(kend.eq.nzm) then
      do j=1,nym
        do i=1,nxm

!    radiative b.c. for x1 velocity at the outflow    
          dvxx2=(qb1n(i,j)-vx(i,j,nzm))*2.d0*udx3c(nz)
          dqb1n(i,j)=-dt*(ga*dvxx2+ro*dvxx2o(i,j))*cou

!    radiative b.c. for x2 velocity at the outflow    
          dvyx2=(qb2n(i,j)-vy(i,j,nzm))*2.d0*udx3c(nz)
          dqb2n(i,j)=-dt*(ga*dvyx2+ro*dvyx2o(i,j))*cou

!    radiative b.c. for x3 velocity at the outflow
          dvzx2=(qb3n(i,j)-vz(i,j,nzm))*udx3c(nz)
          dqb3n(i,j)=-dt*(ga*dvzx2+ro*dvzx2o(i,j))*cou

!    radiative b.c. for dens velocity at the outflow
          ddnx2=(qbdn(i,j)-dens(i,j,nzm))*2.d0*udx3c(nz)
          dqbdn(i,j)=-dt*(ga*ddnx2+ro*ddnx2o(i,j))*cou

!    save data for next time step
          dvxx2o(i,j)=dvxx2
          dvyx2o(i,j)=dvyx2
          dvzx2o(i,j)=dvzx2
          ddnx2o(i,j)=ddnx2

!    radiative b.c. for the age of air at the outflow
          if(iage.eq.1) then
           ddax2=(qban(i,j)-dage(i,j,nzm))*2.d0*udx3c(nz)
           dqban(i,j)=-dt*(ga*ddax2+ro*ddax2o(i,j))*cou
           ddax2o(i,j)=ddax2
          endif



        enddo   
      enddo   
      end if

      call MPI_BCAST(dqb1n,nx*ny,MDP,numtasks-1,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(dqb2n,nx*ny,MDP,numtasks-1,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(dqb3n,nx*ny,MDP,numtasks-1,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(dqbdn,nx*ny,MDP,numtasks-1,MPI_COMM_WORLD,ierr)
      if(iage.eq.1) call MPI_BCAST(dqban,nx*ny,MDP,numtasks-1, &
                                   MPI_COMM_WORLD,ierr)


!RO    Flow is adjusted so that it is globally divergence free
!RO    First mass imbalance is calculated

      area = 0.d0
!      areasub = 0.
      qout=0.d0
      qinf=0.d0
      do j=1,nym
        do i=1,nxm
          darea=g2ym(j)/dx2/dx1
          area = area+darea
!          areasub=area+darea*(1-forclo(i,j,nzm))
          qout=qout+dqb3n(i,j)*darea
          qinf=qinf+dqb3s(i,j)*darea
        end do
      end do

!RO   Then the correction is calculated and implemented at the outflow

      cor=(qinf-qout)/area
      qout2=0.d0
      qoutf=0.d0
      do j=1,nym
        do i=1,nxm
         darea=g2ym(j)/dx2/dx1
         area = area+darea
         dqb3n(i,j)=dqb3n(i,j)+cor
         qout2=qout2+cor*darea
         qoutf=qoutf+dqb3n(i,j)*darea
        end do
      end do

      return
      end

