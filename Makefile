#Makefile for parallel compiling
#=====================================================
# Note: use -C=all to catch array out of bounds errors
#============================================================================ 
# Compiler options
#============================================================================
# IFORT
#FC = mpfort -O3 -qautodbl=dbl4 -compiler xlf90_r -WF,-qfpp -qfixed=72
#FC += -WF,-DMPI -WF,-DFREESLIP
#FC = mpif77 -r8 -ip -O0 -fpp -DFREESLIP

#FC += -openmp
#FC += -debug all -warn all -check all -g -traceback
#FC += -fpe0 -ftrapuv
#FC += -axAVX -xAVX


# GNU
#FC = h5pfc -O3 -g -cpp -Wall -I/usr/include -fdefault-real-8 -fdefault-double-8 
#FC = mpif90 -O0 -g -cpp -Wextra -I/usr/include -fdefault-real-8 -fbounds-check -fdefault-double-8 -ffpe-trap=invalid,zero,overflow -fbacktrace
FC = h5pfc -fdefault-real-8 -fdefault-double-8
#FC = mpif90 -fdefault-real-8 -fdefault-double-8
FC += -O3 
#FC += -O0 -fbacktrace -fbounds-check -fdefault-real-8 -fdefault-double-8
#FC += -I/home/cougarnet.uh.edu/rostilla/Programs/HDF5_Source/hdf5-1.10.1/hdf5/include

#FC = h5pfc -O0 -fbounds-check -fbacktrace -g -fdefault-real-8 -fdefault-double-8 

#FC=h5pfc -real-size 64 -mcmodel=medium -O3 -fpp -check bounds
#FC += -fopenmp
# (with -fopenmp also add -lfftw3_omp to LINKS, before -lfftw3)

# IBM
#FC = mpixlf77_r -O3 -qautodbl=dbl4 -WF,-qfpp
#FC += -g -C -qfullpath -qinfo=all
#FC += -WF,-DMPI -WF,-DFREESLIP
#FC += -WF,-DSTATS
#FC += -WF,-DBALANCE
#FC += -WF,-DBLSNAP
#FC += -DDEBUG
#FC += -qstrict=all

# CRAY

# GENERAL
#FC += -DDEBUG
#FC += -DSTATS -DBALANCE -DFLUCT
#FC += -DBALANCE
#FC += -DBLSNAP
#=======================================================================
# Library
#======================================================================

LINKS = -lfftw3 -lblas -llapack -L/home/cougarnet.uh.edu/rostilla/Programs/HDF5_Source/hdf5-1.10.1/hdf5/lib -lhdf5 -lhdf5_fortran

#============================================================================ 
# make PROGRAM   
#============================================================================

PROGRAM = boutnp

OBJECTS = CalcMaxCFL.o  AuxiliaryRoutines.o   \
          CalcLocalDivergence.o CheckDivergence.o ExplicitTermsVX.o ExplicitTermsVY.o ExplicitTermsVZ.o \
          ReadFlowField.o CreateInitialConditions.o \
          ImplicitAndUpdateVX.o ImplicitAndUpdateVY.o ImplicitAndUpdateVZ.o  CreateGrid.o \
          OpenLogs.o OutflowIO.o\
          matrix_transpose.o mpi_routines.o main.o \
          param.o CorrectPressure.o InitTimeMarcherScheme.o \
          tripvmy_line.o TimeMarcher.o CorrectVelocity.o CheckMaxVel.o InitPressureSolver.o ReadInputFile.o \
          interp.o DefineIBMObject.o InitArrays.o MpiAuxRoutines.o \
          SolvePressureCorrection.o SolvePressureDCT.o um_ib.o QuitRoutine.o LocateLargeDivergence.o \
	  SolveImpScalar_Z.o SolveImpVX_Z.o SolveImpVXZ_Y.o SolveImpVY_Y.o SolveImpVY_Z.o SolveImpVZ_Z.o SolveImpX.o TriPeriodicConst.o IBMMask.o \
          CalcIOFlow.o UpdateIOBCs.o Dump3DFiles.o hdf_read_2d.o ImplicitAndUpdateScalar.o ExplicitTermsScalar.o \
          StatRoutines.o HdfSlabIO.o \


MODULES = param.o
#============================================================================ 
# Linking    
#============================================================================

$(PROGRAM) : $(MODULES) $(OBJECTS)
	$(FC) $(OBJECTS) $(LINKS) -o $@

#============================================================================
#  Dependencies
#============================================================================

param.o: param.F90
	$(FC) -c $(OP_COMP) param.F90

um_ib.o: um_ib.f90 $(MODULES)
	$(FC) -c $(OP_COMP) um_ib.f90

# modules other than those in param.F90
InitArrays.o SolvePressureCorrection.o: AuxiliaryRoutines.o

%.o:   %.F $(MODULES)
	$(FC) -c $(OP_COMP) $< 

%.o:   %.F90 $(MODULES)
	$(FC) -c $(OP_COMP) $< 
        

#============================================================================
#  Clean up
#============================================================================

clean :
	rm *.o 
	rm *.mod

veryclean :
	rm *.o *.mod *.h5 *.out *.dat boutnp 
