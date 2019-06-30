# Inflow_FadlunIBM_Raycasting

Clean version of Inflow/Outflow code with AFiD routine names. Includes raycasting modules for IBM.

There are three velocity components on a Cartesian grid. The code is written in a semiimplicit manner, and paralelized according to the same directives as the Rayleigh-Benard AFiD code (van der Poel et al., C&F 2015).

The code runs by reading the options in bou.in:

NXM/NYM/NZM, resolution in the x-y-z direction

NSST - Choose between 3rd order Runge-Kutta (3) or second order Adams-Bashworth (1)

IDTV - Variable timestep (1) or fixed timestep (0)

NREAD - 0 means restart simulation, 1 means read old files

NTST - maximum number of timesteps before quitting

TOUT - simulation time at which the code outputs data & calculates statistics

TMAX - maximum simulation time before quitting

IRESET - reset logs if 1, if 0 append

WALLTIMEMAX - maximum wall time (real world time) before quitting

The code quits on either NTST, TMAX or WALLTIMEMAX, whichever of the three is satisfied before

XLEN/YLEN/ZLEN - Lengths of the domain in the x-y-z directions

ISTRY/STRRY - Grid clustering for the y-direction
ISTRZ/STRRZ - Grid clustering for the z-direction

The inner cylinder velocity is VIROTINT + AMPL_PERT · sin(2pi · FREQ_PERT · time)

1/NU - inverse of the kinematic viscosity
PRA - Prandtl number

RESID - maximum divergence of the field before crashing

CFLMAX - maximum cfl to determine time-step in variable time-step

TSTA - time at which the code begins to take statistics

STAREAD - read the statistics from the previous run, and append (the code outputs in stats the mean & rms velocity fields)

DTMIN - minimum/maximum time step size for variable time-step

VMAX - maximum velocity before code stop

CFLLIM - maximum CFL for fixed time-step before code stop

Output options are the following:

      Full three dimensional flowfields, outputted every TFRAME3D, and are enabled by IMOVIE
