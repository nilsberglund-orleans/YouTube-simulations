/*********************************************************************************/
/*                                                                               */
/*  Animation of interacting particles in a planar domain                        */
/*                                                                               */
/*  N. Berglund, november 2021                                                   */
/*                                                                               */
/*  UPDATE 24/04: distinction between damping and "elasticity" parameters        */
/*  UPDATE 27/04: new billiard shapes, bug in color scheme fixed                 */
/*  UPDATE 28/04: code made more efficient, with help of Marco Mancini           */
/*                                                                               */
/*  Feel free to reuse, but if doing so it would be nice to drop a               */
/*  line to nils.berglund@univ-orleans.fr - Thanks!                              */
/*                                                                               */
/*  compile with                                                                 */
/*  gcc -o lennardjones lennardjones.c                                           */
/* -L/usr/X11R6/lib -ltiff -lm -lGL -lGLU -lX11 -lXmu -lglut -O3 -fopenmp        */
/*                                                                               */
/*  OMP acceleration may be more effective after executing                       */
/*  export OMP_NUM_THREADS=2 in the shell before running the program             */
/*                                                                               */
/*  To make a video, set MOVIE to 1 and create subfolder tif_ljones              */
/*  It may be possible to increase parameter PAUSE                               */
/*                                                                               */
/*  create movie using                                                           */
/*  ffmpeg -i lj.%05d.tif -vcodec libx264 lj.mp4                                 */
/*                                                                               */
/*********************************************************************************/

#include <math.h>
#include <string.h>
#include <GL/glut.h>
#include <GL/glu.h>
#include <unistd.h>
#include <sys/types.h>
#include <tiffio.h>     /* Sam Leffler's libtiff library. */
#include <omp.h>
#include <time.h>   

#define MOVIE 0         /* set to 1 to generate movie */
#define DOUBLE_MOVIE 0  /* set to 1 to produce movies for wave height and energy simultaneously */
#define SAVE_MEMORY 1   /* set to 1 to save memory while saving frames */
#define NO_EXTRA_BUFFER_SWAP 1    /* some OS require one less buffer swap when recording images */

#define TIME_LAPSE 0     /* set to 1 to add a time-lapse movie at the end */
                         /* so far incompatible with double movie */
#define TIME_LAPSE_FACTOR 3    /* factor of time-lapse movie */
#define TIME_LAPSE_FIRST 1  /* set to 1 to show time-lapse version first */

#define SAVE_TIME_SERIES 0  /* set to 1 to save time series of particle positions */

/* General geometrical parameters */

#define WINWIDTH 	1760  /* window width */
#define WINHEIGHT 	990   /* window height */

#define XMIN -2.0
#define XMAX 2.0	/* x interval */
#define YMIN -1.125
#define YMAX 1.125	/* y interval for 9/16 aspect ratio */

#define INITXMIN -1.0
#define INITXMAX 1.0	/* x interval for initial condition */
#define INITYMIN -0.75
#define INITYMAX 0.75	/* y interval for initial condition */

#define THERMOXMIN -1.25
#define THERMOXMAX 1.25	/* x interval for initial condition */
#define THERMOYMIN 0.0
#define THERMOYMAX 0.75	/* y interval for initial condition */

#define ADDXMIN -1.95
#define ADDXMAX -1.9	/* x interval for adding particles */
#define ADDYMIN -0.1
#define ADDYMAX 0.1	/* y interval for adding particles */
#define ADDRMIN 2.0 
#define ADDRMAX 2.1     /* r interval for adding particles */

#define BCXMIN -2.0
#define BCXMAX 2.0	/* x interval for boundary condition */
#define BCYMIN -1.125
#define BCYMAX 1.125	/* y interval for boundary condition */

#define OBSXMIN -2.0
#define OBSXMAX 2.0     /* x interval for motion of obstacle */
#define OBSYMIN -1.125
#define OBSYMAX 1.125     /* x interval for motion of obstacle */

#define CIRCLE_PATTERN 0  /* pattern of circles, see list in global_ljones.c */

#define ADD_INITIAL_PARTICLES 0 /* set to 1 to add a second type of particles */
#define CIRCLE_PATTERN_B 0  /* pattern of circles for additional particles */

#define ADD_FIXED_OBSTACLES 0   /* set to 1 do add fixed circular obstacles */
#define OBSTACLE_PATTERN 9      /* pattern of obstacles, see list in global_ljones.c */
#define RATTLE_OBSTACLES 0      /* set to 1 to rattle obstacles (for pattern O_SIEVE_B) */
#define OSCILLATE_OBSTACLES 1   /* set to 1 to make obstacles oscillate */ 
#define COUPLE_OBSTACLES 1      /* set to 1 to couple obstacles to neighbours */
#define OBSTACLE_PISC_DISTANCE 0.08  /* minimal distance in Poisson disc process for obstacles, controls density of obstacles */
#define OBSTACLE_COUPLING_DIST 0.2  /* max distance of coupled obstacles */
#define NMAX_OBSTACLE_NEIGHBOURS 8  /* max number of obstacle neighbours */
#define NMAX_OBSTACLE_PINNED 6      /* max number of neighbours to be pinned */
#define OBSTACLE_PINNING_TYPE 0     /* type of obstacle pinning, see OP_ in global_ljones */
#define BDRY_PINNING_STEP 4         /* interval between pinned obstacles on boundary */
#define RECOUPLE_OBSTACLES 0        /* set to 1 to reset obstacle coupling */
#define OBSTACLE_RECOUPLE_TYPE 1    /* algorithm for recoupling, see OR_ in global_ljones */
#define OBSTACLE_RECOUPLE_TIME 200    /* time between obstacle recouplings */
#define UNCOUPLE_MAXLENGTH 2.0      /* length at which bonds decouple */
#define COUPLE_MINLENGTH 0.5        /* length at which bonds decouple */

#define ADD_FIXED_SEGMENTS 0   /* set to 1 to add fixed segments as obstacles */
#define SEGMENT_PATTERN 281    /* pattern of repelling segments, see list in global_ljones.c */
#define ROCKET_SHAPE 3        /* shape of rocket combustion chamber, see list in global_ljones.c */
#define ROCKET_SHAPE_B 3      /* shape of second rocket */
#define NOZZLE_SHAPE 6        /* shape of nozzle, see list in global_ljones.c */
#define NOZZLE_SHAPE_B 6      /* shape of nozzle for second rocket, see list in global_ljones.c */
#define BELT_SPEED1 10.0     /* speed of first conveyor belt */
#define BELT_SPEED2 15.0   /* speed of second conveyor belt */
#define BELT_SPEED3 6.0   /* speed of second conveyor belt */
#define OBSTACLE_OMEGA 300.0  /* obstacle rotation speed */
#define COLOR_SEGMENTS 1    /* color segment region, for certain segment types */

#define TWO_TYPES 0         /* set to 1 to have two types of particles */
#define TYPE_PROPORTION 0.9 /* proportion of particles of first type */
#define TWOTYPE_CONFIG 0    /* choice of types, see TTC_ list in global_ljones.c */
#define SYMMETRIZE_FORCE 0  /* set to 1 to symmetrize two-particle interaction, only needed if particles are not all the same */
#define CENTER_PX 0         /* set to 1 to center horizontal momentum */
#define CENTER_PY 0         /* set to 1 to center vertical momentum */
#define CENTER_PANGLE 0     /* set to 1 to center angular momentum */

#define INTERACTION 1       /* particle interaction, see list in global_ljones.c */
#define INTERACTION_B 1     /* particle interaction for second type of particle, see list in global_ljones.c */
#define SPIN_INTER_FREQUENCY 2.0 /* angular frequency of spin-spin interaction */
#define SPIN_INTER_FREQUENCY_B 2.0 /* angular frequency of spin-spin interaction for second particle type */
#define MOL_ANGLE_FACTOR 1.0    /* rotation angle for P_MOL_ANGLE color scheme */

#define P_PERCOL 0.25       /* probability of having a circle in C_RAND_PERCOL arrangement */
#define NPOISSON 100        /* number of points for Poisson C_RAND_POISSON arrangement */
#define PDISC_DISTANCE 8.0  /* minimal distance in Poisson disc process, controls density of particles */
#define PDISC_CANDIDATES 100 /* number of candidates in construction of Poisson disc process */
#define RANDOM_POLY_ANGLE 0 /* set to 1 to randomize angle of polygons */

#define LAMBDA 0.036	    /* parameter controlling the dimensions of domain */
#define MU 0.015 	    /* parameter controlling radius of particles */
#define MU_B 0.022          /* parameter controlling radius of particles of second type */
#define MU_ADD 0.01         /* parameter controlling radius of added particles */
#define MU_ADD_B 0.022      /* parameter controlling radius of added particles */
#define NPOLY 5             /* number of sides of polygon */
#define APOLY 0.0           /* angle by which to turn polygon, in units of Pi/2 */ 
#define AWEDGE 0.5          /* opening angle of wedge, in units of Pi/2 */ 
#define MDEPTH 4            /* depth of computation of Menger gasket */
#define MRATIO 3            /* ratio defining Menger gasket */
#define MANDELLEVEL 1000    /* iteration level for Mandelbrot set */
#define MANDELLIMIT 10.0    /* limit value for approximation of Mandelbrot set */
#define FOCI 1              /* set to 1 to draw focal points of ellipse */
#define NGRIDX 32           /* number of grid point for grid of disks */
#define NGRIDY 20           /* number of grid point for grid of disks */
#define EHRENFEST_RADIUS 0.9    /* radius of container for Ehrenfest urn configuration */
#define EHRENFEST_WIDTH 0.035     /* width of tube for Ehrenfest urn configuration */
#define TWO_CIRCLES_RADIUS_RATIO 0.8    /* ratio of radii for S_TWO_CIRCLES_EXT segment configuration */
#define DAM_WIDTH 0.05       /* width of dam for S_DAM segment configuration */
#define NOBSX 24
#define NOBSY 14           /* obstacles for O_HEX obstacle pattern */
#define NTREES 50           /* number of trees in S_TREES */
#define OFSSET_TREES 0.0    /* vertical offset in S_TREES_B */
#define SLOPE_TREES 0.015   /* slope in S_TREES_B (default: 0.3) */
#define SLOPE_TREES_B 0.015   /* slope in S_TREES_B (default: 0.25) */

#define X_SHOOTER -0.2
#define Y_SHOOTER -0.6
#define X_TARGET 0.4
#define Y_TARGET 0.7        /* shooter and target positions in laser fight */

/* Parameters for length and speed of simulation */
 
#define NSTEPS 2500      /* number of frames of movie */
#define NVID 50          /* number of iterations between images displayed on screen */
#define NSEG 25          /* number of segments of boundary of circles */
#define INITIAL_TIME 50     /* time after which to start saving frames */
#define OBSTACLE_INITIAL_TIME 0     /* time after which to start moving obstacle */
#define BOUNDARY_WIDTH 1    /* width of particle boundary */
#define LINK_WIDTH 2        /* width of links between particles */
#define CONTAINER_WIDTH 2   /* width of container boundary */
#define VBOUNDARY_WIDTH 1.2   /* width of Voronoi cell boundary */

#define PAUSE 1000         /* number of frames after which to pause */
#define PSLEEP 1         /* sleep time during pause */
#define SLEEP1  1        /* initial sleeping time */
#define SLEEP2  1   /* final sleeping time */
#define MID_FRAMES 100    /* number of still frames between parts of two-part movie */
#define END_FRAMES 200   /* number of still frames at end of movie */

/* Boundary conditions, see list in global_ljones.c */

#define BOUNDARY_COND 1

/* Plot type, see list in global_ljones.c  */

#define PLOT 13
#define PLOT_B 26        /* plot type for second movie */

/* Background color depending on particle properties */

#define COLOR_BACKGROUND 0  /* set to 1 to color background */
#define BG_COLOR 14         /* type of background coloring, see list in global_ljones.c */
#define BG_COLOR_B 3        /* type of background coloring, see list in global_ljones.c */
#define OBSTACLE_COLOR 0    /* type of obstacle, see OC_ in global_ljones.c */
#define SHADE_BG_COLOR_2D 1 /* set to 1 to shade BG color, for option BG_POTENTIAL */
#define SHADE_SCALE_BG_2D 0.1   /* controls 2D shading */

#define DRAW_BONDS 0    /* set to 1 to draw bonds between neighbours */
#define COLOR_BONDS 1   /* set to 1 to color bonds according to length */
#define FILL_TRIANGLES 0    /* set to 1 to fill triangles between neighbours */
#define DRAW_CLUSTER_LINKS 0    /* set to 1 to draw links between particles in cluster */
#define DRAW_OBSTACLE_LINKS 0   /* set to 1 to draw links between interacting obstacles */
#define FILL_OBSTACLE_TRIANGLES 0   /* set to 1 to fill triangles between interacting obstacles */
#define ALTITUDE_LINES 0    /* set to 1 to add horizontal lines to show altitude */
#define COLOR_SEG_GROUPS 0  /* set to 1 to collor segment groups differently */
#define N_PARTICLE_COLORS 5   /* number of colors for P_NUMBER color scheme */
#define INITIAL_POS_TYPE 1     /* type of initial position dependence */
#define ERATIO 0.995          /* ratio for time-averaging in P_EMEAN color scheme */
#define DRATIO 0.999          /* ratio for time-averaging in P_DIRECT_EMEAN color scheme */
#define OBSTACLE_AREA_SHADE_FACTOR 75.0     /* controls sensitivity of triangle shade for option FILL_OBSTACLE_TRIANGLES */
#define SHADE_OBSTACLE_FACETS 1     /* set to 1 to shade facets instead of triangles */

/* Color schemes */

#define COLOR_PALETTE 10             /* Color palette, see list in global_ljones.c  */
#define COLOR_PALETTE_EKIN 10        /* Color palette for kinetic energy */
#define COLOR_PALETTE_ANGLE 17       /* Color palette for angle representation */
#define COLOR_PALETTE_DIRECTION 10   /* Color palette for direction representation */
#define COLOR_PALETTE_INITIAL_POS 10 /* Color palette for initial position representation */
#define COLOR_PALETTE_DIFFNEIGH 10   /* Color palette for different neighbours representation */
#define COLOR_PALETTE_PRESSURE 11    /* Color palette for different neighbours representation */
#define COLOR_PALETTE_CHARGE 18      /* Color palette for charge representation */
#define COLOR_PALETTE_CLUSTER 14     /* Color palette for cluster representation */
#define COLOR_PALETTE_CLUSTER_SIZE 13 /* Color palette for cluster size representation */
#define COLOR_PALETTE_CLUSTER_SELECTED 11 /* Color palette for selected cluster representation */
#define COLOR_PALETTE_ANGULAR_MOMENTUM 17   /* Color palette for angular momentum */
#define COLOR_PALETTE_CURRENT 17      /* Color palette for current */
#define COLOR_PALETTE_POTENTIAL 11    /* Color palette for direction representation */
#define COLOR_PALETTE_INERTIA 17       /* Color palette for inertia representation */
#define COLOR_HUE_CLUSTER_SELECTED 90.0    /* Color hue for selected cluster */
#define COLOR_HUE_CLUSTER_NOT_SELECTED 220.0    /* Color hue for selected cluster */

#define BLACK 1          /* background */

#define COLOR_SCHEME 3   /* choice of color scheme, see list in global_ljones.c  */

#define SCALE 0          /* set to 1 to adjust color scheme to variance of field */
#define SLOPE 0.5        /* sensitivity of color on wave amplitude */
#define COLOR_RANGE 1.0    /* max range of color (default: 1.0) */
#define ATTENUATION 0.0  /* exponential attenuation coefficient of contrast with time */

#define COLORHUE 260     /* initial hue of water color for scheme C_LUM */
#define COLORDRIFT 0.0   /* how much the color hue drifts during the whole simulation */
#define LUMMEAN 0.5      /* amplitude of luminosity variation for scheme C_LUM */
#define LUMAMP 0.3       /* amplitude of luminosity variation for scheme C_LUM */
#define HUEMEAN 220.0    /* mean value of hue for color scheme C_HUE */
#define HUEAMP -50.0      /* amplitude of variation of hue for color scheme C_HUE */
#define COLOR_HUESHIFT 1.0     /* shift in color hue (for some cyclic palettes) */

#define PRINT_PARAMETERS 0  /* set to 1 to print certain parameters */
#define PRINT_TEMPERATURE 0 /* set to 1 to print current temperature */
#define PRINT_ANGLE 0               /* set to 1 to print obstacle orientation */
#define PRINT_OMEGA 0               /* set to 1 to print angular speed */
#define PRINT_PARTICLE_SPEEDS 0     /* set to 1 to print average speeds/momenta of particles */
#define PRINT_SEGMENTS_SPEEDS 0     /* set to 1 to print velocity of moving segments */
#define PRINT_SEGMENTS_FORCE 0      /* set to 1 to print force on segments */
#define PRINT_NPARTICLES 0          /* print number of active particles */
#define PRINT_TYPE_PROP 0           /* print type proportion */
#define PRINT_NABSORBED 0           /* print number of absorbed particles */
#define FORCE_FACTOR 0.1            /* factor controlling length of force vector */

/* particle properties */

#define ENERGY_HUE_MIN 350.0        /* color of original particle */
#define ENERGY_HUE_MAX 50.0         /* color of saturated particle */
#define PARTICLE_HUE_MIN 359.0      /* color of original particle */
#define PARTICLE_HUE_MAX 0.0        /* color of saturated particle */
#define PARTICLE_EMIN 0.0           /* energy of particle with coolest color */
#define PARTICLE_EMAX 10000.0        /* energy of particle with hottest color */
#define PARTICLE_DMIN 200.0         /* energy of particle with largest local density */
#define PARTICLE_DMAX 500.0         /* energy of particle with largest local density */
#define SEGMENT_HUE_MIN 275.0       /* color of original segment */
#define SEGMENT_HUE_MAX 30.0        /* color of saturated segment */
#define OBSTACLE_EMAX 1500.0        /* energy of obstacle with hottest color */
#define OBSTACLE_VMAX 4.0           /* speed of obstacle with largest luminosity */
#define HUE_TYPE0 280.0      /* hue of particles of type 0 */
#define HUE_TYPE1 70.0       /* hue of particles of type 1 */
#define HUE_TYPE2 350.0      /* hue of particles of type 2 */
#define HUE_TYPE3 280.0      /* hue of particles of type 3 */
#define HUE_TYPE4 180.0       /* hue of particles of type 4 */
#define HUE_TYPE5 120.0       /* hue of particles of type 5 */
#define HUE_TYPE6 150.0      /* hue of particles of type 6 */
#define HUE_TYPE7 100.0      /* hue of particles of type 7 */
#define HUE_TYPE8 330.0      /* hue of particles of type 7 */
#define BG_LOG_EKIN_SHIFT 1.0    /* constant in BG_LOG_EKIN background color scheme */
#define BG_FORCE_SLOPE 1.0e-6    /* constant in BG_FORCE backgound color scheme */
#define BG_CHARGE_SLOPE 1.0     /* constant in BG_CHARGE backgound color scheme (default: 0.5) */
#define BG_POTENTIAL_SLOPE 50.0  /* constant in BG_POTENTIAL background color scheme */
#define CHARGE_HUE_RANGE 0.5    /* range of charge colors */
#define PARTICLE_LMAX 1.5e4     /* angular momentum particle with brightest color */
#define VORONOI_AREA_SLOPE 2.5  /* sensitivity of color to Voronoi cell area */
#define VORONOI_EXC_SLOPE 5.0   /* sebsitivity of color to Voronoi cell excentricity */
#define VORONOI_INERTIA_SLOPE 4.0   /* sebsitivity of color to Voronoi cell "iniertia" */

#define RANDOM_RADIUS 0          /* set to 1 for random particle radius */
#define RANDOM_RADIUS_MIN 0.4    /* min of random particle radius (default 0.75) */
#define RANDOM_RADIUS_RANGE 1.0  /* range of random particle radius (default 0.5) */
#define ADAPT_MASS_TO_RADIUS 0   /* set to positive value to for mass prop to power of radius */
#define ADAPT_DAMPING_TO_RADIUS 0.0   /* set to positive value to for friction prop to power of radius */
#define ADAPT_DAMPING_FACTOR 0.0    /* factor by which damping is adapted to radius */
#define DT_PARTICLE 2.0e-6    /* time step for particle displacement */
#define KREPEL 10.0          /* constant in repelling force between particles */
#define EQUILIBRIUM_DIST 4.1  /* Lennard-Jones equilibrium distance */
#define EQUILIBRIUM_DIST_B 3.0  /* Lennard-Jones equilibrium distance for second type of particle */
#define SEGMENT_FORCE_EQR 1.0   /* equilibrium distance factor for force from segments (default 1.5) */
#define REPEL_RADIUS 25.0    /* radius in which repelling force acts (in units of particle radius) */
#define DAMPING 0.0        /* damping coefficient of particles */
#define INITIAL_DAMPING 0.0  /* damping coefficient of particles during initial phase */
#define DAMPING_ROT 50.0     /* damping coefficient for rotation of particles */
#define DAMPING_PAIRS 0.0    /* damping between paired particles */
#define PARTICLE_MASS 1.0    /* mass of particle of radius MU */
#define PARTICLE_MASS_B 3.0     /* mass of particle of radius MU_B */
#define PARTICLE_ADD_MASS 10.0   /* mass of added particles */
#define PARTICLE_ADD_MASS_B 1.0   /* mass of added particles */
#define PARTICLE_INERTIA_MOMENT 0.1     /* moment of inertia of particle */
#define PARTICLE_INERTIA_MOMENT_B 0.1     /* moment of inertia of second type of particle */
#define V_INITIAL 0.1         /* initial velocity range */
#define V_INITIAL_ADD 15000.0        /* initial velocity range for added particles */
#define OMEGA_INITIAL 100.0        /* initial angular velocity range */
#define VICSEK_VMIN 1.0    /* minimal speed of particles in Vicsek model */
#define VICSEK_VMAX 40.0    /* minimal speed of particles in Vicsek model */
#define COULOMB_LJ_FACTOR 1.0   /* relative intensity of LJ interaction in I_COULOMB_LJ interaction (default: 0.01) */
#define KCOULOMB_FACTOR 20.0  /* relative intensity of Coulomb interaction in I_COULOMB_LJ (default: 100.0) */
#define COULOMB_ALWAYS_REPEL 1  /* set to 1 to always repel with I_COULOMB_IMAGINARY */
#define OBSTACLE_DAMPING 0.0   /* damping of oscillating obstacles */

#define V_INITIAL_TYPE 0    /* type of initial speed distribution (see VI_ in global_ljones.c) */

#define THERMOSTAT 1        /* set to 1 to switch on thermostat */
#define VARY_THERMOSTAT 0   /* set to 1 for time-dependent thermostat schedule */
#define SIGMA 5.0           /* noise intensity in thermostat */
#define BETA 0.5            /* initial inverse temperature */
#define MU_XI 0.005           /* friction constant in thermostat */
#define KSPRING_BOUNDARY 5.0e11    /* confining harmonic potential outside simulation region */
#define KSPRING_OBSTACLE 5.0e11    /* harmonic potential of obstacles */
#define NBH_DIST_FACTOR 7.5        /* radius in which to count neighbours */
#define BOND_DIST_FACTOR 10.0       /* radius in which to draw bonds */
#define GRAVITY 0.0            /* gravity acting on all particles */
#define GRAVITY_X 0.0          /* horizontal gravity acting on all particles */
#define CIRCULAR_GRAVITY 0     /* set to 1 to have gravity directed to center */
#define SPHERE_GRAVITY 0       /* set to 1 to have gravity at constant angle wrt sphere */
#define INCREASE_GRAVITY 0     /* set to 1 to increase gravity during the simulation */
#define GRAVITY_SCHEDULE 1     /* type of gravity schedule, see list in global_ljones.c */
#define GRAVITY_FACTOR 10.0     /* factor by which to increase gravity */
#define GRAVITY_INITIAL_TIME 0    /* time at start of simulation with constant gravity */
#define GRAVITY_RESTORE_TIME 600      /* time at end of simulation with gravity restored to initial value */
#define GRAVITY_INITIAL_ANGLE 90.0   /* initial angle for SPHERE_GRAVITY */
#define GRAVITY_DELTA_ANGLE 720.0   /* increase of angle for SPHERE_GRAVITY */
#define KSPRING_VICSEK 0.2   /* spring constant for I_VICSEK_SPEED interaction */
#define VICSEK_REPULSION 10.0    /* repulsion between particles in Vicsek model */

#define ADD_EFIELD 0      /* set to 1 to add an electric field */
#define EFIELD 2500000.0  /* value of electric field */
#define EFIELD_Y 0.0      /* value of electric field */
#define ADD_BFIELD 0      /* set to 1 to add a magnetic field */
#define BFIELD 20000.0       /* value of magnetic field */
#define CHARGE 0.0        /* charge of particles of first type */
#define CHARGE_B 0.0     /* charge of particles of second type */
#define CHARGE_ADD 0.0   /* charge of added particles */
#define CHARGE_ADD_B 0.0   /* charge of added particles */
#define INCREASE_E 0      /* set to 1 to increase electric field */
#define OSCILLATE_E 0     /* set to 1 for oscillating electric field */
#define E_PERIOD 1000      /* period of oscillating electric field */
#define EFIELD_FACTOR 2500.0    /* factor by which to increase electric field */
#define INCREASE_B 0     /* set to 1 to increase magnetic field */
#define BFIELD_FACTOR 1000.0    /* factor by which to increase magnetic field */
#define CHARGE_OBSTACLES 1      /* set to 1 for obstacles to be charged */
#define OBSTACLE_CHARGE 1.0     /* charge of obstacles */
#define OBSTACLE_MASS 1000.0       /* mass of obstacles, if oscillating */
#define KSPRING_OBSTACLE_OSC 1.0e10  /* spring constant for oscillating obstacles */
#define KSPRING_OBSTACLE_COUPLE 1.0e8   /* spring constant for coupled obstacles */
#define OBSTACLE_HARDCORE 0         /* set to 1 to add "hard core" repulsion between obstacles */
#define KSPRING_OBSTACLE_HARDCORE 1.0e11     /* spring constant for obstacle hard core repulsion */
#define KCOULOMB_OBSTACLE 1000.0   /* Coulomb force constant for charged obstacles */
#define EFIELD_REGION 0          /* space-dependent electric field (0 for constant) */
#define BFIELD_REGION 0          /* space-dependent magnetic field (0 for constant) */
#define DRAW_E_ARROW 0           /* set to 1 to draw E field arrow */
#define E_ARROW_YSHIFT 0.05      /* vertical position of E field arrow */
#define PRINT_CURRENT 0          /* set to 1 to print electric current (x component) */
#define DRAW_CURRENT_ARROW 0     /* set to 1 to draw current arrow */
#define MAX_CURRENT 200.0       /* current scale */

#define ADD_WIND 0          /* set to 1 to add a "wind" friction force */
#define WIND_FORCE 1.35e6    /* force of wind */
#define WIND_YMIN -0.6      /* min altitude of region with wind */

#define ROTATE_SPHERE 0     /* set to 1 to add Coriolis and centripetal force */
#define OMEGA_SPHERE 100.0    /* angular frequency of rotating sphere */
#define CHANGE_OMEGA_SPHERE 0   /* set to 1 to change sphere rotation frequency */
#define OMEGA_SPHERE_FACTOR 50.0    /* change factor of sphere rotation frequency */

#define ROTATION 0          /* set to 1 to include rotation of particles */
#define COUPLE_ANGLE_TO_THERMOSTAT 1    /* set to 1 to couple angular degrees of freedom to thermostat */
#define DIMENSION_FACTOR 0.25  /* scaling factor taking into account number of degrees of freedom */  
#define KTORQUE 3.0e4         /* force constant in angular dynamics */
#define KTORQUE_BOUNDARY 1.0e5  /* constant in torque from the boundary */
#define KTORQUE_B 10.0        /* force constant in angular dynamics */
#define KTORQUE_DIFF 500.0    /* force constant in angular dynamics for different particles */
#define DRAW_SPIN 0           /* set to 1 to draw spin vectors of particles */
#define DRAW_SPIN_B 0         /* set to 1 to draw spin vectors of particles */
#define DRAW_CROSS 1          /* set to 1 to draw cross on particles of second type */
#define DRAW_MINUS 1          /* set to 1 to draw cross on particles of negative charge */
#define SPIN_RANGE 5.0       /* range of spin-spin interaction */
#define SPIN_RANGE_B 5.0     /* range of spin-spin interaction for second type of particle */
#define QUADRUPOLE_RATIO 0.6  /* anisotropy in quadrupole potential */ 

#define INCREASE_BETA 0  /* set to 1 to increase BETA during simulation */
#define BETA_SCHEDULE 1    /* type of temperature schedule, see TS_* in global_ljones */
#define BETA_FACTOR 0.01    /* factor by which to change BETA during simulation */
#define TS_SLOPE 8.5          /* controls speed of change of BETA for TS_TANH schedule (default 1.0) */
#define N_TOSCILLATIONS 2.0   /* number of temperature oscillations in BETA schedule */
#define NO_OSCILLATION 0        /* set to 1 to have exponential BETA change only */
#define INITIAL_CONSTANT_PHASE 0 /* initial phase in which temperature is constant */
#define MIDDLE_CONSTANT_PHASE 0   /* middle phase in which temperature is constant */
#define FINAL_DECREASE_PHASE 1    /* final phase in which temperature decreases */ 
#define FINAL_CONSTANT_PHASE 0     /* final phase in which temperature is constant */

#define DECREASE_CONTAINER_SIZE 0   /* set to 1 to decrease size of container */
#define SMOOTH_CONTAINER_DECREASE 1 /* set to 1 to decrease size smoothly at each simulation step */
#define SYMMETRIC_DECREASE 0        /* set tp 1 to decrease container symmetrically */
#define COMPRESSION_RATIO 0.25      /* final size of container */
#define RESTORE_CONTAINER_SIZE 1    /* set to 1 to restore container to initial size at end of simulation */
#define RESTORE_TIME 800            /* time before end of sim at which to restore size */

#define MOVE_OBSTACLE 0     /* set to 1 to have a moving obstacle */
#define CENTER_VIEW_ON_OBSTACLE 0   /* set to 1 to center display on moving obstacle */
#define RESAMPLE_Y 0         /* set to 1 to resample y coordinate of moved particles (for shock waves) */
#define NTRIALS 2000         /* number of trials when resampling */
#define OBSTACLE_RADIUS 0.02  /* radius of obstacle for circle boundary conditions */
#define FUNNEL_WIDTH  0.25   /* funnel width for funnel boundary conditions */
#define OBSTACLE_XMIN 0.0    /* initial position of obstacle */
#define OBSTACLE_XMAX 3.0    /* final position of obstacle */
#define RECORD_PRESSURES 0   /* set to 1 to record pressures on obstacle */
#define N_PRESSURES 100      /* number of intervals to record pressure */
#define N_P_AVERAGE 100      /* size of pressure averaging window */
#define N_T_AVERAGE 1        /* size of temperature averaging window */
#define MAX_PRESSURE 3.0e10  /* pressure shown in "hottest" color */
#define PARTIAL_THERMO_COUPLING 0   /* set to 1 to couple only some particles to thermostat */
#define PARTIAL_THERMO_REGION 2     /* region for partial thermostat coupling (see list in global_ljones.c) */
#define PARTIAL_THERMO_SHIFT 0.2    /* distance from obstacle at the right of which particles are coupled to thermostat */
#define PARTIAL_THERMO_WIDTH 0.3    /* vertical size of partial thermostat coupling */
#define PARTIAL_THERMO_HEIGHT 0.2   /* vertical size of partial thermostat coupling */
#define PARTIAL_THERMO_RIN 0.5      /* initial radius of region without coupling */
#define PARTIAL_THERMO_RFIN 1.3     /* final radius of region without coupling */

#define INCREASE_KREPEL 0   /* set to 1 to increase KREPEL during simulation */
#define KREPEL_FACTOR 0.005   /* factor by which to change KREPEL during simulation */

#define PART_AT_BOTTOM 0     /* set to 1 to include "seed" particles at bottom */
#define MASS_PART_BOTTOM 10000.0 /* mass of particles at bottom */
#define NPART_BOTTOM 100     /* number of particles at the bottom */

#define ADD_PARTICLES 1   /* set to 1 to add particles */
#define ADD_REGION 0      /* shape of add regions, cf ADD_* in global_ljones */
#define ADD_TIME 50       /* time at which to add first particle */
#define ADD_PERIOD 50      /* time interval between adding further particles */
#define ADD_TYPE 0         /* type of added particles */
#define N_ADD_PARTICLES 1  /* number of particles to add */
#define FINAL_NOADD_PERIOD 500  /* final period where no particles are added */
#define SAFETY_FACTOR 3.0  /* no particles are added at distance less than MU*SAFETY_FACTOR of other particles */
#define N_ADD_TRIALS 50     /* number of trials to add particle at safe distance */
#define ADD_ALTERNATE_CHARGE 0   /* set to 1 to randomly select sign of added charge */
#define TIME_DEPENDENT_ADD_CHARGE 0     /* set to 1 to have added charge depend on time */
#define ALTERNATE_CHARGE_PROPORTION 0.5    /* proportion of particles of opposite charge */
#define UNCOUPLE_ADDED_FROM_THERMOSTAT 1    /* set to 1 to uncouple added particles from thermostat */

#define REMOVE_PARTICLES 0  /* set to 1 to remove particles, uses some parameters of ADD_ */

#define TRACER_PARTICLE 0   /* set to 1 to have a tracer particle */
#define N_TRACER_PARTICLES 5000    /* number of tracer particles */
#define TRACER_STEPS 5           /* number of tracer steps recorded between images */
#define TRAJECTORY_LENGTH 4000    /* length of recorded trajectory */
#define TRAJECTORY_DRAW_LENGTH 1000 /* length of drawn trajectory */
#define TRACER_LUM_FACTOR 100.0    /* controls luminosity decrease of trajectories with time */
#define TRACER_PARTICLE_MASS 1.0  /* relative mass of tracer particle */
#define TRAJECTORY_WIDTH 2        /* width of tracer particle trajectory */

#define TRACK_PARTICLE 0          /* set to 1 to track a given particle */
#define TRACKED_PARTICLE 2        /* number of tracked particle */
#define TRACK_INITIAL_TIME 900    /* time when starting to track */

#define ROTATE_BOUNDARY 0           /* set to 1 to rotate the repelling segments */
#define SMOOTH_ROTATION 1           /* set to 1 to update segments at each time step (rather than at each movie frame) */
#define ROTATION_SCHEDULE 0         /* time-dependence of rotation angle, see ROT_* in global_ljones.c */
#define PERIOD_ROTATE_BOUNDARY 1000  /* period of rotating boundary */
#define ROTATE_INITIAL_TIME 150       /* initial time without rotation */
#define ROTATE_FINAL_TIME 300       /* final time without rotation */
#define ROTATE_CHANGE_TIME 0.5     /* relative duration of acceleration/deceleration phases */
#define OMEGAMAX -2.0*PI              /* maximal rotation speed */

#define MOVE_BOUNDARY 0        /* set to 1 to move repelling segments, due to force from particles */
#define SEGMENTS_MASS 40.0     /* mass of collection of segments */
#define DEACTIVATE_SEGMENT 1    /* set to 1 to deactivate last segment after a certain time */
#define SEGMENT_DEACTIVATION_TIME 200   /* time at which to deactivate last segment */
#define RELEASE_ROCKET_AT_DEACTIVATION 0    /* set to 1 to limit segments velocity before segment release */
#define SEGMENTS_X0 1.5        /* initial position of segments */
#define SEGMENTS_Y0 0.0        /* initial position of segments */
#define SEGMENTS_VX0 0.0       /* initial velocity of segments */
#define SEGMENTS_VY0 0.0      /* initial velocity of segments */
#define DAMP_SEGS_AT_NEGATIVE_Y 0   /* set to 1 to dampen segments when y coordinate is negative */
#define SHOW_SEGMENTS_PRESSURE 0    /* set to 1 to show (averaged) pressure acting on segments */
#define SEGMENT_PMAX 7.5e7        /* pressure of segment with hottest color */
#define P_AVRG_FACTOR 0.02      /* factor in computation of mean pressure */
#define INACTIVATE_SEGMENTS_UNDER_PRESSURE 0    /* set to 1 to inactivate segment groups when limit pressure is reached */
#define SEGMENT_P_INACTIVATE 6.0e7  /* pressure at which to inactivate group */

#define MOVE_SEGMENT_GROUPS 0       /* set to 1 to group segments into moving units */
#define SEGMENT_GROUP_MASS 500.0    /* mass of segment group */
#define SEGMENT_GROUP_I 1000.0      /* moment of inertia of segment group */
#define SEGMENT_GROUP_DAMPING 0.0   /* damping of segment groups */
#define GROUP_REPULSION 0           /* set to 1 for groups of segments to repel each other */
#define KSPRING_GROUPS 5.0e11       /* harmonic potential between segment groups */
#define KSPRING_BELT 1.0e4          /* spring constant from belt */
#define GROUP_WIDTH 0.05            /* interaction width of groups */
#define GROUP_G_REPEL 0             /* set to 1 to add repulsion between centers of mass of groups */
#define GROUP_G_REPEL_RADIUS 1.2    /* radius within which centers of mass of groups repel each other */
#define TRACK_SEGMENT_GROUPS 0      /* set to 1 for view to track group of segments */
#define TRACK_X_PADDING 2.0         /* distance from x boundary where tracking starts */

#define POSITION_DEPENDENT_TYPE 0   /* set to PDIC_* to make particle type depend on initial position */
#define POSITION_Y_DEPENDENCE 1     /* set to 1 for the separation between particles to be horizontal */
#define POSITION_DEP_SIGN -1.0      /* sign in position dependence condition */
#define POSITION_DEP_X 1.5         /* threshold value for position-dependent type */
#define POSITION_DEP_Y 1.5         /* threshold value for position-dependent type */
#define POSITION_DEP_MASS_RATIO 5.0    /* position-dependent mass factor */
#define PRINT_ENTROPY 0     /* set to 1 to compute entropy */

#define SPECIAL_IC 0              /* set to 1 for choosing special initial condition RD_INITIAL_COND */
#define REACTION_DIFFUSION 0     /* set to 1 to simulate a chemical reaction (particles may change type) */
#define REACTION_MAX_TIME 100000     /* time after which no reactions take place */  
#define RD_REACTION 100           /* type of reaction, see list in global_ljones.c */
#define RD_TYPES 5                /* number of types in reaction-diffusion equation */
#define RD_PLOT_TYPES 5           /* number of types shown in graph */
#define RD_INITIAL_COND 53        /* initial condition of particles */
#define REACTION_DIST 3.5         /* maximal distance for reaction to occur */
#define REACTION_PROB 0.1         /* probability controlling reaction term */ 
#define DISSOCIATION_PROB 0.0     /* probability controlling dissociation reaction */ 
#define KILLING_PROB 0.0015       /* probability of enzymes being killed */
#define DELTAMAX 0.1              /* max orientation difference for pairing polygons */
#define CENTER_COLLIDED_PARTICLES 1  /* set to 1 to recenter particles upon reaction (may interfere with thermostat) */
#define EXOTHERMIC 0            /* set to 1 to make reaction exo/endothermic */
#define DELTA_EKIN -2.0e3       /* change of kinetic energy in reaction */
#define CORRECT_EQUILIBRIUM_POSITION 1  /* set to 1 to nudge particle dist towards eq dist */
#define NUDGE_FACTOR 0.0005      /* factor by which to correct particle distance */
#define COLLISION_TIME 35       /* time during which collisions are shown */
#define COLLISION_RADIUS 3.0    /* radius of discs showing collisions, in units of MU */
#define DELTAVMAX 500.0         /* maximal deltav allowed for pairing molecules */
#define AGREGMAX 3              /* maximal number of partners for CHEM_AGGREGATION reaction */
#define AGREG_DECOUPLE 12       /* minimal number of partners to decouple from thermostat */
#define NEUTRALIZE_REACTING_PARTICLES 1     /* set to 1 for reacting particles to become neutral */
#define CLUSTER_PARTICLES 0     /* set to 1 for particles to form rigid clusters */
#define CLUSTER_MAXSIZE 2      /* max size of clusters */
#define SMALL_CLUSTER_MAXSIZE 2 /* size limitation on smaller cluster */
#define SMALL_NP_MAXSIZE 2      /* limitation on number of partners of particle in smaller cluster */
#define NOTSELECTED_CLUSTER_MAXSIZE 0   /* limit on size of clusters that can merge with non-selected cluster */
#define REPAIR_CLUSTERS 0       /* set to 1 to repair alignment in clusters */
#define REPAIR_MIN_DIST 0.75    /* relative distance below which overlapping polygons are inactivated */

#define CHANGE_RADIUS 0         /* set to 1 to change particle radius during simulation */
#define MU_RATIO 0.666666667    /* ratio by which to increase radius */

#define PRINT_PARTICLE_NUMBER 0     /* set to 1 to print total number of particles */
#define PLOT_PARTICLE_NUMBER 0      /* set to 1 to make of plot of particle number over time */
#define PARTICLE_NB_PLOT_FACTOR 1.7 /* expected final number of particles over initial number */
#define PRINT_LEFT 0        /* set to 1 to print certain parameters at the top left instead of right */
#define PLOT_SPEEDS 0       /* set to 1 to add a plot of obstacle speeds (e.g. for rockets) */
#define PLOT_TRAJECTORIES 0     /* set to 1 to add a plot of obstacle trajectories (e.g. for rockets) */
#define VMAX_PLOT_SPEEDS 0.25    /* vertical scale of plot of obstacle speeds */
#define PLOT_CURRENTS 0     /* set to 1 to make current vs E field plot */

#define EHRENFEST_COPY 0    /* set to 1 to add equal number of larger particles (for Ehrenfest model) */

#define LID_MASS 1000.0     /* mass of lid for BC_RECTANGLE_LID b.c. */
#define LID_WIDTH 0.1       /* width of lid for BC_RECTANGLE_LID b.c. */
#define WALL_MASS 2000.0    /* mass of wall for BC_RECTANGLE_WALL b.c. */
#define WALL_FRICTION 0.0   /* friction on wall for BC_RECTANGLE_WALL b.c. */
#define WALL_WIDTH 0.025    /* width of wall for BC_RECTANGLE_WALL b.c. */
#define WALL_VMAX 100.0     /* max speed of wall */
#define WALL_TIME 0         /* time during which to keep wall */

#define CHANGE_TYPES 0      /* set to 1 to change type proportion in course of simulation */
#define PROP_MIN 1.0        /* min proportion of type 1 particles */
#define PROP_MAX 0.0        /* max proportion of type 1 particles */
#define PROP_TINITIAL 50    /* initial time without change */
#define PROP_TFINAL 50      /* final time without change */

#define PAIR_PARTICLES 0    /* set to 1 to form particles pairs */
#define RANDOMIZE_ANGLE 0   /* set to 1 for random orientation */
#define DEACIVATE_CLOSE_PAIRS 0 /* set to 1 to test for closeness to other particles */
#define PAIR_SAFETY_FACTOR 1.2  /* distance to deactivate divided by sum of radii */
#define THIRD_TYPE_PROPORTION 1.0   /* proportion of third type pairings, for certain pairing types */

#define KSPRING_PAIRS 5.0e9    /* spring constant for pair interaction */
#define KTORQUE_PAIRS 1.0e10   /* constant for angular coupling in pair interaction */
#define KTORQUE_PAIR_ANGLE 0.0    /* constant for coupling between orientation in pairs */
#define NPARTNERS 2         /* number of partners of particles - for DNA, set NPARTNERS_DNA */
#define NPARTNERS_DNA 8     /* number of partners of particles, case of DNA, should be at least 8 */
#define NARMS 4             /* number of "arms" for certain paring types */ 
#define PAIRING_TYPE 99      /* type of pairing, see POLY_ in global_ljones.c */
#define PARTNER_ANGLE 104.45    /* angle (in degrees) between ions for POLY_WATER case */
#define PAIR_DRATIO 1.0      /* ratio between equilibrium distance and radius (default: 1.0) */
#define MU_C 0.022            /* radius of partner particle */
#define PARTICLE_MASS_C 1.0  /* mass or partner particle */
#define CHARGE_C -1.0         /* charge of partner particle */
#define CLUSTER_COLOR_FACTOR 40  /* factor for initialization of cluster colors */
#define ALTERNATE_POLY_CHARGE 0  /* set to 1 for alternating charges in molecule */
#define SECONDARY_PAIRING 0     /* set to 1 to pair with secondary partners, experimental */
#define DNA_RIGIDITY 0.5     /* controls rigidity for POLY_DNA_DOUBLE pairs, default = 1 */

#define PAIR_TYPEB_PARTICLES 0  /* set to 1 to pair particle of type 1 */
#define NPARTNERS_B 18         /* number of partners of particles */
#define NARMS_B 1               /* number of "arms" for certain paring types */ 
#define PAIRING_TYPE_B 5     /* type of pairing, see POLY_ in global_ljones.c */
#define MU_D 0.022            /* radius of partner particle */
#define PARTICLE_MASS_D 1.0  /* mass or partner particle */
#define CHARGE_D -1.0         /* charge of partner particle */

#define ADD_ABSORBERS 0     /* set to 1 to add absorbing discs */
#define ABSORBER_PATTERN 3  /* pattern of absorbers, see AP_* in global_ljones */
#define ABSORBER_X 0.0
#define ABSORBER_Y 0.0      /* coordinates of first absorber */
#define ABSORBER_R 0.015     /* radius of absorber */
#define ABSORBER_PDIST 0.4  /* parameter of Poisson disc process */

#define ADD_POTENTIAL_SPHERE 0  /* add potential for gradient force field on sphere */
#define DRAW_POTENTIAL_SPHERE 1 /* draw sphere radius depending on potential */
#define SPHERE_POTENTIAL 2      /* type of sphere potential */
#define SPHERE_POT_PATTERN 3    /* pattern of local minma of SPP_WELLS sphere potential */
#define PLANET_DEM 4            /* planet DEM used for SPP_PLANET */
#define POT_SPHERE_AMP 1.0      /* amplitude in definition of potential on sphere */
#define POT_SPHERE_RADIUS 0.1   /* radius in definition of potential on sphere */
#define POT_SPHERE_SMOOTH 0.5   /* smoothing of potential well */
#define POT_SPHERE_STRENGTH 2.5e4    /* coefficient of gradient force */

#define NXMAZE 18     /* width of maze */
#define NYMAZE 10      /* height of maze */
#define MAZE_MAX_NGBH 4     /* max number of neighbours of maze cell */
#define RAND_SHIFT 53       /* seed of random number generator */
#define MAZE_XSHIFT 0.0     /* horizontal shift of maze */
#define MAZE_WIDTH 0.015    /* width of maze walls */

#define FLOOR_FORCE 0      /* set to 1 to limit force on particle to FMAX */
#define FMAX 1.0e8         /* maximal force */
#define FLOOR_OMEGA 0      /* set to 1 to limit particle momentum to PMAX */
#define PMAX 1000.0        /* maximal force */
#define FLOOR_ENERGY 0     /* set to 1 to limit mean energy to EMAX, use sparingly! */
#define EMAX 250.0         /* maximal mean energy */

#define HASHX 80     /* size of hashgrid in x direction */
#define HASHY 40      /* size of hashgrid in y direction */
#define HASHMAX 50   /* maximal number of particles per hashgrid cell */
#define HASHGRID_PADDING 0.1    /* padding of hashgrid outside simulation window */

#define DRAW_COLOR_SCHEME 0     /* set to 1 to plot the color scheme */
#define COLORBAR_RANGE 8.0    /* scale of color scheme bar */
#define COLORBAR_RANGE_B 12.0    /* scale of color scheme bar for 2nd part */
#define ROTATE_COLOR_SCHEME 0   /* set to 1 to draw color scheme horizontally */

#define LIMIT_ENERGY 0      /* set to 1 to limit energy, when there is no thermostat */

#define DRAW_VORONOI_CELLS 1  /* set to 1 if Voronoi cells are drawn */
#define VORONOI_SMALL 1.0e-10   /* small displacement used in Fortune algorithm */
#define VORONOI_BC_PADDING 0.1  /* padding for boundary condition */
#define VORONOI_GHOST_CELLS 4   /* number of ghost cells outside shown region */
#define VORONOI_ERRORA_NMIN 3    /* minimum number of errors (two sites) to trigger repair */
#define VORONOI_ERRORB_NMIN 5   /* minimum number of errors (three sites) to trigger repair */
#define REPAIR_VORONOI_ERRORS 1 /* set to 1 to "repair" images with errors in Voronoi cells */

/* constants related to evolution on a sphere */
#define SPHERE 0        /* set to 1 to compute evolution in spherical geometry */
#define SIN_THETA_REG 0.01   /* regularization of sin(theta) for motion on sphere */
#define POLAR_PADDING 0.01   /* region around poles that belong to the same hashcell */
#define DRAW_SPHERE 0    /* set to 1 to draw 3D sphere */
#define DRAW_ELLIPSES_ON_SPHERE 1   /* set to 1 to draw ellipses instead of circles on sphere in 2D */
#define NX_SPHERE 1800
#define NY_SPHERE 1350   /* number of points on sphere */
#define Z_SCALING_FACTOR 0.75   /* overall scaling factor of z axis for REP_PROJ_3D representation */
#define XY_SCALING_FACTOR 1.9  /* overall scaling factor for on-screen (x,y) coordinates after projection */
#define FLIPX -1.0             /* set to -1 to flip left/right */
#define ZMAX_FACTOR 1.0        /* max value of z coordinate for REP_PROJ_3D representation */
#define XSHIFT_3D -0.0          /* overall x shift for REP_PROJ_3D representation */
#define YSHIFT_3D -0.0          /* overall y shift for REP_PROJ_3D representation */
#define COS_VISIBLE -0.35       /* limit on cosine of normal to shown facets */
#define RSCALE_POTENTIAL 0.15   /* radial scaling of potential */

#define ROTATE_VIEW 1       /* set to 1 to rotate position of observer */
#define ROTATE_ANGLE 360.0   /* total angle of rotation during simulation */
#define VIEWPOINT_TRAJ 1    /* type of viewpoint trajectory */
#define MAX_LATITUDE 45.0   /* maximal latitude for viewpoint trajectory VP_ORBIT2 */
#define DRAW_POLAR_AXIS 0   /* set to 1 to draw polar axis */

double light[3] = {0.816496581, 0.40824829, 0.40824829};      /* vector of "light" direction for P_3D_ANGLE color scheme */
double observer[3] = {2.0, 1.0, 1.5};    /* location of observer for REP_PROJ_3D representation */ 

#define NO_WRAP_BC ((BOUNDARY_COND != BC_PERIODIC)&&(BOUNDARY_COND != BC_PERIODIC_CIRCLE)&&(BOUNDARY_COND != BC_PERIODIC_TRIANGLE)&&(BOUNDARY_COND != BC_KLEIN)&&(BOUNDARY_COND != BC_PERIODIC_FUNNEL)&&(BOUNDARY_COND != BC_BOY)&&(BOUNDARY_COND != BC_GENUS_TWO))
#define PERIODIC_BC ((BOUNDARY_COND == BC_PERIODIC)||(BOUNDARY_COND == BC_PERIODIC_CIRCLE)||(BOUNDARY_COND == BC_PERIODIC_FUNNEL)||(BOUNDARY_COND == BC_PERIODIC_TRIANGLE))
#define TWO_OBSTACLES ((SEGMENT_PATTERN == S_TWO_CIRCLES_EXT)||(SEGMENT_PATTERN == S_TWO_ROCKETS))
#define COMPUTE_EMEAN ((PLOT == P_EMEAN)||(PLOT_B == P_EMEAN)||(PLOT == P_LOG_EMEAN)||(PLOT_B == P_LOG_EMEAN)||(PLOT == P_DIRECT_EMEAN)||(PLOT_B == P_DIRECT_EMEAN)||(PLOT == P_EMEAN_DENSITY)||(PLOT_B == P_EMEAN_DENSITY))
#define COMPUTE_DIRMEAN ((PLOT == P_DIRECT_EMEAN)||(PLOT_B == P_DIRECT_EMEAN))
#define COUNT_PARTNER_TYPE ((RD_REACTION == CHEM_H2O_H_OH)||(RD_REACTION == CHEM_2H2O_H3O_OH))
#define PAIR_FORCE ((PAIR_PARTICLES)||((REACTION_DIFFUSION)&&((RD_REACTION == CHEM_AGGREGATION)||(RD_REACTION == CHEM_AGGREGATION_CHARGE)||(RD_REACTION == CHEM_AGGREGATION_CHARGE_NOTRIANGLE)||(RD_REACTION == CHEM_AGGREGATION_NNEIGH)||(RD_REACTION == CHEM_POLYGON_AGGREGATION))))
#define COMPUTE_PAIR_TORQUE (KTORQUE_PAIR_ANGLE != 0.0)
#define ADD_CONVEYOR_FORCE ((ADD_FIXED_SEGMENTS)&&((SEGMENT_PATTERN == S_CONVEYOR_BELT)||(SEGMENT_PATTERN == S_TWO_CONVEYOR_BELTS)||(SEGMENT_PATTERN == S_PERIODIC_CONVEYORS)||(SEGMENT_PATTERN == S_TEST_CONVEYORS)||(SEGMENT_PATTERN == S_CONVEYOR_SHOVELS)||(SEGMENT_PATTERN == S_CONVEYOR_MIXED)||(SEGMENT_PATTERN == S_CONVEYOR_SIEVE)||(SEGMENT_PATTERN == S_CONVEYOR_SIEVE_B)||(SEGMENT_PATTERN == S_CONVEYOR_SIEVE_LONG)||(SEGMENT_PATTERN == S_CONVEYORS_1400)))
#define MOVE_CONVEYOR_BELT ((ADD_FIXED_SEGMENTS)&&((SEGMENT_PATTERN == S_CONVEYOR_SHOVELS)||(SEGMENT_PATTERN == S_CONVEYOR_MIXED)||(SEGMENT_PATTERN == S_CONVEYOR_SIEVE_LONG)||(SEGMENT_PATTERN == S_CONVEYORS_1400)))
#define ROTATE_OBSTACLES ((ADD_FIXED_OBSTACLES)&&((OBSTACLE_PATTERN == O_SIEVE)||(OBSTACLE_PATTERN == O_SIEVE_B)||(OBSTACLE_PATTERN == O_SIEVE_LONG)||(OBSTACLE_PATTERN == O_SIEVE_VIDEO1400)))
#define POLYGON_INTERACTION ((INTERACTION == I_POLYGON)||(INTERACTION == I_POLYGON_ALIGN)||(INTERACTION == I_POLYGON_CHARGED_ALIGN))
#define TRACK ((TRACK_SEGMENT_GROUPS)||(TRACK_PARTICLE))

double xshift = 0.0;      /* x shift of shown window */
double xspeed = 0.0;      /* x speed of obstacle */
double ylid = 0.9;        /* y coordinate of lid (for BC_RECTANGLE_LID b.c.) */
double vylid = 0.0;       /* y speed coordinate of lid (for BC_RECTANGLE_LID b.c.) */
double xwall = 0.0;       /* x coordinate of wall (for BC_RECTANGLE_WALL b.c.) */
double vxwall = 0.0;      /* x speed of wall (for BC_RECTANGLE_WALL b.c.) */
double angular_speed = 0.0;    /* angular speed of rotating segments */
double xtrack = 0.0;      /* traking coordinate */
double ytrack = 0.0;      /* traking coordinate */
double xsegments[2] = {SEGMENTS_X0, -SEGMENTS_X0};  /* x coordinate of segments (for option MOVE_BOUNDARY) */
double ysegments[2] = {SEGMENTS_Y0, SEGMENTS_Y0};  /* y coordinate of segments (for option MOVE_BOUNDARY) */
double vxsegments[2] = {SEGMENTS_VX0, SEGMENTS_VX0};       /* vx coordinate of segments (for option MOVE_BOUNDARY) */
double vysegments[2] = {SEGMENTS_VY0, SEGMENTS_VY0};       /* vy coordinate of segments (for option MOVE_BOUNDARY) */
int thermostat_on = 1;    /* thermostat switch used when VARY_THERMOSTAT is on */
double cosangle[NSEG+1];      
double sinangle[NSEG+1];      /* precomputed trig functions of angles to draw circles faster */
short int reset_view = 0;     /* for moving observer in 3D plot */  

#define THERMOSTAT_ON ((THERMOSTAT)&&((!VARY_THERMOSTAT)||(thermostat_on)))

#include "global_voronoi.c"
#include "global_ljones.c"
#include "sub_maze.c"
#include "sub_hashgrid.c"
#include "sub_lj_sphere.c"
#include "sub_voronoi.c"
#include "sub_lj.c"

FILE *lj_time_series, *lj_final_position;

/*********************/
/* animation part    */
/*********************/


double repel_schedule(int i)
{
    static double kexponent;
    static int first = 1;
    double krepel;
    
    if (first) 
    {
        kexponent = log(KREPEL_FACTOR)/(double)(INITIAL_TIME + NSTEPS);
        first = 0;
    }
    krepel = KREPEL*exp(kexponent*(double)i);
    printf("krepel = %.3lg\n", krepel);
    return(krepel);
}




double bfield_schedule(int i)
{
    static double bfactor;
    static int first = 1;
    double bfield;
    
    if (first) 
    {
        bfactor = BFIELD_FACTOR/(double)(NSTEPS);
        first = 0;
    }
    if (i < INITIAL_TIME) bfield = BFIELD;
    else bfield = BFIELD*(double)(i-INITIAL_TIME)*bfactor;
    printf("B = %.3lg\n", bfield);
    return(bfield);
}


double temperature_schedule(int i)
{
    static double bexponent, omega, bexp2, factor2, logf, ac, bc;
    static int first = 1, t1, t2, t3, t4;
    double beta, t;
    
    if (first)
    {
        t1 =INITIAL_CONSTANT_PHASE;
        t2 = NSTEPS - MIDDLE_CONSTANT_PHASE - FINAL_DECREASE_PHASE - FINAL_CONSTANT_PHASE; 
        t3 = NSTEPS - FINAL_DECREASE_PHASE - FINAL_CONSTANT_PHASE;
        t4 = NSTEPS - FINAL_CONSTANT_PHASE;
        bexponent = log(BETA_FACTOR)/(double)(t2-t1);
        omega = N_TOSCILLATIONS*DPI/(double)(t2-t1);
        logf = log(BETA_FACTOR);
        
        switch (BETA_SCHEDULE)
        {
            case (TS_EXPONENTIAL):
            {
                factor2 = BETA_FACTOR;
                break;
            }
            case (TS_CYCLING):
            {
                factor2 = BETA_FACTOR*2.0/(1.0 + 1.0e-10 + cos(N_TOSCILLATIONS*DPI));
                break;
            }
            case (TS_PERIODIC):
            {
                factor2 = exp(logf*sin(N_TOSCILLATIONS*DPI));
                break;
            }
            case (TS_LINEAR):
            {
                factor2 = BETA_FACTOR;
                break;
            }
            case (TS_COSINE):
            {
                factor2 = BETA_FACTOR;
                ac = 2.0*BETA*BETA_FACTOR/(1.0 + BETA_FACTOR);
                bc = (BETA_FACTOR - 1.0)/(1.0 + BETA_FACTOR);
                break;
            }
            case (TS_EXPCOS):
            {
                factor2 = BETA_FACTOR;
                bc = -0.5*log(BETA_FACTOR);
                break;
            }
            case (TS_ASYM_EXPCOS):
            {
                factor2 = BETA_FACTOR;
                bc = -0.5*log(BETA_FACTOR);
                break;
            }
            case (TS_ATAN):
            {
                factor2 = (1.0/BETA_FACTOR - 1.0)*2.0/PI;
                break;
            }
            case (TS_TANH):
            {
                factor2 = 1.0/BETA_FACTOR - 1.0;
                break;
            }
        }
        bexp2 = -log(factor2)/(double)(FINAL_DECREASE_PHASE);
        first = 0;
        printf("bexp2 = %.3lg\n", bexp2);
        printf("factor2 = %.3lg\n", factor2);
//         exit(0);
//         printf("t1 = %i, factor2 = %.3lg\n", t1, factor2);
    }
    
//     
    if (i < INITIAL_TIME + t1) beta = BETA;
    else if (i < INITIAL_TIME + t2)
    {
        switch (BETA_SCHEDULE)
        {
            case (TS_EXPONENTIAL):
            {
                beta = BETA*exp(bexponent*(double)(i - INITIAL_TIME - t1));
                break;
            }
            case (TS_CYCLING):
            {
                beta = BETA*exp(bexponent*(double)(i - INITIAL_TIME - t1));
                beta = beta*2.0/(1.0 + 1.0e-10 + cos(omega*(double)(i - INITIAL_TIME - t1)));
                break;
            }
            case (TS_PERIODIC):
            {
                beta = BETA*exp(logf*sin(omega*(double)(i - INITIAL_TIME - t1)));
                break;
            }
            case (TS_LINEAR):
            {
                beta = BETA/(1.0 + (1.0/BETA_FACTOR - 1.0)*(double)(i - INITIAL_TIME - t1)/(double)(t2-t1));
//                 printf("i = %i, beta = %.3lg\n", i, beta); 
                break;
            }
            case (TS_COSINE):
            {
                beta = ac/(1.0 + bc*cos(omega*(double)(i - INITIAL_TIME - t1)));
                printf("i = %i, beta = %.3lg\n", i, beta); 
                break;
            }
            case (TS_EXPCOS):
            {
                beta = BETA*exp(bc*(-1.0 + cos(omega*(double)(i - INITIAL_TIME - t1))));
//                 printf("i = %i, beta = %.3lg\n", i, beta); 
                break;
            }
            case (TS_ASYM_EXPCOS):
            {
                t = (double)(i - INITIAL_TIME - t1)/(double)(t2 - t1);
                beta = BETA*exp(bc*(-1.0 + cos(N_TOSCILLATIONS*DPI*(t - 0.5*t*(1.0-t)))));
                break;
            }
            case (TS_ATAN):
            {
                beta = BETA/(1.0 + factor2*atan(2.0*(double)(i - INITIAL_TIME - t1)/(double)(t2 - t1)));
                break;
            }
            case (TS_TANH):
            {
                beta = BETA/(1.0 + factor2*tanh(TS_SLOPE*(double)(i - INITIAL_TIME - t1)/(double)(t2 - t1)));
                break;
            }
        }
    }
//     else if ((i < INITIAL_TIME + t3)&&(t3 > t2)) beta = BETA*factor2;
//     else if ((i < INITIAL_TIME + t4)&&(t4 > t3))
//         beta = BETA*exp(bexp2*(double)(i - INITIAL_TIME - t3) + 1.0e-10);
    else beta = BETA*factor2;
//     else beta = BETA*1.0e10;
//     else beta = BETA;
    printf("beta = %.3lg\n", beta);
    return(beta);
}

double container_size_schedule(int i)
{
    if ((i < INITIAL_TIME)||(i > INITIAL_TIME + NSTEPS - RESTORE_TIME)) return(INITXMIN);
    else 
        return(INITXMIN + (1.0-COMPRESSION_RATIO)*(INITXMAX-INITXMIN)*(double)(i-INITIAL_TIME)/(double)(NSTEPS-RESTORE_TIME));
}

double container_size_schedule_smooth(int i, int j)
{
    double t;
    
    if ((i < INITIAL_TIME)||(i > INITIAL_TIME + NSTEPS - RESTORE_TIME)) return(INITXMIN);
    else 
    {
        t = (double)(i-INITIAL_TIME) + (double)j/(double)NVID;
        return(INITXMIN + (1.0-COMPRESSION_RATIO)*(INITXMAX-INITXMIN)*t/(double)(NSTEPS-RESTORE_TIME));
    }
}

double obstacle_schedule_old(int i)
{
    double time;
    static double t1 = 0.5, t2 = 0.75, t3 = 0.875;
    
    if (i < INITIAL_TIME) return(OBSTACLE_XMIN);
    else 
    {
        time = (double)(i-INITIAL_TIME)/(double)(NSTEPS);
        
        if (time < t1) return(OBSTACLE_XMIN + (OBSTACLE_XMAX - OBSTACLE_XMIN)*time/t1);
        else if (time < t2) return(OBSTACLE_XMIN + (OBSTACLE_XMAX - OBSTACLE_XMIN)*(time - t1)/(t2 - t1));
        else if (time < t3) return(OBSTACLE_XMIN + (OBSTACLE_XMAX - OBSTACLE_XMIN)*(time - t2)/(t3 - t2));
        else return(OBSTACLE_XMAX);
    }
}

double obstacle_schedule(int i)
{
    double time, acceleration = 40.0;
    double x;
//     static double t1 = 0.5, t2 = 0.75, t3 = 0.875;
    
    if (i < INITIAL_TIME) return(OBSTACLE_XMIN);
    else 
    {
        time = (double)(i-INITIAL_TIME)/(double)(NSTEPS);
        
        x = OBSTACLE_XMIN + 0.5*acceleration*time*time;
        xspeed = acceleration*time;
//         while (x > OBSXMAX) x += OBSXMIN - OBSXMAX;
        return(x);
    }
}

double obstacle_schedule_smooth(int i, int j)
{
    double time, acceleration = 50.0;
    double x;
//     static double t1 = 0.5, t2 = 0.75, t3 = 0.875;
    
    if (i < INITIAL_TIME) return(OBSTACLE_XMIN);
    else 
    {
        time = ((double)(i-INITIAL_TIME) + (double)j/(double)NVID)/(double)(NSTEPS);
        
        x = OBSTACLE_XMIN + 0.5*acceleration*time*time;
        xspeed = acceleration*time;
//         while (x > OBSXMAX) x += OBSXMIN - OBSXMAX;
        return(x);
    }
}

double gravity_schedule(int i, int j)
{
    double time, gravity, x, y, gravity_xy;
    
    if (GRAVITY > 0.0) gravity_xy = GRAVITY;
    else gravity_xy = GRAVITY_X;
    
    switch (GRAVITY_SCHEDULE){
    
        case (G_INCREASE_RELEASE):
        {
            if ((i < INITIAL_TIME + GRAVITY_INITIAL_TIME)||(i > NSTEPS + INITIAL_TIME - GRAVITY_RESTORE_TIME)) return(gravity_xy);
            else 
            {
                time = ((double)(i - INITIAL_TIME - GRAVITY_INITIAL_TIME) 
                + (double)j/(double)NVID)/(double)(NSTEPS - GRAVITY_RESTORE_TIME - GRAVITY_INITIAL_TIME);
                gravity = gravity_xy*(1.0 + time*(GRAVITY_FACTOR - 1.0));
                return(gravity);
            }
            break;
        }
        
        case (G_INCREASE_DECREASE): 
        {
            if ((i < INITIAL_TIME + GRAVITY_INITIAL_TIME)||(i > NSTEPS + INITIAL_TIME - GRAVITY_RESTORE_TIME)) return(gravity_xy);
            else 
            {
                time = ((double)(i - INITIAL_TIME - GRAVITY_INITIAL_TIME) 
                + (double)j/(double)NVID)/(double)(NSTEPS - GRAVITY_RESTORE_TIME - GRAVITY_INITIAL_TIME);
                x = 2.0 - cos(DPI*time);
                y = 0.5*((GRAVITY_FACTOR - 1.0)*x + 3.0 - GRAVITY_FACTOR);
                gravity = gravity_xy*y;
                return(gravity);
            }
            break;
        }
    }
}


double g_angle_schedule(int i, int j)
{
    double time;
    
    if (i < INITIAL_TIME + GRAVITY_INITIAL_TIME) return(0.0);
    time = ((double)(i - INITIAL_TIME - GRAVITY_INITIAL_TIME) + (double)j/(double)NVID)/(double)(NSTEPS - GRAVITY_INITIAL_TIME);
    return(GRAVITY_INITIAL_ANGLE*PI/180.0 + time*GRAVITY_DELTA_ANGLE*PI/180.0);
//     return(PI*time);
}


double rotation_angle(double phase)
{
    /* case of rotating hourglass */
//     while (phase > DPI) phase -= DPI;
//     return(phase - 0.5*sin(2.0*phase));
    
    /* case of centrifuge */
//     while (phase > 1.0) phase -= 1.0;
//     phase *= DPI;
//     angular_speed = 0.5*OMEGAMAX*(1.0 - cos(phase));
//     return(0.5*OMEGAMAX*(phase - sin(phase)));
    
    /* case of centrifuge remaining at constant speed for a while */
    switch (ROTATION_SCHEDULE) {
        case (ROT_SPEEDUP_SLOWDOWN):
        {
            if (phase < ROTATE_CHANGE_TIME)
            {
                return(0.5*OMEGAMAX*(phase - (ROTATE_CHANGE_TIME/PI)*sin(phase*PI/ROTATE_CHANGE_TIME)));
            }
            else if (phase < 1.0 - ROTATE_CHANGE_TIME)
            {
                return(0.5*OMEGAMAX*(2.0*phase - ROTATE_CHANGE_TIME));
            }
            else
            {
                return(0.5*OMEGAMAX*(2.0 - 2.0*ROTATE_CHANGE_TIME + phase - 1.0 + (ROTATE_CHANGE_TIME/PI)*sin((1.0-phase)*PI/ROTATE_CHANGE_TIME)));
            }
        }
        case (ROT_BACK_FORTH):
        {
            return(OMEGAMAX*(1.0 - cos(DPI*phase))/DPI);
        }
    }
}

double rotation_schedule(int i)
{
    double phase;
    static int imin = INITIAL_TIME + ROTATE_INITIAL_TIME, imax = INITIAL_TIME + NSTEPS - ROTATE_FINAL_TIME;
    
    if (i < imin) 
    {
        angular_speed = 0.0;
        return(0.0);
    }
    else
    {
        if (i > imax) i = imax;
        phase = (DPI/(double)PERIOD_ROTATE_BOUNDARY)*(double)(i - imin);
        return(rotation_angle(phase));
    }
}

double rotation_schedule_smooth(int i, int j)
{
    double phase, angle, phase1, angle1;
    static int imin = INITIAL_TIME + ROTATE_INITIAL_TIME, imax = INITIAL_TIME + NSTEPS - ROTATE_FINAL_TIME;
    
    if (i < imin) 
    {
        angular_speed = 0.0;
        return(0.0);
    }
    else
    {
        if (i > imax) 
        {
            angle = rotation_angle(1.0);
            angular_speed = 0.0;
        }
        else 
        {
            phase = (1.0/(double)(imax - imin))*((double)(i - imin) + (double)j/(double)NVID);
            angle = rotation_angle(phase);
            
            phase1 = (1.0/(double)(imax - imin))*((double)(i + 1 - imin) + (double)j/(double)NVID);
            angle1 = rotation_angle(phase1);
            angular_speed = 25.0*(angle1 - angle);
        }
        
        return(angle);
    }
}

int thermostat_schedule(int i)
{
    if (i < INITIAL_TIME) return(1);
    else return(0);
}

double radius_schedule(int i)
{
    return(1.0 + (MU_RATIO - 1.0)*(double)i/(double)NSTEPS);
}

double evolve_particles(t_particle particle[NMAXCIRCLES], t_obstacle obstacle[NMAXOBSTACLES],  
                        t_hashgrid hashgrid[HASHX*HASHY], 
                        double qx[NMAXCIRCLES], double qy[NMAXCIRCLES], double qangle[NMAXCIRCLES],
                        double px[NMAXCIRCLES], double py[NMAXCIRCLES], double pangle[NMAXCIRCLES], 
                        double beta, int *nactive, int *nsuccess, int *nmove, int *ncoupled, int initial_phase)
{
    double a, totalenergy = 0.0, damping, damping1, damping_rot1, direction, dmean, dratio;  
    double ctheta, stheta, stheta_reg, ffx, ffy, vratio, vratio1, energy; 
    static double b = 0.25*SIGMA*SIGMA*DT_PARTICLE/MU_XI, xi = 0.0;
    int j, move, ncoup, k, p;
    
    if (initial_phase) damping = INITIAL_DAMPING;
    else damping = DAMPING;
    
//     printf("Evolving %i particles\n", ncircles);
    
//     #pragma omp parallel for private(j,xi,totalenergy,a,move)
    for (j=0; j<ncircles; j++) if (particle[j].active)
    {
//         printf("Particle %i\n", j);
        if (SPHERE)     /* add inertial terms for equation on a sphere */
        {
            ctheta = cos(particle[j].yc);
            stheta = sin(particle[j].yc);
            stheta_reg = stheta + SIN_THETA_REG;
//             ffx = -2.0*ctheta*px[j]*py[j];
//             ffy = stheta*ctheta*px[j]*px[j];
            ffx = -2.0*ctheta*px[j]*py[j]*particle[j].mass_inv;
            ffy = stheta*ctheta*px[j]*px[j]*particle[j].mass_inv;
            particle[j].vx = px[j] + 0.5*DT_PARTICLE*(particle[j].fx + ffx)/stheta_reg;
            particle[j].vy = py[j] + 0.5*DT_PARTICLE*(particle[j].fy + ffy);
            particle[j].omega = pangle[j] + 0.5*DT_PARTICLE*particle[j].torque;
//             particle[j].omega = pangle[j] + 0.5*DT_PARTICLE*particle[j].torque/stheta_reg;
            /* TODO: check/fix angular evolution */
            
//             ffx = -2.0*ctheta*particle[j].vx*particle[j].vy;
//             ffy = stheta*ctheta*particle[j].vx*particle[j].vx;
            ffx = -2.0*ctheta*particle[j].vx*particle[j].vy*particle[j].mass_inv;
            ffy = stheta*ctheta*particle[j].vx*particle[j].vx*particle[j].mass_inv;
            px[j] = particle[j].vx + 0.5*DT_PARTICLE*(particle[j].fx + ffx)/stheta_reg;
            py[j] = particle[j].vy + 0.5*DT_PARTICLE*(particle[j].fy + ffy);
            pangle[j] = particle[j].omega + 0.5*DT_PARTICLE*particle[j].torque;
//             pangle[j] = particle[j].omega + 0.5*DT_PARTICLE*particle[j].torque/stheta_reg;
            
            particle[j].energy = (stheta*stheta*px[j]*px[j] + py[j]*py[j])*particle[j].mass_inv; 
        }
        else
        {
            particle[j].vx = px[j] + 0.5*DT_PARTICLE*particle[j].fx;
            particle[j].vy = py[j] + 0.5*DT_PARTICLE*particle[j].fy;
            particle[j].omega = pangle[j] + 0.5*DT_PARTICLE*particle[j].torque;
                
            px[j] = particle[j].vx + 0.5*DT_PARTICLE*particle[j].fx;
            py[j] = particle[j].vy + 0.5*DT_PARTICLE*particle[j].fy;
            pangle[j] = particle[j].omega + 0.5*DT_PARTICLE*particle[j].torque;
            
            particle[j].energy = (px[j]*px[j] + py[j]*py[j])*particle[j].mass_inv;
        }
        
        if (COMPUTE_EMEAN)
            particle[j].emean = ERATIO*particle[j].emean + (1.0-ERATIO)*particle[j].energy;
        
        if (COMPUTE_DIRMEAN)
        {
            direction = argument(particle[j].vx, particle[j].vy);
//             printf("direction = %.3lg\t", direction);
            dmean = particle[j].dirmean;
//             printf("dirmean = %.3lg\n", particle[j].dirmean);
            if (dmean < direction - PI) dmean += DPI;
            else if (dmean > direction + PI) dmean -= DPI;
            particle[j].dirmean = DRATIO*dmean + (1.0-DRATIO)*direction;
            if (particle[j].dirmean < 0.0) particle[j].dirmean += DPI;
            else if (particle[j].dirmean > DPI) particle[j].dirmean -= DPI;
        }
        
        if ((COUPLE_ANGLE_TO_THERMOSTAT)&&(particle[j].thermostat))
            particle[j].energy += pangle[j]*pangle[j]*particle[j].inertia_moment_inv;
        
        qx[j] = particle[j].xc + 0.5*DT_PARTICLE*px[j]*particle[j].mass_inv;
        qy[j] = particle[j].yc + 0.5*DT_PARTICLE*py[j]*particle[j].mass_inv;
        qangle[j] = particle[j].angle + 0.5*DT_PARTICLE*pangle[j]*particle[j].inertia_moment_inv;
        
        if ((THERMOSTAT_ON)&&(particle[j].thermostat))
        {
            px[j] *= exp(- 0.5*DT_PARTICLE*xi);
            py[j] *= exp(- 0.5*DT_PARTICLE*xi);
        }
        if ((COUPLE_ANGLE_TO_THERMOSTAT)&&(particle[j].thermostat)) 
            pangle[j] *= exp(- 0.5*DT_PARTICLE*xi);
    }
                
    /* compute kinetic energy */
//     *nactive = 0;
    ncoup = 1;
    for (j=0; j<ncircles; j++)
        if ((particle[j].active)&&(particle[j].thermostat))
        {
            totalenergy += particle[j].energy;
            ncoup++;
//             *nactive++;
        }
    totalenergy *= DIMENSION_FACTOR;    /* normalize energy to take number of degrees of freedom into account */
    if (THERMOSTAT_ON)
    {
        /* TODO - fix nactive vs ncoupled */
//         a = DT_PARTICLE*(totalenergy - (double)*nactive/beta)/MU_XI;
        a = DT_PARTICLE*(totalenergy - (double)ncoup/beta)/MU_XI;
        a += SIGMA*sqrt(DT_PARTICLE)*gaussian();
        xi = (xi + a - b*xi)/(1.0 + b);
    }
    
    move = 0;
    damping1 = damping;
    damping_rot1 = DAMPING_ROT;
    for (j=0; j<ncircles; j++) if (particle[j].active) 
    {
        if (ADAPT_DAMPING_TO_RADIUS > 0.0) 
        {
            damping1 = damping*particle[j].damping;
            damping_rot1 = DAMPING_ROT*particle[j].damping;
        }
        if ((THERMOSTAT_ON)&&(particle[j].thermostat))
        {
            px[j] *= exp(- 0.5*DT_PARTICLE*xi);
            py[j] *= exp(- 0.5*DT_PARTICLE*xi);
            if (!COUPLE_ANGLE_TO_THERMOSTAT) pangle[j] *= exp(- DT_PARTICLE*damping_rot1);
        }
        else 
        {
            px[j] *= exp(- DT_PARTICLE*damping1);
            py[j] *= exp(- DT_PARTICLE*damping1);
            pangle[j] *= exp(- DT_PARTICLE*damping_rot1);
//             printf("Damping particle angular velocity\n");
        }
        if ((THERMOSTAT_ON)&&(COUPLE_ANGLE_TO_THERMOSTAT)&&(particle[j].thermostat))
            pangle[j] *= exp(- 0.5*DT_PARTICLE*xi);
        
        particle[j].xc = qx[j] + 0.5*DT_PARTICLE*px[j]*particle[j].mass_inv;
        particle[j].yc = qy[j] + 0.5*DT_PARTICLE*py[j]*particle[j].mass_inv;
        particle[j].angle = qangle[j] + 0.5*DT_PARTICLE*pangle[j]*particle[j].inertia_moment_inv;
        
//         particle[j].vx = px[j] + 0.5*DT_PARTICLE*particle[j].fx;
//         particle[j].vy = py[j] + 0.5*DT_PARTICLE*particle[j].fy;
//         particle[j].omega = pangle[j] + 0.5*DT_PARTICLE*particle[j].torque;

        /* TO DO: move this to function wrap_particle ? */
        if ((BOUNDARY_COND == BC_PERIODIC_CIRCLE)||(BOUNDARY_COND == BC_PERIODIC_FUNNEL)||(BOUNDARY_COND == BC_PERIODIC_TRIANGLE))
        {
//                       if (particle[j].xc < BCXMIN) 
            if (particle[j].xc < xshift + BCXMIN) 
            {
                particle[j].xc += BCXMAX - BCXMIN;
                if (RESAMPLE_Y) 
                {
                    *nmove++;
                    if (resample_particle(j, NTRIALS, particle) == 1) 
                    {
                        px[j] = particle[j].vx;
                        py[j] = particle[j].vy;
                        update_hashgrid(particle, obstacle, hashgrid, 0);
                        *nsuccess++;
                    }
                }
            }
//                       else if (particle[j].xc > BCXMAX) 
            else if (particle[j].xc > xshift + BCXMAX) 
            {
                particle[j].xc += BCXMIN - BCXMAX;
            }
            if (particle[j].yc > BCYMAX) particle[j].yc += BCYMIN - BCYMAX;
            else if (particle[j].yc < BCYMIN) particle[j].yc += BCYMAX - BCYMIN;
        }
        else if ((!NO_WRAP_BC)||(BOUNDARY_COND == BC_SPHERE))
        {
            move += wrap_particle(&particle[j], &px[j], &py[j]);
        }
//                 if (move > 0) 
//                 {
//                     compute_relative_positions(particle, hashgrid);
//                     update_hashgrid(particle, hashgrid, 0);   /* REDUNDANT ? */
//                 }
    }
    
//     wrap_particles(particle, molecule, cluster); 
    
    *ncoupled = ncoup;
    
    /* TEST */
    if ((FLOOR_ENERGY)&&(totalenergy > (double)*ncoupled*EMAX))
    {
//         printf("Flooring total energy\n"); 
        vratio = sqrt((double)*ncoupled*EMAX/totalenergy);
        for (p=0; p<ncircles; p++) 
        {
            vratio1 = vratio;
            energy = particle[p].energy;
            if (energy > 2.0*EMAX) vratio1 = sqrt(2.0*EMAX/energy);
            if (vabs(particle[p].energy) > 0.1*EMAX)
            {
                particle[p].vx *= vratio1;
                particle[p].vy *= vratio1;
                px[p] *= vratio1;
                py[p] *= vratio1;
            }
        }
    }
        
    return(totalenergy);
}

double evolve_clusters(t_particle particle[NMAXCIRCLES], t_cluster cluster[NMAXCIRCLES], 
                       t_molecule molecule[NMAXCIRCLES], 
                       t_obstacle obstacle[NMAXOBSTACLES], 
                       t_hashgrid hashgrid[HASHX*HASHY], 
                        double cqx[NMAXCIRCLES], double cqy[NMAXCIRCLES], double cqangle[NMAXCIRCLES],
                        double cpx[NMAXCIRCLES], double cpy[NMAXCIRCLES], double cpangle[NMAXCIRCLES], 
                        double px[NMAXCIRCLES], double py[NMAXCIRCLES], 
                        double beta, int *nactive, int *nsuccess, int *nmove, int *ncoupled, int initial_phase, int verbose)
{
    double a, totalenergy = 0.0, damping, direction, dmean, newx, newy, newangle, deltax, deltay, deltaangle;  
    double ctheta, stheta, stheta_reg, ffx, ffy; 
    static double b = 0.25*SIGMA*SIGMA*DT_PARTICLE/MU_XI, xi = 0.0;
    int j, k, move, ncoup, mol, cl;
    short int moved[NMAXCIRCLES];
    
    if (initial_phase) damping = INITIAL_DAMPING;
    else damping = DAMPING;
    
//     printf("1-Cluster 110 is at (%.5lg, %.5lg)\n", cluster[110].xg, cluster[110].yg);
    
    #pragma omp parallel for private(j,xi,totalenergy,a,move)
    for (j=0; j<ncircles; j++) if (cluster[j].active)
    {           
        if (SPHERE)     /* add inertial terms for equation on a sphere */
        {
            ctheta = cos(cluster[j].xg);
            stheta = sin(cluster[j].yg);
            stheta_reg = stheta + SIN_THETA_REG;
            ffx = -2.0*ctheta*cpx[j]*cpy[j];
            ffy = stheta*ctheta*cpx[j]*cpx[j];
            cluster[j].vx = cpx[j] + 0.5*DT_PARTICLE*(cluster[j].fx + ffx)/stheta_reg;
            cluster[j].vy = cpy[j] + 0.5*DT_PARTICLE*(cluster[j].fy + ffy);
            cluster[j].omega = cpangle[j] + 0.5*DT_PARTICLE*cluster[j].torque;
//             particle[j].omega = pangle[j] + 0.5*DT_PARTICLE*particle[j].torque/stheta_reg;
            /* TODO: check/fix angular evolution */
            
            ffx = -2.0*ctheta*cluster[j].vx*cluster[j].vy;
            ffy = stheta*ctheta*cluster[j].vx*cluster[j].vx;
            cpx[j] = cluster[j].vx + 0.5*DT_PARTICLE*(cluster[j].fx + ffx)/stheta_reg;
            cpy[j] = cluster[j].vy + 0.5*DT_PARTICLE*(cluster[j].fy + ffy);
            cpangle[j] = cluster[j].omega + 0.5*DT_PARTICLE*cluster[j].torque;
//             pangle[j] = particle[j].omega + 0.5*DT_PARTICLE*particle[j].torque/stheta_reg;
            
            cluster[j].energy = (stheta*stheta*cpx[j]*cpx[j] + cpy[j]*cpy[j])*cluster[j].mass_inv; 
        }
        else
        {
            cluster[j].vx = cpx[j] + 0.5*DT_PARTICLE*cluster[j].fx;
            cluster[j].vy = cpy[j] + 0.5*DT_PARTICLE*cluster[j].fy;
            cluster[j].omega = cpangle[j] + 0.5*DT_PARTICLE*cluster[j].torque;
        
            cpx[j] = cluster[j].vx + 0.5*DT_PARTICLE*cluster[j].fx;
            cpy[j] = cluster[j].vy + 0.5*DT_PARTICLE*cluster[j].fy;
            cpangle[j] = cluster[j].omega + 0.5*DT_PARTICLE*cluster[j].torque;
        
            cluster[j].energy = (cpx[j]*cpx[j] + cpy[j]*cpy[j])*cluster[j].mass_inv;
        }
                
//         if (j == 110) printf("2-Cluster 110 is at (%.3lg, %.3lg)\n", cluster[110].xg, cluster[110].yg);
        
        if (COMPUTE_EMEAN)
            cluster[j].emean = ERATIO*cluster[j].emean + (1.0-ERATIO)*cluster[j].energy;
        
        if (COMPUTE_DIRMEAN)
        {
            direction = argument(cluster[j].vx, cluster[j].vy);
            dmean = cluster[j].dirmean;
            if (dmean < direction - PI) dmean += DPI;
            else if (dmean > direction + PI) dmean -= DPI;
            cluster[j].dirmean = DRATIO*dmean + (1.0-DRATIO)*direction;
            if (cluster[j].dirmean < 0.0) cluster[j].dirmean += DPI;
            else if (cluster[j].dirmean > DPI) cluster[j].dirmean -= DPI;
            
//             printf("dirmean = %.3lg\n", cluster[j].dirmean);
            
            for (k=0; k<cluster[j].nparticles; k++)
                particle[cluster[j].particle[k]].dirmean = cluster[j].dirmean;
        }
        
        if ((COUPLE_ANGLE_TO_THERMOSTAT)&&(cluster[j].thermostat))
            cluster[j].energy += cpangle[j]*cpangle[j]*cluster[j].inertia_moment_inv;
        
        cqx[j] = cluster[j].xg + 0.5*DT_PARTICLE*cpx[j]*cluster[j].mass_inv;
        cqy[j] = cluster[j].yg + 0.5*DT_PARTICLE*cpy[j]*cluster[j].mass_inv;
        cqangle[j] = cluster[j].angle + 0.5*DT_PARTICLE*cpangle[j]*cluster[j].inertia_moment_inv;
                
        if ((THERMOSTAT_ON)&&(cluster[j].thermostat))
        {
            cpx[j] *= exp(- 0.5*DT_PARTICLE*xi);
            cpy[j] *= exp(- 0.5*DT_PARTICLE*xi);
        }
        if ((COUPLE_ANGLE_TO_THERMOSTAT)&&(cluster[j].thermostat)) 
            cpangle[j] *= exp(- 0.5*DT_PARTICLE*xi);
    }
                
    /* compute kinetic energy */
//     *nactive = 0;
    ncoup = 1;
    for (j=0; j<ncircles; j++)
        if ((cluster[j].active)&&(cluster[j].thermostat))
        {
            totalenergy += cluster[j].energy;
            ncoup++;
//             *nactive++;
        }
        
    totalenergy *= DIMENSION_FACTOR;    /* normalize energy to take number of degrees of freedom into account */
    if (THERMOSTAT_ON)
    {
        /* TODO - fix nactive vs ncoupled */
//         a = DT_PARTICLE*(totalenergy - (double)*nactive/beta)/MU_XI;
        a = DT_PARTICLE*(totalenergy - (double)ncoup/beta)/MU_XI;
        a += SIGMA*sqrt(DT_PARTICLE)*gaussian();
        xi = (xi + a - b*xi)/(1.0 + b);
    }
    
    move = 0;
    for (j=0; j<ncircles; j++) if (cluster[j].active) 
    {
        if ((THERMOSTAT_ON)&&(cluster[j].thermostat))
        {
            cpx[j] *= exp(- 0.5*DT_PARTICLE*xi);
            cpy[j] *= exp(- 0.5*DT_PARTICLE*xi);
            if (!COUPLE_ANGLE_TO_THERMOSTAT) cpangle[j] *= exp(- DT_PARTICLE*DAMPING_ROT);
        }
        else 
        {
            cpx[j] *= exp(- DT_PARTICLE*damping);
            cpy[j] *= exp(- DT_PARTICLE*damping);
            cpangle[j] *= exp(- DT_PARTICLE*DAMPING_ROT);
//             printf("Damping cluster angular velocity\n");
        }
        if ((THERMOSTAT_ON)&&(COUPLE_ANGLE_TO_THERMOSTAT)&&(cluster[j].thermostat))
            cpangle[j] *= exp(- 0.5*DT_PARTICLE*xi);
        
        newx = cqx[j] + 0.5*DT_PARTICLE*cpx[j]*cluster[j].mass_inv;
        newy = cqy[j] + 0.5*DT_PARTICLE*cpy[j]*cluster[j].mass_inv;
        newangle = cqangle[j] + 0.5*DT_PARTICLE*cpangle[j]*cluster[j].inertia_moment_inv;
        
//         if (j == 110) 
//         {
//             printf("3-Cluster 110 is at (%.5lg, %.5lg)\n", cluster[110].xg, cluster[110].yg);
//             printf("newy = %.3lg\n", newy);
//         }
        deltax = newx - cluster[j].xg;
        deltay = newy - cluster[j].yg;
        deltaangle = newangle - cluster[j].angle;
                
//         if (j == 110) printf("deltay = %.5lg\n", deltay); 
                             
//         translate_cluster(j, cluster, particle, deltax, deltay, 0);
//         rotate_cluster(j, cluster, particle, deltaangle);
        translate_and_rotate_cluster(j, cluster, particle, deltax, deltay, deltaangle, 1, 0);
//         translate_molecule(j, molecule, particle, deltax, deltay);
        
//         if (j == 110) printf("4-Cluster 110 is at (%.5lg, %.5lg)\n", cluster[110].xg, cluster[110].yg);
                
//         cluster[j].vx = cpx[j] + 0.5*DT_PARTICLE*cluster[j].fx;
//         cluster[j].vy = cpy[j] + 0.5*DT_PARTICLE*cluster[j].fy;
//         cluster[j].omega = cpangle[j] + 0.5*DT_PARTICLE*cluster[j].torque;

        /* FIXME: adapt to clusters */
//         else if (!NO_WRAP_BC)
//         {
//             move += wrap_particle(&particle[j], &px[j], &py[j]);
//         }
//                 if (move > 0) 
//                 {
//                     compute_relative_positions(particle, hashgrid);
//                     update_hashgrid(particle, hashgrid, 0);   /* REDUNDANT ? */
//                 }
    }
    
//     sleep(1);

    /* TODO: adapt to other boundary conditions */
    
//     if (BOUNDARY_COND == BC_PERIODIC) 
    move = wrap_particles(particle, molecule, cluster); 
    if (move > 0) 
    {
        compute_relative_positions(particle, hashgrid);
        update_hashgrid(particle, obstacle, hashgrid, 0);   /* REDUNDANT ? */
    }
    *ncoupled = ncoup;
    return(totalenergy);
}

void evolve_lid(double fboundary)
{
    double force;
    
    force = fboundary - GRAVITY*LID_MASS;
    if (ylid > BCYMAX + LID_WIDTH) force -= KSPRING_BOUNDARY*(ylid - BCYMAX - LID_WIDTH);
    vylid += force*DT_PARTICLE/LID_MASS;
    ylid += vylid*DT_PARTICLE;
}

void evolve_wall(double fboundary)
{
    double force;
    
    force = fboundary;
    if (xwall > BCYMAX - WALL_WIDTH) force -= KSPRING_BOUNDARY*(xwall - BCYMAX + WALL_WIDTH);
    else if (xwall < BCYMIN + WALL_WIDTH) force += KSPRING_BOUNDARY*(BCYMIN + WALL_WIDTH - xwall);
    
    force -= vxwall*WALL_FRICTION;
    
    vxwall += fboundary*DT_PARTICLE/WALL_MASS;
    
    if (vxwall > WALL_VMAX) vxwall = WALL_VMAX;
    else if (vxwall < -WALL_VMAX) vxwall = -WALL_VMAX;
    
    xwall += vxwall*DT_PARTICLE;
//     printf("fboundary = %.3lg, xwall = %.3lg, vxwall = %.3lg\n", fboundary, xwall, vxwall);
}


void evolve_segments(t_segment segment[NMAXSEGMENTS], int time)
{
    int i, nactive = 0, group;
    double fx[2] = {0.0, 0.0}, fy[2] = {0.0, 0.0}, x, y, padding = 3.0*MU, mass2 = SEGMENTS_MASS;
    
    if (SEGMENT_PATTERN == S_TWO_CIRCLES_EXT) mass2 = SEGMENTS_MASS*TWO_CIRCLES_RADIUS_RATIO;
    
    for (group=0; group<2; group++)
    {
        fx[group] = 0.0;
        fy[group] = 0.0;
    }
    for (i=0; i<nsegments; i++) if (segment[i].active)
    {
        group = segment[i].group;
        fx[group] += segment[i].fx;
        fy[group] += segment[i].fy;
        nactive++;
        if (BOUNDARY_COND == BC_SCREEN) /* add force from simulation boundary */
        {
            x = 0.5*(segment[i].x1 + segment[i].x2);
            y = 0.5*(segment[i].y1 + segment[i].y2);
            if (x < XMIN + padding) fx[group] += KSPRING_BOUNDARY*(XMIN + padding - x);
            else if (x > XMAX - padding) fx[group] -= KSPRING_BOUNDARY*(x - XMAX + padding);
            if (y < YMIN + padding) fy[group] += KSPRING_BOUNDARY*(YMIN + padding - y);
            else if (y > YMAX - padding) fy[group] -= KSPRING_BOUNDARY*(y - YMAX + padding);
        }
        else if ((BOUNDARY_COND == BC_REFLECT_ABS)||(BOUNDARY_COND == BC_REFLECT_ABS_BOTTOM)) 
        /* add force from simulation boundary */
        {
             y = 0.5*(segment[i].y1 + segment[i].y2);
             if (y < YMIN) fy[group] += KSPRING_BOUNDARY*(YMIN - y);
        }
        if (group == 0) fy[group] -= GRAVITY*SEGMENTS_MASS;
        else fy[group] -= GRAVITY*mass2;
    }
    if (nactive > 0) for (group=0; group<2; group++)
    {
        fx[group] = fx[group]/(double)nactive;
        fy[group] = fy[group]/(double)nactive;
    }
    if (FLOOR_FORCE) 
    {   
        if (fx[0] > FMAX) fx[0] = FMAX;
        else if (fx[0] < -FMAX) fx[0] = -FMAX;
        if (fy[0] > FMAX) fy[0] = FMAX;
        else if (fy[0] < -FMAX) fy[0] = -FMAX;
    }
    vxsegments[0] += fx[0]*DT_PARTICLE/SEGMENTS_MASS;
    vysegments[0] += fy[0]*DT_PARTICLE/SEGMENTS_MASS;
    xsegments[0] += vxsegments[0]*DT_PARTICLE;
    ysegments[0] += vysegments[0]*DT_PARTICLE;
    if (TWO_OBSTACLES)
    {
        if (FLOOR_FORCE)
        {
            if (fx[1] > FMAX) fx[1] = FMAX;
            else if (fx[1] < -FMAX) fx[1] = -FMAX;
            if (fy[1] > FMAX) fy[1] = FMAX;
            else if (fy[1] < -FMAX) fy[1] = -FMAX;
        }
        vxsegments[1] += fx[1]*DT_PARTICLE/mass2;
        vysegments[1] += fy[1]*DT_PARTICLE/mass2;
        xsegments[1] += vxsegments[1]*DT_PARTICLE;
        ysegments[1] += vysegments[1]*DT_PARTICLE;
    }
    
    /* add some damping if y coordinate is small (for lunar landing) */
    if (DAMP_SEGS_AT_NEGATIVE_Y)
        for (group=0; group<2; group++) 
            if (ysegments[group] < 0.1) 
            {
                vysegments[group] *= exp(-DAMPING*DT_PARTICLE);
                vxsegments[group] *= exp(-DAMPING*DT_PARTICLE);
            }

    /* to avoid numerical instabilities */
    for (group=0; group<2; group++) 
    {
        if (xsegments[group] + 1.0 > BCXMAX) 
        {
            xsegments[group] = BCXMAX - 1.0;
            vxsegments[group] = 0.0;
        }
        if ((RELEASE_ROCKET_AT_DEACTIVATION)&&((BOUNDARY_COND == BC_REFLECT_ABS)||(BOUNDARY_COND == BC_ABSORBING))) 
        {
//             ysegments[group] = SEGMENTS_Y0;
            if (time < SEGMENT_DEACTIVATION_TIME) vysegments[group] = 0.0;
            else if ((ysegments[group] < SEGMENTS_Y0)&&(vysegments[group] < 0.0)) 
                vysegments[group] = -0.5*vysegments[group];
        }
    }
        
    translate_segments(segment, xsegments, ysegments);
}


void evolve_segment_groups(t_segment segment[NMAXSEGMENTS], int time, t_group_segments segment_group[NMAXGROUPS])
/* new version of evolve_segments that takes the group structure into account */
{
    double fx[NMAXGROUPS], fy[NMAXGROUPS], torque[NMAXGROUPS], dx[NMAXGROUPS], dy[NMAXGROUPS], dalpha[NMAXGROUPS];
    double x, y, dx0, dy0, padding, proj, distance, f, xx[2], yy[2], xmean = 0.0, ymean = 0.0, ymax = 0.0;
    int i, j, k, group = 0;
    static double maxdepth, saturation_depth, xmax;
    static int first = 1;
    
    if (first)
    {
        xmax = XMAX - TRACK_X_PADDING;
        if ((PLOT_SPEEDS)||(PLOT_TRAJECTORIES)) xmax -= 1.8;
        first = 0;
    }
    
    maxdepth = 0.5*GROUP_WIDTH;
    saturation_depth = 0.1*GROUP_WIDTH;
    padding = 0.1;
    
    for (group=0; group<ngroups; group++)
    {
        fx[group] = 0.0;
        fy[group] = 0.0;
        torque[group] = 0.0;
    }
    
    /* only groups of segments of index 1 or larger are mobile */
    for (i=0; i<nsegments; i++) if ((segment[i].active)&&(segment[i].group > 0))
    {
        group = segment[i].group;
        
        fx[group] += segment[i].fx;
        fy[group] += segment[i].fy;
        torque[group] += segment[i].torque;
        
        dx0 = segment[i].xc - segment_group[group].xc;
        dy0 = segment[i].yc - segment_group[group].yc;
        torque[group] += dx0*segment[i].fy - dy0*segment[i].fx;
                
        if (BOUNDARY_COND == BC_SCREEN) /* add force from simulation boundary */
        {
            x = 0.5*(segment[i].x1 + segment[i].x2);
            y = 0.5*(segment[i].y1 + segment[i].y2);
            if (x < XMIN + padding) fx[group] += KSPRING_BOUNDARY*(XMIN + padding - x);
            else if (x > XMAX - padding) fx[group] -= KSPRING_BOUNDARY*(x - XMAX + padding);
            if (y < YMIN + padding) fy[group] += KSPRING_BOUNDARY*(YMIN + padding - y);
            else if (y > YMAX - padding) fy[group] -= KSPRING_BOUNDARY*(y - YMAX + padding);
        }
        else if ((BOUNDARY_COND == BC_REFLECT_ABS)||(BOUNDARY_COND == BC_REFLECT_ABS_BOTTOM)) 
        /* add force from simulation boundary */
        {
             y = 0.5*(segment[i].y1 + segment[i].y2);
             if (y < YMIN) fy[group] += KSPRING_BOUNDARY*(YMIN - y);
        }
        
        /* repulsion between different groups */
        if (GROUP_REPULSION) for (j=0; j<nsegments; j++) if ((segment[j].active)&&(segment[j].group != group))
        {
            xx[0] = segment[j].x1;
            yy[0] = segment[j].y1;
            xx[1] = segment[j].x2;
            yy[1] = segment[j].y2;
            for (k=0; k<2; k++)
            {
                x = xx[k];
                y = yy[k];
                proj = (segment[i].ny*(x - segment[i].x1) - segment[i].nx*(y - segment[i].y1))/segment[i].length;
                if ((proj > 0.0)&&(proj < 1.0))
                {
                    distance = segment[i].nx*x + segment[i].ny*y - segment[i].c;
                    if ((distance > -maxdepth)&&(distance < 0.0))
                    {
                        if (distance < -saturation_depth) distance = -saturation_depth;
                        f = KSPRING_GROUPS*(-distance);
                        segment[j].fx += f*segment[i].nx;
                        segment[j].fy += f*segment[i].ny;
                        segment[j].torque += (x - segment[i].xc)*f*segment[i].ny - (y - segment[i].yc)*f*segment[i].nx;
                    
                        fx[group] -= f*segment[i].nx;
                        fy[group] -= f*segment[i].ny;
                        torque[group] -= (x - segment[i].xc)*f*segment[i].ny - (y - segment[i].yc)*f*segment[i].nx;
                    }
                }
            }
        }
    }
    
    if (GROUP_G_REPEL) for (i=0; i<ngroups; i++) for (j=i+1; j<ngroups; j++) 
    {
        x = segment_group[j].xc - segment_group[i].xc;
        y = segment_group[j].yc - segment_group[i].yc;
        distance = module2(x, y);
        
        if (distance < GROUP_G_REPEL_RADIUS)
        {
            if (distance < 0.1*GROUP_G_REPEL_RADIUS) distance = 0.1*GROUP_G_REPEL_RADIUS;
            f = KSPRING_GROUPS*(GROUP_G_REPEL_RADIUS - distance);
            fx[j] += f*x/distance;
            fy[j] += f*y/distance;
            fx[i] -= f*x/distance;
            fy[i] -= f*y/distance;
        }
    }
        
    if (FLOOR_FORCE) for (group=1; group<ngroups; group++)
    {   
        if (fx[group] > FMAX) fx[group] = FMAX;
        else if (fx[group] < -FMAX) fx[group] = -FMAX;
        if (fy[group] > FMAX) fy[group] = FMAX;
        else if (fy[group] < -FMAX) fy[group] = -FMAX;
    }
    
    for (group=1; group<ngroups; group++)
    {
        fy[group] -= GRAVITY*segment_group[group].mass;
        fx[group] += GRAVITY_X*segment_group[group].mass;
        
        segment_group[group].vx += fx[group]*DT_PARTICLE/segment_group[group].mass;
        segment_group[group].vy += fy[group]*DT_PARTICLE/segment_group[group].mass;
        segment_group[group].omega += torque[group]*DT_PARTICLE/segment_group[group].moment_inertia;

        segment_group[group].vx *= exp(- DT_PARTICLE*SEGMENT_GROUP_DAMPING);
        segment_group[group].vy *= exp(- DT_PARTICLE*SEGMENT_GROUP_DAMPING);
        segment_group[group].omega *= exp(- DT_PARTICLE*SEGMENT_GROUP_DAMPING);

        dx[group] = segment_group[group].vx*DT_PARTICLE;
        dy[group] = segment_group[group].vy*DT_PARTICLE;
        dalpha[group] = segment_group[group].omega*DT_PARTICLE;
        
        segment_group[group].xc += dx[group];
        segment_group[group].yc += dy[group];
        segment_group[group].angle += dalpha[group];
        
//         printf("group %i: (dx, dy) = (%.3lg, %.3lg)\n", group, dx[group], dy[group]);
    }
    
        
    for (i=0; i<nsegments; i++) if ((segment[i].active)&&(segment[i].group > 0))
    {
        group = segment[i].group;
        
        translate_one_segment(segment, i, dx[group], dy[group]);
        rotate_one_segment(segment, i, dalpha[group],  segment_group[group].xc,  segment_group[group].yc);
    }
    
    if (TRACK_SEGMENT_GROUPS) 
    {
        /* compute mean position */
        for (group=1; group<ngroups; group++)
        {
            xmean += segment_group[group].xc;
            ymean += segment_group[group].yc;
            if (segment_group[group].yc > ymax) ymax = segment_group[group].yc;
        }
        xmean = xmean/((double)(ngroups-1));
        ymean = ymean/((double)(ngroups-1));
        
        /* bias towards ymax */
        ymean = 0.75*ymax + 0.25*ymean;
        
        if (ymean > ytrack) ytrack = ymean;
        if (xmean > xmax) 
            xtrack = xmean - xmax;
        else if (xmean < XMIN + TRACK_X_PADDING) 
            xtrack = xmean - XMIN - TRACK_X_PADDING;
    }
}

void evolve_obstacles(t_obstacle obstacle[NMAXOBSTACLES])
/* evolve obstacles, for option OSCILLATE_OBSTACLES */
{
    int i, j, n, m;
    double dist, accel, ekin, epot, etot, shiftx, shifty;
    
//     printf("Evolving %i obstacles\n", nobstacles);
    /* Verlet scheme */
    if (COUPLE_OBSTACLES)
    {
        for (i = 0; i < nobstacles; i++)
        {
            n = obstacle[i].nneighb;
//             printf("Obstacle %i has %i neighbours\n", i, n);
            obstacle[i].vx += DT_PARTICLE*obstacle[i].fx/obstacle[i].mass;
            obstacle[i].vy += DT_PARTICLE*obstacle[i].fy/obstacle[i].mass;
            obstacle[i].energy = 0.0;
//             printf("1\n");
            for (j=0; j<n; j++)
            {
                m = obstacle[i].neighb[j];
//                 printf("Neighbour %i is number %i\n", j, m);
                shiftx = -(XMAX-XMIN)*(double)obstacle[i].shiftx[j];
                shifty = -(YMAX-YMIN)*(double)obstacle[i].shifty[j];
                dist = module2(obstacle[i].xc - obstacle[m].xc - shiftx, obstacle[i].yc - obstacle[m].yc - shifty);
                /* test */
//                 if (dist > 4.0*OBSTACLE_COUPLING_DIST) dist = 4.0*OBSTACLE_COUPLING_DIST;
                if (dist > 5.0*obstacle[i].eqdist[j]) dist = 5.0*obstacle[i].eqdist[j];
                if (dist < 0.2*OBSTACLE_RADIUS) dist = 0.2*OBSTACLE_RADIUS;
                
                accel = KSPRING_OBSTACLE_COUPLE*(obstacle[i].eqdist[j] - dist)/(dist*obstacle[i].mass);
                if (OBSTACLE_HARDCORE) 
                {
                    if (dist < 2.0*OBSTACLE_RADIUS)
                        accel += KSPRING_OBSTACLE_HARDCORE*(2.0*OBSTACLE_RADIUS - dist)/(obstacle[i].mass);
                }   
                obstacle[i].vx += DT_PARTICLE*(obstacle[i].xc - obstacle[m].xc)*accel;
                obstacle[i].vy += DT_PARTICLE*(obstacle[i].yc - obstacle[m].yc)*accel;
                obstacle[i].energy += 0.5*KSPRING_OBSTACLE_COUPLE*(obstacle[i].eqdist[j] - dist)*(obstacle[i].eqdist[j] - dist);
            }
//             printf("2\n");
            if (obstacle[i].pinned)
            {
                obstacle[i].vx -= DT_PARTICLE*KSPRING_OBSTACLE_OSC*(obstacle[i].xc - obstacle[i].xc0)/obstacle[i].mass;
                obstacle[i].vy -= DT_PARTICLE*KSPRING_OBSTACLE_OSC*(obstacle[i].yc - obstacle[i].yc0)/obstacle[i].mass;
                obstacle[i].energy += KSPRING_OBSTACLE_OSC*((obstacle[i].xc - obstacle[i].xc0)*(obstacle[i].xc - obstacle[i].xc0) + (obstacle[i].yc - obstacle[i].yc0)*(obstacle[i].yc - obstacle[i].yc0));
            }
            
            if ((OBSTACLE_DAMPING > 0.0)&&(obstacle[i].damped))
            {
                obstacle[i].vx *= exp(- DT_PARTICLE*OBSTACLE_DAMPING);
                obstacle[i].vy *= exp(- DT_PARTICLE*OBSTACLE_DAMPING);
            }
        }
        for (i = 0; i < nobstacles; i++)
        {
            obstacle[i].xc += DT_PARTICLE*obstacle[i].vx;
            obstacle[i].yc += DT_PARTICLE*obstacle[i].vy;
        }
        for (i = 0; i < nobstacles; i++)
        {
            ekin = obstacle[i].mass*(obstacle[i].vx*obstacle[i].vx + obstacle[i].vy*obstacle[i].vy);
            obstacle[i].energy += ekin;
        }
    }
    else 
    {
        for (i = 0; i < nobstacles; i++)
        {
            obstacle[i].vx += DT_PARTICLE*(obstacle[i].fx - KSPRING_OBSTACLE_OSC*(obstacle[i].xc - obstacle[i].xc0))/obstacle[i].mass;
            obstacle[i].vy += DT_PARTICLE*(obstacle[i].fy - KSPRING_OBSTACLE_OSC*(obstacle[i].yc - obstacle[i].yc0))/obstacle[i].mass;
            obstacle[i].xc += DT_PARTICLE*obstacle[i].vx;
            obstacle[i].yc += DT_PARTICLE*obstacle[i].vy;
        }
        for (i = 0; i < nobstacles; i++)
        {        
            ekin = obstacle[i].mass*(obstacle[i].vx*obstacle[i].vx + obstacle[i].vy*obstacle[i].vy);
            epot = KSPRING_OBSTACLE_OSC*((obstacle[i].xc - obstacle[i].xc0)*(obstacle[i].xc - obstacle[i].xc0) + (obstacle[i].yc - obstacle[i].yc0)*(obstacle[i].yc - obstacle[i].yc0));
            etot = ekin + epot;
            obstacle[i].energy = etot;
        }
    } 
    
    /* TODO: wrap obstacles */
//     printf("Evolved %i obstacles\n", nobstacles);
}

void animation()
{
    double time, scale, diss, rgb[3], dissip, gradient[2], x, y, dx, dy, dt, xleft, xright, a, b, length, fx, fy, force[2], totalenergy = 0.0, pos[2], prop, vx, xi = 0.0, torque, torque_ij, pleft = 0.0, pright = 0.0, entropy[2], speed_ratio, xmin, xmax, ymin, ymax, delta_energy, speed, ratio = 1.0, ratioc, cum_etot = 0.0, emean = 0.0, radius_ratio, t, angle, theta, sum, alpha, bfield, track_x0, track_y0, efield, efieldy, dist, dphi_inv, dtheta_inv, sincos, mass, vratio;
    double *qx, *qy, *px, *py, *qangle, *pangle, *pressure, *obstacle_speeds, *currents;
    double *cqx, *cqy, *cpx, *cpy, *cqangle, *cpangle;
    int i, j, k, n, m, s, ij[2], i0, iplus, iminus, j0, jplus, jminus, p, q, p1, q1, p2, q2,       
        total_neighbours = 0, cl, min_nb, max_nb, close, wrapx = 0, wrapy = 0, nadd_particle = 0, nmove = 0, nsuccess = 0, tracer_n[N_TRACER_PARTICLES], traj_position = 0, traj_length = 0, move = 0, old, m0, floor, nthermo, wall = 0, group, gshift, n_total_active = 0, ncollisions = 0, ncoupled = 1, np, belt, obs, reset_obs, nvertices, nvpoints;
    int *particle_numbers;
    int voronoi_error_table[NSTEPS], nverrors = 0;
    static int imin, imax;
    short int voronoi_error;
    static short int first = 1;
    t_particle *particle;
    t_cluster *cluster;
    t_obstacle *obstacle;
    t_segment *segment;
    t_group_segments *segment_group;     
    t_tracer *trajectory;
    t_group_data *group_speeds;
    t_collision *collisions;
    t_hashgrid *hashgrid;
    t_molecule *molecule;
    t_lj_parameters params;
    t_belt *conveyor_belt;
    t_otriangle *otriangle;
    t_ofacet *ofacet;
    t_lj_sphere *wsphere;
    t_absorber *absorber, *wells;
    t_point *vpoint;        /* points of Voronoi graph */
    t_vvertex *vertex;      /* vertices of Voronoi graph */
    t_voronoi_cell *vcell;  /* cells of Voronoi graph */
    t_half_edge *vedge;     /* boundaries of Voronoi cells */
    char message[100];

    ratioc = 1.0 - ratio;
    
    /* parameter values, grouped in a structure to simplify parameter printing */
    params.beta = BETA;
    params.krepel = KREPEL; 
    params.xmincontainer = BCXMIN;
    params.xmaxcontainer = BCXMAX; 
    params.fboundary = 0.0;
    params.gravity = GRAVITY;
    params.g_angle = 0.0;
    params.radius = MU;
    params.nabsorbed = 0;
    
    particle = (t_particle *)malloc(NMAXCIRCLES*sizeof(t_particle));    /* particles */ 
    
    /* sphere data */
    if (SPHERE) 
    {
        wsphere = (t_lj_sphere *)malloc(NX_SPHERE*NY_SPHERE*sizeof(t_lj_sphere));    
        init_lj_sphere(wsphere);
        dphi_inv = (double)NX_SPHERE/DPI;
        dtheta_inv = (double)NY_SPHERE/PI;        
    }
    
    if (CLUSTER_PARTICLES) 
        cluster = (t_cluster *)malloc(NMAXCIRCLES*sizeof(t_cluster));    /* particle clusters */ 
    
    if (ADD_FIXED_OBSTACLES) obstacle = (t_obstacle *)malloc(NMAXOBSTACLES*sizeof(t_obstacle));    /* circular obstacles */  
    if (ADD_FIXED_SEGMENTS) 
    {
        segment = (t_segment *)malloc(NMAXSEGMENTS*sizeof(t_segment));         /* linear obstacles */  
        segment_group = (t_group_segments *)malloc(NMAXGROUPS*sizeof(t_group_segments));
        conveyor_belt = (t_belt *)malloc(NMAXBELTS*sizeof(t_belt));
    }
    
    if (TRACER_PARTICLE) 
        trajectory = (t_tracer *)malloc(TRAJECTORY_LENGTH*N_TRACER_PARTICLES*TRACER_STEPS*sizeof(t_tracer));
    
    if (PAIR_PARTICLES)
        molecule = (t_molecule *)malloc(NMAXCIRCLES*sizeof(t_molecule));    /* molecules */ 
        
    if (DRAW_VORONOI_CELLS)
    {
        vpoint = (t_point *)malloc(NMAXVPOINTS*sizeof(t_point));    
        vertex = (t_vvertex *)malloc(NMAXVPOINTS*sizeof(t_vvertex));    
        vcell = (t_voronoi_cell *)malloc(NMAXVPOINTS*sizeof(t_voronoi_cell));    
        vedge = (t_half_edge *)malloc(NMAXVPERCELL*NMAXVPOINTS*sizeof(t_half_edge));  
    }
    
    hashgrid = (t_hashgrid *)malloc(HASHX*HASHY*sizeof(t_hashgrid));    /* hashgrid */      
            
    qx = (double *)malloc(NMAXCIRCLES*sizeof(double));
    qy = (double *)malloc(NMAXCIRCLES*sizeof(double));
    px = (double *)malloc(NMAXCIRCLES*sizeof(double));
    py = (double *)malloc(NMAXCIRCLES*sizeof(double));
    qangle = (double *)malloc(NMAXCIRCLES*sizeof(double));
    pangle = (double *)malloc(NMAXCIRCLES*sizeof(double));
    pressure = (double *)malloc(N_PRESSURES*sizeof(double));
    
    if (CLUSTER_PARTICLES)
    {
        cqx = (double *)malloc(NMAXCIRCLES*sizeof(double));
        cqy = (double *)malloc(NMAXCIRCLES*sizeof(double));
        cpx = (double *)malloc(NMAXCIRCLES*sizeof(double));
        cpy = (double *)malloc(NMAXCIRCLES*sizeof(double));
        cqangle = (double *)malloc(NMAXCIRCLES*sizeof(double));
        cpangle = (double *)malloc(NMAXCIRCLES*sizeof(double));
    }
    
    if (FILL_OBSTACLE_TRIANGLES)
    {
        otriangle = (t_otriangle *)malloc(NMAX_TRIANGLES_PER_OBSTACLE*NMAXOBSTACLES*sizeof(t_otriangle));
        ofacet = (t_ofacet *)malloc(NMAXOBSTACLES*sizeof(t_ofacet));
    }
    
    if (REACTION_DIFFUSION) 
    {
        collisions = (t_collision *)malloc(2*NMAXCOLLISIONS*sizeof(t_collision));
        for (i=0; i<2*NMAXCOLLISIONS; i++) collisions[i].time = 0;
    }
    
    if (ADD_POTENTIAL_SPHERE)
    {
        if (SPHERE_POTENTIAL == SPP_WELLS)
        {
            wells = (t_absorber *)malloc(2*NMAX_ABSORBERS*sizeof(t_absorber));
            nwells = init_absorbers(wells, SPHERE_POT_PATTERN, POT_SPHERE_RADIUS);
        }
        init_potential_sphere(wsphere, wells);
    }
    
    if (ADD_ABSORBERS)
    {
        absorber = (t_absorber *)malloc(2*NMAX_ABSORBERS*sizeof(t_absorber));
        nabsorbers = init_absorbers(absorber, ABSORBER_PATTERN, ABSORBER_R); 
        if (DRAW_SPHERE) draw_absorbers_sphere(absorber, wsphere); 
    }
    
    if (SAVE_TIME_SERIES) 
    {
        lj_time_series = fopen("lj_time_series.dat", "w");
        lj_final_position = fopen("lj_final_position.dat", "w");
    }
    
    lj_log = fopen("lj_logfile.txt", "w");
    
    if (ADD_FIXED_OBSTACLES) init_obstacle_config(obstacle, otriangle, ofacet);
    if (ADD_FIXED_SEGMENTS) 
    {
        init_segment_config(segment, conveyor_belt);
        if (DRAW_SPHERE) draw_segments_sphere(segment, wsphere);
    }
    
    if ((MOVE_SEGMENT_GROUPS)&&(ADD_FIXED_SEGMENTS)) 
    {
        for (i=0; i<ngroups; i++) init_segment_group(segment, i, segment_group);
        group_speeds = (t_group_data *)malloc(ngroups*(INITIAL_TIME + NSTEPS)*sizeof(t_group_data));
    }
    
    /* test temperature schedule */
//     for (i=0; i<INITIAL_TIME + NSTEPS; i++)
//         fprintf(lj_log, "T(%i) = %.3lg\n", i, 1.0/temperature_schedule(i));
    
    /* initialise array of trig functions to speed up drawing particles */
    init_angles();
    
    /* initialise positions and radii of circles */
    init_particle_config(particle);
    
    /* add some particles, beta */
    if (ADD_INITIAL_PARTICLES) 
    {
        add_particle_config(particle, INITXMIN - 0.5, INITXMAX + 0.5, INITYMAX + 0.1, YMAX-0.1, NGRIDX*5/4, 3, 0, MU);
        add_particle_config(particle, INITXMIN - 0.5, INITXMAX + 0.5, YMIN + 0.1, INITYMIN-0.1, NGRIDX*5/4, 3, 0, MU);
    }
    
    init_hashgrid(hashgrid);
    
    xshift = OBSTACLE_XMIN;
    speed_ratio = (double)(25*NVID)*DT_PARTICLE;
    
    if (RECORD_PRESSURES) for (i=0; i<N_PRESSURES; i++) pressure[i] = 0.0;
    if (PLOT_SPEEDS) obstacle_speeds = (double *)malloc(2*ngroups*(INITIAL_TIME + NSTEPS)*sizeof(double));
    if (PLOT_PARTICLE_NUMBER) 
        particle_numbers = (int *)malloc((NSTEPS+1)*(RD_TYPES+1)*sizeof(int));
    if (PLOT_CURRENTS) 
        currents = (double *)malloc((INITIAL_TIME + NSTEPS)*sizeof(double));
    
    
    printf("Initializing configuration\n");

    params.nactive = initialize_configuration(particle, hashgrid, obstacle, px, py, pangle, tracer_n, segment, molecule);
    
    /* TEST - correcting bug */
//     if (PAIRING_TYPE == POLY_PLUSMINUS)
//         for (i=0; i<NMAXCIRCLES; i++)
//             if (particle[i].charge != 0.0) particle[i].radius = MU_C;
    
    printf("%i active particles\n", params.nactive);
    printf("%i tracers\n", n_tracers);
    
    if (CLUSTER_PARTICLES) init_cluster_config(particle, cluster);
     
//     xi = 0.0;
    
//     for (i=0; i<ncircles; i++)
//     {
//         printf("Particle %i at (%.3f, %.3f) of energy %.3f\n", i, particle[i].xc, particle[i].yc, particle[i].energy);
//     }
//     sleep(1);
        
    update_hashgrid(particle, obstacle, hashgrid, 1);
    printf("Updated hashgrid\n");
    compute_relative_positions(particle, hashgrid);
    printf("Computed relative positions\n");
    blank();
//     glColor3f(0.0, 0.0, 0.0);

    glutSwapBuffers();
    
    sleep(SLEEP1);

    for (i=0; i<=INITIAL_TIME + NSTEPS; i++)
    {
        /* TEST */
//         if (i >= 2000) exit(0);
        
        frame_time++;
        printf("Computing frame %d\n",i);
                
        if (INCREASE_KREPEL) params.krepel = repel_schedule(i);
        if (INCREASE_BETA) params.beta = temperature_schedule(i);  
        if ((INCREASE_E)||(OSCILLATE_E)) params.efield = efield_schedule(i);
        else params.efield = EFIELD;
        if (INCREASE_B) params.bfield = bfield_schedule(i);
        else params.bfield = BFIELD;
        if (CHANGE_OMEGA_SPHERE) params.omega_sphere = omega_sphere_schedule(i);
        else params.omega_sphere = OMEGA_SPHERE;
        if ((PARTIAL_THERMO_COUPLING)&&(PARTIAL_THERMO_REGION == TH_RING_EXPAND))
            params.thermo_radius = PARTIAL_THERMO_RIN + (double)i/(double)NSTEPS*(PARTIAL_THERMO_RFIN - PARTIAL_THERMO_RIN);
        if (DECREASE_CONTAINER_SIZE) 
        {
            params.xmincontainer = container_size_schedule(i);
            if (SYMMETRIC_DECREASE) params.xmaxcontainer = -container_size_schedule(i);
        }
        if ((ROTATE_BOUNDARY)&&(!SMOOTH_ROTATION)) rotate_segments(segment, rotation_schedule(i));
        if (VARY_THERMOSTAT) 
        {
            thermostat_on = thermostat_schedule(i);
            printf("Termostat: %i\n", thermostat_on);
        }
        
        if (ROTATE_VIEW) 
        {
            viewpoint_schedule(i - INITIAL_TIME);
            reset_view = 1;
        }
        
         
        /* deactivate some segments */
        if ((ADD_FIXED_SEGMENTS)&&(DEACTIVATE_SEGMENT)&&(i == INITIAL_TIME + SEGMENT_DEACTIVATION_TIME + 1))
            for (j=0; j<nsegments; j++) if (segment[j].inactivate) segment[j].active = 0;
            
        /* recolor particles in case if P_INITIAL_POS color code */
        if ((i <= INITIAL_TIME-1)&&(i%10 == 0)&&((PLOT == P_INITIAL_POS)||(PLOT_B == P_INITIAL_POS)))
        {
            printf("Recoloring particles\n"); 
            xmin = particle[0].xc;
            xmax = particle[0].xc;
            ymin = particle[0].yc;
            ymax = particle[0].yc;
            for (j=1; j<ncircles; j++) if (particle[j].active)
            {
                if (particle[j].xc < xmin) xmin = particle[j].xc;
                if (particle[j].xc > xmax) xmax = particle[j].xc;
                if (particle[j].yc < ymin) ymin = particle[j].yc;
                if (particle[j].yc > ymax) ymax = particle[j].yc;
            }
            for (j=0; j<ncircles; j++) if (particle[j].active)
                switch (INITIAL_POS_TYPE) {
                    case (IP_X):
                    {
                        particle[j].color_hue = 360.0*(particle[j].xc - xmin)/(xmax - xmin);
                        break;
                    }
                    case (IP_Y):
                    {
                        particle[j].color_hue = 360.0*(particle[j].yc - ymin)/(ymax - ymin);
                        break;
                    }
                }
//                 particle[j].color_hue = 360.0*(particle[j].yc - ymin)/(ymax - ymin);
        }
	
	blank();
        
        params.fboundary = 0.0;
        pleft = 0.0;
        pright = 0.0;
        if (RECORD_PRESSURES) for (j=0; j<N_PRESSURES; j++) pressure[j] = 0.0;
        
        
//         printf("evolving particles\n");
        for(n=0; n<NVID; n++)
        {
            if (MOVE_OBSTACLE) 
            {
                params.xmincontainer = obstacle_schedule_smooth(i, n);
                xshift = params.xmincontainer;
            }
            if ((ROTATE_BOUNDARY)&&(SMOOTH_ROTATION)) 
                rotate_segments(segment, rotation_schedule_smooth(i,n));
            if (ROTATE_BOUNDARY) 
            {
                params.omega = angular_speed;
                params.angle = rotation_schedule_smooth(i,n);
            }
            if ((DECREASE_CONTAINER_SIZE)&&(SMOOTH_CONTAINER_DECREASE))
            {
                params.xmincontainer = container_size_schedule_smooth(i, n);
                if (SYMMETRIC_DECREASE) params.xmaxcontainer = -container_size_schedule_smooth(i, n);
            }
        
            
            if (INCREASE_GRAVITY) params.gravity = gravity_schedule(i,n); 
            if (SPHERE_GRAVITY > 0) params.g_angle = g_angle_schedule(i,n);
            if ((BOUNDARY_COND == BC_RECTANGLE_WALL)&&(i < INITIAL_TIME + WALL_TIME)) wall = 1;
            else wall = 0;
            
            if ((MOVE_BOUNDARY)||(MOVE_SEGMENT_GROUPS)||(PRINT_SEGMENTS_FORCE)) for (j=0; j<nsegments; j++)
            {
                segment[j].fx = 0.0;
                segment[j].fy = 0.0;
                segment[j].torque = 0.0;
            }
            compute_relative_positions(particle, hashgrid);
            update_hashgrid(particle, obstacle, hashgrid, 0);
            
            
            /* compute forces on particles */
            reset_obs = 1;
            for (j=0; j<ncircles; j++) if (particle[j].active)
            {
                particle[j].fx = 0.0;
                particle[j].fy = 0.0;
                particle[j].torque = 0.0;
                
                /* compute force from other particles */
                compute_particle_force(j, params.krepel, particle, hashgrid);
                
                /* take care of boundary conditions */
                params.fboundary += compute_boundary_force(j, particle, obstacle, segment, params.xmincontainer, params.xmaxcontainer, &pleft, &pright, pressure, wall, params.krepel, reset_obs);
                reset_obs = 0;
                
                /* align velocities in case of Vicsek models */
//                 if (VICSEK_INT) 
                if ((VICSEK_INT)&&(!particle[j].close_to_boundary))
                {
                    if (SPHERE) speed = module2(particle[j].vx*sin(particle[j].yc),particle[j].vy);
                    else speed = module2(particle[j].vx,particle[j].vy);
                    if ((VICSEK_VMIN > 0.0)&&(speed < VICSEK_VMIN)) speed = VICSEK_VMIN;
                    if ((INTERACTION == I_VICSEK_SHARK)&&(particle[j].type == 2)) speed *= 1.75;
                    if (speed > VICSEK_VMAX) speed = 0.5*(speed + VICSEK_VMAX);
                    if (SPHERE) particle[j].vx = speed*cos(particle[j].angle)/(sin(particle[j].yc) + SIN_THETA_REG);
                    else particle[j].vx = speed*cos(particle[j].angle);
                    particle[j].vy = speed*sin(particle[j].angle);
                                        
                    if (SPHERE) speed = module2(px[j]*sin(particle[j].yc),py[j]);
                    else speed = module2(px[j],py[j]);
                    if ((VICSEK_VMIN > 0.0)&&(speed < VICSEK_VMIN)) speed = VICSEK_VMIN;
                    if ((INTERACTION == I_VICSEK_SHARK)&&(particle[j].type == 2)) speed *= 1.75;
                    if (speed > VICSEK_VMAX) speed = 0.5*(speed + VICSEK_VMAX);
                    if (SPHERE) px[j] = speed*cos(particle[j].angle)/(sin(particle[j].yc) + SIN_THETA_REG);
                    else px[j] = speed*cos(particle[j].angle);
                    py[j] = speed*sin(particle[j].angle);
                }

                /* TEST - adjust angles */
                if ((REACTION_DIFFUSION)&&(RD_REACTION == CHEM_AGGREGATION_NNEIGH))
                {
//                     if (particle[j].npartners >= 1)
//                     {
//                         angle = 0.0;
//                         theta = 0.99;
//                         for (p=0; p<particle[j].npartners; p++)
//                             angle += particle[particle[j].partner[p]].angle;
//                         angle *= 1.0/(double)particle[j].npartners;
// //                         particle[j].angle = theta*particle[j].angle - (1.0 - theta)*angle;
//                         for (p=0; p<particle[j].npartners; p++)
//                         {
//                             k = particle[j].partner[p];
//                             particle[k].angle = theta*particle[k].angle + (1.0 - theta)*angle;
//                         }
//                     }
                    if (particle[j].npartners >= 1)
                    {
                        x = 0.0;
                        y = 0.0;
                        for (p=0; p<particle[j].npartners; p++)
                        {
                            x += particle[particle[j].partner[p]].xc;
                            y += particle[particle[j].partner[p]].yc;
                        }
                        angle = argument(x, y);
                        particle[i].angle = angle;
                        for (p=0; p<particle[j].npartners; p++)
                        {
                            k = particle[j].partner[p];
                            particle[k].angle = -angle;
                        }
                    }
                }
                /* TEST: average angles for clustered polygons */
//                 if ((REACTION_DIFFUSION)&&(RD_REACTION == CHEM_POLYGON_AGGREGATION))
//                 {
//                     np = particle[j].npartners;
//                     alpha = DPI/(double)NPOLY;
//                     if (np >= 2)
//                     {
//                         angle = particle[j].angle;
//                         while (angle > alpha) angle -= alpha;
//                         sum = angle;
//                         for (p=0; p<np; p++)
//                         {
//                             angle =  particle[particle[j].partner[p]].angle;
//                             while (angle > alpha) angle -= alpha;
//                             sum += angle;
//                         }
//                         sum *= 1.0/(double)(np+1);
//                         particle[j].angle =  sum;
//                         for (p=0; p<np; p++)
//                             particle[particle[j].partner[p]].angle = sum;
//                     }
//                     
//                 }
                
                /* add gravity */
                if (SPHERE_GRAVITY == SG_POLAR)
                {
                    particle[j].fx += params.gravity*sin(params.g_angle)*sin(particle[j].xc)/particle[j].mass_inv;
                    particle[j].fy -= params.gravity*sin(params.g_angle)*cos(particle[j].xc)*cos(particle[j].yc)/particle[j].mass_inv;
                    particle[j].fy -= params.gravity*cos(params.g_angle)*sin(particle[j].yc)/particle[j].mass_inv;
                }
                else if (SPHERE_GRAVITY == SG_EQUATOR)
                {
                    particle[j].fx += params.gravity*sin(params.g_angle - particle[j].xc)/particle[j].mass_inv;
                    particle[j].fy += params.gravity*cos(params.g_angle - particle[j].xc)*cos(particle[j].yc)/particle[j].mass_inv;
                }
                else if (INCREASE_GRAVITY) 
                {
                    if (CIRCULAR_GRAVITY)
                    {
                        particle[j].fx -= params.gravity*particle[j].xc/particle[j].mass_inv;
                        particle[j].fy -= params.gravity*particle[j].yc/particle[j].mass_inv;
                    }
                    else 
                    {
                        if (GRAVITY > 0.0) 
                            particle[j].fy -= params.gravity/particle[j].mass_inv;
                        else particle[j].fx += params.gravity/particle[j].mass_inv;
                    }
                }
                else if (CIRCULAR_GRAVITY)
                {
                    particle[j].fx -= GRAVITY*particle[j].xc/particle[j].mass_inv;
                    particle[j].fy -= GRAVITY*particle[j].yc/particle[j].mass_inv;
                }
                else 
                {
                    particle[j].fy -= GRAVITY/particle[j].mass_inv;
                    particle[j].fx += GRAVITY_X/particle[j].mass_inv;
                }
                
                /* add electric force */
                if (ADD_EFIELD) 
                {
                    if ((INCREASE_E)||(OSCILLATE_E)) 
                    {
                        if (SPHERE) /* zero E field at poles */
                            particle[j].fx += params.efield*particle[j].charge*sin(particle[j].yc);
                        else particle[j].fx += params.efield*particle[j].charge;
                    }
                    else 
                    {
                        efield = EFIELD;
                        efieldy = EFIELD_Y;
                        if (EFIELD_REGION != EF_CONST)
                        {
                            efield *= (double)partial_efield(particle[j].xc, particle[j].yc); 
                            efieldy *= (double)partial_efield(particle[j].xc, particle[j].yc); 
                        }
                        if (SPHERE) /* zero E field at poles */
                            particle[j].fx += efield*particle[j].charge*sin(particle[j].yc);
                        else particle[j].fx += efield*particle[j].charge;                            
                        particle[j].fy += efieldy*particle[j].charge;
                    }
                }
                
                /* add magnetic force */
                if (ADD_BFIELD)
                {
                    bfield = params.bfield;
                    if (BFIELD_REGION != BF_CONST) 
                        bfield *= (double)partial_bfield(particle[j].xc, particle[j].yc);
                    particle[j].fx += bfield*particle[j].charge*particle[j].vy*particle[j].mass_inv;
                    particle[j].fy -= bfield*particle[j].charge*particle[j].vx*particle[j].mass_inv;
                }
                
                /* add wind force */
                if ((ADD_WIND)&&(particle[j].yc > WIND_YMIN))
                {
                    particle[j].fx += WIND_FORCE*particle[j].radius*particle[j].mass_inv;
                }
                
                if ((SPHERE)&&(ROTATE_SPHERE))
                {
                    /* centrifugal force */ 
                    sincos = cos(particle[j].yc)*sin(particle[j].yc);
                    mass = 1.0/particle[j].mass_inv;
                    particle[j].fy += params.omega_sphere*params.omega_sphere*sincos*mass;
                    /* Coriolis force */
                    particle[j].fx += 2.0*params.omega_sphere*cos(particle[j].yc)*particle[j].vy*mass;
                    particle[j].fy += 2.0*params.omega_sphere*sincos*particle[j].vx*mass;
                }
                
                /* add potential force on sphere */
                if ((SPHERE)&&(ADD_POTENTIAL_SPHERE))
                {
                    i0 = (int)(particle[j].xc*dphi_inv);
                    j0 = (int)(particle[j].yc*dtheta_inv);
//                     printf("(fx, fy) = (%.3lg, %.3lg)\n", POT_SPHERE_STRENGTH*wsphere[i0+NY_SPHERE+j0].nablax, POT_SPHERE_STRENGTH*wsphere[i0+NY_SPHERE+j0].nablay);
                    particle[j].fx -= POT_SPHERE_STRENGTH*wsphere[i0*NY_SPHERE+j0].nablax;
                    particle[j].fy -= POT_SPHERE_STRENGTH*wsphere[i0*NY_SPHERE+j0].nablay;
                }
                
                if (FLOOR_FORCE)
                {
                    if (particle[j].fx > FMAX) particle[j].fx = FMAX;
                    if (particle[j].fx < -FMAX) particle[j].fx = -FMAX;
                    if (particle[j].fy > FMAX) particle[j].fy = FMAX;
                    if (particle[j].fy < -FMAX) particle[j].fy = -FMAX;
                    if (particle[j].torque > FMAX) particle[j].torque = FMAX;
                    if (particle[j].torque < -FMAX) particle[j].torque = -FMAX;
                }
            }
            
            /* compute force and torque on clusters */
            if (CLUSTER_PARTICLES) compute_cluster_force(cluster, particle);
            
            /* timestep of thermostat algorithm */
            if (CLUSTER_PARTICLES) 
            {
                totalenergy = evolve_clusters(particle, cluster, molecule, obstacle, hashgrid, cqx, cqy, cqangle, cpx, cpy, cpangle, px, py, params.beta, &params.nactive, &nsuccess, &nmove, &ncoupled, i < INITIAL_TIME, n == 0);
                
                /* FIXME: update particle data */
                for (j=0; j<ncircles; j++)
                    particle[j].emean = cluster[particle[j].cluster].emean;
            }
            else 
                totalenergy = evolve_particles(particle, obstacle, hashgrid, qx, qy, qangle, px, py, pangle, params.beta, &params.nactive, &nsuccess, &nmove, &ncoupled, i < INITIAL_TIME);
                        
            /* repair clusters */
            if ((CLUSTER_PARTICLES)&&(REPAIR_CLUSTERS)) for (cl=0; cl<ncircles; cl++) 
                if ((cluster[cl].active)&&(cluster[cl].nparticles >= 2))
                    repair_cluster(cl, particle, cluster, 1000/NVID, 1);
            
            
            /* evolution of lid coordinate */
            if (BOUNDARY_COND == BC_RECTANGLE_LID) evolve_lid(params.fboundary);
            if (BOUNDARY_COND == BC_RECTANGLE_WALL) 
            {
                if (i < INITIAL_TIME + WALL_TIME) evolve_wall(params.fboundary);
                else xwall = 0.0;
            }
            if ((MOVE_BOUNDARY)&&(i > OBSTACLE_INITIAL_TIME)) evolve_segments(segment, i);
            
            if (ADD_CONVEYOR_FORCE) for (belt = 0; belt < nbelts; belt++) 
                conveyor_belt[belt].position += conveyor_belt[belt].speed*DT_PARTICLE;
            
            if (MOVE_CONVEYOR_BELT) 
                update_conveyor_belts(segment, conveyor_belt);
            
            if (ROTATE_OBSTACLES) for (obs = 0; obs < nobstacles; obs++) 
            {
                /* TEST */
                obstacle[obs].omega = obstacle[obs].omega0*(1.0 + 0.5*cos(i*DPI/200.0));
                obstacle[obs].angle -= obstacle[obs].omega*DT_PARTICLE;
                if ((RATTLE_OBSTACLES)&&(obstacle[obs].oscillate))
                {
                    theta = obstacle[obs].phase + DPI*(double)i/(double)obstacle[obs].period;
                    obstacle[obs].xc = obstacle[obs].xc0 + obstacle[obs].amplitude*cos(theta);
                    obstacle[obs].yc = obstacle[obs].yc0 + obstacle[obs].amplitude*sin(theta);
                }
            }
            
            if (OSCILLATE_OBSTACLES) evolve_obstacles(obstacle);
            
            if ((MOVE_SEGMENT_GROUPS)&&(i > INITIAL_TIME + SEGMENT_DEACTIVATION_TIME)) evolve_segment_groups(segment, i, segment_group);
            
            /* update tracer particle trajectory */
            if ((TRACER_PARTICLE)&&(i > INITIAL_TIME)&&(n%(NVID/TRACER_STEPS)==0)) 
            {
                for (j=0; j<n_tracers; j++)
                {
                    trajectory[j*TRAJECTORY_LENGTH*TRACER_STEPS + traj_position].xc = particle[tracer_n[j]].xc;
                    trajectory[j*TRAJECTORY_LENGTH*TRACER_STEPS + traj_position].yc = particle[tracer_n[j]].yc;
                }
                traj_position++;
                if (traj_position >= TRAJECTORY_LENGTH*TRACER_STEPS) traj_position = 0;
                traj_length++;
                if (traj_length >= TRAJECTORY_LENGTH*TRACER_STEPS) 
                    traj_length = TRAJECTORY_LENGTH*TRACER_STEPS - 1;
            }
        } /* end of for (n=0; n<NVID; n++) */
        
        /* absorb particles */
        if (ADD_ABSORBERS)
        {
            for (j=0; j<ncircles; j++) if (particle[j].active)
                for (k=0; k<nabsorbers; k++)
                {
                    if (SPHERE) dist = dist_sphere(particle[j].xc, particle[j].yc, absorber[k].xc, absorber[k].yc);
                    else dist = module2(particle[j].xc - absorber[k].xc, particle[j].yc - absorber[k].yc);
                    if (dist < absorber[k].radius) 
                    {
                        particle[j].active = 0;
                        params.nabsorbed++;
                    }
                }
        }
        
        if (TRACK_PARTICLE)
        {
            if (i < TRACK_INITIAL_TIME)
            {
                track_x0 = particle[TRACKED_PARTICLE].xc;
                track_y0 = particle[TRACKED_PARTICLE].yc;
            }
            else
            {
                xtrack *= 0.9;
                ytrack *= 0.9;
                xtrack += 0.1*(particle[TRACKED_PARTICLE].xc - track_x0);
                ytrack += 0.1*(particle[TRACKED_PARTICLE].yc - track_y0);
            }
            printf("(xtrack, ytrack) = (%.3lg, %.3lg)\n", xtrack, ytrack); 
        }
        
        /* TEST */
//         for (j=0; j<ncircles; j++)
//             {
//                 if (particle[j].active) 
//                     printf("Particle %i: (x,y) = (%.3lg, %.3lg), F = (%.3lg, %.3lg)\n", j, particle[j].xc, particle[j].yc, particle[j].fx, particle[j].fy); 
//                 if (cluster[j].active) 
//                     printf("Cluster %i: (x,y) = (%.3lg, %.3lg), F = (%.3lg, %.3lg)\n", j, cluster[j].xg, cluster[j].yg, cluster[j].fx, cluster[j].fy); 
//             }
//             sleep(1);
        
        if ((i>INITIAL_TIME)&&(SAVE_TIME_SERIES))
        {
            n_total_active = 0;
            for (j=0; j<ncircles; j++) if (particle[j].active) n_total_active++;
            fprintf(lj_time_series, "%i\n", n_total_active);
            for (j=0; j<ncircles; j++) if (particle[j].active)
            {
                fprintf(lj_time_series, "%.4f\n", particle[j].xc);
                fprintf(lj_time_series, "%.4f\n", particle[j].yc);
            }
        }

//         printf("evolved particles\n");

        if (PLOT_SPEEDS) /* record speeds of segments */
        {
            gshift = INITIAL_TIME + NSTEPS;
            if (MOVE_SEGMENT_GROUPS) for (group = 1; group < ngroups; group++)
            {
                group_speeds[(group-1)*gshift + i].xc = segment_group[group].xc;
                group_speeds[(group-1)*gshift + i].yc = segment_group[group].yc;
                group_speeds[(group-1)*gshift + i].vx = segment_group[group].vx*speed_ratio;
                group_speeds[(group-1)*gshift + i].vy = segment_group[group].vy*speed_ratio;
                group_speeds[(group-1)*gshift + i].omega = segment_group[group].omega*speed_ratio;
            }
            else
            {
                obstacle_speeds[i] = vysegments[0];
                obstacle_speeds[INITIAL_TIME + NSTEPS + i] = vysegments[1];
            }
        }
        
        if (MOVE_BOUNDARY) 
            printf("segment[%i]: (fx, fy) = (%.3lg, %.3lg), torque = %.3lg)\n", i, fx, fy, torque);
        
        if (MOVE_SEGMENT_GROUPS) for (group=1; group<ngroups; group++)
            printf("segments position [%i] (%.3lg, %.3lg) angle %.3lg\n speed (%.3lg, %.3lg) omega %.3lg\n", 
                   group, segment_group[group].xc, segment_group[group].yc, segment_group[group].angle, segment_group[group].vx, segment_group[group].vy, segment_group[group].omega);
        
//         if ((PARTIAL_THERMO_COUPLING)) 
        if ((PARTIAL_THERMO_COUPLING)&&(i>N_T_AVERAGE)) 
        {
            nthermo = partial_thermostat_coupling(particle, xshift + PARTIAL_THERMO_SHIFT, segment, params);
            printf("%i particles coupled to thermostat out of %i active\n", nthermo, params.nactive);
            params.mean_energy = compute_mean_energy(particle);
        }
        else params.mean_energy = totalenergy/(double)ncircles;
        
        if (CENTER_PX) center_momentum(px);
        if (CENTER_PY) center_momentum(py);
        if (CENTER_PANGLE) center_momentum(pangle);
        if (FLOOR_OMEGA) floor = floor_momentum(pangle);
            
//         printf("pressure left %.5lg, pressure right %.5lg\n", pleft, pright);
//         for (j=0; j<N_PRESSURES; j++) printf("pressure[%i] = %.5lg\n", j, pressure[j]);
        
        /* reset angular values to [0, 2 Pi) */
        if (ROTATION) for (j=0; j<ncircles; j++) 
        {
            while (particle[j].angle > DPI) particle[j].angle -= DPI;
            while (particle[j].angle < 0.0) particle[j].angle += DPI;
        }
        
        /* update tracer particle trajectory */
//         if ((TRACER_PARTICLE)&&(i > INITIAL_TIME)) 
//         {
//             for (j=0; j<n_tracers; j++)
//             {
//                 trajectory[j*TRAJECTORY_LENGTH + traj_position].xc = particle[tracer_n[j]].xc;
//                 trajectory[j*TRAJECTORY_LENGTH + traj_position].yc = particle[tracer_n[j]].yc;
//             }
//             traj_position++;
//             if (traj_position >= TRAJECTORY_LENGTH) traj_position = 0;
//             traj_length++;
//             if (traj_length >= TRAJECTORY_LENGTH) traj_length = TRAJECTORY_LENGTH - 1;
// //             for (j=0; j<traj_length; j++)
// //                 printf("Trajectory[%i] = (%.3lg, %.3lg)\n", j, trajectory[j].xc, trajectory[j].yc);
//         }
                
        printf("Mean kinetic energy: %.3f\n", totalenergy/(double)ncircles); 
        printf("Kinetic energy by coupled particle: %.3f\n",  totalenergy/(double)ncoupled);
        
//         if ((FLOOR_ENERGY)&&(totalenergy > (double)ncoupled*EMAX))
//         {
//             printf("Flooring total energy\n"); 
//             vratio = sqrt((double)ncoupled*EMAX/totalenergy);
//             for (p=0; p<ncircles; p++)
//             {
//                 particle[p].vx *= vratio;
//                 particle[p].vy *= vratio;
//                 px[p] *= vratio;
//                 py[p] *= vratio;
//             }
//         }
        
        if ((!THERMOSTAT)&&(LIMIT_ENERGY))
        {
            if (cum_etot > 0.0)
            {
                emean = cum_etot/(double)(i+1);
                if (totalenergy > 10.0*emean)
                {
                    reset_energy(particle, px, py, totalenergy, emean);
                    totalenergy = 0.0;
                    for (j=0; j<ncircles; j++) if (particle[j].active) 
                        totalenergy += particle[i].energy;
                    printf("Reset mean kinetic energy: %.3f\n", totalenergy/(double)ncircles);
                }
            }
            printf("Emean: %.3f\n", emean/(double)ncircles);
            cum_etot += totalenergy;
        }
        
        printf("1\n");
        printf("Boundary force: %.3f\n", params.fboundary/(double)(ncircles*NVID)); 
        if (RESAMPLE_Y) printf("%i succesful moves out of %i trials\n", nsuccess, nmove);
        if (INCREASE_GRAVITY) printf("Gravity: %.3f\n", params.gravity);
        
        if ((RECOUPLE_OBSTACLES)&&(i%OBSTACLE_RECOUPLE_TIME == 0))
            switch (OBSTACLE_RECOUPLE_TYPE) {
                case (OR_FIXED_DIST):
                {
                    n_ofacets = init_obstacle_coupling(obstacle, otriangle, ofacet);
                    break;
                }
                case (OR_BREAK_MAX):
                {
                    n_ofacets = reset_obstacle_coupling(obstacle, otriangle, ofacet);
                    break;
                }
            }
               
        total_neighbours = 0;
        min_nb = 100;
        max_nb = 0;
        for (j=0; j<ncircles; j++) if (particle[j].active)
        {
            total_neighbours += particle[j].neighb;
            if (particle[j].neighb > max_nb) max_nb = particle[j].neighb; 
            if (particle[j].neighb < min_nb) min_nb = particle[j].neighb; 
        }
//         printf("Mean number of neighbours: %.3f\n", (double)total_neighbours/(double)ncircles); 
//         printf("Min number of neighbours: %i\n", min_nb); 
//         printf("Max number of neighbours: %i\n", max_nb); 
        
        blank();
        /* case of reaction-diffusion equation */
        if ((i > INITIAL_TIME)&&(REACTION_DIFFUSION)&&(i < REACTION_MAX_TIME)) 
        {
            ncollisions = update_types(particle, molecule, cluster, collisions, ncollisions, particle_numbers, i - INITIAL_TIME - 1,  &delta_energy, tracer_n);
            if (EXOTHERMIC) params.beta *= 1.0/(1.0 + delta_energy/totalenergy);
            params.nactive = 0;
            for (j=0; j<ncircles; j++) if (particle[j].active)
            {
                params.nactive++;
                qx[j] = particle[j].xc;
                qy[j] = particle[j].yc;
                px[j] = particle[j].vx;
                py[j] = particle[j].vy;
            }
//             draw_collisions(collisions, ncollisions);
        }
        
        /* case of varying type proportion */
        if (CHANGE_TYPES) 
        {
            if (i < PROP_TINITIAL) t = 0.0;
            else if (i > NSTEPS - PROP_TFINAL) t = 1.0;
            else t = (double)(i - PROP_TINITIAL)/(double)(NSTEPS - PROP_TINITIAL - PROP_TFINAL);
            params.prop = PROP_MIN*(1.0-t) + PROP_MAX*t;
            change_type_proportion(particle, params.prop);
        }
 
//         if (TRACER_PARTICLE) draw_trajectory(trajectory, traj_position, traj_length, particle, cluster, tracer_n, PLOT);
//         draw_particles(particle, cluster, PLOT, params.beta, collisions, ncollisions, BG_COLOR, hashgrid, params);
//         draw_container(params.xmincontainer, params.xmaxcontainer, obstacle, segment, conveyor_belt, wall);
        
        /* add a particle */
        if ((ADD_PARTICLES)&&(i > ADD_TIME)&&((i - INITIAL_TIME - ADD_TIME)%ADD_PERIOD == 1)&&(i - INITIAL_TIME < NSTEPS - FINAL_NOADD_PERIOD))
        {
            /* add enzymes */
            if ((REACTION_DIFFUSION)&&((RD_REACTION == CHEM_DNA_ENZYME)||(RD_REACTION == CHEM_DNA_ENZYME_REPAIR)))
            {
                for (k=0; k<N_ADD_PARTICLES; k++)
                    nadd_particle = add_particles(particle, px, py, nadd_particle, 7, molecule, tracer_n, i);
            }
            else for (k=0; k<N_ADD_PARTICLES; k++)
                nadd_particle = add_particles(particle, px, py, nadd_particle, ADD_TYPE, molecule, tracer_n, i);
//             params.nactive = nadd_particle;
            if (PAIR_PARTICLES) init_molecule_data(particle, molecule);
            params.nactive = 0;
            for (j=0; j<ncircles; j++) if (particle[j].active) 
            {
                params.nactive++;
                pangle[j] = particle[j].omega;
            }
        }
        
        /* remove a particle */
        if ((REMOVE_PARTICLES)&&(i > ADD_TIME)&&((i - INITIAL_TIME - ADD_TIME)%ADD_PERIOD == 1)&&(i - INITIAL_TIME < NSTEPS - FINAL_NOADD_PERIOD))
        {
            remove_particles(particle); 
        }
        
        /* change particle radius */
        if (CHANGE_RADIUS)
        {
            radius_ratio = radius_schedule(i+1)/radius_schedule(i);
            printf("Particle radius factor %.5lg\t", radius_schedule(i+1));
            for (j=0; j<ncircles; j++) particle[j].radius *= radius_ratio;
            printf("Particle 0 radius %.5lg\n", particle[0].radius);
            params.radius *= radius_ratio; 
        }
        
        /* compute force on segments */
        if (PRINT_SEGMENTS_FORCE) compute_segments_force(&params, segment);
        
        update_hashgrid(particle, obstacle, hashgrid, 1);
                
        if ((i > INITIAL_TIME + WALL_TIME)&&(PRINT_ENTROPY)) 
        {
            compute_entropy(particle, entropy);
            printf("Entropy 1 = %.5lg, Entropy 2 = %.5lg\n", entropy[0], entropy[1]);
            print_entropy(entropy);
        }
        
        if (PRINT_CURRENT) 
        {
            params.current = compute_current(particle); 
            if (PLOT_CURRENTS) currents[i] = params.current; 
        }
        
        /* these should be moved to draw_frame */
        if (PRINT_SEGMENTS_SPEEDS)
        {
            if (MOVE_BOUNDARY) print_segments_speeds(vxsegments, vysegments);
            else print_segment_group_speeds(segment_group);
        }
        
        if ((i > INITIAL_TIME)&&(PLOT_PARTICLE_NUMBER))
            count_particle_number(particle, particle_numbers, i - INITIAL_TIME);
        
        /* compute Voronoi cells */
        if (DRAW_VORONOI_CELLS)
        {
            nvpoints = compute_voronoi_cells(particle, ncircles, vpoint, vertex, vcell, vedge, &voronoi_error, &nvertices);
            if ((voronoi_error)&&(i >= INITIAL_TIME))
            {
                voronoi_error_table[nverrors] = i+1-INITIAL_TIME;
                nverrors++;
            }
        }
        
        draw_frame(i, PLOT, BG_COLOR, ncollisions, traj_position, traj_length, 
        wall, pressure, pleft, pright, currents, particle_numbers, 1, params, particle, cluster, 
        collisions, hashgrid, trajectory, obstacle, segment, group_speeds, segment_group, conveyor_belt, tracer_n, otriangle, ofacet, wsphere, absorber, vcell, nvpoints, nvertices);
        
	if (!((NO_EXTRA_BUFFER_SWAP)&&(MOVIE))) glutSwapBuffers();

	if (MOVIE)
        {
            if (i >= INITIAL_TIME) 
            {
                if ((TIME_LAPSE)&&(TIME_LAPSE_FIRST))
                {
                    if ((TIME_LAPSE)&&((i - INITIAL_TIME)%TIME_LAPSE_FACTOR == 0)&&(!DOUBLE_MOVIE))
                    {
                        save_frame_lj();
                    }
                    save_frame_lj_counter(NSTEPS/TIME_LAPSE_FACTOR + MID_FRAMES + i - INITIAL_TIME);
                }
                else
                {
                    save_frame_lj();
                    if ((TIME_LAPSE)&&((i - INITIAL_TIME)%TIME_LAPSE_FACTOR == 0)&&(!DOUBLE_MOVIE))
                    {
                        save_frame_lj_counter(NSTEPS + END_FRAMES + (i - INITIAL_TIME)/TIME_LAPSE_FACTOR);
                    }
                }
            }
            else printf("Initial phase time %i of %i\n", i, INITIAL_TIME);
            
            
            if ((i >= INITIAL_TIME)&&(DOUBLE_MOVIE))
            {
                draw_frame(i, PLOT_B, BG_COLOR_B, ncollisions, traj_position, traj_length, 
                wall, pressure, pleft, pright, currents, particle_numbers, 0, params, particle, cluster, 
                collisions, hashgrid, trajectory, obstacle, segment, group_speeds, segment_group, conveyor_belt, tracer_n, otriangle, ofacet, wsphere, absorber, vcell, nvpoints, nvertices);
                glutSwapBuffers();
                save_frame_lj_counter(NSTEPS + MID_FRAMES + 1 + counter);
                counter++;
            }
            else if (NO_EXTRA_BUFFER_SWAP) glutSwapBuffers();

            /* it seems that saving too many files too fast can cause trouble with the file system */
            /* so this is to make a pause from time to time - parameter PAUSE may need adjusting   */
            if (i % PAUSE == PAUSE - 1)
            {
                printf("Making a short pause\n");
                sleep(PSLEEP);
                s = system("mv lj*.tif tif_ljones/");
            }
        }

        fclose(lj_log);
        lj_log = fopen("lj_logfile.txt", "a");
    }
    
    if (SAVE_TIME_SERIES)
    {
        n_total_active = 0;
        for (j=0; j<ncircles; j++) if (particle[j].active) n_total_active++;
        fprintf(lj_final_position, "%i\n", n_total_active);
        for (j=0; j<ncircles; j++) if (particle[j].active)
        {
            fprintf(lj_final_position, "%i\n", j);
            fprintf(lj_final_position, "%.4f\n", particle[j].xc);
            fprintf(lj_final_position, "%.4f\n", particle[j].yc);
        }
    }

    if (MOVIE) 
    {
        if (DOUBLE_MOVIE) 
        {
            blank();
            draw_frame(NSTEPS, PLOT, BG_COLOR, ncollisions, traj_position, traj_length, 
            wall, pressure, pleft, pright, currents, particle_numbers, 0, params, particle, cluster, 
            collisions, hashgrid, trajectory, obstacle, segment, group_speeds, segment_group, conveyor_belt, tracer_n, otriangle, ofacet, wsphere, absorber, vcell, nvpoints, nvertices);
        }
        if (DOUBLE_MOVIE) for (i=0; i<MID_FRAMES; i++) 
        {
            save_frame_lj();
            if (!NO_EXTRA_BUFFER_SWAP) glutSwapBuffers();
        }
        glutSwapBuffers();
        if (DOUBLE_MOVIE) 
        {
            draw_frame(NSTEPS, PLOT_B, BG_COLOR_B, ncollisions, traj_position, traj_length, 
            wall, pressure, pleft, pright, currents, particle_numbers, 0, params, particle, cluster, 
            collisions, hashgrid, trajectory, obstacle, segment, group_speeds, segment_group, conveyor_belt, tracer_n, otriangle, ofacet, wsphere, absorber, vcell, nvpoints, nvertices);
            if (!((NO_EXTRA_BUFFER_SWAP)&&(MOVIE))) glutSwapBuffers();
        }
        if ((TIME_LAPSE)&&(!DOUBLE_MOVIE)) 
        {
            for (i=0; i<MID_FRAMES; i++) save_frame_lj();
            for (i=0; i<END_FRAMES; i++) 
                save_frame_lj_counter(NSTEPS + MID_FRAMES + NSTEPS/TIME_LAPSE_FACTOR + i);
        }
        else if (DOUBLE_MOVIE) 
            for (i=0; i<END_FRAMES; i++) save_frame_lj_counter(NSTEPS + MID_FRAMES + 1 + counter + i);
        else for (i=0; i<END_FRAMES; i++) save_frame_lj_counter(NSTEPS + 1 + counter + i);
        
        s = system("mv lj*.tif tif_ljones/");
    }
    
    params.nactive = 0;
    for (j=0; j<ncircles; j++) if (particle[j].active) params.nactive++;
    printf("%i active particles\n", params.nactive);  
    
//     printf("1\n");
    free(particle);
    
    if (CLUSTER_PARTICLES) free(cluster);
//     printf("2\n");
    if (ADD_FIXED_OBSTACLES) free(obstacle);
//     printf("3\n");
    if (ADD_FIXED_SEGMENTS) 
    {
        free(segment);
        free(segment_group);
        free(conveyor_belt);
    }
//     printf("4\n");
    if (MOVE_SEGMENT_GROUPS) free(group_speeds);
//     printf("5\n");
    if (TRACER_PARTICLE) free(trajectory);
//     printf("6\n");
    if (PLOT_SPEEDS) free(obstacle_speeds);
//     printf("7\n");
    if (PLOT_PARTICLE_NUMBER) free(particle_numbers);
//     printf("8\n");
    if (PLOT_CURRENTS) free(currents); 
    free(hashgrid);
    if (DRAW_VORONOI_CELLS)
    {
        free(vpoint);
        free(vertex); 
        free(vcell);
        free(vedge); 
        
        if (REPAIR_VORONOI_ERRORS) 
        {
            printf("%i frames with errors detected\n", nverrors);
            for (i=0; i<nverrors; i++) printf("%i, ", voronoi_error_table[i]);
            printf("\n"); 
//         sleep(1);
            for (i=0; i<nverrors; i++) 
            {
                repair_frame(voronoi_error_table[i]);
                if (DOUBLE_MOVIE) 
                    repair_frame(NSTEPS + MID_FRAMES + 1 + voronoi_error_table[i]);
            }
        }
    }
//     printf("9\n");
    free(qx);
//     printf("10\n");
    free(qy);
//     printf("11\n");
    free(px);
//     printf("12\n");
    free(py);
//     printf("13\n");
    free(qangle);
//     printf("14\n");
    free(pangle);
//     printf("15\n");
    
    if (CLUSTER_PARTICLES)
    {
        free(cqx);
        free(cqy);
        free(cpx);
        free(cpy);
        free(cqangle);
        free(cpangle);
    }
    
    if (FILL_OBSTACLE_TRIANGLES)
    {
        free(otriangle);
        free(ofacet);
    }
    
    free(pressure);
//     printf("16\n");
    if (REACTION_DIFFUSION) free(collisions);
    
    if (PAIR_PARTICLES) free(molecule);
    
    if (ADD_ABSORBERS) free(absorber); 
    
    if ((ADD_POTENTIAL_SPHERE)&&(SPHERE_POTENTIAL == SPP_WELLS)) free(wells); 
    
    if (SAVE_TIME_SERIES) 
    {
        fclose(lj_time_series);
        fclose(lj_final_position);
    }
    
    if (SPHERE) free(wsphere); 
    
    fclose(lj_log);
}


void display(void)
{
    time_t rawtime;
    struct tm * timeinfo;

    time(&rawtime);
    timeinfo = localtime(&rawtime);
    
    glPushMatrix();

    blank();
    glutSwapBuffers();
    blank();
    glutSwapBuffers();

    animation();
    sleep(SLEEP2);

    glPopMatrix();

    glutDestroyWindow(glutGetWindow());

    printf("Start local time and date: %s", asctime(timeinfo));
    time(&rawtime);
    timeinfo = localtime(&rawtime);
    printf("Current local time and date: %s", asctime(timeinfo));
}


int main(int argc, char** argv)
{
    glutInit(&argc, argv);
    glutInitDisplayMode(GLUT_RGB | GLUT_DOUBLE | GLUT_DEPTH);
    glutInitWindowSize(WINWIDTH,WINHEIGHT);
    glutCreateWindow("Particles with Lennard-Jones interaction in a planar domain");

    if (DRAW_SPHERE) init_3d();
    else init();

    glutDisplayFunc(display);

    glutMainLoop();

    return 0;
}

