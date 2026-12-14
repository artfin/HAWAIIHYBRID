#ifndef HAWAII_H_
#define HAWAII_H_

#include <assert.h>
#include <errno.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <regex.h>
#include <time.h>
#include <unistd.h>

#ifdef USE_MPI
#include <mpi.h>
#endif // USE_MPI

#include <gsl/gsl_histogram.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_multifit_nlinear.h>
#include <gsl/gsl_spline.h>
#include <gsl/gsl_sf_bessel.h>

#include <gsl/gsl_fft_real.h>
#include <gsl/gsl_fft_complex.h>
#include <gsl/gsl_fft_halfcomplex.h>

#define OMPI_SKIP_MPICXX

#ifndef __cplusplus
#define _GNU_SOURCE
void sincos(double, double*, double*);
int syncfs(int);
#endif
#include <math.h>
#include <complex.h>

#ifndef __cplusplus
#define MT_GENERATE_CODE_IN_HEADER 0
#endif 
#include "mtwist.h"
/*
 * We are using the following functions from mtwist:
 * double mt_drand(void)
 *   Return a pseudorandom double in [0,1) with 32 bits of randomness
 *
 * uint32_t mt_lrand(void);
 *   Generate 32-bit random value 
 */


#include <cvode/cvode.h>
#include <nvector/nvector_serial.h>

#include "array.h"
#include "constants.h"
#include "arena.h"
#include "vector3.h"

#define IPHI    0 ///< = 0
#define IPPHI   1 ///< = 1
#define ITHETA  2 ///< = 2
#define IPTHETA 3 ///< = 3
#define IR      4 ///< = 4
#define IPR     5 ///< = 5
// used only in Monomer.qp
#define IPSI    4 ///< = 4
#define IPPSI   5 ///< = 5

#define UNUSED(x) (void)(x)
#define TODO(message) do { fprintf(stderr, "%s:%d: TODO: %s\n", __FILE__, __LINE__, message); abort(); } while(0)
#define UNREACHABLE(message) do { fprintf(stderr, "%s:%d: UNREACHABLE: %s\n", __FILE__, __LINE__, message); abort(); } while(0)

#define return_defer(value) do { result = (value); goto defer; } while(0)

#define DA_INIT_CAP 256
#define da_append(da, item)                                                          \
    do {                                                                             \
        if ((da)->count >= (da)->capacity) {                                         \
            (da)->capacity = (da)->capacity == 0 ? DA_INIT_CAP : (da)->capacity*2;   \
            (da)->items = realloc((da)->items, (da)->capacity*sizeof(*(da)->items)); \
            assert((da)->items != NULL && "ASSERT: not enough memory\n");            \
        }                                                                            \
                                                                                     \
        (da)->items[(da)->count++] = (item);                                         \
    } while (0)

#define da_insert(da, i, item) \
    do {                                 \
        if ((i < 0) || ((i) > (da)->count)) { \
            assert(0 && "ASSERT: index out of bounds\n"); \
        } \
        if ((da)->count >= (da)->capacity) { \
            (da)->capacity = (da)->capacity == 0 ? DA_INIT_CAP : (da)->capacity*2; \
            (da)->items = realloc((da)->items, (da)->capacity*sizeof(*(da)->items)); \
            assert((da)->items != NULL && "ASSERT: not enough memory\n"); \
        } \
        memmove((da)->items + (i) + 1, (da)->items + (i), ((da)->count - (i))*sizeof(*(da)->items)); \
        (da)->items[(i)] = (item); \
        (da)->count++; \
    } while(0)

#define da_last(da) (da)->items[(da)->count - 1]

extern int   _wrank;                ///< MPI rank of the current process (0 for serial mode)
extern int   _wsize;                ///< Total number of MPI processes (1 for serial mode)
extern bool  _print0_suppress_info; ///< When true, INFO() macro output is suppressed
extern int   _print0_margin;        ///< Number of leading spaces prepended to logging output
extern FILE *_logfile;              ///< When non-NULL, logging macros mirror output to this file
#define HAWAII_LOG "hawaii.log"

#define LOG_TO_FILE(...)                \
    if (_logfile != NULL) {             \
        fprintf(_logfile, __VA_ARGS__); \
        fflush(_logfile);               \
    }

#ifdef USE_MPI
#define INIT_WRANK                          \
    MPI_Comm_rank(MPI_COMM_WORLD, &_wrank); \

#define INIT_WSIZE                          \
    MPI_Comm_size(MPI_COMM_WORLD, &_wsize); \

#define INFO(...)                                                   \
    if ((_wrank == 0) && !_print0_suppress_info) {                  \
        if (_print0_margin > 0) printf("%*s", _print0_margin, " "); \
        printf("INFO: "); printf(__VA_ARGS__);                      \
        LOG_TO_FILE("INFO: "); LOG_TO_FILE(__VA_ARGS__);            \
    }

#define WARNING(...)                                                \
    if (_wrank == 0) {                                              \
        if (_print0_margin > 0) printf("%*s", _print0_margin, " "); \
        printf("WARNING: "); printf(__VA_ARGS__);                   \
        LOG_TO_FILE("WARNING: "); LOG_TO_FILE(__VA_ARGS__);         \
    }

#define ERROR(...)                                                \
    if (_wrank == 0) {                                            \
      if (_print0_margin > 0) printf("%*s", _print0_margin, " "); \
      printf("ERROR: "); printf(__VA_ARGS__);                     \
      LOG_TO_FILE("ERROR: "); LOG_TO_FILE(__VA_ARGS__);           \
    }

#define PRINT0(...)                                               \
    if (_wrank == 0) {                                            \
      if (_print0_margin > 0) printf("%*s", _print0_margin, " "); \
      printf(__VA_ARGS__);                                        \
      LOG_TO_FILE(__VA_ARGS__);                                   \
    }

#else
#define INIT_WRANK
#define INIT_WSIZE

#define INFO(...)                                                   \
    if (!_print0_suppress_info) {                                   \
        if (_print0_margin > 0) printf("%*s", _print0_margin, " "); \
        printf("INFO: "); printf(__VA_ARGS__);                      \
        LOG_TO_FILE("INFO: "); LOG_TO_FILE(__VA_ARGS__);            \
    }

#define WARNING(...)                                            \
    if (_print0_margin > 0) printf("%*s", _print0_margin, " "); \
    printf("WARNING: "); printf(__VA_ARGS__);                   \
    LOG_TO_FILE("WARNING: "); LOG_TO_FILE(__VA_ARGS__);

#define ERROR(...)                                              \
    if (_print0_margin > 0) printf("%*s", _print0_margin, " "); \
    printf("ERROR: "); printf(__VA_ARGS__);                     \
    LOG_TO_FILE("ERROR: "); LOG_TO_FILE(__VA_ARGS__);

#define PRINT0(...)                                             \
    if (_print0_margin > 0) printf("%*s", _print0_margin, " "); \
    printf(__VA_ARGS__);                                        \
    LOG_TO_FILE(__VA_ARGS__);

#endif

#ifdef __cplusplus
extern "C" {
#endif

/* Report a fatal error on the failing rank, flush stderr and any open log,
 * and abort active MPI execution (or exit in serial/before init/after finalize).
 */
void hawaii_fatal(const char *format, ...);

#define MONOMER_COUNT 6
#define MODULO_BASE 100
 /**
  * @enum MonomerType
  * @brief @ref MonomerType enum is used to distinguish between systems of different types and stores the phase point size.
  *
  * The size of phase point is calculated as `size(phase_point) = MonomerType % MODULO_BASE`, 
  * where `MODULO_BASE` is defined to 100 by default.
  */
typedef enum {
    ATOM                                 = 0,                 ///< Represents an atom with phase point size 0.
    LINEAR_MOLECULE                      = 4,                 ///< Represents a linear molecule with phase point size 4. 
    LINEAR_MOLECULE_REQ_INTEGER          = MODULO_BASE + 4,   ///< Represents a linear molecule with integer angular momentum with phase point size 4.
    LINEAR_MOLECULE_REQ_HALFINTEGER      = 2*MODULO_BASE + 4, ///< Represents a linear molecule with half-integer angular momentum with phase point size 4.
    ROTOR                                = 6,                 ///< Represents a rotor with phase point size 6.
    ROTOR_REQUANTIZED_ROTATION           = MODULO_BASE + 6,   ///< Represents a rotor with requantized rotation with phase point size 6.
} MonomerType;

extern MonomerType MONOMER_TYPES[MONOMER_COUNT];

// note: gsl_histogram does have fields for nbins and max but I don't want
// to access them when deciding on what the values should be, so we will have "duplicates"
// The values of 'nbins' and 'max' are the initial values, and can be updated when 
// the histogram is extended. 
typedef struct {
    gsl_histogram *h;
    size_t nbins;  
    double max;
    char *filename;
    FILE *fp;
    bool is_allocated;
} StoredHistogram;

/**
 * @struct Monomer
 * @brief @ref Monomer represents a monomer in a pair with associated dynamic variables.
 * The order of variables in the `qp` array is specified by the following indices: 
 * - @ref IPHI @copybrief IPHI
 * - @ref IPPHI @copybrief IPPHI
 * - @ref ITHETA @copybrief ITHETA
 * - @ref IPTHETA @copybrief IPTHETA
 * - @ref IPSI @copybrief IPSI
 * - @ref IPPSI @copybrief IPPSI
 *
 * The `apply_requantization` will be set to `true` in function computing the right-hand side values of Hamilton equations of motion (within @ref rhs)
 * to signal that the requantization of the monomer’s angular momentum is required at the current step of the trajectory propagation.  
 * @notes 
 * - 17.01.2025: renamed `I[3]` to `II[3]` to avoid collision when including the header file `complex.h` 
 */

typedef struct {
    int index;                 ///< One-based index of the monomer within the molecule system.
    MonomerType t;             ///< Type identifier for the monomer.
    double mass;               ///< Mass in atomic units when using multiple relative orbits.
    double II[3];              ///< Values of inertia tensor.
    double DJ;                 ///< Centrifugal distortion constant.
    
    double *qp;                ///< Dynamic variables (Euler angles and conjugated momenta).
    double *dVdq;              ///< Derivatives of potential energy with respect to coordinates pertaining to this monomer (the order of coordinates is the same as for \c qp).
   
    bool apply_requantization; ///< Flag indicating whether requantization should be applied.
   
    size_t req_switch_counter; ///< Counter for tracking requantization switching events during the single trajectory.
    size_t torque_cache_len;   ///< Length of the torque cache array.
    double torque_limit;       ///< Torque limiting values to decide when requantization should be switched on/off.
    double *torque_cache;      ///< Cached torque values.

    double initial_j;
    
    /* histograms */
    StoredHistogram nswitch_histogram;

    size_t jini_histogram_bins;
    double jini_histogram_max;
    char *jini_histogram_filename; 
    gsl_histogram *jini_histogram;
    FILE *fp_jini_histogram; 
   
    size_t jfin_histogram_bins;
    double jfin_histogram_max;
    char *jfin_histogram_filename;
    gsl_histogram *jfin_histogram;
    FILE *fp_jfin_histogram;
} Monomer; 

#define DEFAULT_JINI_HISTOGRAM_FILENAME1 "jini.dat.1"
#define DEFAULT_JINI_HISTOGRAM_FILENAME2 "jini.dat.2"
#define DEFAULT_JFIN_HISTOGRAM_FILENAME1 "jfin.dat.1"
#define DEFAULT_JFIN_HISTOGRAM_FILENAME2 "jfin.dat.2"
#define DEFAULT_NSWITCH_HISTOGRAM_FILENAME1 "nswitch.dat.1"
#define DEFAULT_NSWITCH_HISTOGRAM_FILENAME2 "nswitch.dat.2"

enum { ORBITAL_QP_SIZE = 6, MAX_MONOMER_QP_SIZE = ROTOR };

typedef Vector3 OrbitalVector;

typedef struct {
    OrbitalVector p;
    OrbitalVector dq[3], dp[3];
} OrbitalMomentum;

typedef struct {
    OrbitalMomentum momentum;
    OrbitalVector other_momentum;
} OrbitWorkspace;

typedef struct {
    Monomer monomer;
    double qp[ORBITAL_QP_SIZE];
    OrbitWorkspace work;
} OrbitingMonomer;

/**
 * @struct MoleculeSystem
 *
 * @brief Angular variables and conjugated momenta are stored within the @ref MoleculeSystem struct in the same order as within the `qp` of @ref Monomer struct.
 *
 * The variables' indices in the `intermolecular_qp` array are defined as follows:
 * - @ref IPHI @copybrief IPHI
 * - @ref IPPHI @copybrief IPPHI
 * - @ref ITHETA @copybrief ITHETA
 * - @ref IPTHETA @copybrief IPTHETA
 * - @ref IR @copybrief IR
 * - @ref IPR @copybrief IPR
 *
 * Keep in mind that intermolecular coordinates and monomer's coordinates are not stored contiguously (monomer's coordinates are stored within the @ref Monomer structure). 
 * The contiguous vector of coordinates can be assembled by calling @ref extract_q_and_write_into_ms function, which stores the coordinates in memory 
 * pointed at by `intermediate_q`. These coordinates are passed to external functions that compute the values of intermolecular energy, its derivatives 
 * with respect to coordinates and induced dipole. There is no guarantee that coordinates stored in 
 * `Monomer`'s and coordinates in memory at `intermediate_q` are always in sync.  The function @ref extract_q_and_write_into_ms
 * must be invoked if the contiguous vector of coordinates is desired at a certain point of the program execution.
 */
typedef struct MoleculeSystem {
    double intermolecular_qp[ORBITAL_QP_SIZE]; ///< Canonical orbit of m2 relative to m1.
    Monomer m1;                                ///< Reference monomer for all relative orbits.
    Monomer m2;                                ///< Second monomer, active when monomer_count >= 2.
    double mu;                   ///< Reduced mass of molecule pair.

    size_t Q_SIZE;               ///< Total number of coordinates for molecule pair.
    size_t QP_SIZE;              ///< Total number of coordinates and momenta for molecular pair (phase point size).

    double *intermediate_q;      ///< Contiguous vector of coordinates.
    double *dVdq;                ///< Contiguous vector of potential energy derivatives.

    size_t seed;

    // time_t: time as the number of seconds since the Epoch (1970-01-01)
    time_t init_rawtime;         ///< Pair initialization time in seconds since the Unix epoch.
    time_t temp_rawtime;         ///< A temporary time field for the time at which the previous iteration of the iterative algorithm was completed; used for tracking elapsed time between iterations.
    size_t monomer_count;        ///< Number of active monomers, including m1.
    size_t extra_capacity;
    OrbitingMonomer *extra; ///< Owned slots for the third and subsequent monomers.
    OrbitWorkspace m2_orbit_work;
    void (*add_kinetic_coupling)(struct MoleculeSystem *ms, const double *qp, double *deriv);
} MoleculeSystem;

/**
 * @enum PairState
 *
 * @brief @ref PairState is an enumeration representing the possible states of a pair.
 */
typedef enum {
    PAIR_STATE_NONE,                ///< Default/uninitialized state.
    PAIR_STATE_FREE_AND_METASTABLE, ///< Free and metastable states (TODO: automatically separate the contributions based on the number of turning points).
    PAIR_STATE_BOUND,               ///< Bound states.
    PAIR_STATE_ALL,                 ///< Represents the totality of all possible states (aggregate value).
    PAIR_STATE_COUNT,               ///< Enum counter value (not a valid state). Used for array sizing.
} PairState;

extern const char *PAIR_STATES[PAIR_STATE_COUNT];

typedef enum {
    CALCULATION_NONE,
    CALCULATION_FLUX,
    CALCULATION_CORRELATION_SINGLE,
    CALCULATION_CORRELATION_ARRAY,
    CALCULATION_PROCESSING,
    CALCULATION_PHASE_SPACE_M0,
    CALCULATION_PHASE_SPACE_M2,
    CALCULATION_FLUX_TRANSITION_FREQUENCY_SAMPLING,
    CALCULATION_PARTITION_FUNCTION,
    CALCULATION_NMZ_FLUX,
    CALCULATION_ROTOR_BATH_DYNAMICS,
    CALCULATION_TYPES_COUNT,
    CALCULATION_MANUAL,
} CalculationType;

extern const char* CALCULATION_TYPES[CALCULATION_TYPES_COUNT];

/**
 * @enum IdenticalMonomersSetting
 * @brief Tri-state value of the `IDENTICAL_MONOMERS` configuration field.
 *
 * The field is optional, so we have to tell "not specified" apart from an explicit `false`.
 * When it is left unspecified the value is inferred from the monomers themselves.
 */
typedef enum {
    IDENTICAL_MONOMERS_UNSET = 0, ///< Not given in the config file; infer from the monomers.
    IDENTICAL_MONOMERS_YES,       ///< Explicitly set to true by the user.
    IDENTICAL_MONOMERS_NO,        ///< Explicitly set to false by the user.
} IdenticalMonomersSetting;

/* A model supplies all real channels of the translational observable.
 * Return zero on success; reject unsupported channel counts before writing.
 * Coordinates use the same layout/units as the PES callback; output uses
 * atomic dipole units. The engine sums channel powers without extra weights.
 * Optional C exports: void envelope_init(bool log), void envelope_free(void).
 * The driver initializes each rank before evaluation (log is true on rank 0)
 * and calls cleanup before unloading on normal completion; -check skips hooks.
 */
typedef int (*envelopePtr)(const double *q, size_t channels, double *out);

typedef enum {
    ENVELOPE_WINDOW_KAISER = 0,
    ENVELOPE_WINDOW_NONE,
} EnvelopeWindow;

typedef enum {
    FLUX_OBSERVABLE_SPECTRUM,
    FLUX_OBSERVABLE_GORDON_LINEWIDTHS,
} FluxObservable;

typedef struct {
    PairState ps;
    CalculationType calculation_type;
    FluxObservable flux_observable;

    /* sampling */
    double sampler_Rmin; // a.u.
    double sampler_Rmax; // a.u.
    double pesmin; // Hartree 

    /* initial spectral moments check */ 
    size_t initialM0_npoints;
    size_t initialM2_npoints;
    double partial_partition_function_ratio;

    size_t hep_m0_niterations;
    size_t hep_m0_npoints;
    size_t hep_m2_niterations;
    size_t hep_m2_npoints;
    size_t hep_ppf_niterations;
    size_t hep_ppf_npoints;

    /* weights to factor in spin statistics */
    double odd_j_spin_weight;
    double even_j_spin_weight;

    /*
     * Whether the two monomers are the same species. For a gas of identical molecules the number
     * of distinct pairs is N^2/2 rather than N1*N2, so all quantities normalized per unit density
     * squared (correlation function, spectral function, spectral moments) carry an extra factor
     * of 1/2, carried by `pair_symmetry_factor` (0.5 for identical monomers, 1.0 otherwise).
     *
     * `identical_monomers` is inferred from the monomer types and inertia tensors by
     * @ref resolve_identical_monomers; `identical_monomers_setting` records the value supplied
     * in the configuration file (if any), which overrides the inferred one.
     */
    bool identical_monomers;
    IdenticalMonomersSetting identical_monomers_setting;
    double pair_symmetry_factor;

    /* trajectory */
    double sampling_time; // a.t.u.
    size_t MaxTrajectoryLength;
    bool allow_truncating_trajectories_at_length_limit;
    double cvode_tolerance;
   
    /* iteration parameters :: applicable to both correlation function AND spectral function calculations */ 
    size_t niterations; // the accumulation of the total_trajectories is split into this number of iterations
    size_t total_trajectories; // the total number of accumulated trajectories (ALL iterations) 

    /* correlation function and correlation function array calculations ONLY */
    const char* cf_filename;
    double Rcut; // distance at which the trajectory is forcefully stopped, a.u. 
    bool accelerate_averaging;

    /* Flux spectrum settings. */
    const char *sf_filename;
    bool translational_envelope; // false: Cartesian dipole; true: model-supplied channels
    size_t envelope_channels;
    EnvelopeWindow envelope_window; // zero initialization preserves Kaiser default
    bool envelope_diagnostics;
    envelopePtr envelope_callback; // loaded by the driver from SO_ENVELOPE
    double ApproximateFrequencyMax; // cm-1
    double R0;                      /* initial separation or rotor-bath boundary radius, in bohr */
    double average_time_between_collisions; // a.t.u.
    double *average_time_between_collisions_per_j; // a.t.u., array indexed by J
    size_t  num_average_time_between_collisions_per_j;

    double *weight_per_j;      // per-J trajectory weight, array indexed by kappa (1, 2, ..., Jmax)
    size_t  num_weight_per_j;

    /* Connected scattering flux, independent of CFnc and legacy windows. */
    size_t nmz_kmax, nmz_lags;
    double nmz_lag_step, nmz_escape_radius;
    bool nmz_triangular;
    const char *nmz_provenance;

    /* Gordon impact broadening of isolated rotational R(J) lines. */
    size_t gordon_j_min, gordon_j_max;
    double gordon_pressure_torr;
    double impact_parameter_max; /* bohr */

    /* Rotor-bath autocorrelation and conditional reservoir. */
    double rotor_bath_cf_burn_in_tolerance;
    double rotor_bath_pressure_bar;
    double rotor_bath_molecule_mass;
    double rotor_bath_atom_mass;
    double rotor_bath_rigid_inertia;

    /* correlation function array ONLY */
    double* partial_partition_function_ratios;
    double *satellite_temperatures;
    size_t num_satellite_temperatures;
    const char **cf_filenames;
} CalcParams;

/** @brief Unweighted channel powers before and after windowing and FFT. */
typedef struct {
    double raw;
    double windowed;
    double fft;
} ChannelPower;

/** @brief State and work buffers for the FLUX spectral encounter. */
typedef struct {
    double temperature;
    double rigid_inertia;
    double coefficient;
    size_t channel_count;
    size_t frequency_count;
    double *dipx;
    double *dipy;
    double *dipz;
    double *envelope;
    double *envelope_sample;
    double *power_sum;
    gsl_histogram *radius_histogram;
    ChannelPower diagnostic_power;
    double incoming_radial_speed;
    double trajectory_weight;
} FluxSpectrumEncounter;

typedef enum {
    REJECT,
    MCMC
} SamplingType;


typedef struct {
    double *t; 
    double *data;
    size_t len;      // # of samples in *t, *data
    size_t capacity; // capacity *t, *data
    double ntraj;    // # of trajectories used for averaging
    double Temperature;
    bool normalized; // flag that indicates whether the *data samples are normalized by # of trajectories 
} CFnc;

typedef struct {
    CFnc **items;
    size_t count;
    size_t capacity;
} CFncs;


/*
 * An array of correlation functions for a fixed 'base temperature'
 * 'base temperature'      -- a temperature for which sampling of initial conditions is performed
 * 'satellite temperature' -- a target temperature for which correlation function is re-weighted 
 */ 
typedef struct {
    double *t;
    double **data;
    size_t ntemp;
    size_t len;    // # of samples in *t and elements of *data 
    double *nstar; // array of # effective trajectories
    size_t ntraj; // # of calculated trajectories
} CFncArray;

// SFnc may originate from CFnc which itself was derived 
// via multi-temperature reweighting. As a result its 'ntraj' 
// turns out be floating-point value rather than an integer
typedef struct {
    double *nu;
    double *data;
    size_t len;      // # of samples in *nu, *data
    size_t capacity; // capacity of *nu, *data
    double ntraj;    // # of trajectories used for averaging
    double Temperature;
    bool normalized; 
} SFnc;


typedef struct {
    double *nu;
    double *data;
    size_t len;      // # of samples of *nu, *data
    size_t capacity; // capacity of *nu, *data
    double ntraj;    // # of trajectories used for averaging
    double Temperature;
    bool normalized;
} Spectrum;

typedef struct {
    Spectrum **items;
    size_t count;
    size_t capacity;
} Spectra;

/*
 * MODEL: Lorentzian function shifted upwards by constant: 
 *             y = C + A /(1 + B^2 x^2)
 */
typedef struct {
    double A;
    double B;
    double C;
} WingParams;
    
typedef struct {
    size_t n;
    double* t;
    double* y;
} WingData;

typedef struct {
    double before2;
    double before;
    double current;

    size_t turning_points;
    
    size_t called;
    bool ready;
} Tracker;


/* ---------------------------------------------------------------------------------------------------------------- */
/* --------------------------   User-Supplied Functions: loaded from dynamic libs --------------------------------- */
/* ---------------------------------------------------------------------------------------------------------------- */
/**
 * \typedef dipolePtr
 * @ref dipolePtr
 */ 
typedef void (*dipolePtr)(double*, double[3]);
extern dipolePtr dipole_1;
extern dipolePtr dipole_2;

/* Optional C exports: dipole_init(bool log), dipole_free(void). The driver
 * owns their lifecycle once per distinct loaded library on each MPI rank.
 */
typedef void (*dipoleInit)(bool log);
typedef void (*dipoleFree)(void);

/** 
 * \typedef pesPtr 
 * @ref pes function accepts an array of `Q_SIZE` variables. @ref MoleculeSystem describes the order of variables.
 * The pointer to @ref pes is a global variable in `hawaii.c` file. The potential energy function is loaded from the 
 * dynamic library (see keyword @ref subsec_so_potential in @ref input_reference). 
 * Intermolecular distance is measured in Bohrs,  while angles are measured in radians. 
 * The function is expected to return energy in units of Hartree.
 */
typedef double (*pesPtr)(double*);
extern pesPtr pes;

/**
 * \typedef dpesPtr
 * @ref dpes function accepts an array of `Q_SIZE` variables. @ref MoleculeSystem describes the order of variables. 
 * The pointer to @ref dpes is a global variable in `hawaii.c` file. The derivative of potential energy function is loaded
 * from the dynamic library (see keyword @ref subsec_so_potential in @ref input_reference). 
 * Intermolecular distance measured in Bohrs, while angles are measured in radians. The function is expected to return an array 
 * of derivatives of energy in units of Hartree/Bohr of length `Q_SIZE`. 
 */ 
typedef void (*dpesPtr)(double*, double*);
extern dpesPtr dpes;
/* ---------------------------------------------------------------------------------------------------------------- */

MoleculeSystem init_ms(double mu, MonomerType t1, MonomerType t2, double *I1, double *I2, size_t seed);
size_t resolve_random_seed(size_t seed);
MoleculeSystem init_ms_from_monomers(double mu, Monomer *m1, Monomer *m2, size_t seed);
MoleculeSystem init_ms_from_monomers_with_resolved_seed(double mu, Monomer *m1, Monomer *m2,
                                                        size_t seed);
void free_monomer(Monomer *monomer);
void free_ms(MoleculeSystem *ms);

/* Active monomers are zero-based. Only monomers after m1 have relative orbits. */
Monomer *molecule_system_monomer(MoleculeSystem *ms, size_t index);
double *molecule_system_orbit(MoleculeSystem *ms, size_t index);
OrbitWorkspace *molecule_system_orbit_work(MoleculeSystem *ms, size_t index);
size_t molecule_system_qp_size(const MoleculeSystem *ms);

#ifdef USE_MPI
enum { PAIR_HISTOGRAM_OUTPUT_COUNT = 6 };
size_t pair_histogram_output_paths(const Monomer *first, const Monomer *second,
                                   bool record_switches, const char **paths);
int run_flux(MoleculeSystem *ms, CalcParams *params, double temperature, FluxObservable observable,
             const char *directory, const char *linewidth_path, SFnc *spectrum);
CFnc run_rotor_bath_dynamics(MoleculeSystem *ms, const CalcParams *params, double temperature,
                             const char *directory);
CFnc calculate_correlation_and_save(MoleculeSystem *ms, CalcParams *params, double Temperature);
SFnc calculate_flux_spectral_function_and_save(MoleculeSystem *ms, CalcParams *params,
                                               double temperature);
SFnc calculate_flux_tfs_spectral_function_and_save(MoleculeSystem *ms, CalcParams *params,
                                                   double temperature);
CFncArray calculate_correlation_array_and_save(MoleculeSystem *ms, CalcParams *params, double base_temperature);
#endif // USE_MPI

const char* display_monomer_type(MonomerType t);

void put_qp_into_ms(MoleculeSystem *ms, Array qp);
void get_qp_from_ms(MoleculeSystem *ms, Array *qp);

// this function takes the phase point from MoleculeSystem 
// and packs it into "intermediate_q" field. Then this pointer
// can be passed to potential energy / its derivatives / dipole function 
void extract_q_and_write_into_ms(MoleculeSystem *ms);
void extract_orbit_pair_q(MoleculeSystem *ms, size_t index, double *q);

// this function takes the corresponding components of "ms.dVdq" and writes
// them into "m.dVdq" vectors for each monomer 
void extract_dVdq_and_write_into_monomers(MoleculeSystem *ms);

// 20.12.2024 NOTE: 
// the MoleculeSystem struct needs to be passed as void* into "rhs" function.
// Then, the first step is to write the phase point (N_Vector y) into the fields of MoleculeSystem
// using the method "put_qp_into_ms".
int rhs(realtype t, N_Vector y, N_Vector ydot, void *data);
void rhsIntermolecular(MoleculeSystem *ms, double *deriv);
void rhsMonomer(Monomer *m, double *deriv);

Array compute_numerical_derivatives(double (*f)(double *q), double *q, size_t len, size_t order);
Array compute_numerical_rhs(MoleculeSystem *ms, size_t order); 
gsl_matrix* compute_numerical_jac(void (*transform_angles)(double *qlab, double *qmol), double *qlab, size_t ninput_coordinates, size_t noutput_coordinates, size_t order);

double monomer_kinetic_energy(const Monomer *monomer);
double kinetic_energy(MoleculeSystem *ms);
OrbitalVector orbit_cartesian_momentum(const double orbit[ORBITAL_QP_SIZE],
                                       OrbitalMomentum *workspace);
double Hamiltonian(MoleculeSystem *ms);

double generate_open_uniform(void);
double generate_exponential_wait(double mean);
double generate_normal(double sigma);

double linear_rotor_canonical_p_phi(const Monomer *rotor, double local_momentum);
void sample_rotor_at_fixed_j(Monomer *rotor, double j);
void q_generator(MoleculeSystem *ms, const CalcParams *params);
void p_generator(MoleculeSystem *ms, double Temperature);
bool reject(MoleculeSystem *ms, double Temperature, double pesmin);

void check_if_requantization_should_be_applied_to_monomer(Monomer *m, size_t step_counter);
void j_monomer(Monomer *m, double j[3]);
void j_orbital(MoleculeSystem *ms, double j[3]);
double rotor_j(MoleculeSystem *ms);
void rotate_free_linear_rotor(Monomer *m, double elapsed);
double set_incoming_pair_orbit(double qp[ORBITAL_QP_SIZE], double mu, double radius, double impact,
                               double speed, OrbitalVector direction, double direction_phi,
                               double impact_phi);
double sample_flux_weighted_speed(double sigma);
double mean_maxwell_relative_speed(double speed, double sigma);
double sample_incoming_pair_orbit(double qp[ORBITAL_QP_SIZE], double mu, double radius,
                                  double sigma);
double torque_monomer(Monomer *m);
double rotor_effective_inertia(double inertia, double distortion, double kappa);
double find_closest_integer(double j);
double find_closest_half_integer(double j); 

void invert_momenta(MoleculeSystem *ms);

double analytic_full_partition_function_by_V(MoleculeSystem *ms, double Temperature);

bool detect_identical_monomers(Monomer *m1, Monomer *m2);
void resolve_identical_monomers(Monomer *m1, Monomer *m2, CalcParams *params);

// ----------------------------------------------------------
// Spectral moments calculation 
// ----------------------------------------------------------
double integrate_composite_simpson(double *x, double *y, size_t len); 
bool compute_Mn_from_cf_using_classical_detailed_balance(CFnc cf, size_t n, double *result);
double compute_Mn_from_sf_using_classical_detailed_balance(SFnc sf, size_t n);
double compute_Mn_from_sf_using_quantum_detailed_balance(SFnc sf, size_t n);
void calculate_M0(MoleculeSystem *ms, CalcParams *params, double Temperature, double *m, double *q);
void compute_dHdp(MoleculeSystem *ms, gsl_matrix* dHdp); 
void calculate_M2(MoleculeSystem *ms, CalcParams *params, double Temperature, double *m, double *q);

#ifdef USE_MPI
void mpi_calculate_M0(MoleculeSystem *ms, CalcParams *params, double Temperature, double *m, double *q);
void mpi_calculate_M2(MoleculeSystem *ms, CalcParams *params, double Temperature, double *m, double *q);
#endif // USE_MPI
// ----------------------------------------------------------

    
int assert_float_is_equal_to(double estimate, double true_value, double abs_tolerance);

double* linspace(double start, double end, size_t n);
double* arena_linspace(Arena *a, double start, double end, size_t n); 
size_t* arena_linspace_size_t(Arena *a, size_t start, size_t end, size_t n);

// ----------------------------------------------------------
// Histogram manipulation
// ----------------------------------------------------------
void send_histogram_and_reset(gsl_histogram *h);
void recv_histogram_and_append(Arena *a, int source, gsl_histogram **h);
gsl_histogram* gsl_histogram_extend_right(gsl_histogram* h, size_t add_bins);
int write_histogram_ext(FILE *fp, gsl_histogram *h, double count);
// ----------------------------------------------------------

// ----------------------------------------------------------
// String manipulation
// ----------------------------------------------------------
/* 
 * This struct represents a resizable buffer designed to build strings 
 * dynamically. It stores characters in a contiguous block of memory, 
 * allowing for manipulation of strings.
 */
typedef struct {
    char *items;
    size_t count;
    size_t capacity;
} String_Builder;

void sb_reserve(String_Builder *sb, size_t n);
void sb_append(String_Builder *sb, const char *line, size_t n);
void sb_append_null(String_Builder *sb);
void sb_append_cstring(String_Builder *sb, const char *line);
void sb_append_format(String_Builder *sb, const char *format, ...);
void sb_append_seconds_as_datetime_string(String_Builder *sb, int seconds);
void sb_reset(String_Builder *sb);
void sb_free(String_Builder *sb);
// ----------------------------------------------------------

// ----------------------------------------------------------
// Processing the results   
// ----------------------------------------------------------
CFnc copy_cfnc(CFnc cf);
SFnc copy_sfnc(SFnc sf);
Spectrum copy_spectrum(Spectrum sp); 

void normalize_cfnc(CFnc *cf);

void free_cfnc(CFnc cf);
void free_cfnc_array(CFncArray ca);
void free_sfnc(SFnc cf);
void free_spectrum(Spectrum sp); 

bool writetxt(const char *filename, double *x, double *y, size_t len, const char *header); 

bool write_correlation_function(const char *filename, CFnc cf);
int write_correlation_function_ext(FILE *fp, CFnc cf);
/** @brief Write a normalized rotor-bath CF with the metadata used by spectral processing. */
int write_rotor_bath_correlation_ext(FILE *fp, CFnc cf, const CalcParams *params,
                                     double distortion);

bool write_spectral_function(const char *filename, SFnc sf);
int write_spectral_function_ext(FILE *fp, SFnc sf);

bool write_spectrum(const char *filename, Spectrum sp);
int write_spectrum_ext(FILE *fp, Spectrum sp);

bool parse_number_of_trajectories_from_header(const char *header, double *ntraj);
bool parse_temperature_from_header(const char *header, double *Temperature); 

bool read_correlation_function(const char *filename, String_Builder *sb, CFnc *cf); 
bool read_spectral_function(const char *filename, String_Builder *sb, SFnc *sf); 
bool read_spectrum(const char *filename, String_Builder *sb, Spectrum *sp);

bool average_correlation_functions(CFnc *average, CFncs cfncs);
#define average_correlation_functions_ext(average, ...) average_correlation_functions__impl(average, sizeof((CFnc[]){__VA_ARGS__}) / sizeof(CFnc), __VA_ARGS__)
int average_correlation_functions__impl(CFnc *average, int arg_count,  ...);

void kaiser_apodization(Array a, double sampling_time); 
void blackman_apodization(Array a, double sampling_time); 
void connes_apodization(Array a, double sampling_time); 
double *dct(double *v, size_t len);
double *idct(double *v, size_t len);
CFnc dct_sf_to_cf(SFnc sf);
SFnc idct_cf_to_sf(CFnc cf);

Spectrum compute_alpha(SFnc sf);

SFnc desymmetrize_d1(SFnc sf); 
SFnc desymmetrize_d2_sf(SFnc sf); 
Spectrum desymmetrize_d2_sp(Spectrum sp); 
SFnc desymmetrize_schofield_sf(SFnc sf); 
Spectrum desymmetrize_schofield_sp(Spectrum sp); 
SFnc desymmetrize_egelstaff(SFnc sf);
SFnc desymmetrize_egelstaff_from_cf(CFnc cf);
SFnc desymmetrize_frommhold(SFnc sf);
SFnc desymmetrize_frommhold_from_cf(CFnc cf);
CFnc egelstaff_time_transform(CFnc cf, bool frommhold_renormalization); 
Spectrum inv_desymmetrize_schofield(Spectrum sp);
Spectrum inv_desymmetrize_d2(Spectrum sp);

double* pad_to_power_of_two(double* v, size_t len, size_t* padded_len); 

extern WingParams INIT_WP;
double wingmodel(WingParams *wp, double t);
double wingmodel_image(WingParams *wp, double nu);

int wingmodel_f(const gsl_vector* x, void* data, gsl_vector* f);
int wingmodel_df(const gsl_vector* x, void* data, gsl_matrix * J);

void gsl_nonlinear_opt(size_t n, double* x, double* y, WingParams *wing_params);
WingParams fit_baseline(CFnc *cf, size_t EXT_RANGE_MIN);


/* Uses bit hack taken from: http://www.graphics.stanford.edu/~seander/bithacks.html#DetermineIfPowerOf2 */ 
static inline bool is_power_of_two(size_t n) {
    return n && !(n & (n - 1));
}

static inline unsigned int round_to_next_power_of_two(unsigned int n)
/*
 * rounds up to the next highest power of 2 using a clever bit hack
 * Taken from: 
 *  https://graphics.stanford.edu/~seander/bithacks.html#RoundUpPowerOf2
 * 
 * works on 32-bit numbers
 */ 
{
    n--;
    n |= n >> 1;
    n |= n >> 2;
    n |= n >> 4;
    n |= n >> 8;
    n |= n >> 16;
    n++;

    return n;
}
    
#ifdef __cplusplus
}
#endif

#endif // HAWAII_H_

/*
 *  Copyright (C) 2026 A.Finenko & D.Chistikov 
 *  Distributed under the GNU General Public License, version 3
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 */       
