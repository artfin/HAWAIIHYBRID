#define _GNU_SOURCE

//#define ARENA_REGION_DEFAULT_CAPACITY (32*1024*1024)
#define ARENA_REGION_DEFAULT_CAPACITY (8*1024)

#define HISTOGRAM_MAX_TPS 50

#define R_HISTOGRAM_BINS 100
#define R_HISTOGRAM_MAX  10000000.0

#define DEFAULT_JINI_HISTOGRAM_BINS 352
#define DEFAULT_JINI_HISTOGRAM_MAX 35.0

#define DEFAULT_JFIN_HISTOGRAM_BINS 352
#define DEFAULT_JFIN_HISTOGRAM_MAX  35.0

#define DEFAULT_NSWITCH_HISTOGRAM_BINS 20
#define DEFAULT_NSWITCH_HISTOGRAM_MAX 20.0

#include "hawaii.h"
#include "file_utils.h"
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <sys/time.h>

#define ARENA_IMPLEMENTATION
#include "arena.h"

// TODO: if NITERATIONS = 10 and TOTAL_TRAJECTORIES = 10 - the code crashes with the error
// 'cannot normalize ...'


dipolePtr dipole_1       = NULL;
dipolePtr dipole_2       = NULL;
pesPtr pes               = NULL;
dpesPtr dpes             = NULL;

int _wrank = 0;
int _wsize = 1;
bool _print0_suppress_info = false;
int _print0_margin = 0;
FILE *_logfile = NULL;

static size_t INIT_SB_CAPACITY = 256;

const char *PAIR_STATES[PAIR_STATE_COUNT] = {
    "NONE",
    "FREE_AND_METASTABLE",
    "BOUND",
    "ALL",
};
static_assert(PAIR_STATE_COUNT == 4, "");

const char *CALCULATION_TYPES[CALCULATION_TYPES_COUNT] = {
    "NONE",
    "FLUX",
    "CORRELATION_SINGLE",
    "CORRELATION_ARRAY",
    "PROCESSING",
    "CALCULATE_PHASE_SPACE_M0",
    "CALCULATE_PHASE_SPACE_M2",
    "FLUX_TRANSITION_FREQUENCY_SAMPLING",
    "PARTITION_FUNCTION",
    "NMZ_FLUX",
    "ROTOR_BATH_DYNAMICS",
};
static_assert(CALCULATION_TYPES_COUNT == 11, "");

static_assert(MONOMER_COUNT == 6, "");
MonomerType MONOMER_TYPES[MONOMER_COUNT] = {
    ATOM, 
    LINEAR_MOLECULE, 
    LINEAR_MOLECULE_REQ_INTEGER, 
    LINEAR_MOLECULE_REQ_HALFINTEGER, 
    ROTOR, 
    ROTOR_REQUANTIZED_ROTATION,
};

void hawaii_fatal(const char *format, ...)
{
    int rank = _wrank;

#ifdef USE_MPI
    int initialized = 0, finalized = 0;

    MPI_Initialized(&initialized);
    if (initialized) {
        MPI_Finalized(&finalized);
        if (!finalized) MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    }
#endif
    va_list args;

    fprintf(stderr, "ERROR [%d]: ", rank);

    va_start(args, format);
    vfprintf(stderr, format, args);
    va_end(args);

    fputc('\n', stderr);
    fflush(stderr);

    if (_logfile != NULL && _logfile != stderr) {
        fprintf(_logfile, "ERROR [%d]: ", rank);

        va_start(args, format);
        vfprintf(_logfile, format, args);
        va_end(args);

        fputc('\n', _logfile);
        fflush(_logfile);
    }

#ifdef USE_MPI
    if (initialized && !finalized) MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#endif
    exit(EXIT_FAILURE);
}

/**
 * @brief Read a seed for calculations without an explicit or environment seed.
 *
 * Read the same system entropy source used by mtwist's automatic seeder.
 * Use the microsecond clock if the device is unavailable. The selected value
 * is passed to the common molecular-system RNG setup.
 */
static uint32_t automatic_random_seed(void) {
    uint32_t seed;
    FILE *entropy = fopen("/dev/random", "rb");
    if (entropy != NULL) {
        setbuf(entropy, NULL);
        const bool read_seed = fread(&seed, sizeof(seed), 1, entropy) == 1;
        fclose(entropy);
        if (read_seed) {
            return seed;
        }
    }

    struct timeval now;
    if (gettimeofday(&now, NULL) != 0) {
        hawaii_fatal("Cannot obtain an automatic random seed");
    }
    return (uint32_t)((uint64_t)now.tv_sec * UINT64_C(1000000) + (uint64_t)now.tv_usec);
}

/**
 * @brief Select a seed for molecular-system setup before initializing mtwist.
 *
 * A nonzero request takes precedence. For a zero request, use HAWAII_SEED
 * plus the current MPI rank offset when set, or use system entropy.
 * The driver can share the resulting value before any process seeds its stream.
 * @param[in] seed Requested seed, or zero to select one using the run environment.
 * @return The resolved seed, including zero for mtwist's deterministic default.
 */
size_t resolve_random_seed(size_t seed) {
    if (seed != 0) {
        return seed;
    }

    const char *value = getenv("HAWAII_SEED");
    if (value == NULL) {
        return automatic_random_seed();
    }
    if (*value == '\0') {
        hawaii_fatal("HAWAII_SEED must contain an unsigned decimal integer");
    }
    for (const char *p = value; *p; ++p) {
        if (*p < '0' || *p > '9') {
            hawaii_fatal("HAWAII_SEED must contain an unsigned decimal integer");
        }
    }

    errno = 0;
    char *end = NULL;
    const unsigned long long base = strtoull(value, &end, 10);
    if (errno == ERANGE || *end != '\0' || base > SIZE_MAX) {
        hawaii_fatal("HAWAII_SEED is outside the supported integer range");
    }
    if (_wrank < 0 || (size_t)_wrank > (SIZE_MAX - (size_t)base) / 104729u) {
        hawaii_fatal("HAWAII_SEED plus the MPI rank offset overflows");
    }
    return (size_t)base + 104729u * (size_t)_wrank;
}

/**
 * @brief Set up a native pair using the local run's seed selection policy.
 *
 * The driver and direct callers use this entry point for a local stream.
 * A nonzero seed is explicit. Zero selects the environment or an automatic
 * seed through @ref resolve_random_seed.
 */
MoleculeSystem init_ms_from_monomers(double mu, Monomer *m1, Monomer *m2, size_t seed)
{
    INIT_WRANK;
    return init_ms_from_monomers_with_resolved_seed(mu, m1, m2, resolve_random_seed(seed));
}

/**
 * @brief Initialize a native pair and its process's RNG from a resolved seed.
 *
 * The driver uses this when it must coordinate a seed between MPI ranks.
 * The caller supplies the final seed and has initialized the process rank.
 * @param[in] mu Pair reduced mass in atomic units.
 * @param[in] m1 Reference monomer settings.
 * @param[in] m2 Partner monomer settings.
 * @param[in] seed Final seed. Zero selects the deterministic mtwist default.
 * @return Molecular system owning its integration buffers.
 */
MoleculeSystem init_ms_from_monomers_with_resolved_seed(double mu, Monomer *m1, Monomer *m2,
                                                        size_t seed) {
    MoleculeSystem ms = {0};
    ms.monomer_count = 2;
    ms.mu = mu;
    if (ms.mu <= 0) {
        PRINT0("ERROR: invalid reduced mass (%.5e) -- must be positive  \n", ms.mu);
        exit(1);
    }
    
    time(&ms.init_rawtime);
    struct tm *init_timeinfo;
    init_timeinfo = localtime(&ms.init_rawtime);
     
    PRINT0("-------------------------------------------------------------------\n");
    PRINT0("CURRENT TIME: %04d-%02d-%02d %02d:%02d:%02d\n\n",  
           init_timeinfo->tm_year + 1900, init_timeinfo->tm_mon + 1, init_timeinfo->tm_mday,
           init_timeinfo->tm_hour,        init_timeinfo->tm_min,     init_timeinfo->tm_sec);

    {
        memcpy(&ms.m1, m1, sizeof(Monomer));
        memcpy(&ms.m2, m2, sizeof(Monomer));

        ms.m1.index = 1;
        ms.m2.index = 2;
    }

    PRINT0("    INITIALIZING MOLECULE SYSTEM %s-%s\n", display_monomer_type(ms.m1.t), display_monomer_type(ms.m2.t));
    PRINT0("Reduced mass of the molecule system: %.6e\n", mu);
    { 
        ms.m1.qp   = malloc((ms.m1.t%MODULO_BASE)   * sizeof(double));
        ms.m1.dVdq = malloc((ms.m1.t%MODULO_BASE)/2 * sizeof(double));

        if (m1->nswitch_histogram.filename != NULL) ms.m1.nswitch_histogram.filename = strdup(m1->nswitch_histogram.filename); 
        if (m1->jini_histogram_filename != NULL) ms.m1.jini_histogram_filename = strdup(m1->jini_histogram_filename); 
        if (m1->jfin_histogram_filename != NULL) ms.m1.jfin_histogram_filename = strdup(m1->jfin_histogram_filename); 

        PRINT0("1st monomer inertia tensor [%s]: ", display_monomer_type(ms.m1.t));
        switch (ms.m1.t) {
            case ATOM: PRINT0("(null)\n"); break;
            
            case LINEAR_MOLECULE_REQ_HALFINTEGER:
            case LINEAR_MOLECULE_REQ_INTEGER:
            case LINEAR_MOLECULE: PRINT0("%.3e %.3e\n", ms.m1.II[0], ms.m1.II[1]); break;
            
            case ROTOR_REQUANTIZED_ROTATION:
            case ROTOR: PRINT0("%.3e %.3e %.3e\n", ms.m1.II[0], ms.m1.II[1], ms.m1.II[2]); break;
        }

        if ((ms.m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms.m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
            assert(ms.m1.torque_cache_len > 0);
            ms.m1.torque_cache = (double*) malloc(ms.m1.torque_cache_len * sizeof(double));
            memset(ms.m1.torque_cache, 0, ms.m1.torque_cache_len * sizeof(double));
        }
    }

    {
        ms.m2.qp   = malloc((ms.m2.t%MODULO_BASE)   * sizeof(double));
        ms.m2.dVdq = malloc((ms.m2.t%MODULO_BASE)/2 * sizeof(double));

        if (m2->nswitch_histogram.filename != NULL) ms.m2.nswitch_histogram.filename = strdup(m2->nswitch_histogram.filename); 
        if (m2->jini_histogram_filename != NULL) ms.m2.jini_histogram_filename = strdup(m2->jini_histogram_filename); 
        if (m2->jfin_histogram_filename != NULL) ms.m2.jfin_histogram_filename = strdup(m2->jfin_histogram_filename); 
    
        PRINT0("2nd monomer inertia tensor [%s]: ", display_monomer_type(ms.m2.t));
        switch (ms.m2.t) {
            case ATOM: PRINT0("(null)\n"); break;

            case LINEAR_MOLECULE_REQ_HALFINTEGER:
            case LINEAR_MOLECULE_REQ_INTEGER:
            case LINEAR_MOLECULE: PRINT0("%.3e %.3e\n", ms.m2.II[0], ms.m2.II[1]); break;

            case ROTOR:                      PRINT0("%.3e %.3e %.3e\n", ms.m2.II[0], ms.m2.II[1], ms.m2.II[2]); break;
            case ROTOR_REQUANTIZED_ROTATION: PRINT0("%.3e %.3e %.3e\n", ms.m2.II[0], ms.m2.II[1], ms.m2.II[2]); break;
        }
    }
   
    ms.QP_SIZE = (ms.m1.t%MODULO_BASE) + (ms.m2.t%MODULO_BASE) + 6;
    ms.Q_SIZE  = ms.QP_SIZE / 2;

    ms.dVdq = malloc(ms.Q_SIZE * sizeof(double));
    ms.intermediate_q = malloc(ms.Q_SIZE * sizeof(double));
    
    memset(ms.intermolecular_qp, 0.0, 6 * sizeof(double));

    ms.seed = seed;
    mt_seed32((uint32_t)seed);

    PRINT0("Length of Q vector:  3 + %d + %d = %zu\n", (ms.m1.t % MODULO_BASE)/2, (ms.m2.t % MODULO_BASE)/2, ms.Q_SIZE); 
    PRINT0("Length of QP vector: 6 + %d + %d = %zu\n", (ms.m1.t % MODULO_BASE), (ms.m2.t % MODULO_BASE), ms.QP_SIZE);
    PRINT0("Generator seed is set to %zu\n", ms.seed);
    PRINT0("-------------------------------------------------------------------\n");

    return ms;
}

/**
 * @brief Convert the type and principal moments accepted by @ref init_ms to monomer settings.
 *
 * Pair examples can supply two equal moments for a linear molecule or three
 * moments for a rotor. Atoms have no internal moments.
 */
static Monomer monomer_from_type_and_inertia(MonomerType type, const double *inertia) {
    Monomer monomer = {.t = type};
    switch (type) {
        case ATOM:
            break;
        case LINEAR_MOLECULE:
        case LINEAR_MOLECULE_REQ_INTEGER:
        case LINEAR_MOLECULE_REQ_HALFINTEGER:
            assert(inertia[0] == inertia[1]);
            memcpy(monomer.II, inertia, 2 * sizeof(*inertia));
            break;
        case ROTOR:
            memcpy(monomer.II, inertia, sizeof(monomer.II));
            break;
        case ROTOR_REQUANTIZED_ROTATION:
            TODO("init_ms");
    }
    return monomer;
}

/**
 * @brief Initialize a native pair from monomer types and moments of inertia.
 *
 * This entry point supports pair examples that provide the types and moments
 * directly. Use @ref init_ms_from_monomers for calculations whose monomers
 * need further settings such as a torque cache.
 * @param[in] mu Pair reduced mass in atomic units.
 * @param[in] t1 Type of the reference monomer.
 * @param[in] t2 Type of the partner monomer.
 * @param[in] II1 Reference principal moments in atomic units. Use two for a
 *                linear molecule and three for a rotor. An atom accepts NULL.
 * @param[in] II2 Partner principal moments under the same convention.
 * @param[in] seed Nonzero explicit seed, or zero to select the seed via
 *                 @ref resolve_random_seed.
 * @return Molecular system owning its integration buffers.
 */
MoleculeSystem init_ms(double mu, MonomerType t1, MonomerType t2, double *II1, double *II2,
                       size_t seed) {
    Monomer m1 = monomer_from_type_and_inertia(t1, II1);
    Monomer m2 = monomer_from_type_and_inertia(t2, II2);
    return init_ms_from_monomers(mu, &m1, &m2, seed);
}

void free_stored_histogram(StoredHistogram *sh) 
{
    if (sh->filename != NULL) free(sh->filename);
    if ((sh->fp != stdout) && (sh->fp != NULL)) fclose(sh->fp);
}

void free_monomer(Monomer *monomer) {
    free(monomer->qp);
    free(monomer->dVdq);
    free_stored_histogram(&monomer->nswitch_histogram);
    if (monomer->jini_histogram) gsl_histogram_free(monomer->jini_histogram);
    if (monomer->jfin_histogram) gsl_histogram_free(monomer->jfin_histogram);
    free(monomer->jini_histogram_filename);
    free(monomer->jfin_histogram_filename);
    free(monomer->torque_cache);
    *monomer = (Monomer){0};
}

void free_ms(MoleculeSystem *ms) {
    free_monomer(&ms->m1);
    free_monomer(&ms->m2);
    for (size_t i = 2; i < ms->monomer_count; ++i)
        free_monomer(&ms->extra[i - 2].monomer);
    free(ms->extra);
    free(ms->intermediate_q);
    free(ms->dVdq);
}

const char* display_monomer_type(MonomerType t) {
    switch (t) {
        case ATOM:                            return "ATOM";
        case LINEAR_MOLECULE:                 return "LINEAR_MOLECULE";
        case LINEAR_MOLECULE_REQ_INTEGER:     return "LINEAR_MOLECULE_REQ_INTEGER";
        case LINEAR_MOLECULE_REQ_HALFINTEGER: return "LINEAR_MOLECULE_REQ_HALFINTEGER";
        case ROTOR:                           return "ROTOR";
        case ROTOR_REQUANTIZED_ROTATION:      return "ROTOR_REQUANTIZED_ROTATION";
    }

    UNREACHABLE("display_monomer_type");
    return NULL;
}

//void make_qp_odd(double *q, double *qp, size_t QP_SIZE) {
//    for (size_t k = 0; k < QP_SIZE; k += 2) {
//        qp[k + 1] = q[k / 2];
//    }
//}

/**
 * @brief Compute the effective moment of inertia for a distorted linear rotor.
 *
 * FLUX, FLUX_TRANSITION_FREQUENCY_SAMPLING, NMZ_FLUX, and rotor-bath
 * calculations use this correction. For the free-rotor R branch with
 * \f$\kappa = J_{\mathrm{lower}} + 1\f$, the line
 * wavenumber is \f$2\kappa B_{\mathrm{eff}}\f$, where
 * \f$B_{\mathrm{eff}} = B - 2D\kappa^2\f$ and \f$B\f$ is the rigid-rotor
 * constant in inverse centimetres.
 *
 * @param[in] inertia Positive rigid-rotor moment of inertia in atomic units.
 * @param[in] distortion Centrifugal distortion constant \f$D\f$ in inverse centimetres.
 * @param[in] kappa Angular-momentum argument in units of \f$\hbar\f$ with
 *                  the shift required by the caller's convention.
 * @return \f$I_{\mathrm{eff}} = I B / B_{\mathrm{eff}}\f$ in atomic units.
 *         Returns the input inertia at zero distortion.
 * @note With nonzero distortion, a nonpositive or NaN correction factor
 *       \f$B_{\mathrm{eff}}/B\f$ triggers @ref hawaii_fatal.
 */
double rotor_effective_inertia(double inertia, double distortion, double kappa) {
    if (distortion == 0.) return inertia;
    const double b = Planck / (8. * M_PI * M_PI * inertia * AMU * ALU * ALU) / LightSpeed_cm;
    const double factor = 1. - 2. * distortion * kappa * kappa / b;
    if (!(factor > 0.)) hawaii_fatal("Nonpositive rotor carrier");
    return inertia / factor;
}

double find_closest_integer(double j) 
/** 
 * @brief @ref find_closest_integer
 *
 * requantization to:
 *    0.0, 1.0, 2.0, 3.0 ...
 */ 
{
    return round(j); 
}

double find_closest_half_integer(double j) 
/** 
 * @brief @ref find_closest_half_integer
 *
 * requantization to:
 *    0.0, 0.5, 1.5, 2.5, 3.5 ...
 */ 
{

   if (j < 0.25) return 0.0;
    if (j < 1.0) {                  // Диапазон 0.25-1.0
        // Ближайшее к 0.5 или 1.5
        return (fabs(j - 0.5) < fabs(j - 1.5)) ? 0.5 : 1.5;
    }

    // Общий случай для j >= 1.0
   double r = 0.0;
    while (j - r >= 1.0) {
        r += 1.0;
    }
    
    // Выбираем между n.5 и (n+1).5
    double lower = r + 0.5;
    double higher = r + 1.5;
    return (fabs(j - lower) < fabs(j - higher)) ? lower : higher;
}


void j_monomer(Monomer *m, double j[3])
/** 
 * @brief @ref j_monomer computes the space-fixed angular momentum vector of a linear or asymmetric-rotor monomer.
 *  \f[ 
        [\textrm{linear molecule}]: j = \begin{bmatrix}
          - p_\theta \sin \varphi - p_\varphi \cos \varphi / \tan \theta \\
          p_\theta \cos \varphi - p_\varphi \sin \varphi / \tan \theta \\
          p_\varphi
        \end{bmatrix} 
 *  \f] 
 */ 
{
    switch (m->t) {
        case ATOM: TODO("j_monomer"); 
        case LINEAR_MOLECULE_REQ_INTEGER: 
        case LINEAR_MOLECULE_REQ_HALFINTEGER: 
        case LINEAR_MOLECULE: {
            double phi    = m->qp[IPHI]; 
            double pPhi   = m->qp[IPPHI];
            double theta  = m->qp[ITHETA];
            double pTheta = m->qp[IPTHETA];

            j[0] = -pTheta * sin(phi) - pPhi * cos(phi) / tan(theta);
            j[1] = pTheta * cos(phi) - pPhi * sin(phi) / tan(theta);
            j[2] = pPhi;
            break; 
        }
        case ROTOR_REQUANTIZED_ROTATION: 
        case ROTOR: {
            double phi    = m->qp[IPHI];
            double pPhi   = m->qp[IPPHI];
            double theta  = m->qp[ITHETA];
            double pTheta = m->qp[IPTHETA];
            double pPsi   = m->qp[IPPSI];
            double sinTheta = sin(theta);

            /* Space-fixed angular momentum for the active z-x-z Euler
             * convention used by angles_handler.cpp.  The linear rotor uses
             * spherical polar angles and therefore has a different formula. */
            double a = (pPsi - pPhi * cos(theta)) / sinTheta;
            j[0] = pTheta * cos(phi) + a * sin(phi);
            j[1] = pTheta * sin(phi) - a * cos(phi);
            j[2] =  pPhi;
            break;
        }
    }
}

void j_orbital(MoleculeSystem *ms, double j[3])
/** Compute space-fixed orbital angular momentum from spherical momenta. */
{
    double phi = ms->intermolecular_qp[IPHI];
    double pPhi = ms->intermolecular_qp[IPPHI];
    double theta = ms->intermolecular_qp[ITHETA];
    double pTheta = ms->intermolecular_qp[IPTHETA];

    j[0] = -pTheta * sin(phi) - pPhi * cos(phi) / tan(theta);
    j[1] =  pTheta * cos(phi) - pPhi * sin(phi) / tan(theta);
    j[2] =  pPhi;
}

/**
 * @brief Measure the reference rotor's angular momentum in mini-MD.
 *
 * Mini-MD and CO-Ar pair calculations use the magnitude in units of hbar
 * for rotor projection and dipole readout.
 */
double rotor_j(MoleculeSystem *ms) {
    double l[3];
    j_monomer(&ms->m1, l);
    return hypot(hypot(l[0], l[1]), l[2]);
}

/**
 * @brief Advance a free linear rotor about its fixed laboratory angular momentum.
 *
 * Used for empty baths and for the phase before the first thermal-average
 * entrance. The elapsed time is signed and is given in atomic units.
 */
void rotate_free_linear_rotor(Monomer *rotor, double elapsed) {
    if (elapsed == 0.) {
        return;
    }

    double l[3];
    j_monomer(rotor, l);
    const OrbitalVector axis = {l[0], l[1], l[2]};
    const double magnitude = vector3_norm(axis);
    if (magnitude < 1e-12) {
        return;
    }

    const OrbitalVector direction = vector3_radial_unit(rotor->qp[IPHI], rotor->qp[ITHETA]);
    const OrbitalVector tangent = vector3_cross(axis, direction);
    const double phase = magnitude * elapsed / rotor->II[0];
    const OrbitalVector next = vector3_add(vector3_scale(cos(phase), direction),
                                           vector3_scale(sin(phase) / magnitude, tangent));
    vector3_spherical_angles(next, &rotor->qp[IPHI], &rotor->qp[ITHETA]);
    rotor->qp[IPPHI] = axis.z;
    rotor->qp[IPTHETA] = vector3_dot(axis, vector3_azimuthal_unit(rotor->qp[IPHI]));
}

/**
 * @brief Set a canonical orbit at the upstream crossing of the entry sphere.
 *
 * The bath samplers use the same geometry for a supplied direction and impact
 * parameter. Lengths, reduced mass, and speed are in atomic units.
 * @return Free-flight time from the crossing to closest approach in atomic units.
 */
double set_incoming_pair_orbit(double qp[ORBITAL_QP_SIZE], double mu, double radius, double impact,
                               double speed, OrbitalVector direction, double direction_phi,
                               double impact_phi) {
    double chord = sqrt((radius - impact) * (radius + impact));

    OrbitalVector ephi = vector3_azimuthal_unit(direction_phi);
    OrbitalVector etheta = vector3_cross(ephi, direction);
    OrbitalVector transverse =
        vector3_add(vector3_scale(cos(impact_phi), etheta), vector3_scale(sin(impact_phi), ephi));

    OrbitalVector r =
        vector3_subtract(vector3_scale(impact, transverse), vector3_scale(chord, direction));
    vector3_spherical_angles(r, &qp[IPHI], &qp[ITHETA]);

    OrbitalVector local_phi = vector3_azimuthal_unit(qp[IPHI]);
    OrbitalVector local_theta = vector3_cross(local_phi, vector3_radial_unit(qp[IPHI], qp[ITHETA]));

    qp[IR] = radius;
    qp[IPR] = -mu * speed * chord / radius;
    qp[IPPHI] = mu * speed * vector3_cross(r, direction).z;
    qp[IPTHETA] = mu * speed * radius * vector3_dot(direction, local_theta);

    return chord / speed;
}

/**
 * @brief Sample a speed from a Maxwell distribution weighted by speed.
 *
 * The thermal pair sampler and the conditional mini-MD proposal use this
 * draw from the initialized mtwist stream.
 * @param[in] sigma Standard deviation of one velocity component in atomic units.
 * @return Sampled speed in atomic units.
 */
double sample_flux_weighted_speed(double sigma) {
    const double first = generate_open_uniform();
    const double second = generate_open_uniform();
    return sigma * sqrt(-2. * log(first * second));
}

/**
 * @brief Average the relative speed over thermal atoms at fixed molecule speed.
 *
 * The conditional mini-MD arrival intensity uses this moment of the shifted
 * Maxwell distribution. Near zero speed, use the series to avoid division by
 * the dimensionless speed.
 */
double mean_maxwell_relative_speed(double speed, double sigma) {
    const double a = speed / sigma;
    const double factor = sqrt(2. / M_PI);
    if (a < 1e-4) {
        return 2. * sigma * factor * (1. + a * a / 6.);
    }
    return sigma * (factor * exp(-a * a / 2.) + (a + 1. / a) * erf(a / sqrt(2.)));
}

/**
 * @brief Sample an incoming thermal pair orbit using the initialized mtwist stream.
 *
 * Draw uniformly by area on the impact disk and by speed from the Maxwell
 * incoming flux. This initializes thermal bath entrances and the provisional
 * pair solver.
 * @param[out] qp Canonical coordinates and momenta at the upstream crossing.
 * @param[in] mu Reduced mass in atomic units.
 * @param[in] radius Entry radius in bohr.
 * @param[in] sigma Standard deviation of a relative velocity component in atomic units.
 * @return The sampled impact parameter in bohr.
 */
double sample_incoming_pair_orbit(double qp[ORBITAL_QP_SIZE], double mu, double radius,
                                  double sigma) {
    const double impact = radius * sqrt(mt_drand());
    const double speed = sample_flux_weighted_speed(sigma);
    const double phi = 2. * M_PI * mt_drand();
    const double theta = acos(2. * generate_open_uniform() - 1.);
    const double psi = 2. * M_PI * mt_drand();

    set_incoming_pair_orbit(qp, mu, radius, impact, speed, vector3_radial_unit(phi, theta), phi,
                            psi);

    return impact;
}

double torque_monomer(Monomer *m)
// torque: T = dJ/dt 
/** 
 * @brief @ref torque_monomer computes the magnitude of torque (time-derivative of angular momentum) of passed-in monomer. 
 * Requires the derivative of potential Monomer::dVdq to be set within the monomer. 
 * <span style="color:red;">Currently, implemented only for linear molecules.</span>
 * \f[
       [\textrm{linear molecule}]: \tau = \begin{bmatrix}
            \displaystyle \sin \varphi \frac{\diff{V}}{\diff{\theta}} + \cos \varphi / \tan \theta \frac{\diff{V}}{\diff{\varphi}} \\
            \displaystyle -\cos \varphi \frac{\diff{V}}{\diff{\theta}} + \sin \varphi / \tan \theta \frac{\diff{V}}{\diff{\varphi}} \\
            \displaystyle -\frac{\diff{V}}{\diff{\varphi}}
        \end{bmatrix}
 * \f] 
 */ 
{
    switch (m->t) {
        case ATOM: return 0.0;
        case LINEAR_MOLECULE_REQ_INTEGER: 
        case LINEAR_MOLECULE_REQ_HALFINTEGER: 
        case LINEAR_MOLECULE: {
            double phi   = m->qp[IPHI];
            double theta = m->qp[ITHETA];

            double dVdphi   = m->dVdq[IPHI / 2];
            double dVdtheta = m->dVdq[ITHETA / 2];

            double torquex = sin(phi) * dVdtheta + cos(phi) / tan(theta) * dVdphi;
            double torquey = -cos(phi) * dVdtheta + sin(phi) / tan(theta) * dVdphi;
            double torquez = -dVdphi;

            return sqrt(torquex*torquex + torquey*torquey + torquez*torquez);
        }
        case ROTOR: 
        case ROTOR_REQUANTIZED_ROTATION: {
           TODO("torque_monomer");
        }
    }

    UNREACHABLE("torque_monomer");
}

void rhsMonomer(Monomer *m, double *deriv) 
/** 
 * @brief @ref rhsMonomer dispatches between computing the right-hand side of Hamilton's equations of motion
 * depending on the type of monomer. In addition to differentiating the kinetic energy, the derivatives of potential energy, 
 * which are taken from @ref Monomer::dVdq, are also added to compute the right-hand side.   
 * @ref rhsMonomer does not account for requantization which should happen after this function has been called.
 */ 
{
    switch (m->t) {
        case ATOM: break;
        case LINEAR_MOLECULE_REQ_INTEGER: 
        case LINEAR_MOLECULE_REQ_HALFINTEGER: 
        case LINEAR_MOLECULE: {
           double pPhi   = m->qp[IPPHI];
           double Theta  = m->qp[ITHETA];
           double pTheta = m->qp[IPTHETA];

           double sin_theta = sin(Theta);
           double cos_theta = cos(Theta);

           deriv[IPHI]    = pPhi / m->II[0] / sin_theta / sin_theta;
           deriv[IPPHI]   = -m->dVdq[IPHI/2];
           deriv[ITHETA]  = pTheta / m->II[0]; 
           deriv[IPTHETA] = pPhi * pPhi * cos_theta / m->II[0] / sin_theta / sin_theta / sin_theta - m->dVdq[ITHETA/2]; 
          
           break;                                                    
        }
        case ROTOR: {
          double pPhi   = m->qp[IPPHI];
          double theta  = m->qp[ITHETA];
          double pTheta = m->qp[IPTHETA];
          double psi    = m->qp[IPSI];
          double pPsi   = m->qp[IPPSI];

          double sin_theta = sin(theta);
          double cos_theta = cos(theta);

          double sin_psi = sin(psi); 
          double cos_psi = cos(psi);
          
          double t1 = (pPhi - pPsi * cos_theta) * sin_psi + pTheta * sin_theta * cos_psi;
          double t2 = (pPhi - pPsi * cos_theta) * cos_psi - pTheta * sin_theta * sin_psi; 
          deriv[IPHI] = t1 * sin_psi / (m->II[0] * sin_theta * sin_theta) + t2 * cos_psi / (m->II[1] * sin_theta * sin_theta);
          deriv[IPPHI] = -m->dVdq[IPHI/2]; 
   
          deriv[ITHETA] = t1 * cos_psi / (m->II[0] * sin_theta) - t2 * sin_psi / (m->II[1] * sin_theta);

          double t3 = pPhi * cos_theta - pPsi;
          double t4 = pPsi * cos_theta - pPhi; 
          deriv[IPTHETA] = -t3 * (t4 * (m->II[0] - m->II[1]) * cos_psi * cos_psi + \
                            pTheta * (m->II[0] - m->II[1]) * sin_theta * sin_psi * cos_psi + \
                            t4 * m->II[1]) / (m->II[0] * m->II[1] * sin_theta * sin_theta * sin_theta) - m->dVdq[ITHETA/2];

          deriv[IPSI] = -t1 * cos_theta * sin_psi / (m->II[0] * sin_theta * sin_theta) - \
                         t2 * cos_theta * cos_psi / (m->II[1] * sin_theta * sin_theta) + \
                         pPsi / m->II[2];
          deriv[IPPSI] = -t1*t2 / (m->II[0] * sin_theta * sin_theta) + t1*t2 / (m->II[1] * sin_theta * sin_theta) - m->dVdq[IPSI/2];
           
          break;                                                    
        }
        case ROTOR_REQUANTIZED_ROTATION: {
          TODO("rhsMonomer");
        }
    } 
}

void extract_dVdq_and_write_into_monomers(MoleculeSystem *ms) {
    size_t n1 = (ms->m1.t % MODULO_BASE) / 2, n2 = (ms->m2.t % MODULO_BASE) / 2;
    if (n1) memcpy(ms->m1.dVdq, ms->dVdq + 3, n1 * sizeof(double));
    if (n2) memcpy(ms->m2.dVdq, ms->dVdq + 3 + n1, n2 * sizeof(double));
}

static void extract_q(const double *qp, double *q, size_t size) {
    for (size_t k = 0; k < size; k += 2)
        q[k / 2] = qp[k];
}

static void extract_pair_q(const double *orbit, const Monomer *m1, const Monomer *m2, double *q) {
    size_t n1 = m1->t % MODULO_BASE;
    extract_q(orbit, q, ORBITAL_QP_SIZE);
    extract_q(m1->qp, q + 3, n1);
    extract_q(m2->qp, q + 3 + n1 / 2, m2->t % MODULO_BASE);
}

static void rhs_pair_orbit(const double *orbit, const Monomer *m1, const Monomer *m2, double mu,
                           double *q, double *dVdq, double *deriv) {
    extract_pair_q(orbit, m1, m2, q);
    dpes(q, dVdq);

    double pPhi = orbit[IPPHI];
    double Theta = orbit[ITHETA];
    double pTheta = orbit[IPTHETA];
    double R = orbit[IR];
    double pR = orbit[IPR];

    double R2 = R * R;
    double R3 = R2 * R;
    double sinTheta = sin(Theta);
    double cosTheta = cos(Theta);
    double sinTheta2 = sinTheta * sinTheta;
    double sinTheta3 = sinTheta2 * sinTheta;

    deriv[IR] = pR / mu;
    deriv[IPR] = pTheta * pTheta / (mu * R3) + pPhi * pPhi / (mu * R3 * sinTheta2) - dVdq[IR / 2];
    deriv[IPHI] = pPhi / (mu * R2 * sinTheta2);
    deriv[IPPHI] = -dVdq[IPHI / 2];
    deriv[ITHETA] = pTheta / (mu * R2);
    deriv[IPTHETA] = pPhi * pPhi * cosTheta / (mu * R2 * sinTheta3) - dVdq[ITHETA / 2];
}

void rhsIntermolecular(MoleculeSystem *ms, double *deriv) {
    rhs_pair_orbit(ms->intermolecular_qp, &ms->m1, &ms->m2, ms->mu, ms->intermediate_q, ms->dVdq,
                   deriv);
    extract_dVdq_and_write_into_monomers(ms);
}

/** @brief CVODE right-hand side for a reference monomer and its relative orbits. */
int rhs(realtype t, N_Vector y, N_Vector ydot, void *data) {
    UNUSED(t);

    assert(data != NULL);
    MoleculeSystem *ms = data;

    if (!ms->monomer_count || (ms->monomer_count > 2 && !ms->add_kinetic_coupling)) return -1;

    size_t size = molecule_system_qp_size(ms);
    if ((size_t)NV_LENGTH_S(y) != size || (size_t)NV_LENGTH_S(ydot) != size) return -1;

    double *qp = N_VGetArrayPointer(y), *deriv = N_VGetArrayPointer(ydot);
    put_qp_into_ms(ms, (Array){.data = qp, .n = size});
    size_t reference_angles = (ms->m1.t % MODULO_BASE) / 2;

    if (ms->monomer_count > 1) {
        rhsIntermolecular(ms, deriv);
    } else if (reference_angles) {
        memset(ms->m1.dVdq, 0, reference_angles * sizeof(double));
    }

    for (size_t i = 2; i < ms->monomer_count; ++i) {
        OrbitingMonomer *member = &ms->extra[i - 2];
        Monomer *partner = &member->monomer;
        double mu = ms->mu;
        if (partner->mass != ms->m2.mass) {
            double smaller = fmin(ms->m1.mass, partner->mass);
            mu = smaller / (1. + smaller / fmax(ms->m1.mass, partner->mass));
            if (!(mu > 0.) || !isfinite(mu)) return -1;
        }
        double q[3 + MAX_MONOMER_QP_SIZE], dVdq[3 + MAX_MONOMER_QP_SIZE];
        rhs_pair_orbit(member->qp, &ms->m1, partner, mu, q, dVdq,
                       deriv + ORBITAL_QP_SIZE * (i - 1));
        for (size_t k = 0; k < reference_angles; ++k) {
            ms->m1.dVdq[k] += dVdq[3 + k];
        }
        size_t partner_angles = (partner->t % MODULO_BASE) / 2;
        if (partner_angles)
            memcpy(partner->dVdq, dVdq + 3 + reference_angles, partner_angles * sizeof(double));
    }
    if (ms->monomer_count > 2) ms->add_kinetic_coupling(ms, qp, deriv);

    size_t offset = ORBITAL_QP_SIZE * (ms->monomer_count - 1);
    for (size_t i = 0; i < ms->monomer_count; ++i) {
        Monomer *monomer = molecule_system_monomer(ms, i);
        rhsMonomer(monomer, deriv + offset);
        offset += monomer->t % MODULO_BASE;
    }
    return 0;
}

gsl_matrix* compute_numerical_jac(void (*transform_angles)(double *qlab, double *qmol), double *qlab, size_t ninput_coordinates, size_t noutput_coordinates, size_t order)
/** 
 * @brief @ref compute_numerical_jac
 */ 
{
    gsl_matrix *jac = gsl_matrix_alloc(ninput_coordinates, noutput_coordinates);
    for (size_t i = 0; i < ninput_coordinates; ++i) {
        for (size_t j = 0; j < noutput_coordinates; ++j) {
            gsl_matrix_set(jac, i, j, 0.0);
        }
    }

    double *result = (double*) malloc(noutput_coordinates * sizeof(double));
    double *temp = (double*) malloc(noutput_coordinates * sizeof(double));

    double step = 1e-3;

    for (size_t i = 0; i < ninput_coordinates; ++i) {
        memset(result, 0, noutput_coordinates*sizeof(double));

        switch (order) {
            case 2: {
                double c = qlab[i];
                qlab[i] = c + step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] += 1.0/2.0 * temp[j]; 
                }

                qlab[i] = c - step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] -= 1.0/2.0 * temp[j]; 
                }

                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    gsl_matrix_set(jac, i, j, result[j]/step);
                }
                
                qlab[i] = c;
                break;
            }
            case 4: {
                // 1/12, −2/3, 0, 2/3, −1/12	
                double c = qlab[i]; 
                qlab[i] = c - 2*step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] += 1.0/12.0 * temp[j]; 
                }
                
                qlab[i] = c - step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] -= 2.0/3.0 * temp[j]; 
                }
                
                qlab[i] = c + step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] += 2.0/3.0 * temp[j]; 
                }

                qlab[i] = c + 2*step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] -= 1.0/12.0 * temp[j]; 
                }
                
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    gsl_matrix_set(jac, i, j, result[j]/step);
                }
                
                qlab[i] = c;
                break;
            }
            case 6: {
                // −1/60, 3/20, −3/4, 0, 3/4, −3/20, 1/60
                double c = qlab[i];

                qlab[i] = c - 3*step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] -= 1.0/60.0 * temp[j]; 
                }
                
                qlab[i] = c - 2*step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] += 3.0/20.0 * temp[j]; 
                }
                
                qlab[i] = c - step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] -= 3.0/4.0 * temp[j]; 
                }
                
                qlab[i] = c + step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] += 3.0/4.0 * temp[j]; 
                }
                
                qlab[i] = c + 2*step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] -= 3.0/20.0 * temp[j]; 
                }
                
                qlab[i] = c + 3*step;
                transform_angles(qlab, temp);
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    result[j] += 1.0/60.0 * temp[j]; 
                }
                
                for (size_t j = 0; j < noutput_coordinates; ++j) {
                    gsl_matrix_set(jac, i, j, result[j]/step);
                }
                        
                qlab[i] = c;
                break;
            }
            default: {
                assert(0 && "ERROR: only order = 2, 4 and 6 are implemented"); 
            }
        }
    }

    free(result);
    free(temp);
    
    return jac;
}

Array compute_numerical_derivatives(double (*f)(double *q), double *q, size_t len, size_t order)
/** 
 * @brief @ref compute_numerical_derivatives   
 */ 
{
    Array derivatives = create_array(len);
    
    double step = 1e-6;
    if (order == 4) {
        step = 1e-4;
    } else if (order == 6) {
        step = 1e-3;
    }

    for (size_t i = 0; i < len; ++i) {
        switch (order) {
            case 2: {
              // -1/2, 0, 1/2
              double c = q[i]; 
              double r = 0.0;

              q[i] = c + step;
              r += 1.0/2.0 * f(q);

              q[i] = c - step;
              r -= 1.0/2.0 * f(q);

              q[i] = c;
              derivatives.data[i] = r/step; 
              break; 
            }
            case 4: {
                // 1/12, −2/3, 0, 2/3, −1/12	
                double c = q[i];
                double r = 0.0;

                q[i] = c - 2*step;
                r += 1.0/12.0 * f(q);

                q[i] = c - step;
                r -= 2.0/3.0 * f(q);

                q[i] = c + step;
                r += 2.0/3.0 * f(q);

                q[i] = c + 2*step;
                r -= 1.0/12.0 * f(q);

                q[i] = c;
                derivatives.data[i] = r/step; 
                break;
            }
            case 6: {
                // −1/60, 3/20, −3/4, 0, 3/4, −3/20, 1/60
                double c = q[i];
                double r = 0.0;

                q[i] = c - 3*step;
                r -= 1.0/60.0 * f(q);

                q[i] = c - 2*step;
                r += 3.0/20.0 * f(q);

                q[i] = c - step;
                r -= 3.0/4.0 * f(q);

                q[i] = c + step;
                r += 3.0/4.0 * f(q);

                q[i] = c + 2*step;
                r -= 3.0/20.0 * f(q);

                q[i] = c + 3*step;
                r += 1.0/60.0 * f(q);

                q[i] = c;
                derivatives.data[i] = r/step;
                break;
            }
            default: {
                assert(0 && "ERROR: only order = 2, 4 and 6 are implemented"); 
            }
        }
    }

    return derivatives;
}

Array compute_numerical_rhs(MoleculeSystem *ms, size_t order)
/** 
 * @brief @ref compute_numerical_rhs Computes the right-hand side of Hamilton's equations of motion using finite-difference formulas. 
 * The returned Array contains derivatives whose order corresponds to variable ordering employed in the @ref MoleculeSystem structure.
 *
 * @param ms Pointer to the MoleculeSystem for which to compute the derivatives.
 * @param order Order of the finite-difference formula to employ for calculation. 
 */ 
{
    Array derivatives = create_array(ms->QP_SIZE);
    Array qp = create_array(ms->QP_SIZE);
   
    double step = 1e-6;
    if (order == 6) {
        step = 1e-3;
    }

    for (size_t i = 0; i < ms->QP_SIZE; ++i) {
        get_qp_from_ms(ms, &qp);

        if (i % 2 == 0) {
            switch (order) {
              case 2: {
                // −1/2, 0, 1/2
                double c = qp.data[i + 1];
                double r = 0.0;

                qp.data[i + 1] = c + step;
                put_qp_into_ms(ms, qp);
                r += 0.5 * Hamiltonian(ms);

                qp.data[i + 1] = c - step;
                put_qp_into_ms(ms, qp);
                r -= 0.5 * Hamiltonian(ms);
     
                qp.data[i + 1] = c; 
                put_qp_into_ms(ms, qp);

                derivatives.data[i] = r/step;
                break;
              }
              case 4: {
                // 1/12, −2/3, 0, 2/3, −1/12	
                double c = qp.data[i + 1];
                double r = 0.0;

                qp.data[i + 1] = c - 2*step;
                put_qp_into_ms(ms, qp);
                r += 1.0/12.0 * Hamiltonian(ms);
                
                qp.data[i + 1] = c - step;
                put_qp_into_ms(ms, qp);
                r -= 2.0/3.0 * Hamiltonian(ms);
                
                qp.data[i + 1] = c + step;
                put_qp_into_ms(ms, qp);
                r += 2.0/3.0 * Hamiltonian(ms);
                
                qp.data[i + 1] = c + 2*step;
                put_qp_into_ms(ms, qp);
                r -= 1.0/12.0 * Hamiltonian(ms);

                qp.data[i + 1] = c; 
                put_qp_into_ms(ms, qp);

                derivatives.data[i] = r/step; 
                break;
              }
              case 6: {
                // −1/60, 3/20, −3/4, 0, 3/4, −3/20, 1/60
                double c = qp.data[i + 1];
                double r = 0.0;

                qp.data[i + 1] = c - 3*step;
                put_qp_into_ms(ms, qp);
                r -= 1.0/60.0 * Hamiltonian(ms);
                
                qp.data[i + 1] = c - 2*step;
                put_qp_into_ms(ms, qp);
                r += 3.0/20.0 * Hamiltonian(ms);
                
                qp.data[i + 1] = c - step;
                put_qp_into_ms(ms, qp);
                r -= 3.0/4.0 * Hamiltonian(ms);
                
                qp.data[i + 1] = c + step;
                put_qp_into_ms(ms, qp);
                r += 3.0/4.0 * Hamiltonian(ms);
                
                qp.data[i + 1] = c + 2*step;
                put_qp_into_ms(ms, qp);
                r -= 3.0/20.0 * Hamiltonian(ms);
                
                qp.data[i + 1] = c + 3*step;
                put_qp_into_ms(ms, qp);
                r += 1.0/60.0 * Hamiltonian(ms);

                qp.data[i + 1] = c; 
                put_qp_into_ms(ms, qp);

                derivatives.data[i] = r/step; 
                break;
              }
              default: {
                assert(false);
              }
            }
        } else {
            switch (order) {
              case 2: {
                double c = qp.data[i - 1];
                double r = 0.0;

                qp.data[i - 1] = c + step;
                put_qp_into_ms(ms, qp);
                r += 0.5 * Hamiltonian(ms);

                qp.data[i - 1] = c - step;
                put_qp_into_ms(ms, qp);
                r -= 0.5 * Hamiltonian(ms);

                qp.data[i - 1] = c; 
                put_qp_into_ms(ms, qp);

                derivatives.data[i] = -r/step;
                break;
              }
              case 4: {
                double c = qp.data[i - 1];
                double r = 0.0;

                qp.data[i - 1] = c - 2*step;
                put_qp_into_ms(ms, qp);
                r += 1.0/12.0 * Hamiltonian(ms);
                
                qp.data[i - 1] = c - step;
                put_qp_into_ms(ms, qp);
                r -= 2.0/3.0 * Hamiltonian(ms);
                
                qp.data[i - 1] = c + step;
                put_qp_into_ms(ms, qp);
                r += 2.0/3.0 * Hamiltonian(ms);
                
                qp.data[i - 1] = c + 2*step;
                put_qp_into_ms(ms, qp);
                r -= 1.0/12.0 * Hamiltonian(ms);

                qp.data[i - 1] = c; 
                put_qp_into_ms(ms, qp);

                derivatives.data[i] = -r/step; 
                break;
              }
              case 6: {
                // −1/60, 3/20, −3/4, 0, 3/4, −3/20, 1/60
                double c = qp.data[i - 1];
                double r = 0.0;

                qp.data[i - 1] = c - 3*step;
                put_qp_into_ms(ms, qp);
                r -= 1.0/60.0 * Hamiltonian(ms);
                
                qp.data[i - 1] = c - 2*step;
                put_qp_into_ms(ms, qp);
                r += 3.0/20.0 * Hamiltonian(ms);
                
                qp.data[i - 1] = c - step;
                put_qp_into_ms(ms, qp);
                r -= 3.0/4.0 * Hamiltonian(ms);
                
                qp.data[i - 1] = c + step;
                put_qp_into_ms(ms, qp);
                r += 3.0/4.0 * Hamiltonian(ms);
                
                qp.data[i - 1] = c + 2*step;
                put_qp_into_ms(ms, qp);
                r -= 3.0/20.0 * Hamiltonian(ms);
                
                qp.data[i - 1] = c + 3*step;
                put_qp_into_ms(ms, qp);
                r += 1.0/60.0 * Hamiltonian(ms);

                qp.data[i - 1] = c; 
                put_qp_into_ms(ms, qp);

                derivatives.data[i] = -r/step; 
                break;
              }
              default: {
                assert(false);
              }
            }
        }
    }

    free_array(&qp);

    return derivatives;
}

/**
 * @brief Compute the rotational energy of one monomer.
 *
 * The pair Hamiltonian and the mini-MD ledger use the same expression. In
 * mini-MD it also isolates the energy jump at fixed geometry during projection.
 */
double monomer_kinetic_energy(const Monomer *monomer) {
    switch (monomer->t) {
        case ATOM:
            return 0.;
        case LINEAR_MOLECULE:
        case LINEAR_MOLECULE_REQ_INTEGER:
        case LINEAR_MOLECULE_REQ_HALFINTEGER: {
            const double axial_momentum = monomer->qp[IPPHI];
            const double polar_momentum = monomer->qp[IPTHETA];
            const double sin_theta = sin(monomer->qp[ITHETA]);
            return polar_momentum * polar_momentum / (2. * monomer->II[0]) +
                   axial_momentum * axial_momentum / (2. * monomer->II[1] * sin_theta * sin_theta);
        }
        case ROTOR:
        case ROTOR_REQUANTIZED_ROTATION: {
            const double theta = monomer->qp[ITHETA];
            const double psi = monomer->qp[IPSI];
            const double p_phi = monomer->qp[IPPHI];
            const double p_theta = monomer->qp[IPTHETA];
            const double p_psi = monomer->qp[IPPSI];
            const double sin_theta = sin(theta);
            const double cos_theta = cos(theta);
            const double sin_psi = sin(psi);
            const double cos_psi = cos(psi);
            const double j1 = (p_phi - p_psi * cos_theta) * sin_psi + p_theta * sin_theta * cos_psi;
            const double j2 = (p_phi - p_psi * cos_theta) * cos_psi - p_theta * sin_theta * sin_psi;
            return j1 * j1 / (2. * monomer->II[0] * sin_theta * sin_theta) +
                   j2 * j2 / (2. * monomer->II[1] * sin_theta * sin_theta) +
                   p_psi * p_psi / (2. * monomer->II[2]);
        }
    }
    UNREACHABLE("monomer_kinetic_energy");
    return 0.;
}

/**
 * @brief Transform a canonical relative orbit momentum to Cartesian components.
 *
 * Mini-MD uses this transform for the centre-of-mass changes and for energy.
 * Its multi-orbit RHS additionally requests the canonical derivatives.
 *
 * @param[in] orbit Canonical phase point ordered by Phi, Theta and R.
 * @param[out] workspace Optional momentum and its derivatives at fixed q or p.
 */
OrbitalVector orbit_cartesian_momentum(const double orbit[ORBITAL_QP_SIZE],
                                       OrbitalMomentum *workspace) {
    OrbitalVector er, et, ep;
    const double theta = orbit[ITHETA];
    vector3_spherical_basis(orbit[IPHI], theta, &er, &et, &ep);
    const double r = orbit[IR];
    const double sin_theta = sin(theta);
    const double radial = orbit[IPR];
    const double polar = orbit[IPTHETA] / r;
    const double azimuthal = orbit[IPPHI] / (r * sin_theta);
    const OrbitalVector tangent =
        vector3_add(vector3_scale(polar, et), vector3_scale(azimuthal, ep));
    const OrbitalVector momentum = vector3_add(vector3_scale(radial, er), tangent);
    if (workspace) {
        const double cos_theta = cos(theta);
        workspace->p = momentum;
        workspace->dp[0] = vector3_scale(1. / (r * sin_theta), ep);
        workspace->dp[1] = vector3_scale(1. / r, et);
        workspace->dp[2] = er;
        const OrbitalVector phi_basis =
            vector3_add(vector3_scale(sin_theta, er), vector3_scale(cos_theta, et));
        workspace->dq[0] =
            vector3_subtract(vector3_scale(radial * sin_theta + polar * cos_theta, ep),
                             vector3_scale(azimuthal, phi_basis));
        const OrbitalVector polar_derivative =
            vector3_subtract(vector3_scale(radial, et), vector3_scale(polar, er));
        workspace->dq[1] = vector3_subtract(polar_derivative,
                                            vector3_scale(azimuthal * cos_theta / sin_theta, ep));
        workspace->dq[2] = vector3_scale(-1. / r, tangent);
    }
    return momentum;
}

/**
 * @brief Compute the kinetic energy in the active centre-of-mass frame.
 *
 * Keep the native pair expression for pair modes and the one-atom mini-MD
 * limit. With several atoms, include the recoil energy of the shared molecule.
 */
double kinetic_energy(MoleculeSystem *ms) {
    if (ms->monomer_count == 2) {
        const double *orbit = ms->intermolecular_qp;
        const double p_phi = orbit[IPPHI];
        const double p_theta = orbit[IPTHETA];
        const double p_r = orbit[IPR];
        const double r = orbit[IR];
        const double sin_theta = sin(orbit[ITHETA]);
        const double translation = p_r * p_r / (2. * ms->mu) +
                                   p_theta * p_theta / (2. * ms->mu * r * r) +
                                   p_phi * p_phi / (2. * ms->mu * r * r * sin_theta * sin_theta);
        return translation + monomer_kinetic_energy(&ms->m1) + monomer_kinetic_energy(&ms->m2);
    }

    double energy = monomer_kinetic_energy(&ms->m1);
    OrbitalVector total_momentum = {0};
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        const Monomer *partner = molecule_system_monomer(ms, i);
        const OrbitalVector momentum = orbit_cartesian_momentum(molecule_system_orbit(ms, i), NULL);
        energy += vector3_dot(momentum, momentum) / (2. * partner->mass);
        energy += monomer_kinetic_energy(partner);
        total_momentum = vector3_add(total_momentum, momentum);
    }
    if (ms->monomer_count > 1) {
        energy += vector3_dot(total_momentum, total_momentum) / (2. * ms->m1.mass);
    }
    return energy;
}

Monomer *molecule_system_monomer(MoleculeSystem *ms, size_t index) {
    assert(index < ms->monomer_count);
    if (index == 0) return &ms->m1;
    if (index == 1) return &ms->m2;
    return &ms->extra[index - 2].monomer;
}

double *molecule_system_orbit(MoleculeSystem *ms, size_t index) {
    assert(index > 0 && index < ms->monomer_count);
    return index == 1 ? ms->intermolecular_qp : ms->extra[index - 2].qp;
}

OrbitWorkspace *molecule_system_orbit_work(MoleculeSystem *ms, size_t index) {
    assert(index > 0 && index < ms->monomer_count);
    return index == 1 ? &ms->m2_orbit_work : &ms->extra[index - 2].work;
}

size_t molecule_system_qp_size(const MoleculeSystem *ms) {
    assert(ms->monomer_count > 0);
    size_t size = ORBITAL_QP_SIZE * (ms->monomer_count - 1) + ms->m1.t % MODULO_BASE;
    if (ms->monomer_count > 1) size += ms->m2.t % MODULO_BASE;
    for (size_t i = 2; i < ms->monomer_count; ++i)
        size += ms->extra[i - 2].monomer.t % MODULO_BASE;
    return size;
}

/* Orbit blocks (Phi, pPhi, Theta, pTheta, R, pR), then internal monomer blocks. */
void put_qp_into_ms(MoleculeSystem *ms, Array qp) {
    assert(qp.n == molecule_system_qp_size(ms));
    size_t offset = 0;
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        memcpy(molecule_system_orbit(ms, i), qp.data + offset, ORBITAL_QP_SIZE * sizeof(double));
        offset += ORBITAL_QP_SIZE;
    }
    for (size_t i = 0; i < ms->monomer_count; ++i) {
        Monomer *monomer = molecule_system_monomer(ms, i);
        size_t size = monomer->t % MODULO_BASE;
        if (size) memcpy(monomer->qp, qp.data + offset, size * sizeof(double));
        offset += size;
    }
}

void get_qp_from_ms(MoleculeSystem *ms, Array *qp) {
    assert(qp->n == molecule_system_qp_size(ms));
    size_t offset = 0;
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        memcpy(qp->data + offset, molecule_system_orbit(ms, i), ORBITAL_QP_SIZE * sizeof(double));
        offset += ORBITAL_QP_SIZE;
    }
    for (size_t i = 0; i < ms->monomer_count; ++i) {
        Monomer *monomer = molecule_system_monomer(ms, i);
        size_t size = monomer->t % MODULO_BASE;
        if (size) memcpy(qp->data + offset, monomer->qp, size * sizeof(double));
        offset += size;
    }
}

void extract_q_and_write_into_ms(MoleculeSystem *ms) {
    extract_pair_q(ms->intermolecular_qp, &ms->m1, &ms->m2, ms->intermediate_q);
}

void extract_orbit_pair_q(MoleculeSystem *ms, size_t index, double *q) {
    extract_pair_q(molecule_system_orbit(ms, index), &ms->m1, molecule_system_monomer(ms, index),
                   q);
}

void invert_momenta(MoleculeSystem *ms) 
/** 
 * @brief @ref invert_momenta
 */
{
    for (size_t i = 1; i < 6; i += 2) {
        ms->intermolecular_qp[i] = -ms->intermolecular_qp[i];
    }

    for (size_t i = 1; i < (ms->m1.t%MODULO_BASE); i += 2) {
        ms->m1.qp[i] = -ms->m1.qp[i];
    }
    
    for (size_t i = 1; i < (ms->m2.t%MODULO_BASE); i += 2) {
        ms->m2.qp[i] = -ms->m2.qp[i];
    }
}

/**
 * @brief Evaluate the Hamiltonian of the current active composition.
 *
 * Pair modes keep their native callback coordinates. Mini-MD sums the
 * reference-atom potentials over the active orbits and uses the same
 * centre-of-mass energy as the equations of motion.
 */
double Hamiltonian(MoleculeSystem *ms) {
    if (ms->monomer_count == 2) {
        extract_q_and_write_into_ms(ms);
        const double potential = pes(ms->intermediate_q);
        return kinetic_energy(ms) + potential;
    }

    double energy = kinetic_energy(ms);
    double q[3 + MAX_MONOMER_QP_SIZE];
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        extract_orbit_pair_q(ms, i, q);
        energy += pes(q);
    }
    return energy;
}

/**
 * @brief Draw from the open unit interval using the initialized mtwist stream.
 *
 * Mini-MD needs positive variates for logarithms and polar angles away from
 * the coordinate singularities.
 */
double generate_open_uniform(void) {
    double value;
    do {
        value = mt_drand();
    } while (value == 0.);
    return value;
}

/**
 * @brief Sample the waiting time to the next event of a Poisson process using mtwist.
 *
 * @param mean Finite, nonnegative mean waiting time, in the caller's time units.
 * @return A finite waiting time in the same units. Zero mean disables the wait.
 *         Positive waits outside the representable range use the nearest finite endpoint.
 */
double generate_exponential_wait(double mean) {
    if (!isfinite(mean) || mean < 0.)
        hawaii_fatal("Mean waiting time must be finite and nonnegative");
    if (mean == 0.) return 0.;

    // Invert the exponential CDF for a unit-mean wait, then scale by the mean.
    const double unit_wait = -log1p(-generate_open_uniform());
    if (unit_wait > 1. && mean >= DBL_MAX / unit_wait) return DBL_MAX;
    return fmax(DBL_TRUE_MIN, mean * unit_wait);
}

double generate_normal(double sigma) 
/*
 * Generate normally distributed variable using Box-Muller method
 */
{
    bool success = false;

    double r;

    do {
        double U = mt_drand();
        double V = mt_drand();

        double logU = log(U);
        if (isnan(logU) || (isinf(logU) != 0)) {
            // printf("WARNING: generate U failed\n"); 
            continue;    
        }

        r = sigma * sqrt(-2 * logU) * cos(2.0 * M_PI * V);
        success = true;
    } while(!success);

    return r;
}

/**
 * @brief Draw an isotropic linear-rotor orientation from the initialized mtwist stream.
 * @param[in,out] rotor Linear monomer with allocated canonical coordinates.
 * @param[in] open_polar Exclude zero from the polar draw to avoid the south pole.
 */
static void linear_rotor_set_isotropic_angles(Monomer *rotor, bool open_polar) {
    rotor->qp[IPHI] = 2. * M_PI * mt_drand();
    const double polar_draw = open_polar ? generate_open_uniform() : mt_drand();
    rotor->qp[ITHETA] = acos(2. * polar_draw - 1.);
}

/**
 * @brief Convert a local linear-rotor momentum into its canonical azimuthal momentum.
 *
 * The local component is measured per unit arc on the orientation sphere.
 * Thermal and fixed-angular-momentum sampling use the same spherical metric
 * factor at the current polar angle.
 */
double linear_rotor_canonical_p_phi(const Monomer *rotor, double local_momentum) {
    return local_momentum * sin(rotor->qp[ITHETA]);
}

/**
 * @brief Set linear-rotor momenta from a magnitude and an angle in the tangent plane.
 *
 * The rotor orientation is set first. The angle is in radians and the
 * angular momentum is in atomic units.
 */
static void linear_rotor_set_tangent_momentum(Monomer *rotor, double j, double angle) {
    rotor->qp[IPTHETA] = j * cos(angle);
    rotor->qp[IPPHI] = linear_rotor_canonical_p_phi(rotor, j * sin(angle));
}

/**
 * @brief Draw an isotropic linear-rotor phase point at fixed angular momentum.
 *
 * Gordon and Mini-MD use the initialized mtwist
 * stream. The orientation is sampled first, followed by the tangent momentum direction.
 * @param[in,out] rotor Linear monomer whose canonical phase point is set.
 * @param[in] j Nonnegative angular momentum magnitude in atomic units.
 */
void sample_rotor_at_fixed_j(Monomer *rotor, double j) {
    linear_rotor_set_isotropic_angles(rotor, true);
    linear_rotor_set_tangent_momentum(rotor, j, 2.0 * M_PI * mt_drand());
}

/**
 * @brief Draw coordinates for volume sampling of a pair phase point.
 *
 * Sample the separation with density proportional to R squared between
 * the configured radial bounds, and sample the orbit and monomer angles
 * isotropically in the laboratory frame.
 */
void q_generator(MoleculeSystem *ms, const CalcParams *params) {
    assert(params->sampler_Rmin > 0);
    assert(params->sampler_Rmax > 0);

    double RMIN = params->sampler_Rmin;
    double RMAX = params->sampler_Rmax;

    double R3 = mt_drand()*(RMAX*RMAX*RMAX - RMIN*RMIN*RMIN) + RMIN*RMIN*RMIN;

    ms->intermolecular_qp[IR]     = pow(R3, 1.0/3.0);
    ms->intermolecular_qp[IPHI]   = mt_drand() * 2.0 * M_PI;
    ms->intermolecular_qp[ITHETA] = acos(2.0*mt_drand() - 1.0);

    switch (ms->m1.t) {
        case ATOM: break;
        case LINEAR_MOLECULE_REQ_INTEGER:
        case LINEAR_MOLECULE_REQ_HALFINTEGER:
        case LINEAR_MOLECULE: {
            linear_rotor_set_isotropic_angles(&ms->m1, false);
            break;
        }
        case ROTOR: {
          ms->m1.qp[IPHI]   = mt_drand() * 2.0 * M_PI;
          ms->m1.qp[ITHETA] = acos(2.0*mt_drand() - 1.0);
          ms->m1.qp[IPSI]   = mt_drand() * 2.0 * M_PI;
          break;
        }                        
        case ROTOR_REQUANTIZED_ROTATION: { 
          TODO("q_generator");
        }
    } 
    
    switch (ms->m2.t) {
        case ATOM: break;
        case LINEAR_MOLECULE_REQ_INTEGER:
        case LINEAR_MOLECULE_REQ_HALFINTEGER:
        case LINEAR_MOLECULE: {
            linear_rotor_set_isotropic_angles(&ms->m2, false);
            break;
        }
        case ROTOR: {
          ms->m2.qp[IPHI]   = mt_drand() * 2.0 * M_PI;
          ms->m2.qp[ITHETA] = acos(2.0*mt_drand() - 1.0);
          ms->m2.qp[IPSI]   = mt_drand() * 2.0 * M_PI;
          break;
        }                        
        case ROTOR_REQUANTIZED_ROTATION: { 
          TODO("q_generator");
        }
    }
}

/**
 * @brief Draw the thermal linear-rotor momenta for pair phase-space sampling.
 *
 * Use independent Gaussians in the local tangent plane and express the
 * resulting momenta in the canonical coordinates used by the pair RHS.
 */
static void p_generator_linear_molecule(Monomer *m, double Temperature)
{
    const double sigma = sqrt(m->II[0] / kBinv_Hartree * Temperature);
    const double polar_draw = generate_normal(1.0);
    const double azimuth_draw = generate_normal(1.0);

    assert(m->II[0] == m->II[1]);
    m->qp[IPPHI] = linear_rotor_canonical_p_phi(m, sigma) * azimuth_draw;
    m->qp[IPTHETA] = sigma * polar_draw;
}

static void p_generator_rotor(Monomer *m, double Temperature)
{
    double theta = m->qp[ITHETA]; 
    double psi = m->qp[IPSI]; 
    
    double sqrt_IIx = sqrt(m->II[0] / kBinv_Hartree * Temperature);
    double sqrt_IIy = sqrt(m->II[1] / kBinv_Hartree * Temperature);
    double sqrt_IIz = sqrt(m->II[2] / kBinv_Hartree * Temperature);

    double sin_theta, cos_theta;
    double sin_psi, cos_psi;

    sincos(theta, &sin_theta, &cos_theta);
    sincos(psi, &sin_psi, &cos_psi);
    
    double x0 = generate_normal(1.0);
    double x1 = generate_normal(1.0);
    double x2 = generate_normal(1.0);

    m->qp[IPPHI]   = sqrt_IIx * sin_theta * sin_psi * x0 + sqrt_IIy * sin_theta * cos_psi * x1 + sqrt_IIz * cos_theta * x2;
    m->qp[IPTHETA] = sqrt_IIx * cos_psi * x0 - sqrt_IIy * sin_psi * x1;
    m->qp[IPPSI]   = sqrt_IIz * x2;
}


void p_generator_flux(MoleculeSystem *ms, double Temperature)
/**
 * @brief Function @ref p_generator samples momenta \f$ p \f$ from distribution \f$ \rho \sim e^{-K/kT} \f$ at given temperature. 
 */ 
{
    double sqrt_MUKT = sqrt(ms->mu / kBinv_Hartree * Temperature);
    double sinTheta = sin(ms->intermolecular_qp[ITHETA]);

    // NOTE: only 3 x-values are generated; the x-values for monomers are generated in the corresponding p_generator_... functions 
    for (size_t i = 0; i < 3; ++i) { 
        ms->intermediate_q[i] = generate_normal(1.0);
    }

    ms->intermolecular_qp[IPPHI]   = sqrt_MUKT * ms->intermolecular_qp[IR] * sinTheta * ms->intermediate_q[0];
    ms->intermolecular_qp[IPTHETA] = sqrt_MUKT * ms->intermolecular_qp[IR]            * ms->intermediate_q[1];

    double a = 1.0 / (2 * ms->mu / kBinv_Hartree* Temperature);  // exponent coefficient
    double u = mt_drand();
    double q = sqrt(-log(1 - u) / a);
    ms->intermolecular_qp[IPR]     = -fabs(q);

    switch (ms->m1.t) {
        case ATOM: break;
        case LINEAR_MOLECULE_REQ_INTEGER:
        case LINEAR_MOLECULE_REQ_HALFINTEGER:
        case LINEAR_MOLECULE: {
          p_generator_linear_molecule(&ms->m1, Temperature);
          break;
        }
        case ROTOR: {
          p_generator_rotor(&ms->m1, Temperature);
          break;
        }
        case ROTOR_REQUANTIZED_ROTATION: { 
          TODO("p_generator");
        }
    }

    switch (ms->m2.t) {
        case ATOM: break;
        case LINEAR_MOLECULE_REQ_INTEGER:
        case LINEAR_MOLECULE_REQ_HALFINTEGER:
        case LINEAR_MOLECULE: {
          p_generator_linear_molecule(&ms->m2, Temperature);
          break;
        }
        case ROTOR: {
          p_generator_rotor(&ms->m2, Temperature);
          break;
        }
        case ROTOR_REQUANTIZED_ROTATION: { 
          TODO("p_generator");
        }
    }
}


void p_generator(MoleculeSystem *ms, double Temperature)
/**
 * @brief Function @ref p_generator samples momenta \f$ p \f$ from distribution \f$ \rho \sim e^{-K/kT} \f$ at given temperature. 
 */ 
{
    double sqrt_MUKT = sqrt(ms->mu / kBinv_Hartree * Temperature);
    double sinTheta = sin(ms->intermolecular_qp[ITHETA]);

    // NOTE: only 3 x-values are generated; the x-values for monomers are generated in the corresponding p_generator_... functions 
    for (size_t i = 0; i < 3; ++i) { 
        ms->intermediate_q[i] = generate_normal(1.0);
    }

    ms->intermolecular_qp[IPPHI]   = sqrt_MUKT * ms->intermolecular_qp[IR] * sinTheta * ms->intermediate_q[0];
    ms->intermolecular_qp[IPTHETA] = sqrt_MUKT * ms->intermolecular_qp[IR]            * ms->intermediate_q[1];
    ms->intermolecular_qp[IPR]     = sqrt_MUKT * ms->intermediate_q[2];
    
    switch (ms->m1.t) {
        case ATOM: break;
        case LINEAR_MOLECULE_REQ_INTEGER:
        case LINEAR_MOLECULE_REQ_HALFINTEGER:
        case LINEAR_MOLECULE: {
          p_generator_linear_molecule(&ms->m1, Temperature);
          break;
        }
        case ROTOR: {
          p_generator_rotor(&ms->m1, Temperature);
          break;
        }
        case ROTOR_REQUANTIZED_ROTATION: { 
          TODO("p_generator");
        }
    }

    switch (ms->m2.t) {
        case ATOM: break;
        case LINEAR_MOLECULE_REQ_INTEGER:
        case LINEAR_MOLECULE_REQ_HALFINTEGER:
        case LINEAR_MOLECULE: {
          p_generator_linear_molecule(&ms->m2, Temperature);
          break;
        }
        case ROTOR: {
          p_generator_rotor(&ms->m2, Temperature);
          break;
        }
        case ROTOR_REQUANTIZED_ROTATION: { 
          TODO("p_generator");
        }
    }
}

bool reject(MoleculeSystem *ms, double Temperature, double pesmin)
/**
 * @brief @ref reject applies the rejection step to the phase-point that is stored in the @ref MoleculeSystem. 
 * It presupposes that the provided phase-point is sampled from \f$ \rho \sim e^{-K/kT} \f$ using @ref q_generator and 
 * @ref p_generator functions. The random variable \f$ u \sim U[0, 1] \f$ is chosen, to determine whether the current 
 * phase-point is to be accepted with probability \f$ \rho \sim \exp(-H/kT) \f$.   
 */
{
    static double PRECAUTION_FACTOR = 1.5;

    double u = mt_drand(); 

    double Mval = exp(-pesmin * kBinv_Hartree / Temperature); 
    double M = PRECAUTION_FACTOR * Mval;

    double kin_part = kinetic_energy(ms); 
    extract_q_and_write_into_ms(ms);
    double pot_part = pes(ms->intermediate_q);

    if (pot_part < pesmin) {
        String_Builder sb_for_q = {0};
        for (size_t i = 0; i < ms->Q_SIZE; ++i) {
            sb_append_format(&sb_for_q, "%.5e", ms->intermediate_q[i]); 
            if (i != ms->Q_SIZE - 1) {
                sb_append_cstring(&sb_for_q, ", ");
            } 
        }
        
        WARNING("rejection step :: Found potential energy value (%.5e) smaller than provided minimum (%.5e) at configuration:\n %s\n",
                pot_part, pesmin, sb_for_q.items);

        sb_free(&sb_for_q);
    } 

    double proposal = exp(-kin_part * kBinv_Hartree / Temperature); 
    double desired  = exp(-(kin_part + pot_part) * kBinv_Hartree / Temperature);

    double weight = desired / proposal / M;
    return weight < u;
}

void calculate_M0(MoleculeSystem *ms, CalcParams *params, double Temperature, double *m, double *q)
/** 
 * @brief @ref calculate_M0
 * Running mean/variance formulas taken from GSL 1.15
 * https://github.com/ampl/gsl/blob/master/monte/plain.c 
 */ 
{
    assert(params->initialM0_npoints > 0);
    assert(fabs(params->pesmin) > 1e-15);

    size_t counter = 0;
    size_t desired_dist = 0;
    size_t integral_counter = 0;

    double d1[3];
    double d2[3];
    double fval;

    *m = 0.0;
    *q = 0.0;

    size_t print_every_nth_iteration = 1;
    switch (params->ps) {
        case PAIR_STATE_FREE_AND_METASTABLE: print_every_nth_iteration = 1000000; break;
        case PAIR_STATE_BOUND:               print_every_nth_iteration = 1000;    break;
        case PAIR_STATE_ALL:                 print_every_nth_iteration = 1000000; break;
        case PAIR_STATE_NONE: UNREACHABLE("calculate_M0");
        case PAIR_STATE_COUNT: UNREACHABLE("calculate_M0");
    } 
   
    while (integral_counter < params->initialM0_npoints) {
        q_generator(ms, params);
        p_generator(ms, Temperature);

        double energy = Hamiltonian(ms);
        ++counter;

        if (!reject(ms, Temperature, params->pesmin)) {
            ++desired_dist;

            if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
                if (energy < 0.0) continue; 
            }

            if (params->ps == PAIR_STATE_BOUND) {
                if (energy > 0.0) continue;
            }
    
            extract_q_and_write_into_ms(ms);
            (*dipole_1)(ms->intermediate_q, d1);
            (*dipole_2)(ms->intermediate_q, d2);
            
            fval = d1[0]*d2[0] + d1[1]*d2[1] + d1[2]*d2[2]; 
            double diff = fval - *m;
            *m += diff / (integral_counter + 1.0);
            *q += diff * diff * (integral_counter / (integral_counter + 1.0));
            integral_counter++;

            if (integral_counter % print_every_nth_iteration == 0) {
                double M0_est = *m * ZeroCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
                double M0std_est = sqrt(*q / integral_counter / (integral_counter - 1)) * ZeroCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
                printf("[calculate_M0] %zu/%zu points: \t M0 = %.5e +/- %.5e\n", integral_counter, params->initialM0_npoints, M0_est, M0std_est);
            }
        }
    } 
    
    *m = *m * ZeroCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
    *q = sqrt(*q / integral_counter / (integral_counter - 1)) * ZeroCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
}

void compute_dHdp(MoleculeSystem *ms, gsl_matrix* dHdp) 
/** 
 * @brief @ref compute_dHdp
 */ 
{
    double R      = ms->intermolecular_qp[IR];
    double pR     = ms->intermolecular_qp[IPR];
    double pPhi   = ms->intermolecular_qp[IPPHI];
    double Theta  = ms->intermolecular_qp[ITHETA];
    double pTheta = ms->intermolecular_qp[IPTHETA];
    
    double sinTheta = sin(Theta);

    // strange choice to use /2... 
    gsl_matrix_set(dHdp, 0, IPHI/2,   pPhi / (ms->mu * R * R * sinTheta * sinTheta));
    gsl_matrix_set(dHdp, 0, ITHETA/2, pTheta / (ms->mu * R * R));
    gsl_matrix_set(dHdp, 0, IR/2,     pR / ms->mu);
    
    double rhs_monomer1[ms->m1.t%MODULO_BASE];
    rhsMonomer(&ms->m1, rhs_monomer1);
    for (size_t i = 0; i < ms->m1.t%MODULO_BASE; i += 2) {
        gsl_matrix_set(dHdp, 0, i/2 + 6/2, rhs_monomer1[i]);
    }

    double rhs_monomer2[ms->m2.t%MODULO_BASE];
    rhsMonomer(&ms->m2, rhs_monomer2);
    for (size_t i = 0; i < ms->m2.t%MODULO_BASE; i += 2) {
        gsl_matrix_set(dHdp, 0, i/2 + 6/2 + ms->m1.t%MODULO_BASE/2, rhs_monomer2[i]);
    }
}

void calculate_M2(MoleculeSystem *ms, CalcParams *params, double Temperature, double *m, double *q)
/** 
 * @brief @ref calculate_M2
 * Running mean/variance formulas taken from GSL 1.15
 * https://github.com/ampl/gsl/blob/master/monte/plain.c 
 */ 
{
    assert(params->initialM2_npoints > 0);
    assert(fabs(params->pesmin) > 1e-15);

    double h = 1.0e-3;

    gsl_matrix *D           = gsl_matrix_alloc(ms->Q_SIZE, 3);
    gsl_matrix *dHdp        = gsl_matrix_alloc(1, ms->Q_SIZE);
    gsl_matrix *dip_lab_dot = gsl_matrix_alloc(1, 3);
    
    size_t counter = 0;
    size_t desired_dist = 0;
    size_t integral_counter = 0;

    *m = 0.0;
    *q = 0.0;

    size_t print_every_nth_iteration = 1;
    switch (params->ps) {
        case PAIR_STATE_FREE_AND_METASTABLE: print_every_nth_iteration = 100000; break;
        case PAIR_STATE_BOUND:               print_every_nth_iteration = 1000; break;
        case PAIR_STATE_ALL:                 print_every_nth_iteration = 100000; break;
        case PAIR_STATE_NONE: UNREACHABLE("calculate_M2"); 
        case PAIR_STATE_COUNT: UNREACHABLE("calculate_M2"); 
    } 

    while (integral_counter < params->initialM2_npoints) {
        q_generator(ms, params);
        p_generator(ms, Temperature);

        double energy = Hamiltonian(ms);
        ++counter;

        if (!reject(ms, Temperature, params->pesmin)) {
            ++desired_dist;

            if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
                if (energy < 0.0) continue; 
            }

            if (params->ps == PAIR_STATE_BOUND) {
                if (energy > 0.0) continue;
            }
            
            extract_q_and_write_into_ms(ms);
    
            double dp[3];
            double dm[3];

            for (size_t i = 0; i < ms->Q_SIZE; ++i) {
                double tmp = ms->intermediate_q[i];
              
                ms->intermediate_q[i] = tmp + h;
                (*dipole_1)(ms->intermediate_q, dp);
                
                ms->intermediate_q[i] = tmp - h;
                (*dipole_1)(ms->intermediate_q, dm);

                gsl_matrix_set(D, i, 0, (dp[0] - dm[0])/(2.0*h)); 
                gsl_matrix_set(D, i, 1, (dp[1] - dm[1])/(2.0*h)); 
                gsl_matrix_set(D, i, 2, (dp[2] - dm[2])/(2.0*h)); 

                ms->intermediate_q[i] = tmp;
            } 

            compute_dHdp(ms, dHdp); 

            gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, dHdp, D, 0.0, dip_lab_dot);
            
            double fval = gsl_matrix_get(dip_lab_dot, 0, 0)*gsl_matrix_get(dip_lab_dot, 0, 0) + \
                          gsl_matrix_get(dip_lab_dot, 0, 1)*gsl_matrix_get(dip_lab_dot, 0, 1) + \
                          gsl_matrix_get(dip_lab_dot, 0, 2)*gsl_matrix_get(dip_lab_dot, 0, 2); 
            double diff = fval - *m;
            *m += diff / (integral_counter + 1.0);
            *q += diff * diff * (integral_counter / (integral_counter + 1.0));
            integral_counter++;

            if (integral_counter % print_every_nth_iteration == 0) {
                double M2_est = *m * SecondCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
                double M2std_est = sqrt(*q / integral_counter / (integral_counter - 1)) * SecondCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
                printf("[calculate_M2] %zu/%zu points: \t M2 = %.5e +/- %.5e\n", integral_counter, params->initialM2_npoints, M2_est, M2std_est);
            }
        }
    } 

    *m = *m * SecondCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
    *q = sqrt(*q / integral_counter / (integral_counter - 1)) * SecondCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
}

#ifdef USE_MPI
void mpi_calculate_M0(MoleculeSystem *ms, CalcParams *params, double Temperature, double *m, double *q)
/** 
 * @brief @ref mpi_calculate_M0
 */ 
{
    assert(params->initialM0_npoints > 0);
    assert(fabs(params->pesmin) > 1e-15);
    assert(params->partial_partition_function_ratio > 0);

    size_t counter = 0;
    size_t desired_dist = 0;
    size_t integral_counter = 0;

    double d1[3];
    double d2[3];
    double fval;

    size_t print_every_nth_iteration = 1;
    switch (params->ps) {
        case PAIR_STATE_FREE_AND_METASTABLE: print_every_nth_iteration = 1000000; break;
        case PAIR_STATE_BOUND:               print_every_nth_iteration = 1000;    break;
        case PAIR_STATE_ALL:                 print_every_nth_iteration = 1000000; break;
        case PAIR_STATE_NONE: UNREACHABLE("mpi_calculate_M0"); 
        case PAIR_STATE_COUNT: UNREACHABLE("mpi_calculate_M0"); 
    } 
    
    size_t local_npoints = params->initialM0_npoints / _wsize;
    
    *m = 0.0;
    *q = 0.0;
    double ml = 0.0, ql = 0.0;

    while (integral_counter < local_npoints) {
        q_generator(ms, params);
        p_generator(ms, Temperature);

        double energy = Hamiltonian(ms);
        ++counter;

        if (!reject(ms, Temperature, params->pesmin)) {
            ++desired_dist;

            if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
                if (energy < 0.0) continue; 
            }

            if (params->ps == PAIR_STATE_BOUND) {
                if (energy > 0.0) continue;
            }
   
            extract_q_and_write_into_ms(ms);

            if (dipole_1 != dipole_2) { 
                (*dipole_1)(ms->intermediate_q, d1);
                (*dipole_2)(ms->intermediate_q, d2);

                fval = d1[0]*d2[0] + d1[1]*d2[1] + d1[2]*d2[2]; 
            } else {
                (*dipole_1)(ms->intermediate_q, d1);

                fval = d1[0]*d1[0] + d1[1]*d1[1] + d1[2]*d1[2]; 
            }

            double diff = fval - ml;
            ml += diff / (integral_counter + 1.0);
            ql += diff * diff * (integral_counter / (integral_counter + 1.0));
            integral_counter++;

            if (integral_counter % print_every_nth_iteration == 0) {
                if (_wrank == 0) {
                    *m = ml;
                    *q = ql;

                    MPI_Status status;
                    double results[2];
                    for (int i = 1; i < _wsize; ++i) {
                        MPI_Recv(results, 2, MPI_DOUBLE, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);
                        *m += results[0];
                        *q += results[1];
                    }

                    *m = (*m/_wsize) * ZeroCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
                    *q = sqrt((*q/_wsize) / integral_counter / (integral_counter - 1)) * ZeroCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;

                    PRINT0("[mpi_calculate_M0] %zu/%zu points: \t M0 = %.5e +/- %.5e\n", 
                            _wsize*integral_counter, params->initialM0_npoints, *m, *q);
                } else {
                    double results[2] = {ml, ql};
                    MPI_Send(results, 2, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);
                }
            }
        }
    } 

    if (_wrank == 0) {
        *m = ml;
        *q = ql;

        MPI_Status status;
        double results[2];
        for (int i = 1; i < _wsize; ++i) {
            MPI_Recv(results, 2, MPI_DOUBLE, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);
            *m += results[0];
            *q += results[1];
        }

        *m = (*m/_wsize) * ZeroCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
        *q = sqrt((*q/_wsize) / integral_counter / (integral_counter - 1)) * ZeroCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;

        PRINT0("[mpi_calculate_M0] Final result over %zu points: \t M0 = %.5e +/- %.5e\n", _wsize*integral_counter, *m, *q);
    } else {
        double results[2] = {ml, ql};
        MPI_Send(results, 2, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);
    }
         
    int broadcast_root = 0;
    MPI_Bcast(m, 1, MPI_DOUBLE, broadcast_root, MPI_COMM_WORLD); 
    MPI_Bcast(q, 1, MPI_DOUBLE, broadcast_root, MPI_COMM_WORLD); 
}

void mpi_calculate_M2(MoleculeSystem *ms, CalcParams *params, double Temperature, double *m, double *q)
/** 
 * @brief @ref mpi_calculate_M2
 */ 
{
    assert(params->initialM2_npoints > 0);
    assert(fabs(params->pesmin) > 1e-15);
    assert(params->partial_partition_function_ratio > 0);

    double h = 1.0e-3;

    gsl_matrix *D           = gsl_matrix_alloc(ms->Q_SIZE, 3);
    gsl_matrix *dHdp        = gsl_matrix_alloc(1, ms->Q_SIZE);
    gsl_matrix *dip_lab_dot = gsl_matrix_alloc(1, 3);

    size_t counter = 0;
    size_t desired_dist = 0;
    size_t integral_counter = 0;

    size_t print_every_nth_iteration = 1;
    switch (params->ps) {
        case PAIR_STATE_FREE_AND_METASTABLE: print_every_nth_iteration = 1000000; break;
        case PAIR_STATE_BOUND:               print_every_nth_iteration = 1000;    break;
        case PAIR_STATE_ALL:                 print_every_nth_iteration = 1000000; break;
        case PAIR_STATE_NONE: UNREACHABLE("mpi_calculate_M2"); 
        case PAIR_STATE_COUNT: UNREACHABLE("mpi_calculate_M2"); 
    } 
    
    size_t local_npoints = params->initialM2_npoints / _wsize;
    
    *m = 0.0;
    *q = 0.0;
    double ml = 0.0, ql = 0.0;

    while (integral_counter < local_npoints) {
        q_generator(ms, params);
        p_generator(ms, Temperature);

        double energy = Hamiltonian(ms);
        ++counter;

        if (!reject(ms, Temperature, params->pesmin)) {
            ++desired_dist;

            if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
                if (energy < 0.0) continue; 
            }

            if (params->ps == PAIR_STATE_BOUND) {
                if (energy > 0.0) continue;
            }
    
            extract_q_and_write_into_ms(ms);
            
            double dp[3];
            double dm[3];

            for (size_t i = 0; i < ms->Q_SIZE; ++i) {
                double tmp = ms->intermediate_q[i];
                
                ms->intermediate_q[i] = tmp + h;
                (*dipole_1)(ms->intermediate_q, dp);
                
                ms->intermediate_q[i] = tmp - h;
                (*dipole_1)(ms->intermediate_q, dm);

                gsl_matrix_set(D, i, 0, (dp[0] - dm[0])/(2.0*h)); 
                gsl_matrix_set(D, i, 1, (dp[1] - dm[1])/(2.0*h)); 
                gsl_matrix_set(D, i, 2, (dp[2] - dm[2])/(2.0*h)); 

                ms->intermediate_q[i] = tmp;
            } 

            compute_dHdp(ms, dHdp); 

            gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, dHdp, D, 0.0, dip_lab_dot);
            
            double fval = gsl_matrix_get(dip_lab_dot, 0, 0)*gsl_matrix_get(dip_lab_dot, 0, 0) + \
                          gsl_matrix_get(dip_lab_dot, 0, 1)*gsl_matrix_get(dip_lab_dot, 0, 1) + \
                          gsl_matrix_get(dip_lab_dot, 0, 2)*gsl_matrix_get(dip_lab_dot, 0, 2);

            if (isnan(fval) || (isinf(fval) != 0)) {
                PRINT0("Energy = %.10e\n", energy);
                PRINT0("Caught NaN value of integrand at:\n");
                
                Array qp = create_array(ms->QP_SIZE);
                get_qp_from_ms(ms, &qp);

                for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                    PRINT0("qp[%zu] = %.10e\n", i, qp.data[i]);
                }

                free_array(&qp);
                    
                continue;
            }

            double diff = fval - ml;
            ml += diff / (integral_counter + 1.0);
            ql += diff * diff * (integral_counter / (integral_counter + 1.0));
            integral_counter++;

            if (integral_counter % print_every_nth_iteration == 0) {
                double M2_est    = ml * SecondCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
                double M2std_est = sqrt(ql / integral_counter / (integral_counter - 1)) * SecondCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
                PRINT0("[mpi_calculate_M2] %zu/%zu points: \t M2 = %.5e +/- %.5e\n", _wsize*integral_counter, params->initialM2_npoints, M2_est, M2std_est);
            }
        }
    } 

    MPI_Allreduce(MPI_IN_PLACE, &ml, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &ql, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
     
    *m = (ml/_wsize) * SecondCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
    *q = sqrt((ql/_wsize) / integral_counter / (integral_counter - 1)) * SecondCoeff * params->partial_partition_function_ratio * params->pair_symmetry_factor;
    
    gsl_matrix_free(D);
    gsl_matrix_free(dHdp);
    gsl_matrix_free(dip_lab_dot);
}
#endif // USE_MPI


#include "trajectory.h"

void track_turning_points(Tracker *tr, double R)
{
    tr->before2 = tr->before;
    tr->before  = tr->current;
    tr->current = R; 

    if (tr->ready) {
        // local maxima
        if ((tr->before > tr->before2) && (tr->before > tr->current)) {
            tr->turning_points++;
        }

        // local minima
        if ( (tr->before < tr->before2) && (tr->before < tr->current)) { 
            tr->turning_points++;
        }
    }

    tr->called++;
    if (tr->called > 1) tr->ready = true; 
} 

int correlation_eval_zimmerman_trick_free_metastable(Arena *a, MoleculeSystem *ms, Trajectory *traj, CalcParams *params, double *crln, size_t *tps, double Temperature)
/** 
 * @brief @ref correlation_eval_zimmerman_trick
 */ 
{
    memset(crln, 0, params->MaxTrajectoryLength * sizeof(double));

    //NOTE:for convenience: dip_: 0, 1, ... MaxTrajectoryLength-1, ... 2*MaxTrajectoryLength-2  :::: total 2*MaxTrajectoryLength-1 points
    double *dipx1 = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    double *dipy1 = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    double *dipz1 = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    memset(dipx1, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    memset(dipy1, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    memset(dipz1, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));

    double *dipx2, *dipy2, *dipz2;
    if (dipole_1 != dipole_2) {
        dipx2 = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
        dipy2 = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
        dipz2 = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
        memset(dipx2, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
        memset(dipy2, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
        memset(dipz2, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    }
            
    double dip1_0[3], dip1_t[3];
    extract_q_and_write_into_ms(ms);
    (*dipole_1)(ms->intermediate_q, dip1_0);
    dipx1[0] = dip1_0[0];
    dipy1[0] = dip1_0[1];
    dipz1[0] = dip1_0[2]; 
   
    double dip2_0[3], dip2_t[3];
    if (dipole_1 != dipole_2) { 
        (*dipole_2)(ms->intermediate_q, dip2_0);
        dipx2[0] = dip2_0[0];
        dipy2[0] = dip2_0[1];
        dipz2[0] = dip2_0[2]; 
    }

    Array qp = arena_create_array(a, ms->QP_SIZE);
    get_qp_from_ms(ms, &qp);
    set_initial_condition(traj, qp);
   
    // return value: 
    // 0 -- means trajectories propagated successfully
    // >0 -- an error was encountered during trajectory propagation 
    int status = 0;
    
    double t = 0.0;
    double tout = params->sampling_time;
    
    ms->m1.req_switch_counter = 0;
    ms->m2.req_switch_counter = 0;
   
    Tracker tr = {
      .before2 = qp.data[IR],
      .before  = qp.data[IR],
      .current = qp.data[IR],
      .ready   = false,
    };

    /*
     * We start step_counter from 1 so that correlation value after the first integration step
     * will go into correlation_forw[1] 
     */
    for (size_t step_counter = 1; step_counter < 2*params->MaxTrajectoryLength-1; ++step_counter, tout += params->sampling_time)
    {
        status = make_step(traj, tout, &t);

        if (status) {
           printf("CVODE ERROR: status = %d\n", status);
           goto restart;
        }

        if (ms->intermolecular_qp[IR] > params->Rcut) {
            goto restart;
        }

        extract_q_and_write_into_ms(ms);
        
        (*dipole_1)(ms->intermediate_q, dip1_t);
        if (isnan(dip1_t[0]) || isnan(dip1_t[1]) || isnan(dip1_t[2])) {
            printf("ERROR: one of the components of the dipole_1 is corrupted!\n");
            printf("The initial phase-point for broken trajectory in the forward direction is:\n");
            for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                printf("%.10e ", qp.data[i]);
            }
            printf("\n");
            return 1;         
        }
       
        // TODO: we should somehow check that there are no significant jumps in dipole value (1)
        // between trajectory steps

        check_if_requantization_should_be_applied_to_monomer(&ms->m1, step_counter); 
        
        dipx1[step_counter] = dip1_t[0];
        dipy1[step_counter] = dip1_t[1];
        dipz1[step_counter] = dip1_t[2]; 
       
        if (dipole_1 != dipole_2) {
            (*dipole_2)(ms->intermediate_q, dip2_t);

            if (isnan(dip2_t[0]) || isnan(dip2_t[2]) || isnan(dip2_t[2])) {
                printf("ERROR: one of the components of the dipole_2 is corrupted!\n");
                printf("The initial phase-point for broken trajectory in the forward direction is:\n");
                for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                    printf("%.10e ", qp.data[i]);
                }
                printf("\n");
                return 1;         
            }
        
            dipx2[step_counter] = dip2_t[0];
            dipy2[step_counter] = dip2_t[1];
            dipz2[step_counter] = dip2_t[2]; 
        } 
        
        // TODO: we should somehow check that there are no significant jumps in dipole value (2)
        // between trajectory steps

        // TODO: apply to 2nd monomer 
        // check_if_requantization_should_be_applied_to_monomer(&ms->m2, step_counter); 
        
        track_turning_points(&tr, ms->intermolecular_qp[IR]);
        continue;

    restart:
        q_generator(ms, params);
        ms->intermolecular_qp[IR] = params->Rcut;
        p_generator_flux(ms, Temperature);
       
        t = 0.0;
        tout = params->sampling_time;

        get_qp_from_ms(ms, &qp);
        set_initial_condition(traj, qp);
    }
    

    if (dipole_1 != dipole_2) {
        for (size_t shif = 0; shif < params->MaxTrajectoryLength; ++shif) {
            for (size_t curpt = 0; curpt < params->MaxTrajectoryLength; ++curpt) {
                crln[shif] += (dipx1[curpt]*dipx2[shif+curpt] + dipy1[curpt]*dipy2[shif+curpt] + dipz1[curpt]*dipz2[shif+curpt])*ALU*ALU*ALU;
                crln[shif] += (dipx2[curpt]*dipx1[shif+curpt] + dipy2[curpt]*dipy1[shif+curpt] + dipz2[curpt]*dipz1[shif+curpt])*ALU*ALU*ALU;
            }

            crln[shif] /= (params->MaxTrajectoryLength);
        }
    } else {
        for (size_t shif = 0; shif < params->MaxTrajectoryLength; ++shif) {
            for (size_t curpt = 0; curpt < params->MaxTrajectoryLength; ++curpt) {
                crln[shif] += (dipx1[curpt]*dipx1[shif+curpt] + dipy1[curpt]*dipy1[shif+curpt] + dipz1[curpt]*dipz1[shif+curpt])*ALU*ALU*ALU;
            }

            crln[shif] /= (params->MaxTrajectoryLength);
        }
    }
    
    *tps = tr.turning_points;

    return status;
}

int correlation_eval_zimmerman_trick(Arena *a, MoleculeSystem *ms, Trajectory *traj, CalcParams *params, double *crln, size_t *tps)
/** 
 * @brief @ref correlation_eval_zimmerman_trick
 */ 
{
    // TODO: this function *for now* only works for autocorrelation 
    assert(dipole_1 == dipole_2);
    
    memset(crln, 0, params->MaxTrajectoryLength * sizeof(double));

    // NOTE: for convenience: dip_: -MaxTrajectoryLength+1,-MaxTrajectoryLength+2... 0, 1, ... MaxTrajectoryLength-1
    double *dipx = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    double *dipy = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    double *dipz = arena_alloc(a, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));

    memset(dipx, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    memset(dipy, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    memset(dipz, 0.0, (params->MaxTrajectoryLength*2 - 1) * sizeof(double));
    
    // put the dipole at t = 0 at the center of the array
    double dip0[3], dipt[3];
    extract_q_and_write_into_ms(ms);
    (*dipole_1)(ms->intermediate_q, dip0);
    dipx[params->MaxTrajectoryLength - 1] = dip0[0]; 
    dipy[params->MaxTrajectoryLength - 1] = dip0[1];
    dipz[params->MaxTrajectoryLength - 1] = dip0[2]; 
    
    Array qp = arena_create_array(a, ms->QP_SIZE);
    get_qp_from_ms(ms, &qp);
    set_initial_condition(traj, qp);
   
    // return value: 
    // 0 -- means trajectories propagated successfully
    // >0 -- an error was encountered during trajectory propagation 
    int status = 0;
    
    double t = 0.0;
    double tout = params->sampling_time;
   
    Tracker tr = {
      .before2 = qp.data[IR],
      .before  = qp.data[IR],
      .current = qp.data[IR],
      .ready   = false,
    };

    /*
     * We start step_counter from 1 so that correlation value after the first integration step
     * will go into correlation_forw[1] 
     */
    for (size_t step_counter = 1; step_counter < params->MaxTrajectoryLength; ++step_counter, tout += params->sampling_time)
    {
        status = make_step(traj, tout, &t);
        if (status) {
            printf("CVODE ERROR: status = %d\n", status);
            break;
        }

        extract_q_and_write_into_ms(ms);
        (*dipole_1)(ms->intermediate_q, dipt);
        
        if (isnan(dipt[0]) || isnan(dipt[1]) || isnan(dipt[2])) {
            printf("ERROR: one of the components of the dipole is corrupted!\n");
            printf("The initial phase-point for broken trajectory in the forward direction is:\n");
            for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                printf("%.10e ", qp.data[i]);
            }
            printf("\n");
            return 1;         
        }
        
        dipx[params->MaxTrajectoryLength - 1 + step_counter] = dipt[0];
        dipy[params->MaxTrajectoryLength - 1 + step_counter] = dipt[1];
        dipz[params->MaxTrajectoryLength - 1 + step_counter] = dipt[2]; 

        track_turning_points(&tr, ms->intermolecular_qp[IR]);

        if (ms->intermolecular_qp[IR] > params->Rcut) break;
    }
    
    put_qp_into_ms(ms, qp);
    invert_momenta(ms);
    get_qp_from_ms(ms, &qp);
    set_initial_condition(traj, qp); // re-initialization of the CVode happens here 
    
    t = 0.0;
    tout = params->sampling_time;
   
    tr.before2 = qp.data[IR];
    tr.before  = qp.data[IR];
    tr.current = qp.data[IR];
    tr.called  = 0;
    tr.ready   = false;

    for (size_t step_counter = 1; step_counter < params->MaxTrajectoryLength; ++step_counter, tout += params->sampling_time)
    {
        status = make_step(traj, tout, &t);
        if (status) {
            printf("CVODE ERROR: status = %d\n", status);
            break;
        }

        extract_q_and_write_into_ms(ms);
        (*dipole_1)(ms->intermediate_q, dipt);
        
        if (isnan(dipt[0]) || isnan(dipt[1]) || isnan(dipt[2])) {
            printf("ERROR: one of the components of the dipole is corrupted!\n");
            printf("The initial phase-point for broken trajectory in the backward direction is:\n");
            for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                printf("%.10e ", qp.data[i]);
            }
            printf("\n");
            return 1;         
        }
        
        dipx[params->MaxTrajectoryLength - 1 - step_counter] = dipt[0];
        dipy[params->MaxTrajectoryLength - 1 - step_counter] = dipt[1];
        dipz[params->MaxTrajectoryLength - 1 - step_counter] = dipt[2]; 
        
        track_turning_points(&tr, ms->intermolecular_qp[IR]);

        if (ms->intermolecular_qp[IR] > params->Rcut) break;
    }

    
    for (size_t shif = 0; shif < params->MaxTrajectoryLength; ++shif) {
        for (size_t curpt = 0; curpt < params->MaxTrajectoryLength; ++curpt) {
            crln[shif] += (dipx[curpt]*dipx[curpt+shif] + dipy[curpt]*dipy[curpt+shif] + dipz[curpt]*dipz[curpt+shif])*ALU*ALU*ALU;
        }
        crln[shif] /= (params->MaxTrajectoryLength);
    }

    *tps = tr.turning_points;

    return status;
}

void check_if_requantization_should_be_applied_to_monomer(Monomer *m, size_t step_counter)
{
    // Handle requantization if needed
    if ((m->t == LINEAR_MOLECULE_REQ_INTEGER) || (m->t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
        double torq = torque_monomer(m);
        m->torque_cache[step_counter % m->torque_cache_len] = torq;

        bool all_less_than_limit = true;
        bool all_more_than_limit = true;
        for (size_t i = 0; i < m->torque_cache_len; ++i) {
            torq = m->torque_cache[i];

            if (torq > m->torque_limit) all_less_than_limit = false;
            if (torq < m->torque_limit) all_more_than_limit = false;

            if (!all_less_than_limit && !all_more_than_limit) break;
        }

        if (all_less_than_limit) {
            if (!m->apply_requantization) {
                //printf("Setting requantization to 'true': switch counter = %zu\n", m->req_switch_counter);
                m->apply_requantization = true;
                m->req_switch_counter++;
            }
        }
        else if (all_more_than_limit) {
            if (m->apply_requantization) {
                //printf("Setting requantization to 'false': switch counter = %zu\n", m->req_switch_counter);
                m->apply_requantization = false;
                m->req_switch_counter++;
            }
        }
    }
}

int correlation_eval(Arena *a, MoleculeSystem *ms, Trajectory *traj, CalcParams *params, double *crln, size_t *tps)
/** 
 * @brief @ref correlation_eval
 */ 
{
    memset(crln, 0, params->MaxTrajectoryLength * sizeof(double));

    double *correlation_forw = arena_alloc(a, params->MaxTrajectoryLength * sizeof(double));
    memset(correlation_forw, 0.0, params->MaxTrajectoryLength * sizeof(double));

    double *correlation_back = arena_alloc(a, params->MaxTrajectoryLength * sizeof(double));
    memset(correlation_back, 0.0, params->MaxTrajectoryLength * sizeof(double));
            
    double dip1_0[3], dip1_t[3];
    double dip2_0[3], dip2_t[3];
    extract_q_and_write_into_ms(ms);

    if (dipole_1 != dipole_2) {
        (*dipole_1)(ms->intermediate_q, dip1_0);
        (*dipole_2)(ms->intermediate_q, dip2_0);

        correlation_forw[0] = 2*(dip1_0[0]*dip2_0[0] + dip1_0[1]*dip2_0[1] + dip1_0[2]*dip2_0[2]);
        correlation_back[0] = 2*(dip1_0[0]*dip2_0[0] + dip1_0[1]*dip2_0[1] + dip1_0[2]*dip2_0[2]);
    } else {
        (*dipole_1)(ms->intermediate_q, dip1_0);
        
        correlation_forw[0] = dip1_0[0]*dip1_0[0] + dip1_0[1]*dip1_0[1] + dip1_0[2]*dip1_0[2];
        correlation_back[0] = dip1_0[0]*dip1_0[0] + dip1_0[1]*dip1_0[1] + dip1_0[2]*dip1_0[2];
    }
   
    Array qp = arena_create_array(a, ms->QP_SIZE);
    get_qp_from_ms(ms, &qp);
    set_initial_condition(traj, qp);
   
    // return value: 
    // 0 -- means trajectories propagated successfully
    // >0 -- an error was encountered during trajectory propagation 
    int status = 0;
    
    double t = 0.0;
    double tout = params->sampling_time;

    ms->m1.req_switch_counter = 0;
    ms->m2.req_switch_counter = 0;

    // TODO: move tracker inside Trajectory, I think we have information inside make_step
    //       to track the turning points 
    Tracker tr = {
      .before2 = qp.data[IR],
      .before  = qp.data[IR],
      .current = qp.data[IR],
      .ready   = false,
    };
    
    double prev_value, curr_value;

    /*
     * We start step_counter from 1 so that correlation value after the first integration step
     * will go into correlation_forw[1] 
     */
    for (size_t step_counter = 1; step_counter < params->MaxTrajectoryLength; ++step_counter, tout += params->sampling_time)
    {
        status = make_step(traj, tout, &t);
        if (status) {
            printf("CVODE ERROR: status = %d\n", status);
            return status;
        }

        extract_q_and_write_into_ms(ms);

        (*dipole_1)(ms->intermediate_q, dip1_t);

        // TODO: refactor the testing of dipole components into separate function
        if (isnan(dip1_t[0]) || isnan(dip1_t[1]) || isnan(dip1_t[2])) {
            printf("ERROR: one of the components of the dipole_1 is corrupted!\n");
            printf("The initial phase-point for broken trajectory in the forward direction is:\n");
            for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                printf("%.10e ", qp.data[i]);
            }
            printf("\n");
            return 1;         
        }

        check_if_requantization_should_be_applied_to_monomer(&ms->m1, step_counter); 

        if (dipole_1 != dipole_2) {
            (*dipole_2)(ms->intermediate_q, dip2_t);

            if (isnan(dip2_t[0]) || isnan(dip2_t[2]) || isnan(dip2_t[2])) {
                printf("ERROR: one of the components of the dipole_2 is corrupted!\n");
                printf("The initial phase-point for broken trajectory in the forward direction is:\n");
                for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                    printf("%.10e ", qp.data[i]);
                }
                printf("\n");
                return 1;         
            }

            prev_value = curr_value;
            curr_value = dip1_0[0]*dip2_t[0] + dip1_0[1]*dip2_t[1] + dip1_0[2]*dip2_t[2] + \
                         dip1_t[0]*dip2_0[0] + dip1_t[1]*dip2_0[1] + dip1_t[2]*dip2_0[2];
        } else {
            prev_value = curr_value;
            curr_value = dip1_0[0]*dip1_t[0] + dip1_0[1]*dip1_t[1] + dip1_0[2]*dip1_t[2];
        } 

        if (fabs(curr_value) > 1e100) {
            printf("ERROR: corrupted value (%.5e) of correlation function at index = %zu\n", curr_value, step_counter);
            printf("The initial phase-point for broken trajectory in the forward direction is:\n");
            for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                printf("%.10e ", qp.data[i]);
            }
            printf("\n");
            return 1;         
        }

        if (step_counter > 1) {
            double ratio = fabs(curr_value / prev_value);
            // if (ratio > 10000) {
            //     printf("ratio = %.10f, prev = %.10e, curr = %.10e\n", ratio, prev_value, curr_value); 
            // }
            if (ratio > 1e10) {
                printf("ERROR: unexpectedly large jump in dipole value!\n"); 
                printf("The initial phase-point for broken trajectory in the forward direction is:\n");
                for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                    printf("%.10e ", qp.data[i]);
                }
                printf("\n");
                return 1;         
            } 
        }

        correlation_forw[step_counter] = curr_value; 

        track_turning_points(&tr, ms->intermolecular_qp[IR]);

        if (ms->intermolecular_qp[IR] > params->Rcut) break;
    }
    
    put_qp_into_ms(ms, qp);
    invert_momenta(ms);
    get_qp_from_ms(ms, &qp);
    set_initial_condition(traj, qp); // re-initialization of the CVode happens here 
   
    t = 0.0;
    tout = params->sampling_time;
   
    tr.before2 = qp.data[IR];
    tr.before  = qp.data[IR];
    tr.current = qp.data[IR];
    tr.called  = 0;
    tr.ready   = false;

    for (size_t step_counter = 1; step_counter < params->MaxTrajectoryLength; ++step_counter, tout += params->sampling_time)
    {
        status = make_step(traj, tout, &t);
        if (status) {
            printf("CVODE ERROR: status = %d\n", status);
            return status;
        }

        extract_q_and_write_into_ms(ms);

        (*dipole_1)(ms->intermediate_q, dip1_t);
        if (isnan(dip1_t[0]) || isnan(dip1_t[1]) || isnan(dip1_t[2])) {
            printf("ERROR: one of the components of the dipole_1 is corrupted!\n");
            printf("The initial phase-point for broken trajectory in the backward direction is:\n");
            for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                printf("%.10e ", qp.data[i]);
            }
            printf("\n");
            return 1;         
        }
        
        check_if_requantization_should_be_applied_to_monomer(&ms->m1, step_counter); 

        if (dipole_1 != dipole_2) {        
            (*dipole_2)(ms->intermediate_q, dip2_t);

            if (isnan(dip2_t[0]) || isnan(dip2_t[2]) || isnan(dip2_t[2])) {
                printf("ERROR: one of the components of the dipole_2 is corrupted!\n");
                printf("The initial phase-point for broken trajectory in the backward direction is:\n");
                for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                    printf("%.10e ", qp.data[i]);
                }
                printf("\n");
                return 1;         
            }

            prev_value = curr_value;
            curr_value = dip1_0[0]*dip2_t[0] + dip1_0[1]*dip2_t[1] + dip1_0[2]*dip2_t[2] + \
                         dip1_t[0]*dip2_0[0] + dip1_t[1]*dip2_0[1] + dip1_t[2]*dip2_0[2];
        } else {
            prev_value = curr_value;
            curr_value = dip1_0[0]*dip1_t[0] + dip1_0[1]*dip1_t[1] + dip1_0[2]*dip1_t[2];
        }
      
        if (fabs(curr_value) > 1e100) {
            printf("ERROR: corrupted value (%.5e) of correlation function at index = %zu\n", curr_value, step_counter);
            printf("The initial phase-point for broken trajectory in the backward direction is:\n");
            for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                printf("%.10e ", qp.data[i]);
            }
            printf("\n");
            return 1;         
        }

        if (step_counter > 1) {
            double ratio = fabs(curr_value / prev_value); 
            // if (ratio > 10000) {
            //     printf("ratio = %.10f, prev = %.10e, curr = %.10e\n", ratio, prev_value, curr_value); 
            // }
            if (ratio > 1e10) {
                printf("ERROR: unexpectedly large jump in dipole value!\n"); 
                printf("The initial phase-point for broken trajectory in the backward direction is:\n");
                for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                    printf("%.10e ", qp.data[i]);
                }
                printf("\n");
                return 1;         
            } 
        }

        correlation_back[step_counter] = curr_value; 
        
        track_turning_points(&tr, ms->intermolecular_qp[IR]);

        if (ms->intermolecular_qp[IR] > params->Rcut) break;
    }

	
    for (size_t i = 0; i < params->MaxTrajectoryLength; ++i) {
        crln[i] = 0.5 * (correlation_forw[i] + correlation_back[i]) * ALU*ALU*ALU;
       // printf("(TEST) CRLN_VALUE: %e\n",crln[i]);
    } 

    *tps = tr.turning_points;

    return status;
}


#ifdef USE_MPI
#include "dipole_correlation.h"
#include "gordon.h"
#include "flux.h"
#include "hep_hawaii.h"
#include "nmz.h"
#include "mini_md_bath.h"
#include "mini_md_burn_in.h"
#include "mini_md_checkpoint.h"
#include "mini_md_diagnostics.h"
#include "mini_md_reservoir.h"
#include "mini_md_spectrum.h"
#include <limits.h>

/** @brief Print the completed iteration and cumulative wall times. */
static void print_iteration_times(double iteration_elapsed, double run_elapsed) {
    PRINT0("  Iteration wall time: %.3f s\n", iteration_elapsed);
    PRINT0("  Total wall time: %.3f s\n", run_elapsed);
    fflush(stdout);
}

/** @brief Report wall times measured on rank zero. */
static void report_iteration_time(double iteration_start, double run_start) {
    if (_wrank != 0) return;
    const double now = MPI_Wtime();
    print_iteration_times(now - iteration_start, now - run_start);
}

/** @brief Draw the same starting phase space for a production or pilot rotor-bath history. */
static MiniMdBath prepare_rotor_bath_history(MoleculeSystem *ms, const CalcParams *params,
                                             const RotorBathGrid *grid,
                                             const MiniMdThermalFill *thermal_fill, bool report) {
    double kappa = ms->m1.initial_j;
    if (thermal_fill) {
        const double sigma_j = sqrt(params->rotor_bath_rigid_inertia * grid->thermal_energy);
        kappa = round(sigma_j * sqrt(-2. * log(generate_open_uniform())));
        if (!isfinite(kappa)) hawaii_fatal("Nonfinite initial thermal rotor angular momentum");
    }
    const double inertia =
        rotor_effective_inertia(params->rotor_bath_rigid_inertia, ms->m1.DJ, kappa);
    sample_rotor_at_fixed_j(&ms->m1, kappa);
    ms->m1.II[0] = inertia;
    ms->m1.II[1] = inertia;

    MiniMdBath bath = mini_md_init_bath(ms, params, 0.);
    bath.centre_velocity = mini_md_draw_maxwell_velocity(grid->sigma_molecule);
    if (thermal_fill) {
        mini_md_draw_initial_atoms(&bath, thermal_fill, grid->sigma_atom);
        mini_md_finish_initial_fill(&bath);
        if (report) {
            MINI_MD_HISTORY_SUMMARY("# ROTOR_BATH_THERMAL_START atoms=%zu kappa=%.0f\n",
                                    linear_atoms_count(ms), kappa);
        }
    }
    if (report) {
        MINI_MD_HISTORY_SUMMARY("  Initial angular momentum = %.0f hbar, active atoms = %zu\n",
                                kappa, linear_atoms_count(ms));
    }
    return bath;
}

/** @brief Advance to the readout point after departures and before arrivals on a bath grid. */
static void advance_rotor_bath_to_readout(MiniMdBath *bath, const MiniMdArrivalClock *arrivals,
                                          size_t node, double step) {
    if (node > 0) {
        mini_md_advance_bath(bath, node * step, arrivals->next * step);
        mini_md_depart_atoms(bath);
    }
}

/** @brief Evaluate the laboratory dipole in atomic units at a rotor-bath readout point. */
static CartesianDipole read_rotor_bath_dipole(MoleculeSystem *ms) {
    CartesianDipole dipole;
    extract_q_and_write_into_ms(ms);
    dipole_1(ms->intermediate_q, dipole.component);
    return dipole;
}

/** @brief Propagate a pilot prefix and accumulate its paired window differences. */
static void sample_rotor_bath_pilot(MoleculeSystem *ms, const CalcParams *params,
                                    const RotorBathGrid *grid,
                                    const MiniMdThermalFill *thermal_fill, MiniMdBurnIn *burn_in,
                                    MiniMdBurnInPilot *pilot, size_t samples) {
    MiniMdBath bath = prepare_rotor_bath_history(ms, params, grid, thermal_fill, false);
    MiniMdArrivalClock arrivals = mini_md_start_arrival_clock(&bath, grid);
    for (size_t k = 0; k < samples; ++k) {
        advance_rotor_bath_to_readout(&bath, &arrivals, k, params->sampling_time);
        const CartesianDipole dipole = read_rotor_bath_dipole(ms);
        const OrbitalVector velocity = linear_atoms_lab_velocity(ms, bath.centre_velocity);
        mini_md_observe_burn_in(burn_in, k, rotor_j(ms), linear_atoms_count(ms), velocity, &dipole);
        mini_md_process_arrivals(&bath, grid, &arrivals, k);
    }
    mini_md_add_burn_in_probe(burn_in, pilot);
    mini_md_free_bath(&bath);
}

/**
 * @brief Choose one production origin for the rotor-bath ensemble.
 *
 * All ranks reduce the sufficient statistics of independent pilot histories.
 * An independently seeded mtwist stream preserves the production draw order.
 * A wider probe uses fresh histories and must still fit before the last origin.
 */
static size_t rotor_bath_ensemble_first_sample(MoleculeSystem *ms, const CalcParams *params,
                                               const RotorBathGrid *grid,
                                               const MiniMdThermalFill *thermal_fill,
                                               size_t pilot_histories) {
    const size_t last_origin = grid->horizon - grid->max_lag;
    MiniMdBurnIn *burn_in = mini_md_create_burn_in(params, grid, last_origin);
    mt_state *rng = mt_getstate();
    const mt_state production_rng = *rng;
    mts_seed32new(rng, (uint32_t)ms->seed ^ UINT32_C(0x6baa7fb9));
    const size_t quota = flux_quota(pilot_histories, (size_t)_wsize, (size_t)_wrank);
    const bool root = _wrank == 0;
    PRINT0("  Calibrating rotor-bath burn-in on %zu independent pilot histories\n",
           pilot_histories);

    size_t first_sample = 0;
    for (;;) {
        MiniMdBurnInPilot pilot = {0};
        const size_t samples = mini_md_begin_burn_in_probe(burn_in);
        for (size_t n = 0; n < quota; ++n) {
            mini_md_begin_burn_in_probe(burn_in);
            sample_rotor_bath_pilot(ms, params, grid, thermal_fill, burn_in, &pilot, samples);
        }
        const int differences = sizeof(pilot.differences) / sizeof(double);
        const int transitions = sizeof(pilot.transitions) / sizeof(uint64_t);
        MPI_Reduce(root ? MPI_IN_PLACE : pilot.differences, pilot.differences, differences,
                   MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(root ? MPI_IN_PLACE : pilot.squares, pilot.squares, differences, MPI_DOUBLE,
                   MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(root ? MPI_IN_PLACE : pilot.transitions, pilot.transitions, transitions,
                   MPI_UINT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
        int agrees = root && mini_md_burn_in_pilot_agrees(burn_in, &pilot, pilot_histories);
        MPI_Bcast(&agrees, 1, MPI_INT, 0, MPI_COMM_WORLD);
        if (agrees) {
            first_sample = samples;
            break;
        }
        if (!mini_md_grow_burn_in_probe(burn_in))
            hawaii_fatal("Ensemble rotor-bath burn-in unresolved before the last valid CF origin");
    }

    *rng = production_rng;
    mini_md_free_burn_in(burn_in);
    PRINT0("  Common burn-in: %zu samples (%.6g a.u.)\n", first_sample,
           first_sample * params->sampling_time);
    return first_sample;
}

/**
 * @brief Propagate a production history and retain its dipoles after burn-in.
 *
 * The selected cutoff leaves the full correlation lag grid available. A small
 * run without an ensemble pilot uses the single-history online check.
 * @return Number of retained dipoles on the integration grid.
 */
static size_t sample_rotor_bath_dipole_history(MoleculeSystem *ms, const CalcParams *params,
                                               const RotorBathGrid *grid,
                                               const MiniMdThermalFill *thermal_fill,
                                               CartesianDipole *dipoles,
                                               MiniMdDiagnostics *diagnostics,
                                               size_t ensemble_first_sample) {
    MiniMdBath bath = prepare_rotor_bath_history(ms, params, grid, thermal_fill, true);
    const OrbitalVector initial_p = mini_md_total_momentum(&bath);
    MiniMdArrivalClock arrivals = mini_md_start_arrival_clock(&bath, grid);
    const double step = params->sampling_time;
    const bool adaptive = params->rotor_bath_pressure_bar > 0. && ensemble_first_sample == 0;
    const size_t latest_origin = grid->horizon - grid->max_lag;
    MiniMdBurnIn *burn_in = adaptive ? mini_md_create_burn_in(params, grid, latest_origin) : NULL;
    size_t first_sample = ensemble_first_sample;
    for (size_t k = 0; k <= grid->horizon; ++k) {
        if (burn_in && k == latest_origin) {
            mini_md_free_burn_in(burn_in);
            mini_md_free_bath(&bath);
            hawaii_fatal("Automatic rotor-bath burn-in unresolved before the last valid CF origin");
        }
        advance_rotor_bath_to_readout(&bath, &arrivals, k, step);
        const bool retained = !burn_in && k >= first_sample;
        mini_md_observe_diagnostics(diagnostics, k, &bath, arrivals.entered, initial_p, retained);
        if (burn_in) {
            const CartesianDipole dipole = read_rotor_bath_dipole(ms);
            const OrbitalVector velocity = linear_atoms_lab_velocity(ms, bath.centre_velocity);
            if (mini_md_observe_burn_in(burn_in, k, rotor_j(ms), linear_atoms_count(ms), velocity,
                                        &dipole)) {
                first_sample = k + 1;
                mini_md_free_burn_in(burn_in);
                burn_in = NULL;
            }
        } else if (retained) {
            dipoles[k - first_sample] = read_rotor_bath_dipole(ms);
        }
        mini_md_process_arrivals(&bath, grid, &arrivals, k);
    }
    const size_t samples = grid->horizon + 1 - first_sample;
    const char *mode = ensemble_first_sample ? "ensemble"
                       : adaptive            ? "automatic"
                                             : "free_rotation";
    const size_t origins = samples - grid->max_lag;
    MINI_MD_HISTORY_SUMMARY("  Burn-in: %zu samples (%.6g a.u.)\n", first_sample,
                            first_sample * step);
    MINI_MD_HISTORY_SUMMARY("  Dipole samples: %zu retained, %zu common time origins\n", samples,
                            origins);
    MINI_MD_HISTORY_SUMMARY(
        "# ROTOR_BATH_BURN_IN mode=%s burn_in=%zu time_au=%.17g retained=%zu origins=%zu\n", mode,
        first_sample, first_sample * step, samples, origins);
    mini_md_report_arrival_statistics(&bath, grid, &arrivals);
    mini_md_report_energy(&bath);
    mini_md_free_bath(&bath);
    return samples;
}

/** @brief Limit each MPI transfer to a count representable by an int. */
static int rotor_bath_mpi_count(size_t remaining) {
    return remaining > INT_MAX ? INT_MAX : (int)remaining;
}

enum { ROTOR_BATH_HISTORY_REPORT_TAG, ROTOR_BATH_HISTORY_LAGS_TAG, ROTOR_BATH_HISTORY_GRID_TAG };

/** @brief Send the raw lag sums of the finished worker history to the checkpoint writer. */
static void send_rotor_bath_lags(const double *sums, size_t lags) {
    for (size_t offset = 0; offset < lags;) {
        const int count = rotor_bath_mpi_count(lags - offset);
        MPI_Send(sums + offset, count, MPI_DOUBLE, 0, ROTOR_BATH_HISTORY_LAGS_TAG, MPI_COMM_WORLD);
        offset += (size_t)count;
    }
}

/** @brief Merge the received history into its assigned group in global iteration order. */
static void receive_rotor_bath_lags(int worker, double *group, double *buffer, size_t lags) {
    for (size_t offset = 0; offset < lags;) {
        const int count = rotor_bath_mpi_count(lags - offset);
        MPI_Recv(buffer, count, MPI_DOUBLE, worker, ROTOR_BATH_HISTORY_LAGS_TAG, MPI_COMM_WORLD,
                 MPI_STATUS_IGNORE);
        for (int i = 0; i < count; ++i) {
            group[offset + (size_t)i] += buffer[i];
        }
        offset += (size_t)count;
    }
}

/** @brief Return the accumulator for a history's fixed round-robin group. */
static double *rotor_bath_lag_group(double **groups, size_t count, size_t history, size_t lags) {
    const size_t group = (history - 1) % count;
    if (!groups[group]) {
        groups[group] = calloc(lags, sizeof(*groups[group]));
        if (!groups[group]) hawaii_fatal("Cannot allocate rotor-bath lag group");
    }
    return groups[group];
}

/** @brief Form the normalized cumulative CF and commit the matching diagnostic snapshot. */
static void save_rotor_bath_iteration(Checkpoint *checkpoint, CFnc *correlation,
                                      const CalcParams *params, double distortion,
                                      const MiniMdDiagnostics *diagnostics, double **groups,
                                      size_t planned_groups, size_t completed) {
    const size_t occupied =
        planned_groups ? (completed < planned_groups ? completed : planned_groups) : 1;
    const size_t bytes = correlation->len * sizeof(*correlation->data);
    memcpy(correlation->data, groups[0], bytes);
    for (size_t group = 1; group < occupied; ++group) {
        for (size_t lag = 0; lag < correlation->len; ++lag) {
            correlation->data[lag] += groups[group][lag];
        }
    }
    if (!normalize_correlation_by_zero_lag(correlation->data, correlation->len))
        hawaii_fatal("Cannot normalize rotor-bath correlation at checkpoint %zu", completed);
    correlation->ntraj = (double)completed;
    if (!mini_md_write_checkpoint(checkpoint, *correlation, params, distortion, diagnostics, groups,
                                  planned_groups)) {
        hawaii_fatal("Cannot publish rotor-bath checkpoint %zu/%zu", completed,
                     params->total_trajectories);
    }
    PRINT0("  Checkpoint %zu/%zu saved\n", completed, params->total_trajectories);
}

/** @brief Forward one worker history's diagnostics and propagation time to rank zero. */
static void send_rotor_bath_report(const char *report, size_t length, double elapsed) {
    const uint64_t bytes = length;
    MPI_Send(&bytes, 1, MPI_UINT64_T, 0, ROTOR_BATH_HISTORY_REPORT_TAG, MPI_COMM_WORLD);
    MPI_Send(&elapsed, 1, MPI_DOUBLE, 0, ROTOR_BATH_HISTORY_REPORT_TAG, MPI_COMM_WORLD);
    for (size_t offset = 0; offset < length;) {
        const int count = rotor_bath_mpi_count(length - offset);
        MPI_Send(report + offset, count, MPI_CHAR, 0, ROTOR_BATH_HISTORY_REPORT_TAG,
                 MPI_COMM_WORLD);
        offset += (size_t)count;
    }
}

/**
 * @brief Publish a worker's history report on rank zero in global iteration order.
 */
static double receive_rotor_bath_report(int rank, size_t history, size_t total) {
    PRINT0("\nITERATION %zu/%zu: Rotor-bath history (rank %d)\n", history, total, rank);
    fflush(stdout);

    uint64_t bytes = 0;
    double elapsed = 0.;
    MPI_Recv(&bytes, 1, MPI_UINT64_T, rank, ROTOR_BATH_HISTORY_REPORT_TAG, MPI_COMM_WORLD,
             MPI_STATUS_IGNORE);
    MPI_Recv(&elapsed, 1, MPI_DOUBLE, rank, ROTOR_BATH_HISTORY_REPORT_TAG, MPI_COMM_WORLD,
             MPI_STATUS_IGNORE);
    if (bytes >= SIZE_MAX) hawaii_fatal("Rotor-bath history report is too large");
    const size_t length = (size_t)bytes;
    char *report = malloc(length + 1);
    if (!report) hawaii_fatal("Cannot allocate a rotor-bath history report");
    for (size_t offset = 0; offset < length;) {
        const int count = rotor_bath_mpi_count(length - offset);
        MPI_Recv(report + offset, count, MPI_CHAR, rank, ROTOR_BATH_HISTORY_REPORT_TAG,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        offset += (size_t)count;
    }
    report[length] = '\0';
    PRINT0("%s", report);
    free(report);
    return elapsed;
}

/**
 * @brief Calculate the normalized laboratory dipole autocorrelation of a rotor bath.
 *
 * Histories use thermal initial conditions or the requested fixed J and an
 * empty bath. Each MPI process propagates complete histories using its own
 * mtwist stream. Rank zero publishes each cumulative checkpoint in global history order.
 * @param temperature Temperature of the rotor bath in kelvin.
 * @return The normalized correlation and lag grid in atomic time units on rank zero.
 *         Other ranks return an empty CFnc.
 */
CFnc run_rotor_bath_dynamics(MoleculeSystem *ms, const CalcParams *params, double temperature,
                             const char *directory) {
    INIT_WRANK;
    INIT_WSIZE;
    const size_t ranks = (size_t)_wsize;
    const size_t rank = (size_t)_wrank;
    const size_t histories = params->total_trajectories;
    const size_t local_histories = flux_quota(histories, ranks, rank);
    const double molecule_mass = params->rotor_bath_molecule_mass;
    const double atom_mass = params->rotor_bath_atom_mass;
    const size_t points = params->MaxTrajectoryLength;
    const double density = nmz_density(params->rotor_bath_pressure_bar, temperature);
    const double thermal_energy = temperature / kBinv_Hartree;
    const double sigma_atom = sqrt(thermal_energy / atom_mass);

    const double step = params->sampling_time;
    if (histories > UINT64_MAX / points) hawaii_fatal("Rotor-bath sample count overflows");
    const RotorBathGrid grid = {.horizon = points - 1,
                                .max_lag = points / 2,
                                .thermal_energy = thermal_energy,
                                .sigma_molecule = sqrt(thermal_energy / molecule_mass),
                                .sigma_atom = sigma_atom,
                                .mean_atom_speed = sqrt(8. / M_PI) * sigma_atom,
                                .exposure = density * M_PI * params->R0 * params->R0 * step};

    if (!isfinite(grid.exposure)) {
        hawaii_fatal("Nonfinite atom entrance rate");
    }
    const bool thermal = ms->m1.initial_j < 0.;
    MiniMdThermalFill thermal_fill = {0};
    const size_t lags = grid.max_lag + 1;
    Checkpoint *checkpoint =
        rank == 0 ? mini_md_create_checkpoint(directory, params->cf_filename) : NULL;
    PRINT0("\nRotor-bath calculation\n"
           "  CALCULATION_TYPE = ROTOR_BATH_DYNAMICS\n"
           "  TEMPERATURE = %.12g K\n"
           "  PRESSURE = %.12g Torr\n"
           "  R0 = %.12g bohr\n"
           "  Histories = %zu across %zu MPI ranks\n"
           "  History grid = %zu samples at %.6g a.u. intervals\n"
           "  Correlation grid = %zu lags through %.6g a.u.\n"
           "  CVODE tolerance = %.3g\n"
           "  CF_FILENAME = %s\n",
           temperature, params->rotor_bath_pressure_bar / TORR_TO_BAR, params->R0, histories, ranks,
           points, step, lags, grid.max_lag * step, params->cvode_tolerance, params->cf_filename);
    if (density > 0.)
        PRINT0("  CF_BURN_IN_TOLERANCE = %.6g\n", params->rotor_bath_cf_burn_in_tolerance);
    if (thermal && local_histories) {
        thermal_fill = mini_md_prepare_thermal_fill(params, density, thermal_energy);
        PRINT0("  Thermal start: mean initial bath population = %.6g atoms\n",
               thermal_fill.mean_atoms);
        PRINT0("# ROTOR_BATH_THERMAL_FILL mean_atoms=%.17g\n", thermal_fill.mean_atoms);
    }

    const size_t pilot_histories = mini_md_burn_in_pilot_count(params);
    const size_t ensemble_first_sample =
        pilot_histories ? rotor_bath_ensemble_first_sample(
                              ms, params, &grid, thermal ? &thermal_fill : NULL, pilot_histories)
                        : 0;

    if (points > SIZE_MAX / sizeof(CartesianDipole)) {
        hawaii_fatal("Rotor-bath dipole buffer size overflows");
    }
    CartesianDipole *dipoles = local_histories ? malloc(points * sizeof(*dipoles)) : NULL;
    double *history_sums = local_histories ? malloc(lags * sizeof(*history_sums)) : NULL;
    const size_t planned_groups = mini_md_spectral_block_count(histories);
    const size_t group_count = planned_groups ? planned_groups : 1;
    double **groups = rank == 0 ? calloc(group_count, sizeof(*groups)) : NULL;
    CFnc correlation = {.data = rank == 0 ? malloc(lags * sizeof(*correlation.data)) : NULL,
                        .len = lags,
                        .capacity = lags,
                        .Temperature = temperature,
                        .normalized = true};
    if ((local_histories && (!dipoles || !history_sums)) ||
        (rank == 0 && (!groups || !correlation.data))) {
        hawaii_fatal("Cannot allocate rotor-bath correlation buffers");
    }
    if (planned_groups) PRINT0("  Spectral jackknife groups = %zu\n", planned_groups);
    MiniMdDiagnostics *diagnostics = mini_md_create_diagnostics(points, local_histories != 0);

    const double run_start = MPI_Wtime();
    for (size_t local = 0; local < local_histories; ++local) {
        const size_t history = local * ranks + rank + 1;
        char *report = NULL;
        size_t report_length = 0;
        FILE *const journal = _logfile;
        if (rank != 0) {
            mini_md_reset_diagnostics(diagnostics);
            memset(history_sums, 0, lags * sizeof(*history_sums));
            _logfile = open_memstream(&report, &report_length);
            if (!_logfile) hawaii_fatal("Cannot open rotor-bath history report buffer");
        } else {
            if (ranks == 1) {
                PRINT0("\nITERATION %zu/%zu: Rotor-bath history\n", history, histories);
            } else {
                PRINT0("\nITERATION %zu/%zu: Rotor-bath history (rank 0)\n", history, histories);
            }
            fflush(stdout);
        }
        const double iteration_start = MPI_Wtime();
        const size_t samples =
            sample_rotor_bath_dipole_history(ms, params, &grid, thermal ? &thermal_fill : NULL,
                                             dipoles, diagnostics, ensemble_first_sample);
        double *sums =
            rank == 0 ? rotor_bath_lag_group(groups, group_count, history, lags) : history_sums;
        if (!accumulate_dipole_autocorrelation_sums(dipoles, samples, sums, lags)) {
            hawaii_fatal("Cannot accumulate finite rotor-bath dipole sums for history %zu",
                         history);
        }
        const double elapsed = MPI_Wtime() - iteration_start;

        if (rank == 0) {
            save_rotor_bath_iteration(checkpoint, &correlation, params, ms->m1.DJ, diagnostics,
                                      groups, planned_groups, history);
            print_iteration_times(elapsed, MPI_Wtime() - run_start);
            const size_t remaining = histories - history;
            const size_t peers = remaining < ranks - 1 ? remaining : ranks - 1;
            for (size_t worker = 1; worker <= peers; ++worker) {
                const size_t peer_history = history + worker;
                const double peer_time =
                    receive_rotor_bath_report((int)worker, peer_history, histories);
                double *group = rotor_bath_lag_group(groups, group_count, peer_history, lags);
                receive_rotor_bath_lags((int)worker, group, history_sums, lags);
                mini_md_receive_diagnostics(diagnostics, (int)worker, ROTOR_BATH_HISTORY_GRID_TAG);
                save_rotor_bath_iteration(checkpoint, &correlation, params, ms->m1.DJ, diagnostics,
                                          groups, planned_groups, peer_history);
                print_iteration_times(peer_time, MPI_Wtime() - run_start);
            }
        } else {
            if (fclose(_logfile) != 0)
                hawaii_fatal("Cannot close rotor-bath history report buffer");
            _logfile = journal;
            send_rotor_bath_report(report, report_length, elapsed);
            free(report);
            send_rotor_bath_lags(history_sums, lags);
            mini_md_send_diagnostics(diagnostics, ROTOR_BATH_HISTORY_GRID_TAG);
        }
    }
    free(thermal_fill.cumulative_weight);
    free(dipoles);
    free(history_sums);
    mini_md_free_diagnostics(diagnostics);
    if (rank == 0) {
        for (size_t group = 0; group < group_count; ++group) {
            free(groups[group]);
        }
        free(groups);
        checkpoint_free(checkpoint);
        correlation.t = linspace(0., step * grid.max_lag, lags);
    }
    MPI_Barrier(MPI_COMM_WORLD);
    return rank == 0 ? correlation : (CFnc){0};
}

CFncArray calculate_correlation_array_and_save(MoleculeSystem *ms, CalcParams *params, double base_temperature)
/** 
 * @brief @ref calculate_correlation_array_and_save
 *
 */
// TODO: this function uses different MPI communication model compared to calculate_correlation_and_save
{
    assert(dipole_1 != NULL);
    assert(dipole_2 != NULL);
    
    assert(params->MaxTrajectoryLength > 0);
    assert(params->Rcut > 0);
    assert(params->sampling_time > 0);
    assert(params->total_trajectories > 0);
    assert(params->cvode_tolerance > 0);
    assert(params->niterations >= 1);
    assert(params->num_satellite_temperatures >= 1);
    assert(params->satellite_temperatures != NULL); 
    assert(params->cf_filenames != NULL);
    if (_wrank == 0 &&
        !file_check_output_paths(params->cf_filenames, params->num_satellite_temperatures))
        hawaii_fatal("Invalid correlation array output paths");

    Arena a = {0};

    double *hep_M0s = (double*) arena_alloc(&a, params->num_satellite_temperatures * sizeof(double));
    memset(hep_M0s, 0, params->num_satellite_temperatures*sizeof(double));

    double *hep_M2s = (double*) arena_alloc(&a, params->num_satellite_temperatures * sizeof(double)); 
    memset(hep_M2s, 0, params->num_satellite_temperatures*sizeof(double));
    
    if (params->partial_partition_function_ratios == NULL) {
        PRINT0("Ratios of partial partition functions to full (analytic) partial partition function are not provided.\n");
        PRINT0("Conducting calculations using adaptive Monte Carlo method.\n");
    
        params->partial_partition_function_ratios = (double*) malloc(params->num_satellite_temperatures*sizeof(double));

        size_t hep_ppf_niterations = 12;
        if (params->hep_ppf_niterations > 0) hep_ppf_niterations = params->hep_ppf_niterations;

        size_t hep_ppf_npoints = 1000000;
        if (params->hep_ppf_npoints > 0) hep_ppf_npoints = params->hep_ppf_npoints;

        size_t hep_m0_niterations = 12;
        if (params->hep_m0_niterations > 0) hep_m0_niterations = params->hep_m0_niterations;

        size_t hep_m0_npoints = 1000000;
        if (params->hep_m0_npoints > 0) hep_m0_npoints = params->hep_m0_npoints;

        size_t hep_m2_niterations = 12;
        if (params->hep_m2_niterations > 0) hep_m2_niterations = params->hep_m2_niterations;

        size_t hep_m2_npoints = 1000000;
        if (params->hep_m2_npoints > 0) hep_m2_npoints = params->hep_m2_npoints;

        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
            double T = params->satellite_temperatures[st];

            PRINT0("Satellite temperature = %.2e\n", T);
            double pf_analytic = analytic_full_partition_function_by_V(ms, T);
            PRINT0("Analytic partition function divided by V: %.5e\n\n\n", pf_analytic);

            double hep_ppf, hep_ppf_err;    
            c_mpi_perform_integration(ms, INTEGRAND_PF, params, T, hep_ppf_niterations, hep_ppf_npoints, &hep_ppf, &hep_ppf_err);
    
            params->partial_partition_function_ratios[st] = hep_ppf / pf_analytic;
            PRINT0("T = %.2e => PPF ratio: %.5e\n", T, params->partial_partition_function_ratios[st]);

            double hep_M0, hep_M0_err; 
            c_mpi_perform_integration(ms, INTEGRAND_M0, params, T, hep_m0_niterations, hep_m0_npoints, &hep_M0, &hep_M0_err);

            hep_M0     *= ZeroCoeff * params->pair_symmetry_factor / pf_analytic;
            hep_M0_err *= ZeroCoeff * params->pair_symmetry_factor / pf_analytic;
            hep_M0s[st] = hep_M0;
            PRINT0("T = %.2e => M0: %.5e\n", T, hep_M0);
            
            double hep_M2, hep_M2_err; 
            c_mpi_perform_integration(ms, INTEGRAND_M2, params, T, hep_m2_niterations, hep_m2_npoints, &hep_M2, &hep_M2_err);
    
            hep_M2     *= SecondCoeff * params->pair_symmetry_factor / pf_analytic;
            hep_M2_err *= SecondCoeff * params->pair_symmetry_factor / pf_analytic;
            hep_M2s[st] = hep_M2;
            PRINT0("T = %.2e => M2: %.5e\n", T, hep_M2);
        }
    }    
   
    String_Builder sb_datetime = {0};

    FILE **fps = arena_alloc(&a, params->num_satellite_temperatures * sizeof(FILE*)); 
    if (_wrank == 0) {
        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
            fps[st] = file_open_output(params->cf_filenames[st], "w");
            if (fps[st] == NULL) { 
                printf("ERROR: Could not open '%s' for writing! Exiting...\n", params->cf_filenames[st]);
                exit(1);
            }
        }
    } 
    
    // TODO: handle the distribution of trajectories between processes so that in total we 
    //       calculate 'total_trajectories/niterations' each iteration. Basically, handle 
    //       the case when total_trajectories is not divisible by niterations. 
    size_t local_ntrajectories = params->total_trajectories / params->niterations / _wsize;

    CFncArray ca = {
        .t     = linspace(0.0, params->sampling_time*(params->MaxTrajectoryLength-1), params->MaxTrajectoryLength),
        .data  = malloc(params->num_satellite_temperatures * sizeof(double*)),
        .ntemp = params->num_satellite_temperatures,
        .len   = params->MaxTrajectoryLength,
        .nstar = malloc(params->num_satellite_temperatures * sizeof(double)),
        .ntraj = 0,
    };
    memset(ca.nstar, 0.0, params->num_satellite_temperatures*sizeof(double));
    for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
        ca.data[st] = malloc(params->MaxTrajectoryLength * sizeof(double));
        memset(ca.data[st], 0.0, params->MaxTrajectoryLength * sizeof(double));
    }

    CFncArray ca_iter = {
        .t     = linspace(0.0, params->sampling_time*(params->MaxTrajectoryLength-1), params->MaxTrajectoryLength),
        .data  = malloc(params->num_satellite_temperatures * sizeof(double*)),
        .ntemp = params->num_satellite_temperatures,
        .len   = params->MaxTrajectoryLength,
        .nstar = malloc(params->num_satellite_temperatures * sizeof(double)),
        .ntraj = 0,
    };
    memset(ca_iter.nstar, 0.0, params->num_satellite_temperatures*sizeof(double));
    for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
        ca_iter.data[st] = malloc(params->MaxTrajectoryLength * sizeof(double));
        memset(ca_iter.data[st], 0.0, params->MaxTrajectoryLength * sizeof(double));
    }

    CFncArray ca_total = {
        .t     = linspace(0.0, params->sampling_time*(params->MaxTrajectoryLength-1), params->MaxTrajectoryLength),
        .data  = malloc(params->num_satellite_temperatures * sizeof(double*)),
        .ntemp = params->num_satellite_temperatures,
        .len   = params->MaxTrajectoryLength,
        .nstar = malloc(params->num_satellite_temperatures * sizeof(double)),
        .ntraj = 0,
    };
    memset(ca_total.nstar, 0.0, params->num_satellite_temperatures*sizeof(double));
    for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
        ca_total.data[st] = malloc(params->MaxTrajectoryLength * sizeof(double));
        memset(ca_total.data[st], 0.0, params->MaxTrajectoryLength * sizeof(double));
    }

    double *base_crln  = malloc(params->MaxTrajectoryLength * sizeof(double));
    memset(base_crln, 0, params->MaxTrajectoryLength * sizeof(double));

    Trajectory traj = init_trajectory(ms, params->cvode_tolerance);
    
    PRINT0("\n\n"); 
    PRINT0("------------------------------------------------------------------------\n");
    PRINT0("Calculating an array of correlation functions using following parameters:\n");
    PRINT0("    base temperature:                                                    %.2f\n", base_temperature);
    PRINT0("    number of satellite temperatures:                                    %zu\n", params->num_satellite_temperatures);

    String_Builder sb = {0};
    for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
        sb_append_format(&sb, "%.2f ", params->satellite_temperatures[st]);
    }
    PRINT0("      %s\n", sb.items);
    sb_reset(&sb);


    PRINT0("    pair state (pair_state):                                             %s\n",  PAIR_STATES[params->ps]);
    PRINT0("    trajectories to be calculated (total_trajectories):                  %zu\n", params->total_trajectories);
    PRINT0("    # of iterations that the calculation is divided into (niterations):  %zu\n", params->niterations);
    PRINT0("    maximum length of trajectory (MaxTrajectoryLength):                  %zu\n", params->MaxTrajectoryLength);

    PRINT0("    partial partition functions:\n");
    for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
        sb_append_format(&sb, "%.6e ", params->partial_partition_function_ratios[st]);
    }
    PRINT0("      %s\n", sb.items);
    sb_reset(&sb); 


    PRINT0("    sampling time of dipole on trajectory (sampling_time):               %.2f\n", params->sampling_time);
    PRINT0("    maximum intermolecular distance on trajectory (Rcut):                %.2f\n", params->Rcut);
    PRINT0("    CVode tolerance:                                                     %.3e\n", params->cvode_tolerance);
    PRINT0("    minimum intermolecular distance for sampler (sampler_Rmin):          %.3e\n", params->sampler_Rmin);
    PRINT0("    maximum intermolecular distance for sampler (sampler_Rmax):          %.3e\n", params->sampler_Rmax);
    PRINT0("    use averaging acceleration:                                          %d\n", params->accelerate_averaging);

    if (params->accelerate_averaging && (params->ps != PAIR_STATE_BOUND)) {
        PRINT0("ERROR: averaging acceleration can be used only for bound states!\n");
        exit(1);
    } 
    
    PRINT0("    Writing resulting correlation functions to:\n");
    for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
        PRINT0("      %s\n", params->cf_filenames[st]);
    }

    PRINT0("------------------------------------------------------------------------\n");
    PRINT0("\n\n"); 
   
    if (params->initialM0_npoints > 0) { 
        assert(params->partial_partition_function_ratios != NULL);

        PRINT0("Running preliminary calculations of M0 using rejection sampler to generate phase-points from Boltzmann distribution\n");
        PRINT0("The estimate for M0 will be based on %zu points\n", params->initialM0_npoints); 

        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
            double M0, M0std;
            params->partial_partition_function_ratio = params->partial_partition_function_ratios[st];
            mpi_calculate_M0(ms, params, params->satellite_temperatures[st], &M0, &M0std);

            PRINT0("T = %.2f\n", params->satellite_temperatures[st]);
            PRINT0("M0 = %.10e +/- %.10e [%.10e ... %.10e]\n", M0, M0std, M0 - M0std, M0 + M0std);
            PRINT0("Error: %.3f%%\n\n", M0std/M0 * 100.0);
        }

        PRINT0("\n\n");
    }
        
    if (params->initialM2_npoints > 0) {
        assert(params->partial_partition_function_ratios != NULL);
        
        PRINT0("Running preliminary calculations of M2 using rejection sampler to generate phase-points from Boltzmann distribution\n");
        PRINT0("The estimate for M2 will be based on %zu points\n", params->initialM0_npoints); 

        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
            double M2, M2std;

            params->partial_partition_function_ratio = params->partial_partition_function_ratios[st];
            mpi_calculate_M2(ms, params, base_temperature, &M2, &M2std);

            PRINT0("T = %.2f\n", params->satellite_temperatures[st]);
            PRINT0("M2 = %.10e +/- %.10e [%.10e ... %.10e]\n", M2, M2std, M2 - M2std, M2 + M2std);
            PRINT0("Error: %.3f%%\n", M2std/M2 * 100.0);
        }
    }

    // saving the state of the arena before the start of any iterations
    // so we could clean up the memory reserved during each iteration
    Arena_Mark arena_iter_mark = arena_snapshot(&a);
    
    for (size_t iter = 0; iter < params->niterations; ++iter) 
    {
        size_t counter = 0;
        size_t desired_dist = 0;
        size_t integral_counter = 0;
        size_t tps = 0; 

        while (integral_counter < local_ntrajectories) 
        {
            q_generator(ms, params);
            p_generator(ms, base_temperature);

            double energy = Hamiltonian(ms);
            ++counter;

            if (!reject(ms, base_temperature, params->pesmin)) {
                ++desired_dist;

                if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
                    if (energy < 0.0) continue; 
                }

                if (params->ps == PAIR_STATE_BOUND) {
                    if (energy > 0.0) continue;
                }

                Arena_Mark eval_mark = arena_snapshot(&a);

                if (params->accelerate_averaging) {
                    correlation_eval_zimmerman_trick(&a, ms, &traj, params, base_crln, &tps);
                    arena_rewind(&a, eval_mark);
                } else {
                    int status = correlation_eval(&a, ms, &traj, params, base_crln, &tps);
                    arena_rewind(&a, eval_mark); 

                    if (status == -1) continue;
                }  

                // TODO: turning points counting
                //
                // if (params->ps == FREE_AND_METASTABLE) {
                //     gsl_histogram_increment(tps_hist, tps);
                // }

                double WTT = 1.0; // maximum weight for the pair state
                double weight; 
                
                for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
                    double satellite_temperature = params->satellite_temperatures[st];

                    switch (params->ps) {
                        case PAIR_STATE_FREE_AND_METASTABLE: {
                          WTT = 1.0;
                          break;
                        }
                        case PAIR_STATE_BOUND: {
                          if (satellite_temperature < base_temperature) {
                              WTT = exp(-params->pesmin*kBinv_Hartree/base_temperature/satellite_temperature*(base_temperature - satellite_temperature));
                          } else {
                              WTT = 1.0;
                          }
                          break;
                        }
                        case PAIR_STATE_ALL: TODO("calculate_correlation_array_and_save");
                        case PAIR_STATE_NONE: UNREACHABLE("calculate_correlation_array_and_save");
                        case PAIR_STATE_COUNT: UNREACHABLE("calculate_correlation_array_and_save");
                    }

                    weight = exp(-energy*kBinv_Hartree/base_temperature/satellite_temperature*(base_temperature - satellite_temperature)) / WTT;
                    
                    if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
                        if (satellite_temperature > base_temperature) {
                            weight = 0.0;
                            continue;
                        }
                    }

                    double ratio = params->partial_partition_function_ratios[st] * params->pair_symmetry_factor;
                    for (size_t i = 0; i < params->MaxTrajectoryLength; ++i) {
                        ca.data[st][i] += weight * ratio * base_crln[i];
                    }
                    ca.nstar[st] += weight;
                }

                ca.ntraj++;
                integral_counter++;
            }
        }

        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
            MPI_Allreduce(ca.data[st], ca_iter.data[st], params->MaxTrajectoryLength, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        }
        MPI_Allreduce(ca.nstar, ca_iter.nstar, params->num_satellite_temperatures, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&ca.ntraj, &ca_iter.ntraj, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
            for (size_t i = 0; i < params->MaxTrajectoryLength; ++i) {
                ca_total.data[st][i] += ca_iter.data[st][i];
            }
            
            ca_total.nstar[st] += ca_iter.nstar[st];
        }

        ca_total.ntraj += ca_iter.ntraj; 

        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
            memset(ca.data[st],      0, params->MaxTrajectoryLength * sizeof(double));
            memset(ca_iter.data[st], 0, params->MaxTrajectoryLength * sizeof(double));
        }

        memset(ca.nstar,      0, params->num_satellite_temperatures * sizeof(double));
        memset(ca_iter.nstar, 0, params->num_satellite_temperatures * sizeof(double));
        ca.ntraj = 0;
        ca_iter.ntraj = 0;
        
        PRINT0("\n"); 
        PRINT0("ITERATION %zu/%zu: accumulated %zu trajectories. Saving the temporary results\n", iter+1, params->niterations, ca_total.ntraj);
          
        time_t current_rawtime;
        time(&current_rawtime);
        double elapsed_since_begin = difftime(current_rawtime, ms->init_rawtime); 

        sb_reset(&sb_datetime);
        sb_append_seconds_as_datetime_string(&sb_datetime, elapsed_since_begin);
        
        if (iter == 0) {
            PRINT0("TIME ELAPSED SINCE BEGIN: %s\n", sb_datetime.items);  
        } else {
            PRINT0("TIME ELAPSED SINCE BEGIN: %s, ", sb_datetime.items);
           
            double elapsed_since_last_iter = difftime(current_rawtime, ms->temp_rawtime);
            sb_reset(&sb_datetime);
            sb_append_seconds_as_datetime_string(&sb_datetime, elapsed_since_last_iter);
            PRINT0("ELAPSED SINCE LAST ITERATION: %s\n", sb_datetime.items);  
        }

        ms->temp_rawtime = current_rawtime;
       
        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) { 
            double M0_crln_est =  ca_total.data[st][0] / ca_total.nstar[st] * ZeroCoeff / ALU/ALU/ALU;
            PRINT0("T = %.2f: NSTAR = %.2f, M0 ESTIMATE FROM CF: %.5e, PRELIMINARY M0 ESTIMATE: %.5e, diff: %.3f%%\n", 
                    params->satellite_temperatures[st], ca_total.nstar[st], M0_crln_est, hep_M0s[st], (M0_crln_est - hep_M0s[st])/hep_M0s[st]*100.0);

            if (params->MaxTrajectoryLength >= 5) {
                double M2_crln_est_5pt = -SecondCoeff * (-14350.0*ca_total.data[st][0] + 8064.0*2.0*ca_total.data[st][1] - 1008.0*2.0*ca_total.data[st][2] + \
                        128.0*2.0*ca_total.data[st][3] - 9.0*2.0*ca_total.data[st][4])/5040.0/params->sampling_time/params->sampling_time/ALU/ALU/ALU/ ca_total.nstar[st];
                PRINT0("M2 ESTIMATE FROM CF (9-point): %.5e, PRELIMINARY M2 ESTIMATE: %.5e, diff: %.3f%%\n", M2_crln_est_5pt, hep_M2s[st], (M2_crln_est_5pt - hep_M2s[st])/hep_M2s[st]*100.0);
            } else {
                PRINT0("Trajectory is too short to estimate M2\n");
            }
            
            if (params->MaxTrajectoryLength >= 11) {
                double M2_crln_est_11pt = -(-31752*ca_total.data[st][10]+784000*ca_total.data[st][9]-9426375*ca_total.data[st][8]+73872000*ca_total.data[st][7]-
                        427329000*ca_total.data[st][6]+1969132032*ca_total.data[st][5]-7691922000*ca_total.data[st][4]+27349056000*ca_total.data[st][3]-99994986000*ca_total.data[st][2]+
                        533306592000*ca_total.data[st][1]-909151481810*ca_total.data[st][0]+533306592000*ca_total.data[st][1]-99994986000*ca_total.data[st][2]+
                        27349056000*ca_total.data[st][3]-7691922000*ca_total.data[st][4]+1969132032*ca_total.data[st][5]-427329000*ca_total.data[st][6]+73872000*ca_total.data[st][7]-
                        9426375*ca_total.data[st][8]+784000*ca_total.data[st][9]-31752*ca_total.data[st][10])/(293318625600*params->sampling_time*params->sampling_time)/ALU/ALU/ALU*1.385614560E13/1E6/ ca_total.nstar[st];

                PRINT0("M2 ESTIMATE FROM CF (21-point): %.5e, PRELIMINARY M2 ESTIMATE: %.5e, diff: %.3f%%\n\n", M2_crln_est_11pt, hep_M2s[st], (M2_crln_est_11pt - hep_M2s[st])/hep_M2s[st]*100.0);
            }
        }

        // PRINT0("M2 ESTIMATE FROM CF: %.5e, PRELIMINARY M2 ESTIMATE: %.5e, diff: %.3f%%\n\n", M2_crln_est, prelim_M2, (M2_crln_est - prelim_M2)/prelim_M2*100.0);

        if (_wrank == 0) { 
            for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
                CFnc cf = {
                    .t = ca_total.t,
                    .data = ca_total.data[st],
                    .len = ca_total.len,
                    .ntraj = ca_total.nstar[st],
                    .Temperature = params->satellite_temperatures[st],
                    .normalized = false, 
                }; 

                PRINT0("Writing to '%s'\n", params->cf_filenames[st]); 
                write_correlation_function_ext(fps[st], cf);
            }
        }

        arena_rewind(&a, arena_iter_mark);
    }

    free(base_crln);
    free_cfnc_array(ca_iter);
    free_cfnc_array(ca);

    free_trajectory(&traj);

    sb_free(&sb);
    sb_free(&sb_datetime);

    if (_wrank == 0) {    
        for (size_t st = 0; st < params->num_satellite_temperatures; ++st) {
            fclose(fps[st]);
        }
    }

    arena_free(&a);

    return ca_total;
}

/** @brief Whether the linear monomer records requantization switches. */
static bool has_switch_histogram(const Monomer *monomer) {
    return monomer->t == LINEAR_MOLECULE_REQ_INTEGER ||
           monomer->t == LINEAR_MOLECULE_REQ_HALFINTEGER;
}

/** @brief Whether the linear monomer records its angular momenta. */
static bool has_angular_histograms(const Monomer *monomer) {
    return monomer->t == LINEAR_MOLECULE || has_switch_histogram(monomer);
}

/** @brief Use no file path for a histogram sent to standard output. */
static const char *histogram_file_path(const char *path) {
    return path && strcmp(path, "stdout") != 0 ? path : NULL;
}

/** @brief Collect the histogram files opened for the two native monomers. */
size_t pair_histogram_output_paths(const Monomer *first, const Monomer *second,
                                   bool record_switches, const char **paths) {
    const Monomer *monomers[] = {first, second};
    size_t count = 0;
    for (size_t i = 0; i < sizeof(monomers) / sizeof(monomers[0]); ++i) {
        const Monomer *m = monomers[i];
        if (has_angular_histograms(m)) {
            paths[count++] = histogram_file_path(m->jini_histogram_filename);
            paths[count++] = histogram_file_path(m->jfin_histogram_filename);
        }
        if (record_switches && has_switch_histogram(m))
            paths[count++] = histogram_file_path(m->nswitch_histogram.filename);
    }
    return count;
}

/** @brief Check a pair calculation's results and histogram files as one group. */
static bool check_pair_output_paths(const MoleculeSystem *ms, const char *result, const char *extra,
                                    bool record_switches) {
    const char *paths[2 + PAIR_HISTOGRAM_OUTPUT_COUNT] = {result, extra};
    const size_t count = pair_histogram_output_paths(&ms->m1, &ms->m2, record_switches, paths + 2);
    return file_check_output_paths(paths, 2 + count);
}

/** @brief Set up the histogram of requantization switches for eligible FLUX or correlation
 * monomers. */
void setup_nswitch_histogram_for_monomer(Monomer *m) {
    if (!has_switch_histogram(m)) {
        INFO("nswitch histogram is not set up for monomer %d (%s)\n\n", m->index,
             display_monomer_type(m->t));
        return;
    }

    if (m->nswitch_histogram.nbins <= 0) m->nswitch_histogram.nbins = DEFAULT_NSWITCH_HISTOGRAM_BINS;
    if (m->nswitch_histogram.max  <= 0) m->nswitch_histogram.max  = DEFAULT_NSWITCH_HISTOGRAM_MAX;

    assert(m->nswitch_histogram.filename != NULL);

    PRINT0("Initializing histogram to store number of requantization switches for monomer %d (%s) on individual trajectories within the range"
            " [%.1e -- %.1e] using %zu bins\n", m->index, display_monomer_type(m->t), 0.0, m->nswitch_histogram.max, m->nswitch_histogram.nbins);

    if (_wrank == 0) {
        if (strcmp(m->nswitch_histogram.filename, "stdout") == 0) {
            PRINT0("Outputting the histogram to standard output\n\n");
            m->nswitch_histogram.fp = stdout;
        } else {
            PRINT0("Writing the histogram to %s\n\n", m->nswitch_histogram.filename);
            m->nswitch_histogram.fp = file_open_output(m->nswitch_histogram.filename, "w");
            if (!m->nswitch_histogram.fp)
                hawaii_fatal("Cannot open switch histogram '%s': %s", m->nswitch_histogram.filename,
                             strerror(errno));
        }
    }

     m->nswitch_histogram.h = gsl_histogram_alloc(m->nswitch_histogram.nbins);
     gsl_histogram_set_ranges_uniform(m->nswitch_histogram.h, 0.0, m->nswitch_histogram.max);

     m->nswitch_histogram.is_allocated = true;
}

/** @brief Allocate local angular counts and open the shared output on rank zero. */
static void setup_angular_momentum_histogram(const Monomer *monomer, const char *label, size_t bins,
                                             double maximum, const char *filename,
                                             gsl_histogram **histogram, FILE **output) {
    if (!filename)
        hawaii_fatal("Missing %s histogram filename for monomer %d", label, monomer->index);
    PRINT0("Initializing %s angular momentum histogram for monomer %d (%s) "
           "on [0, %.3e] hbar with %zu bins\n",
           label, monomer->index, display_monomer_type(monomer->t), maximum, bins);
    *histogram = gsl_histogram_alloc(bins);
    if (!*histogram) hawaii_fatal("Cannot allocate %s angular momentum histogram", label);
    if (gsl_histogram_set_ranges_uniform(*histogram, 0., maximum) != GSL_SUCCESS)
        hawaii_fatal("Cannot set %s angular momentum histogram range", label);

    if (_wrank != 0 || !output) return;
    PRINT0("Writing the histogram to %s\n\n", filename);
    *output = strcmp(filename, "stdout") == 0 ? stdout : file_open_output(filename, "w");
    if (!*output)
        hawaii_fatal("Cannot open %s angular momentum histogram '%s': %s", label, filename,
                     strerror(errno));
}

/** @brief Allocate a histogram for initial angular momenta of a linear monomer. */
static void init_jini_histogram(Monomer *m, bool open_output) {
    if (!has_angular_histograms(m)) return;
    if (m->jini_histogram_bins == 0) m->jini_histogram_bins = DEFAULT_JINI_HISTOGRAM_BINS;
    if (m->jini_histogram_max <= 0.) m->jini_histogram_max = DEFAULT_JINI_HISTOGRAM_MAX;
    setup_angular_momentum_histogram(m, "initial", m->jini_histogram_bins, m->jini_histogram_max,
                                     m->jini_histogram_filename, &m->jini_histogram,
                                     open_output ? &m->fp_jini_histogram : NULL);
}

/** @brief Allocate a histogram for final angular momenta of a linear monomer. */
static void init_jfin_histogram(Monomer *m, bool open_output) {
    if (!has_angular_histograms(m)) return;
    if (m->jfin_histogram_bins == 0) m->jfin_histogram_bins = DEFAULT_JFIN_HISTOGRAM_BINS;
    if (m->jfin_histogram_max <= 0.) m->jfin_histogram_max = DEFAULT_JFIN_HISTOGRAM_MAX;
    setup_angular_momentum_histogram(m, "final", m->jfin_histogram_bins, m->jfin_histogram_max,
                                     m->jfin_histogram_filename, &m->jfin_histogram,
                                     open_output ? &m->fp_jfin_histogram : NULL);
}

/** @brief Allocate and open the initial histogram for correlation and spectral runs. */
void setup_jini_histogram_for_monomer(Monomer *m) {
    init_jini_histogram(m, true);
}

/** @brief Allocate and open the final histogram for correlation and spectral runs. */
void setup_jfin_histogram_for_monomer(Monomer *m) {
    init_jfin_histogram(m, true);
}

/** @brief Allocate angular-momentum diagnostics and defer file creation for checkpoints. */
static void flux_init_angular_histograms(MoleculeSystem *ms, bool open_outputs) {
    init_jini_histogram(&ms->m1, open_outputs);
    init_jfin_histogram(&ms->m1, open_outputs);
    init_jini_histogram(&ms->m2, open_outputs);
    init_jfin_histogram(&ms->m2, open_outputs);
}

/** @brief Send one rank's histogram bins to rank zero then reset the local counts. */
void send_histogram_and_reset(gsl_histogram *h) {
    if (h->n > INT_MAX) hawaii_fatal("Histogram exceeds the MPI count limit");
    const int count = (int)h->n;
    MPI_Send(&count, 1, MPI_INT, 0, 0, MPI_COMM_WORLD);
    MPI_Send(h->bin, count, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);
    gsl_histogram_reset(h);
}

/** @brief Normalize a correlation by its zero-lag value and mark it as normalized. */
void normalize_cfnc(CFnc *cf) {
    if (!cf->normalized) {
        for (size_t i = 0; i < cf->len; ++i) {
            cf->data[i] /= cf->ntraj;
        }

        cf->normalized = true;
    }
}

CFnc calculate_correlation_and_save(MoleculeSystem *ms, CalcParams *params, double Temperature)
/** 
 * @brief @ref calculate_correlation_and_save
 *
 * TODO: check 'sampler_Rmin': we want to catch the situation when it's too low for given Temperature
 */ 
{
    assert(dipole_1 != NULL);
    assert(dipole_2 != NULL);

    assert(params->MaxTrajectoryLength > 0);
    assert(params->Rcut > 0);
    assert(params->sampling_time > 0);
    assert(params->total_trajectories > 0);
    assert(params->cvode_tolerance > 0);
    assert(params->niterations >= 1);
    assert(params->cf_filename != NULL);
    if (_wrank == 0 && !check_pair_output_paths(ms, params->cf_filename, NULL, true))
        hawaii_fatal("Invalid correlation output paths");

    Arena a = {0};

    if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
        assert(ms->m1.torque_cache_len > 0);
        assert(ms->m1.torque_limit > 0);

        // by default we turn on the requantization
        ms->m1.apply_requantization = true;
	}

        FILE *fp = NULL;
        if (_wrank == 0) {
            fp = file_open_output(params->cf_filename, "w");
            if (fp == NULL) {
                printf("ERROR: Could not open '%s' for writing! Exiting...\n", params->cf_filename);
                exit(1);
            }
        }

    double pf_analytic = analytic_full_partition_function_by_V(ms, Temperature);

    if (params->partial_partition_function_ratio <= 0) {
        PRINT0("Ratio of partial partition functions to full (analytic) partial partition function is not provided.\n");
        PRINT0("Conducting calculations using adaptive Monte Carlo method.\n\n\n");
        
        PRINT0("Analytic partition function divided by V: %.5e\n", pf_analytic);
        
        size_t hep_ppf_niterations = 12;
        if (params->hep_ppf_niterations > 0) hep_ppf_niterations = params->hep_ppf_niterations;

        size_t hep_ppf_npoints = 1000000;
        if (params->hep_ppf_npoints > 0) hep_ppf_npoints = params->hep_ppf_npoints;

        double hep_ppf, hep_ppf_err;    
        c_mpi_perform_integration(ms, INTEGRAND_PF, params, Temperature, hep_ppf_niterations, hep_ppf_npoints, &hep_ppf, &hep_ppf_err);
    
        params->partial_partition_function_ratio = hep_ppf / pf_analytic;
        PRINT0("T = %.2e => PPF ratio: %.5e\n", Temperature, params->partial_partition_function_ratio);
    }       

    double hep_M0 = 0.0;
    { 
        size_t hep_m0_niterations = 12;
        if (params->hep_m0_niterations > 0) hep_m0_niterations = params->hep_m0_niterations;

        size_t hep_m0_npoints = 1000000;
        if (params->hep_m0_npoints > 0) hep_m0_npoints = params->hep_m0_npoints;

        double hep_M0_err; 
        c_mpi_perform_integration(ms, INTEGRAND_M0, params, Temperature, hep_m0_niterations, hep_m0_npoints, &hep_M0, &hep_M0_err);

        hep_M0     *= ZeroCoeff * params->pair_symmetry_factor / pf_analytic;
        hep_M0_err *= ZeroCoeff * params->pair_symmetry_factor / pf_analytic;
        PRINT0("T = %.2e => M0: %.5e\n", Temperature, hep_M0);
    }    
   
    double hep_M2 = 0.0;
    {
        size_t hep_m2_niterations = 12;
        if (params->hep_m2_niterations > 0) hep_m2_niterations = params->hep_m2_niterations;

        size_t hep_m2_npoints = 1000000;
        if (params->hep_m2_npoints > 0) hep_m2_npoints = params->hep_m2_npoints;

        double hep_M2_err; 
        c_mpi_perform_integration(ms, INTEGRAND_M2, params, Temperature, hep_m2_niterations, hep_m2_npoints, &hep_M2, &hep_M2_err);

        hep_M2     *= SecondCoeff * params->pair_symmetry_factor / pf_analytic;
        hep_M2_err *= SecondCoeff * params->pair_symmetry_factor / pf_analytic;
        PRINT0("T = %.2e => M2: %.5e\n", Temperature, hep_M2);
    } 

    // TODO: handle the distribution of trajectories between processes so that in total we 
    //       calculate 'total_trajectories/niterations' each iteration. Basically, handle 
    //       the case when total_trajectories is not divisible by niterations. 
    size_t local_ntrajectories = params->total_trajectories / params->niterations / _wsize;
   
    // crln - correlation function for individual trajectory
    // local_crln - sum of correlation functions for an iteration (count = local_trajectories) 
    double *crln       = malloc(params->MaxTrajectoryLength * sizeof(double));
    double *local_crln = malloc(params->MaxTrajectoryLength * sizeof(double));
    memset(crln, 0, params->MaxTrajectoryLength * sizeof(double));
    memset(local_crln, 0, params->MaxTrajectoryLength * sizeof(double));

    // this is a total correlation function that is kept track of in the master process
    CFnc total_crln = {
        .t           = linspace(0.0, params->sampling_time*(params->MaxTrajectoryLength-1), params->MaxTrajectoryLength),
        .data        = malloc(params->MaxTrajectoryLength * sizeof(double)),
        .len         = params->MaxTrajectoryLength,
        .ntraj       = 0,
        .Temperature = Temperature,
    }; 
    memset(total_crln.data, 0, params->MaxTrajectoryLength * sizeof(double)); 
    
    Trajectory traj = init_trajectory(ms, params->cvode_tolerance);
    // TODO: need to think how to check energy conservation so that it would not spam the output file 
    traj.check_energy_conservation = false; 

    // TODO: this histogram is filled but not extended yet at the appropriate moment
    // TODO: we should probably save it to a file at the end of the iteration if 
    //       some variable is set in the 'params' structure.
    gsl_histogram *tps_hist = NULL;
    if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
        size_t nbins = HISTOGRAM_MAX_TPS;
        tps_hist = gsl_histogram_alloc(nbins);
        gsl_histogram_set_ranges_uniform(tps_hist, 0, HISTOGRAM_MAX_TPS);
    }

    PRINT0("\n\n"); 
    PRINT0("------------------------------------------------------------------------\n");
    PRINT0("Calculating single correlation function at T = %.2f using following parameters:\n", Temperature);

    _print0_margin = 4;
    PRINT0("pair state (pair_state):                                             %s\n",   PAIR_STATES[params->ps]);
    PRINT0("trajectories to be calculated (total_trajectories):                  %zu\n",  params->total_trajectories);
    PRINT0("# of iterations that the calculation is divided into (niterations):  %zu\n",  params->niterations);
    PRINT0("maximum length of trajectory (MaxTrajectoryLength):                  %zu\n",  params->MaxTrajectoryLength);
    PRINT0("partial partition function (partial_partition_function_ratio):       %.6e\n", params->partial_partition_function_ratio);
    PRINT0("sampling time of dipole on trajectory (sampling_time):               %.2f\n", params->sampling_time);
    PRINT0("maximum intermolecular distance on trajectory (Rcut):                %.2f\n", params->Rcut);
    PRINT0("CVode tolerance:                                                     %.3e\n", params->cvode_tolerance);
    PRINT0("use averaging acceleration:                                          %d\n\n", params->accelerate_averaging);
    

    if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
        if (ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) {
            PRINT0("Applying requantization to nearest integer for the 1st monomer (%s)\n", display_monomer_type(ms->m1.t));
        } else if (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER) {
            PRINT0("Applying requantization to nearest half-integer for the 1st monomer (%s)\n", display_monomer_type(ms->m1.t));
        }
        PRINT0("limiting value of torque (torque_limit):                                  %.3e a.u.\n", ms->m1.torque_limit);
        PRINT0("torque cache length to turn on/off the requantization (torque_cache_len): %zu samples\n", ms->m1.torque_cache_len);

    } 
    
    setup_nswitch_histogram_for_monomer(&ms->m1);
    setup_nswitch_histogram_for_monomer(&ms->m2);
    
    setup_jini_histogram_for_monomer(&ms->m1);
    setup_jfin_histogram_for_monomer(&ms->m1);

    setup_jini_histogram_for_monomer(&ms->m2);
    setup_jfin_histogram_for_monomer(&ms->m2);

    if (ms->m1.DJ > 0) {
        assert((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER));
        PRINT0("ERROR: using an effective rotational constant for the 1st monomer that accounts for centrifugal distortion is not implemented\n");
        exit(1);
    }
    
    if (ms->m2.DJ > 0) {
        assert((ms->m2.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m2.t == LINEAR_MOLECULE_REQ_HALFINTEGER));
        PRINT0("ERROR: using an effective rotational constant for the 2nd monomer that accounts for centrifugal distortion is not implemented\n");
        exit(1);
    }

    _print0_margin = 0;
    PRINT0("------------------------------------------------------------------------\n");
    PRINT0("\n\n");
    
   
    if (ms->m1.initial_j >= 0) {
        // TODO: does it really make sense to implement this?
        PRINT0("ERROR: setting fixed J for initial conditions for 1st monomer for calculating correlation function is not implemented\n");
        exit(1); 
    }

    if (ms->m2.initial_j >= 0) { 
        // TODO: does it really make sense to implement this?
        PRINT0("ERROR: setting fixed J for initial conditions for 2nd monomer for calculating correlation function is not implemented\n");
        exit(1);
    }
    
    if (params->initialM0_npoints > 0) { 
        PRINT0("Running preliminary calculations of M0 using rejection sampler to generate phase-points from Boltzmann distribution\n");
        PRINT0("The estimate for M0 will be based on %zu points\n", params->initialM0_npoints); 

        double prelim_M0, prelim_M0std;
        mpi_calculate_M0(ms, params, Temperature, &prelim_M0, &prelim_M0std);
        PRINT0("M0 = %.10e +/- %.10e [%.10e ... %.10e]\n", prelim_M0, prelim_M0std, prelim_M0-prelim_M0std, prelim_M0+prelim_M0std);
        PRINT0("Error: %.3f%%\n", prelim_M0std/prelim_M0 * 100.0);
    }

    if (params->initialM2_npoints > 0) { 
        PRINT0("Running preliminary calculations of M2 using rejection sampler to generate phase-points from Boltzmann distribution\n");
        PRINT0("The estimate for M2 will be based on %zu points\n\n", params->initialM2_npoints); 

        double prelim_M2, prelim_M2std;
        mpi_calculate_M2(ms, params, Temperature, &prelim_M2, &prelim_M2std); 
        PRINT0("M2 = %.10e +/- %.10e [%.10e ... %.10e]\n", prelim_M2, prelim_M2std, prelim_M2-prelim_M2std, prelim_M2+prelim_M2std);
        PRINT0("Error: %.3f%%\n", prelim_M2std/prelim_M2 * 100.0);
    } 

    String_Builder sb_datetime = {0};

    for (size_t iter = 0; iter < params->niterations; ++iter) 
    {
        size_t counter = 0;
        size_t desired_dist = 0;
        size_t integral_counter = 0;
        size_t tps = 0;

if (_wrank > 0) {
        /* SLAVE CODE */
        memset(local_crln, 0, params->MaxTrajectoryLength * sizeof(double));

        while (integral_counter < local_ntrajectories) 
        {
            q_generator(ms, params);
            p_generator(ms, Temperature);

            double energy = Hamiltonian(ms);
            ++counter;

            if (!reject(ms, Temperature, params->pesmin)) {
                ++desired_dist;

                if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
                    if (energy < 0.0) continue; 
                }

                if (params->ps == PAIR_STATE_BOUND) {
                    if (energy > 0.0) continue;
                }

                Arena_Mark eval_mark = arena_snapshot(&a);

                if (params->accelerate_averaging && (params->ps == PAIR_STATE_BOUND) )  
                {
                    correlation_eval_zimmerman_trick(&a, ms, &traj, params, crln, &tps); 
                    arena_rewind(&a, eval_mark);
                } else if (params->accelerate_averaging && (params->ps == PAIR_STATE_FREE_AND_METASTABLE)) 
                {
                    correlation_eval_zimmerman_trick_free_metastable(&a, ms, &traj, params, crln, &tps, Temperature);
                    arena_rewind(&a, eval_mark);
                } else {
                    int status = correlation_eval(&a, ms, &traj, params, crln, &tps); 
                    arena_rewind(&a, eval_mark);

                    if (status != 0) {
                        fprintf(stderr, "ERROR: correlation trajectory failed on MPI rank %d with status %d; aborting before accumulation.\n",
                                _wrank, status);
                        fflush(stderr);
                        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
                        exit(EXIT_FAILURE);
                    }
                }

                if (params->ps == PAIR_STATE_FREE_AND_METASTABLE) {
                    gsl_histogram_increment(tps_hist, tps);
                }

                if (ms->m1.nswitch_histogram.is_allocated) {
                    if (ms->m1.req_switch_counter > ms->m1.nswitch_histogram.h->range[ms->m1.nswitch_histogram.h->n]) {
                        ms->m1.nswitch_histogram.h = gsl_histogram_extend_right(ms->m1.nswitch_histogram.h, 
                                                                                ms->m1.req_switch_counter - ms->m1.nswitch_histogram.h->range[ms->m1.nswitch_histogram.h->n] + 1);
                    }

                    gsl_histogram_increment(ms->m1.nswitch_histogram.h, ms->m1.req_switch_counter);
                }

                for (size_t i = 0; i < params->MaxTrajectoryLength; ++i) {
                    local_crln[i] += params->partial_partition_function_ratio * params->pair_symmetry_factor * crln[i];
                }

                integral_counter++;
            }
        }

        MPI_Send(local_crln, params->MaxTrajectoryLength, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);

        if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
            send_histogram_and_reset(ms->m1.nswitch_histogram.h);
        }
        /* END OF SLAVE CODE */
} else {
        /* MASTER CODE */
        MPI_Status status;

        for (size_t i = 1; i < (size_t) _wsize; ++i) 
        {
           Arena_Mark recv_mark = arena_snapshot(&a);
            
           double *buf = (double*) arena_alloc(&a, params->MaxTrajectoryLength * sizeof(double));
           memset(buf, 0, params->MaxTrajectoryLength * sizeof(double));
           MPI_Recv(buf, params->MaxTrajectoryLength, MPI_DOUBLE, i, 0, MPI_COMM_WORLD, &status);

           for (size_t j = 0; j < params->MaxTrajectoryLength; ++j) {
               total_crln.data[j] += buf[j];
           }
           total_crln.ntraj += local_ntrajectories;

           if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
               recv_histogram_and_append(&a, status.MPI_SOURCE, &ms->m1.nswitch_histogram.h);
           }

           arena_rewind(&a, recv_mark);
        }

        PRINT0("ITERATION %zu/%zu: accumulated %zu trajectories. Saving the temporary result to '%s'\n", iter+1, params->niterations, (size_t)total_crln.ntraj, params->cf_filename);

        time_t current_rawtime;
        time(&current_rawtime);
        double elapsed_since_begin = difftime(current_rawtime, ms->init_rawtime); 
        
        sb_reset(&sb_datetime);
        sb_append_seconds_as_datetime_string(&sb_datetime, elapsed_since_begin);
        
        if (iter == 0) {
            PRINT0("TIME ELAPSED SINCE BEGIN: %s\n", sb_datetime.items);  
        } else {
            PRINT0("TIME ELAPSED SINCE BEGIN: %s, ", sb_datetime.items);
           
            double elapsed_since_last_iter = difftime(current_rawtime, ms->temp_rawtime);
            sb_reset(&sb_datetime);
            sb_append_seconds_as_datetime_string(&sb_datetime, elapsed_since_last_iter);
            PRINT0("ELAPSED SINCE LAST ITERATION: %s\n", sb_datetime.items);  
        }

        ms->temp_rawtime = current_rawtime;

        double M0_crln_est = total_crln.data[0] / total_crln.ntraj * ZeroCoeff / ALU/ALU/ALU;
        PRINT0("M0 ESTIMATE FROM CF: %.5e, PRELIMINARY M0 ESTIMATE: %.5e, diff: %.3f%%\n", M0_crln_est, hep_M0, (M0_crln_est - hep_M0)/hep_M0*100.0);
        
        {
            if (total_crln.len >= 5) {
                size_t saved_len = total_crln.len;
                total_crln.len = 5;

                double M2_9pt;
                compute_Mn_from_cf_using_classical_detailed_balance(total_crln, 2, &M2_9pt); 
                PRINT0("M2 ESTIMATE FROM CF (9-point): %.5e, PRELIMINARY M2 ESTIMATE: %.5e, diff: %.3f%%\n", M2_9pt, hep_M2, (M2_9pt - hep_M2)/hep_M2*100.0);

                total_crln.len = saved_len;
            } else {
                PRINT0("Trajectory is too short to estimate M2\n");
            }

            if (total_crln.len >= 11) {
                double M2_21pt;
                compute_Mn_from_cf_using_classical_detailed_balance(total_crln, 2, &M2_21pt); 
                PRINT0("M2 ESTIMATE FROM CF (21-point): %.5e, PRELIMINARY M2 ESTIMATE: %.5e, diff: %.3f%%\n", M2_21pt, hep_M2, (M2_21pt - hep_M2)/hep_M2*100.0);
            } 
        }

        {
            _print0_suppress_info = true;
            int r = write_correlation_function_ext(fp, total_crln);
            _print0_suppress_info = false;

            if (r < 0 || ferror(fp)) {
                fprintf(stderr, "ERROR: could not save cumulative correlation to '%s'.\n", params->cf_filename);
                fflush(stderr);
                MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
                exit(EXIT_FAILURE);
            }
            INFO("wrote %d characters to '%s'\n\n", r, params->cf_filename);

            /* Preserve cumulative snapshots so disjoint iteration means can be recovered. */
            String_Builder checkpoint_name = {0};
            sb_append_format(&checkpoint_name, "%s.iter%04zu.txt", params->cf_filename, iter + 1);
            const bool checkpoint_allowed =
                check_pair_output_paths(ms, params->cf_filename, checkpoint_name.items, true) &&
                file_reserve_output(checkpoint_name.items);
            FILE *checkpoint_fp =
                checkpoint_allowed ? file_open_output(checkpoint_name.items, "w") : NULL;
            if (checkpoint_fp == NULL) {
                fprintf(stderr, "ERROR: could not open correlation checkpoint '%s': %s\n",
                        checkpoint_name.items, strerror(errno));
                fflush(stderr);
                MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
                exit(EXIT_FAILURE);
            }
            _print0_suppress_info = true;
            int checkpoint_chars = write_correlation_function_ext(checkpoint_fp, total_crln);
            _print0_suppress_info = false;
            bool checkpoint_error = checkpoint_chars < 0 || ferror(checkpoint_fp);
            if (fflush(checkpoint_fp) != 0) checkpoint_error = true;
            if (fclose(checkpoint_fp) != 0) checkpoint_error = true;
            if (checkpoint_error) {
                fprintf(stderr, "ERROR: could not save correlation checkpoint '%s'.\n", checkpoint_name.items);
                fflush(stderr);
                MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
                exit(EXIT_FAILURE);
            }
            INFO("wrote %d characters to checkpoint '%s'\n\n", checkpoint_chars, checkpoint_name.items);
            sb_free(&checkpoint_name);
	    }

        if (ms->m1.nswitch_histogram.is_allocated) {
	    	double count = gsl_histogram_sum(ms->m1.nswitch_histogram.h);
	    	INFO("wrote normalized histogram of number of angular momentum switches for monomer %d (%s)\n",
                  ms->m1.index, display_monomer_type(ms->m1.t));

            _print0_suppress_info = true;
	    	int nchars = write_histogram_ext(ms->m1.nswitch_histogram.fp, ms->m1.nswitch_histogram.h, (int) count);
            _print0_suppress_info = false;

            INFO("wrote %d characters to %s (histogram count = %d)\n\n", nchars, ms->m1.nswitch_histogram.filename, (int) count);
	    }
        /* END OF MASTER CODE */
}
    }
 
    if (tps_hist != NULL) {
        gsl_histogram_free(tps_hist);
    }
   
    normalize_cfnc(&total_crln);

    free(crln);
    free(local_crln);
    sb_free(&sb_datetime); 
    arena_free(&a);              

    return total_crln; 
}

void recv_histogram_and_append(Arena *a, int source, gsl_histogram **h)
{
    MPI_Status status;

    int n;
    MPI_Recv(&n, 1, MPI_INT, source, 0, MPI_COMM_WORLD, &status);
    assert(status.MPI_SOURCE == source);

    double *buf = (double*) arena_alloc(a, n*sizeof(double));
    assert(buf != NULL && "ASSERT: not enough memory"); 
    memset(buf, 0.0, n*sizeof(double));

    MPI_Recv(buf, n, MPI_DOUBLE, source, 0, MPI_COMM_WORLD, &status);
    assert(status.MPI_SOURCE == source);

    if ((*h)->n < (size_t) n) {
        *h = gsl_histogram_extend_right(*h, n - (*h)->n + 1);
    }

    // We iterate only up to 'n', the length of the received histogram,
    // since we have already ensured that the histogram buffer (*h) has at least 'n' elements. 
    for (size_t i = 0; i < (size_t) n; ++i) {
        (*h)->bin[i] += buf[i]; 
    }
}

/* Transform one real time series into unnormalized one-sided FFT powers.
 * Optional diagnostic sums are left unweighted so callers preserve their
 * trajectory weights and spectral accumulation order.
 */
static void transform_channel_power(double *channel, size_t nfft, double sampling_time,
                                    EnvelopeWindow window, ChannelPower *power)
{
    if (nfft < 2 || (nfft & (nfft - 1)) != 0) {
        hawaii_fatal("Channel FFT requires a power-of-two length of at least 2");
    }
    if (window != ENVELOPE_WINDOW_KAISER && window != ENVELOPE_WINDOW_NONE) {
        hawaii_fatal("Unsupported channel window");
    }
    if (power != NULL) {
        *power = (ChannelPower){0};
        for (size_t i = 0; i < nfft; ++i) power->raw += channel[i] * channel[i];
    }
    if (window == ENVELOPE_WINDOW_KAISER) {
        kaiser_apodization((Array){.data = channel, .n = nfft}, sampling_time);
    }
    if (power != NULL) {
        for (size_t i = 0; i < nfft; ++i) power->windowed += channel[i] * channel[i];
    }

    int fft_status = gsl_fft_real_radix2_transform(channel, 1, nfft);
    if (fft_status != GSL_SUCCESS) hawaii_fatal("Channel FFT failed with status %d", fft_status);
    multiply_real_fft_by_conjugate(channel, channel, nfft);

    if (power != NULL) {
        power->fft = channel[0] + channel[nfft / 2];
        for (size_t i = 1; i < nfft / 2; ++i) power->fft += 2 * channel[i];
    }
}

#include "angles_handler.hpp"

/** @brief Include the current angular momentum of a monomer if the histogram is active. */
static void record_angular_momentum_histogram(Monomer *monomer, gsl_histogram **histogram) {
    if (!*histogram) return;
    double j[3];
    j_monomer(monomer, j);
    flux_record_angular_momentum(histogram, sqrt(j[0] * j[0] + j[1] * j[1] + j[2] * j[2]));
}

/** @brief Send the initial and final angular momentum histograms for both monomers. */
static void flux_send_angular_histograms(MoleculeSystem *ms) {
    Monomer *monomers[] = {&ms->m1, &ms->m2};
    for (size_t i = 0; i < sizeof(monomers) / sizeof(monomers[0]); ++i) {
        Monomer *m = monomers[i];
        if (m->jini_histogram) send_histogram_and_reset(m->jini_histogram);
        if (m->jfin_histogram) send_histogram_and_reset(m->jfin_histogram);
    }
}

/** @brief Merge a worker's angular momentum histograms into rank zero's bins. */
static void flux_recv_angular_histograms(Arena *arena, int source, MoleculeSystem *ms) {
    Monomer *monomers[] = {&ms->m1, &ms->m2};
    for (size_t i = 0; i < sizeof(monomers) / sizeof(monomers[0]); ++i) {
        Monomer *m = monomers[i];
        if (m->jini_histogram) recv_histogram_and_append(arena, source, &m->jini_histogram);
        if (m->jfin_histogram) recv_histogram_and_append(arena, source, &m->jfin_histogram);
    }
}

/** @brief Write one normalized angular momentum histogram with its observed sample count. */
static int write_angular_momentum_histogram(const Monomer *m, const char *label,
                                            gsl_histogram *histogram, FILE *output) {
    if (!histogram) return 0;
    const double count = gsl_histogram_sum(histogram);
    INFO("Writing %s angular momentum histogram for monomer %d (count=%.0f)\n", label, m->index,
         count);
    return write_histogram_ext(output, histogram, count) < 0;
}

/** @brief Publish the pooled initial and final angular momentum counts on rank zero. */
static int flux_write_angular_histograms(MoleculeSystem *ms) {
    const Monomer *monomers[] = {&ms->m1, &ms->m2};
    int result = 0;
    for (size_t i = 0; i < sizeof(monomers) / sizeof(monomers[0]); ++i) {
        const Monomer *m = monomers[i];
        result |=
            write_angular_momentum_histogram(m, "initial", m->jini_histogram, m->fp_jini_histogram);
        result |=
            write_angular_momentum_histogram(m, "final", m->jfin_histogram, m->fp_jfin_histogram);
    }
    return result;
}

/** @brief Merge worker increments into the cumulative histograms on rank zero. */
static void flux_merge_angular_histograms(MoleculeSystem *ms) {
    if (_wrank != 0) {
        flux_send_angular_histograms(ms);
        return;
    }

    Arena scratch = {0};
    for (int rank = 1; rank < _wsize; ++rank) {
        const Arena_Mark mark = arena_snapshot(&scratch);
        flux_recv_angular_histograms(&scratch, rank, ms);
        arena_rewind(&scratch, mark);
    }
    arena_free(&scratch);
}

/** @brief Close the FLUX histogram files owned by rank zero. */
static int flux_close_angular_histograms(MoleculeSystem *ms) {
    FILE **files[] = {&ms->m1.fp_jini_histogram, &ms->m1.fp_jfin_histogram,
                      &ms->m2.fp_jini_histogram, &ms->m2.fp_jfin_histogram};
    int result = 0;
    for (size_t i = 0; i < sizeof(files) / sizeof(files[0]); ++i) {
        FILE **file = files[i];
        if (*file && *file != stdout && fclose(*file) != 0) {
            ERROR("Cannot close FLUX angular momentum histogram: %s\n", strerror(errno));
            result = 1;
        }
        *file = NULL;
    }
    MPI_Bcast(&result, 1, MPI_INT, 0, MPI_COMM_WORLD);
    return result;
}

/**
 * @brief Update the transverse moments of inertia of a requantized FLUX rotor.
 *
 * The integer convention uses the nearest integer to the angular-momentum
 * magnitude. The half-integer convention uses the magnitude plus one.
 *
 * @param[in,out] m Requantized linear rotor.
 * @param[in] inertia Rigid-rotor moment of inertia in atomic units.
 * @param[in] angular_momentum Angular-momentum magnitude in units of \f$\hbar\f$.
 */
static void update_flux_rotor_inertia(Monomer *m, double inertia, double angular_momentum) {
    const double kappa = m->t == LINEAR_MOLECULE_REQ_INTEGER
                             ? find_closest_integer(angular_momentum)
                             : angular_momentum + 1.;
    const double effective_inertia = rotor_effective_inertia(inertia, m->DJ, kappa);
    m->II[0] = effective_inertia;
    m->II[1] = effective_inertia;
}

/** @brief Draw an incoming FLUX spectral encounter and clear its signal buffers. */
static void sample_flux_spectrum(Trajectory *traj, const CalcParams *params, void *data) {
    FluxSpectrumEncounter *encounter = data;
    MoleculeSystem *ms = traj->ms;
    const size_t nfft = params->MaxTrajectoryLength;

    q_generator(ms, params);
    ms->intermolecular_qp[IR] = params->R0;
    p_generator(ms, encounter->temperature);

    if (ms->intermolecular_qp[IPR] > 0.0) {
        ms->intermolecular_qp[IPR] = -ms->intermolecular_qp[IPR];
    }

    // TODO: insert the correct distribution for fixed j
    if (ms->m1.initial_j >= 0) {
        assert((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER));

        double j[3];
        j_monomer(&ms->m1, j);
        double jl = sqrt(j[0] * j[0] + j[1] * j[1] + j[2] * j[2]);
        double scale = (jl > 1e-15) ? ms->m1.initial_j / jl : 0.0;

        ms->m1.qp[IPPHI] *= scale;
        ms->m1.qp[IPTHETA] *= scale;
    }

    if (ms->m2.initial_j >= 0) {
        assert(false);
    }

    // Clear every attempt, including after a failed or rejected trajectory.
    if (params->translational_envelope) {
        memset(encounter->envelope, 0, encounter->channel_count * nfft * sizeof(double));
    } else {
        memset(encounter->dipx, 0, nfft * sizeof(double));
        memset(encounter->dipy, 0, nfft * sizeof(double));
        memset(encounter->dipz, 0, nfft * sizeof(double));
    }
    encounter->incoming_radial_speed = -ms->intermolecular_qp[IPR] / ms->mu;
}

/** @brief Record the sampled spectrum signal, including any free Poisson continuation. */
static int propagate_flux_spectrum(Trajectory *traj, const CalcParams *params, bool first,
                                   void *data) {
    (void)first;
    FluxSpectrumEncounter *encounter = data;
    MoleculeSystem *ms = traj->ms;
    const size_t nfft = params->MaxTrajectoryLength;
    const size_t nchannels = encounter->channel_count;
    double *dipx = encounter->dipx;
    double *dipy = encounter->dipy;
    double *dipz = encounter->dipz;
    double t = 0.;
    double tout = params->sampling_time;
    int cvode_status = 0;

    ms->m1.req_switch_counter = 0;
    ms->m2.req_switch_counter = 0;

    if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) ||
        (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
        memset(ms->m1.torque_cache, 0, ms->m1.torque_cache_len * sizeof(double));
    }

    double poisson_tmax = -1.0;
    if (params->average_time_between_collisions > 0) {
        poisson_tmax = generate_exponential_wait(params->average_time_between_collisions);
    }

    encounter->trajectory_weight = 1.0;

    if (ms->m1.t != ATOM) {
        Monomer *m = &ms->m1;

        double jini[3];
        j_monomer(m, jini);
        double jini_len = sqrt(jini[0] * jini[0] + jini[1] * jini[1] + jini[2] * jini[2]);

        if (m->DJ > 0) update_flux_rotor_inertia(m, encounter->rigid_inertia, jini_len);

        // Apply requantization *after* the centrifugal distortion adjustment to the inertia tensor.
        // If performed before, requantized angular momentum would be invalidated by inertia tensor
        // adjustment (it's a minor thing, but could lead to confusing values in angular momentum
        // histograms)
        if (trajectory_apply_requantization(traj)) {
            trajectory_reinit(traj);
        }

        j_monomer(m, jini);
        jini_len = sqrt(jini[0] * jini[0] + jini[1] * jini[1] + jini[2] * jini[2]);

        flux_record_angular_momentum(&ms->m1.jini_histogram, jini_len);

        {
            if ((params->even_j_spin_weight > 0) || (params->odd_j_spin_weight > 0)) {
                switch (ms->m1.t) {
                    case ATOM:
                        assert(false);
                    case LINEAR_MOLECULE:
                        assert(false);
                    case ROTOR:
                        assert(false);
                    case ROTOR_REQUANTIZED_ROTATION:
                        assert(false);
                    case LINEAR_MOLECULE_REQ_HALFINTEGER: {
                        int j_int = round(jini_len - 1.5);
                        encounter->trajectory_weight = (j_int % 2 == 0) ? params->even_j_spin_weight
                                                                        : params->odd_j_spin_weight;
                        break;
                    }
                    case LINEAR_MOLECULE_REQ_INTEGER: {
                        assert(false);
                    }
                    default:
                        UNREACHABLE("trajectory weight assignment");
                }
            }
        }
    }

    record_angular_momentum_histogram(&ms->m2, &ms->m2.jini_histogram);

    // flag to update the inertia tensor based on the angular momentum when the requantization is
    // turned on
    bool is_requantization_enabled_this_step = false;

    size_t step_counter = 0;
    for (; step_counter < params->MaxTrajectoryLength;
         ++step_counter, tout += params->sampling_time) {
        cvode_status = make_step(traj, tout, &t);
        if (cvode_status) {
            printf("CVODE ERROR: status =  %d\n", cvode_status);
            break;
        }

        // 28.05.2025
        // when 'apply_requantization' is enabled, 'is_requantization_enable_this_step' is set true.
        // On the next iteration in 'make_step', requantization is applied and the CVode state is
        // reset. Since the CVode state has just been reset at the end of 'make_step', updating
        // inertia tensor at this specific moment is unlikely to introduce any problems
        if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) ||
            (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
            if (is_requantization_enabled_this_step && (ms->m1.DJ > 0)) {
                Monomer *m = &ms->m1;

                double j[3];
                j_monomer(m, j);
                double jlen = sqrt(j[0] * j[0] + j[1] * j[1] + j[2] * j[2]);

                update_flux_rotor_inertia(m, encounter->rigid_inertia, jlen);
            }

            double torq = torque_monomer(&ms->m1);
            ms->m1.torque_cache[step_counter % ms->m1.torque_cache_len] = torq;

            is_requantization_enabled_this_step = false;

            bool all_less_than_limit = true;
            bool all_more_than_limit = true;
            for (size_t i = 0; i < ms->m1.torque_cache_len; ++i) {
                torq = ms->m1.torque_cache[i];

                if (torq > ms->m1.torque_limit) all_less_than_limit = false;
                if (torq < ms->m1.torque_limit) all_more_than_limit = false;

                // early exit
                if (!all_less_than_limit && !all_more_than_limit) break;
            }

            if (all_less_than_limit) {
                if (!ms->m1.apply_requantization) {
                    ms->m1.apply_requantization = true;
                    is_requantization_enabled_this_step = true;
                    ms->m1.req_switch_counter++;
                }
            } else if (all_more_than_limit) {
                if (ms->m1.apply_requantization) {
                    ms->m1.apply_requantization = false;
                    ms->m1.req_switch_counter++;
                }
            }
        }

        extract_q_and_write_into_ms(ms);
        if (params->translational_envelope) {
            // A callback that fails to write a channel must not reuse
            // values from an earlier point on this trajectory.
            for (size_t k = 0; k < nchannels; ++k) {
                encounter->envelope_sample[k] = NAN;
            }
            int envelope_status = params->envelope_callback(ms->intermediate_q, nchannels,
                                                            encounter->envelope_sample);
            if (envelope_status != 0) {
                hawaii_fatal("Envelope callback failed with status %d at trajectory sample %zu",
                             envelope_status, step_counter);
            }
            for (size_t k = 0; k < nchannels; ++k) {
                if (!isfinite(encounter->envelope_sample[k])) {
                    hawaii_fatal("Envelope callback returned a nonfinite value for channel %zu at "
                                 "sample %zu",
                                 k, step_counter);
                }
                encounter->envelope[k * nfft + step_counter] = encounter->envelope_sample[k];
            }
        } else {
            double dipt[3] = {NAN, NAN, NAN};
            (*dipole_1)(ms->intermediate_q, dipt);
            if (!isfinite(dipt[0]) || !isfinite(dipt[1]) || !isfinite(dipt[2]))
                hawaii_fatal("FLUX dipole callback returned a nonfinite value at sample %zu",
                             step_counter);

            dipx[step_counter] = dipt[0];
            dipy[step_counter] = dipt[1];
            dipz[step_counter] = dipt[2];
        }

        if (ms->intermolecular_qp[IR] > params->R0) break;
    }

    if (cvode_status) {
        printf("Caught CVode error. Resampling new conditions...\n");
        return FLUX_ENCOUNTER_RETRY;
    }

    if (ms->intermolecular_qp[IR] < params->R0 &&
        !params->allow_truncating_trajectories_at_length_limit) {
        printf("FLUX trajectory reached MAXTRAJECTORYLENGTH before leaving R0. "
               "Resampling conditions.\n");
        return FLUX_ENCOUNTER_RETRY;
    }

    if (ms->m1.t != ATOM) {
        // this call is probably not needed and performed just in case
        trajectory_apply_requantization(traj);

        double jfin[3];
        j_monomer(&ms->m1, jfin);
        double jfinl = sqrt(jfin[0] * jfin[0] + jfin[1] * jfin[1] + jfin[2] * jfin[2]);

        flux_record_angular_momentum(&ms->m1.jfin_histogram, jfinl);
    }

    record_angular_momentum_histogram(&ms->m2, &ms->m2.jfin_histogram);

    if (ms->m1.nswitch_histogram.is_allocated) {
        if (ms->m1.req_switch_counter >
            ms->m1.nswitch_histogram.h->range[ms->m1.nswitch_histogram.h->n]) {
            ms->m1.nswitch_histogram.h = gsl_histogram_extend_right(
                ms->m1.nswitch_histogram.h,
                ms->m1.req_switch_counter -
                    ms->m1.nswitch_histogram.h->range[ms->m1.nswitch_histogram.h->n] + 1);
        }

        gsl_histogram_increment(ms->m1.nswitch_histogram.h, ms->m1.req_switch_counter);
    }

    if (poisson_tmax > 0.0) {
        assert((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) ||
               (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER));

        double psi0, ppsi;
        // Phi, Theta are saved within the rotation matrices of angles_handler
        compute_psi_ppsi_for_linear_molecule(ms->m1.qp[IPHI], ms->m1.qp[IPPHI], ms->m1.qp[ITHETA],
                                             ms->m1.qp[IPTHETA], &psi0, &ppsi);

        if (fabs(ppsi) < 1e-14) {
            // when ppsi = 0 (J = 0) the dipole remains stationary, we maintain its initial
            // orientation as determined by the numerically calculated part of the trajectory
            while ((tout < poisson_tmax) && (step_counter < params->MaxTrajectoryLength)) {
                const size_t previous = step_counter ? step_counter - 1 : 0;
                dipx[step_counter] = dipx[previous];
                dipy[step_counter] = dipy[previous];
                dipz[step_counter] = dipz[previous];

                step_counter++;
                tout += params->sampling_time;
            }
        } else {
            if (!isfinite(psi0)) {
                printf("INFO: nonfinite Poisson continuation phase. Resampling conditions...\n");
                return FLUX_ENCOUNTER_RETRY;
            }

            double tini = tout; // initial time for analytic solution of dynamic equation

            while ((tout < poisson_tmax) && (step_counter < params->MaxTrajectoryLength)) {
                ms->intermolecular_qp[IR] += ms->intermolecular_qp[IPR] / ms->mu * (tout - tini);
                double psit =
                    psi0 + ppsi / ms->m1.II[0] * (tout - tini); // should we wrap it around 2*Pi?

                double dipmol[3];
                dipmol[0] = mu_CO * cos(psit);
                dipmol[1] = mu_CO * sin(psit);
                dipmol[2] = 0.0;

                double diplab[3];
                rotate_to_lab_for_linear_molecule(dipmol, diplab);
                if (!isfinite(diplab[0]) || !isfinite(diplab[1]) || !isfinite(diplab[2])) {
                    printf("ERROR: nonfinite dipole in Poisson continuation. Resampling "
                           "conditions...\n");
                    return FLUX_ENCOUNTER_RETRY;
                }

                dipx[step_counter] = diplab[0];
                dipy[step_counter] = diplab[1];
                dipz[step_counter] = diplab[2];

                step_counter++;
                tout += params->sampling_time;
            }
        }

        if ((tout < poisson_tmax) && !params->allow_truncating_trajectories_at_length_limit) {
            printf("INFO: trajectory exceeds maximum length. Insufficient memory allocated for "
                   "storing dipole."
                   "The Fouier transform of the dipole for this trajectory will be skipped.\n"
                   "Consider increasing MaxTrajectoryLength to include longer trajectories in the "
                   "cumulative result. Continuing...\n");
            return FLUX_ENCOUNTER_RETRY;
        }

        while (ms->intermolecular_qp[IR] >
               encounter->radius_histogram->range[encounter->radius_histogram->n]) {
            int bins_to_add = 10;
            encounter->radius_histogram =
                gsl_histogram_extend_right(encounter->radius_histogram, bins_to_add);
            //       _wrank, encounter->radius_histogram->range[0],
            //       encounter->radius_histogram->range[encounter->radius_histogram->n]);
        }

        gsl_histogram_increment(encounter->radius_histogram, ms->intermolecular_qp[IR]);
    }
    return FLUX_ENCOUNTER_READY;
}

/** @brief Add the weighted power of one accepted encounter to the spectral sum. */
static void accumulate_flux_spectrum(Trajectory *traj, const CalcParams *params, void *data) {
    (void)traj;
    FluxSpectrumEncounter *encounter = data;
    const size_t nfft = params->MaxTrajectoryLength;
    const size_t nchannels = encounter->channel_count;

    if (params->translational_envelope) {
        for (size_t k = 0; k < nchannels; ++k) {
            double *channel = encounter->envelope + k * nfft;
            ChannelPower power;
            transform_channel_power(channel, nfft, params->sampling_time, params->envelope_window,
                                    params->envelope_diagnostics ? &power : NULL);
            if (params->envelope_diagnostics) {
                encounter->diagnostic_power.raw +=
                    encounter->incoming_radial_speed * power.raw * encounter->trajectory_weight;
                encounter->diagnostic_power.windowed += encounter->incoming_radial_speed *
                                                        power.windowed *
                                                        encounter->trajectory_weight;
                encounter->diagnostic_power.fft += encounter->incoming_radial_speed * power.fft /
                                                   nfft * encounter->trajectory_weight;
            }
            for (size_t i = 0; i < encounter->frequency_count; ++i) {
                encounter->power_sum[i] += encounter->coefficient *
                                           encounter->incoming_radial_speed * channel[i] *
                                           encounter->trajectory_weight;
            }
        }
    } else {
        transform_channel_power(encounter->dipx, nfft, params->sampling_time,
                                ENVELOPE_WINDOW_KAISER, NULL);
        transform_channel_power(encounter->dipy, nfft, params->sampling_time,
                                ENVELOPE_WINDOW_KAISER, NULL);
        transform_channel_power(encounter->dipz, nfft, params->sampling_time,
                                ENVELOPE_WINDOW_KAISER, NULL);

        for (size_t i = 0; i < encounter->frequency_count; ++i) {
            encounter->power_sum[i] +=
                encounter->coefficient * encounter->incoming_radial_speed *
                (encounter->dipx[i] + encounter->dipy[i] + encounter->dipz[i]) *
                encounter->trajectory_weight;
        }
    }
}

/** @brief Run the FLUX spectrum calculation and write cumulative MPI checkpoints. */
static SFnc run_flux_spectrum(Trajectory *traj, CalcParams *params, double Temperature) {
    MoleculeSystem *ms = traj->ms;
    // TODO: should we do any M0/M2 estimates at the beginning and then show the convergence
    // throughtout the iterations?
    const size_t nchannels = params->translational_envelope ? params->envelope_channels : 0;
    const size_t nfft = params->MaxTrajectoryLength;
    if (params->translational_envelope) {
        if (nchannels == 0 || params->envelope_callback == NULL) {
            hawaii_fatal("Translational envelopes require positive ENVELOPE_CHANNELS and an "
                         "envelope callback");
        }
        if (nfft < 2 || (nfft & (nfft - 1)) != 0 || nfft > INT_MAX) {
            hawaii_fatal("Translational envelopes require a power-of-two MaxTrajectoryLength "
                         "between 2 and INT_MAX");
        }
        if (nchannels > SIZE_MAX / sizeof(double) || nfft > SIZE_MAX / sizeof(double) / nchannels) {
            hawaii_fatal("Translational envelope buffer size overflows");
        }
        if (params->envelope_window != ENVELOPE_WINDOW_KAISER &&
            params->envelope_window != ENVELOPE_WINDOW_NONE) {
            hawaii_fatal("Unsupported translational envelope window");
        }
        if (params->average_time_between_collisions > 0 ||
            params->average_time_between_collisions_per_j != NULL ||
            params->num_average_time_between_collisions_per_j > 0) {
            hawaii_fatal("Translational envelopes do not support Poisson analytic continuation");
        }
    } else {
        assert(dipole_1 != NULL);
        assert(dipole_2 != NULL);
        // TODO: experiment with calculating a 'mixed-dipole' spectral function
        assert(dipole_1 == dipole_2);
    }

    assert(params->MaxTrajectoryLength > 0);
    assert(params->sampling_time > 0);
    assert(params->cvode_tolerance > 0);
    assert(params->total_trajectories > 0);
    assert(params->niterations >= 1);
    const size_t iterations = params->niterations < params->total_trajectories
                                  ? params->niterations
                                  : params->total_trajectories;
    assert(params->R0 > 0);
    assert(params->ApproximateFrequencyMax > 0);
    assert(params->sf_filename != NULL);

    Arena a = {0};

    if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) ||
        (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
        assert(ms->m1.torque_cache_len > 0);
        assert(ms->m1.torque_limit > 0);

        // by default we turn on the requantization
        ms->m1.apply_requantization = true;
    }

    FILE *fp = NULL;
    if (_wrank == 0) {
        fp = file_open_output(params->sf_filename, "w");
        if (fp == NULL) hawaii_fatal("Cannot open FLUX spectrum '%s'", params->sf_filename);
    }

    double frequency_step =
        1.0 / (params->sampling_time * ATU) / LightSpeed_cm / params->MaxTrajectoryLength; // cm^-1
    double theoretical_frequency_max =
        1.0 / (LightSpeed * 100.0 * params->sampling_time * ATU) / 2.0; // cm^-1

    if (params->ApproximateFrequencyMax > theoretical_frequency_max) {
        PRINT0("ERROR: Requested maximum frequency (%.3e) should be less than 1/2 of the maximum "
               "signal frequency, which is (%.3e)\n",
               params->ApproximateFrequencyMax, theoretical_frequency_max);
        exit(1);
    }

    size_t frequency_array_length = (int)(params->ApproximateFrequencyMax / frequency_step) + 1;
    double max_frequency = frequency_step * (frequency_array_length - 1);

    PRINT0("\n\n");
    PRINT0("------------------------------------------------------------------------\n");
    PRINT0("Flux-based spectrum settings\n");

    _print0_margin = 4;
    PRINT0("Spectrum output = %s\n", params->sf_filename);
    PRINT0("Iterations = %zu\n", iterations);
    PRINT0("Requested maximum frequency = %.3e cm-1\n", params->ApproximateFrequencyMax);

    if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) ||
        (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
        PRINT0("\n");

        if (ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) {
            PRINT0("Applying requantization to nearest integer for the 1st monomer (%s)\n",
                   display_monomer_type(ms->m1.t));
        } else if (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER) {
            PRINT0("Applying requantization to nearest half-integer for the 1st monomer (%s)\n", display_monomer_type(ms->m1.t));
        }
        PRINT0("limiting value of torque (torque_limit):                                  %.3e a.u.\n", ms->m1.torque_limit);
        PRINT0("torque cache length to turn on/off the requantization (torque_cache_len): %zu samples\n", ms->m1.torque_cache_len);
    }

    setup_nswitch_histogram_for_monomer(&ms->m1);
    
    if ((ms->m2.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m2.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
        assert(false);
    }
    
    setup_nswitch_histogram_for_monomer(&ms->m2);

    gsl_histogram *R_histogram = NULL;

    if (params->average_time_between_collisions > 0) {
        PRINT0("Sampling exponential Poisson free-flight times with mtwist\n");
        PRINT0("Mean time between collisions: %.3e a.t.u. = %.3e ns\n",
               params->average_time_between_collisions,
               params->average_time_between_collisions * ATU * 1e9);

        PRINT0("Initializing histogram to store maximum intermolecular distances (R) within the range [%.3e...%.3e] using %d bins\n",
               params->R0, R_HISTOGRAM_MAX, R_HISTOGRAM_BINS);
        
        R_histogram = gsl_histogram_alloc(R_HISTOGRAM_BINS);
        gsl_histogram_set_ranges_uniform(R_histogram, params->R0, R_HISTOGRAM_MAX);
    } else {
        PRINT0("The trajectory will be cut off at initial distance R0 = %.3e\n", params->R0);
    }

    if (ms->m1.initial_j >= 0) {
        PRINT0("\n");
        PRINT0("The initial conditions for 1st monomer will use fixed J = %.3e\n", ms->m1.initial_j);
        PRINT0("\n");
    }

    if (ms->m2.initial_j >= 0) {
        assert(false);
    }

    // These are the 'default' inertia tensor values, corresponding to centrifugal distortion
    // correction equal to zero for J = 0. When inertia tensor values are corrected to account for
    // centrifugal distortion, the rotational constant B is calculated using these saved inertia
    // tensor values.
    const double rigid_inertia = ms->m1.II[0];
    if (ms->m1.DJ > 0) {
        assert((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER));
        PRINT0("An effective rotational constant (which accounts for centrifugal distortion) will be used. "
               "The following value D for the 1st monomer is provided: %.5e cm-1\n", ms->m1.DJ);
    }
    
    if (ms->m2.DJ > 0) {
        assert((ms->m2.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m2.t == LINEAR_MOLECULE_REQ_HALFINTEGER));
        PRINT0("ERROR: using an effective rotational constant for the 2nd monomer that accounts for centrifugal distortion is not implemented\n");
        exit(1);
    }

    if (params->odd_j_spin_weight > 0) {
        assert((ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER));
        
        PRINT0("Trajectories with odd j-values are assigned a spin weight of %.3e\n", params->odd_j_spin_weight);
    }

    if (params->even_j_spin_weight > 0) {
        assert((ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER));

        PRINT0("Trajectories with even j-values are assigned a spin weight of %.3e\n", params->even_j_spin_weight); 
    }

    _print0_margin = 0;
    PRINT0("------------------------------------------------------------------------\n");
    PRINT0("\n");


    PRINT0("Theoretical maximum frequency with provided parameters: %.3e cm-1\n", theoretical_frequency_max);
    PRINT0("The frequency step with provided parameters:            %.3e cm-1\n", frequency_step);
    PRINT0("The spectral function will be calculated in the range [0 .. %.3e cm-1] for %zu points\n", max_frequency, frequency_array_length);

    if (params->translational_envelope) {
        PRINT0("Translational envelopes: %zu channels, %s window\n", params->envelope_channels,
               params->envelope_window == ENVELOPE_WINDOW_KAISER ? "Kaiser" : "no");
    } else {
        PRINT0("NOTE: Kaiser apodization will be applied to the dipole before Fourier transformation\n");
    }

    // convert spectral funciton [atomic units -> J * m^6 * s]
    double SF_COEFF = Hartree * pow(ALU, 6) * ATU * params->R0 * params->R0 * params->sampling_time * params->sampling_time * params->pair_symmetry_factor;

    double *envelope = NULL;
    double *envelope_sample = NULL;
    if (params->translational_envelope) {
        envelope = calloc(nchannels * nfft, sizeof(double));
        envelope_sample = malloc(nchannels * sizeof(double));
        if (envelope == NULL || envelope_sample == NULL) {
            hawaii_fatal("Could not allocate translational envelope buffers (%zu channels, %zu samples)",
                         nchannels, nfft);
        }
    }

    // Cartesian and envelope buffers are disjoint; envelope-only models
    // need neither dipole callbacks nor storage for Cartesian dipoles.
    double *dipx = NULL, *dipy = NULL, *dipz = NULL;
    if (!params->translational_envelope) {
        dipx = calloc(nfft, sizeof(double));
        dipy = calloc(nfft, sizeof(double));
        dipz = calloc(nfft, sizeof(double));
        if (dipx == NULL || dipy == NULL || dipz == NULL) {
            hawaii_fatal("Could not allocate Cartesian dipole buffers");
        }
    }

    SFnc sf_iter = {
        .nu          = NULL,
        .data        = (double*) arena_alloc(&a, frequency_array_length*sizeof(double)),
        .len         = frequency_array_length,
        .capacity    = frequency_array_length,
        .ntraj       = 0,
        .Temperature = Temperature, 
    };

    SFnc sf_total = {
        .nu = linspace(0.0, max_frequency, frequency_array_length),
        .data = (double *)malloc(frequency_array_length * sizeof(double)),
        .len = frequency_array_length,
        .capacity = frequency_array_length,
        .ntraj = 0,
        .Temperature = Temperature,
    };
    memset(sf_total.data, 0, frequency_array_length * sizeof(double));

    double prelim_M0 = NAN, prelim_M2 = NAN;
    if (params->translational_envelope) {
        PRINT0(
            "Skipping preliminary Cartesian-dipole M0/M2 estimates for translational envelopes.\n");
    } else {
        if (params->partial_partition_function_ratio == 0 &&
            (params->initialM0_npoints > 0 || params->initialM2_npoints > 0)) {
            PRINT0("\n\n");
            INFO("No value of the ratio of partial partition function (ppf) to full partition "
                 "function is provided\n");
            PRINT0("Invoking estimation of ppf using adaptive Monte Carlo integration\n");

            double pf_analytic = analytic_full_partition_function_by_V(ms, Temperature);
            PRINT0("Full partition function Q/V = %.12lf\n", pf_analytic);

            assert(params->sampler_Rmin > 0);
            assert(params->sampler_Rmax > 0);

            double hep_ppf, hep_ppf_err;
            c_mpi_perform_integration(ms, INTEGRAND_PF, params, Temperature, 15, 2e6, &hep_ppf,
                                      &hep_ppf_err);

            PRINT0("Partial partition function Qp/V = %.12lf\n", hep_ppf);

            double ppf_ratio = hep_ppf / pf_analytic;
            PRINT0("Ratio of partial partition to full partition function: %.5e\n\n", ppf_ratio);

            params->partial_partition_function_ratio = ppf_ratio;
        }

        if (params->initialM0_npoints > 0) {
            PRINT0("\n\n");
            PRINT0("Running preliminary calculation of M0 to test the sampler and dipole "
                   "function...\n");
            PRINT0("The estimate will be based on %zu points\n\n", params->initialM0_npoints);

            double prelim_M0std;
            mpi_calculate_M0(ms, params, Temperature, &prelim_M0, &prelim_M0std);
            PRINT0("M0 = %.10e +/- %.10e [%.10e ... %.10e]\n", prelim_M0, prelim_M0std,
                   prelim_M0 - prelim_M0std, prelim_M0 + prelim_M0std);
            PRINT0("Error: %.3f%%\n\n", prelim_M0std / prelim_M0 * 100.0);
        }

        if (params->initialM2_npoints > 0) {
            double prelim_M2std;
            mpi_calculate_M2(ms, params, Temperature, &prelim_M2, &prelim_M2std);
            PRINT0("M2 = %.10e +/- %.10e [%.10e ... %.10e]\n", prelim_M2, prelim_M2std,
                   prelim_M2 - prelim_M2std, prelim_M2 + prelim_M2std);
            PRINT0("Error: %.3f%%\n\n", prelim_M2std / prelim_M2 * 100.0);
        }
    }

    // saving the state of the arena before the start of any iterations
    // so we could clean up the memory reserved during each iteration
    Arena_Mark iter_mark = arena_snapshot(&a);

    FluxSpectrumEncounter encounter = {
        .temperature = Temperature,
        .rigid_inertia = rigid_inertia,
        .coefficient = SF_COEFF,
        .channel_count = nchannels,
        .frequency_count = frequency_array_length,
        .dipx = dipx,
        .dipy = dipy,
        .dipz = dipz,
        .envelope = envelope,
        .envelope_sample = envelope_sample,
        .power_sum = sf_iter.data,
        .radius_histogram = R_histogram,
    };
    const FluxEncounterOps spectrum = {
        .sample = sample_flux_spectrum,
        .propagate = propagate_flux_spectrum,
        .accumulate = accumulate_flux_spectrum,
    };

    const double run_start = MPI_Wtime();
    for (size_t iter = 0; iter < iterations; ++iter) {
        const double iteration_start = MPI_Wtime();
        const size_t block_count = flux_quota(params->total_trajectories, iterations, iter);
        memset(sf_iter.data, 0, frequency_array_length * sizeof(double));

        if (_wrank > 0) {
            const size_t local_count = flux_quota(block_count, _wsize - 1, _wrank - 1);
            const int status = flux_collect(traj, params, &spectrum, &encounter, local_count);
            if (status < 0)
                hawaii_fatal("FLUX spectrum trajectory setup failed with status %d", status);

            MPI_Send(sf_iter.data, frequency_array_length, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);

            if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) ||
                (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
                // printf("[%d] sending %lf switch values\n", _wrank,
                // gsl_histogram_sum(nswitch_histogram));
                send_histogram_and_reset(ms->m1.nswitch_histogram.h);
            }

            flux_send_angular_histograms(ms);

            if (params->average_time_between_collisions > 0) {
                MPI_Send(&encounter.radius_histogram->n, 1, MPI_INT, 0, 0, MPI_COMM_WORLD);
                MPI_Send(encounter.radius_histogram->bin, encounter.radius_histogram->n, MPI_DOUBLE,
                         0, 0, MPI_COMM_WORLD);
                gsl_histogram_reset(encounter.radius_histogram);
            }
        } else {

            MPI_Status status;

            for (int i = 1; i < _wsize; ++i) {
                memset(sf_iter.data, 0, frequency_array_length * sizeof(double));
                MPI_Recv(sf_iter.data, frequency_array_length, MPI_DOUBLE, MPI_ANY_SOURCE, 0,
                         MPI_COMM_WORLD, &status);

                for (size_t j = 0; j < frequency_array_length; ++j) {
                    sf_total.data[j] += sf_iter.data[j];
                }

                Arena_Mark recv_mark = arena_snapshot(&a);

                if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) ||
                    (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
                    recv_histogram_and_append(&a, status.MPI_SOURCE, &ms->m1.nswitch_histogram.h);
                }

                flux_recv_angular_histograms(&a, status.MPI_SOURCE, ms);

                if (params->average_time_between_collisions > 0) {
                    recv_histogram_and_append(&a, status.MPI_SOURCE, &encounter.radius_histogram);
                }

                arena_rewind(&a, recv_mark);
            }
            sf_total.ntraj += block_count;

            if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) ||
                (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
                double count = gsl_histogram_sum(ms->m1.nswitch_histogram.h);
                INFO("writing normalized histogram of number of angular momentum switches for 1st "
                     "monomer (# elements = %d):\n",
                     (int)count);

                _print0_suppress_info = true;
                int nchars = write_histogram_ext(ms->m1.nswitch_histogram.fp,
                                                 ms->m1.nswitch_histogram.h, count);
                _print0_suppress_info = false;

                INFO("wrote %d characters to %s (histogram count = %d)\n\n", nchars,
                     ms->m1.nswitch_histogram.filename, (int)count);
            }

            if (flux_write_angular_histograms(ms))
                hawaii_fatal("Cannot write FLUX angular momentum histograms");

            if (params->average_time_between_collisions > 0) {
                double count = gsl_histogram_sum(encounter.radius_histogram);
                printf("INFO: Normalized histogram of final intermolecular distances where "
                       "trajectories are terminated (# elements = %d):\n",
                       (int)count);

                for (size_t i = 0; i < encounter.radius_histogram->n; ++i) {
                    if (gsl_histogram_get(encounter.radius_histogram, i) > 0) {
                        printf("  %.5e %.3e\n", encounter.radius_histogram->range[i],
                               gsl_histogram_get(encounter.radius_histogram, i) / count);
                    }
                }
                printf("=======================================\n");
                printf("\n\n");
            }

            double M0_est =
                compute_Mn_from_sf_using_classical_detailed_balance(sf_total, 0) / sf_total.ntraj;
            double M2_est =
                compute_Mn_from_sf_using_classical_detailed_balance(sf_total, 2) / sf_total.ntraj;

            PRINT0("ITERATION %zu/%zu: accumulated %zu trajectories. Saving temporary result to "
                   "'%s'\n",
                   iter + 1, iterations, (size_t)sf_total.ntraj, params->sf_filename);

            if (params->translational_envelope) {
                PRINT0("ENVELOPE M0 ESTIMATE FROM SF: %.5e, M2 ESTIMATE FROM SF: %.5e\n", M0_est,
                       M2_est);
            } else {
                if (params->initialM0_npoints > 0) {
                    PRINT0(
                        "M0 ESTIMATE FROM SF: %.5e, PRELIMINARY M0 ESTIMATE: %.5e, diff: %.3f%%\n",
                        M0_est, prelim_M0, (M0_est - prelim_M0) / prelim_M0 * 100.0);
                } else {
                    PRINT0("M0 ESTIMATE FROM SF: %.5e\n", M0_est);
                }
                if (params->initialM2_npoints > 0) {
                    PRINT0("M2 ESTIMATE FROM SF: %.5e, PRELIMINARY M2 ESTIMATE: %.5e, diff: "
                           "%.3f%%\n",
                           M2_est, prelim_M2, (M2_est - prelim_M2) / prelim_M2 * 100.0);
                } else {
                    PRINT0("M2 ESTIMATE FROM SF: %.5e\n", M2_est);
                }
            }

            write_spectral_function_ext(fp, sf_total);
            report_iteration_time(iteration_start, run_start);

            arena_rewind(&a, iter_mark);
        }
    }

    if (encounter.radius_histogram != NULL) gsl_histogram_free(encounter.radius_histogram);
    if (fp != NULL && fclose(fp) != 0)
        hawaii_fatal("Cannot close spectrum '%s'", params->sf_filename);

    if (params->translational_envelope && params->envelope_diagnostics) {
        printf("ENVELOPE_DIAGNOSTIC {\"rank\":%d,\"channels\":%zu,\"raw_power\":%.17g,"
               "\"windowed_power\":%.17g,\"fft_power\":%.17g,\"M0_conversion_per_trajectory\":%."
               "17g,\"window\":\"%s\"}\n",
               _wrank, nchannels, encounter.diagnostic_power.raw,
               encounter.diagnostic_power.windowed, encounter.diagnostic_power.fft,
               SF_COEFF * Moment_SF_Coeff / (LightSpeed_cm * ATU * params->sampling_time),
               params->envelope_window == ENVELOPE_WINDOW_KAISER ? "kaiser" : "none");
    }
    free(envelope_sample);
    free(envelope);
    free(dipx);
    free(dipy);
    free(dipz);    
    arena_free(&a);

    if (_wrank == 0) {
        for (size_t i = 0; i < frequency_array_length; ++i) {
            sf_total.data[i] /= sf_total.ntraj;
        }
    }

    return sf_total;
}

/**
 * @brief Reject a Poisson setup that would retry every trajectory at the time limit.
 *
 * The smallest positive mt_drand value is 2^-32. Twice the nominal final
 * sample time bounds the accumulated grid conservatively under round-to-nearest.
 * Compare by division so the grid bound itself cannot overflow.
 */
static void validate_poisson_waits(const CalcParams *params, const double *means, size_t count,
                                   const char *keyword) {
    double smallest_mean = DBL_MAX;
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(means[i]) || means[i] < 0.)
            hawaii_fatal("%s requires finite, nonnegative means in atomic time units", keyword);
        smallest_mean = fmin(smallest_mean, means[i]);
    }
    if (!count || smallest_mean == 0. || params->allow_truncating_trajectories_at_length_limit)
        return;

    const double shortest_wait = smallest_mean * -log1p(-0x1p-32);
    const double grid_increments = (double)params->MaxTrajectoryLength + 1.;
    if (shortest_wait / (2. * grid_increments) > params->sampling_time)
        hawaii_fatal("%s leaves no waiting time that can fit in MAXTRAJECTORYLENGTH at this "
                     "SAMPLING_TIME",
                     keyword);
}

static const char gordon_linewidth_filename[] = "linewidths";

/** @brief Store the cumulative Gordon table in a private snapshot. */
static bool write_gordon_table(const char *snapshot, const char *table, size_t bytes) {
    FILE *output = checkpoint_open_file(snapshot, gordon_linewidth_filename);
    if (!output) return false;
    const bool complete = fwrite(table, 1, bytes, output) == bytes;
    return fclose(output) == 0 && complete;
}

/** @brief Write the current rotor histograms in the standard jini/jfin format. */
static bool write_gordon_histograms(const char *snapshot, const Monomer *rotor) {
    const char *names[] = {DEFAULT_JINI_HISTOGRAM_FILENAME1, DEFAULT_JFIN_HISTOGRAM_FILENAME1};
    const char *labels[] = {"initial", "final"};
    gsl_histogram *histograms[] = {rotor->jini_histogram, rotor->jfin_histogram};
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i) {
        FILE *output = checkpoint_open_file(snapshot, names[i]);
        if (!output) return false;
        const int result =
            write_angular_momentum_histogram(rotor, labels[i], histograms[i], output);
        if (fclose(output) != 0 || result) return false;
    }
    return true;
}

/** @brief Publish the linewidths and histograms after the same completed line. */
static bool save_gordon_checkpoint(Checkpoint *checkpoint, const Monomer *rotor, const char *table,
                                   size_t bytes) {
    char *snapshot = checkpoint_start(checkpoint);
    if (!snapshot) return false;
    if (write_gordon_table(snapshot, table, bytes) && write_gordon_histograms(snapshot, rotor))
        return checkpoint_publish(checkpoint, snapshot);

    const int error = errno;
    checkpoint_discard(checkpoint, snapshot);
    errno = error;
    return false;
}

/**
 * @brief Compute impact HWHM for each requested R(J) of a linear rotor.
 *
 * Integrate independent scattering draws across ranks and publish each completed
 * line with its cumulative histograms. Keep the formatted linewidth table in memory
 * so each checkpoint preserves the two-column output format.
 * @param temperature Gas temperature in kelvin.
 */
static int run_gordon_linewidths(Trajectory *trajectory, const CalcParams *params,
                                 double temperature, const char *directory,
                                 const char *linewidth_path) {
    MoleculeSystem *ms = trajectory->ms;
    const size_t ranks = (size_t)_wsize;
    const size_t rank = (size_t)_wrank;
    const size_t samples_per_j = params->total_trajectories;
    const size_t local_samples = flux_quota(samples_per_j, ranks, rank);
    const double sigma = sqrt(temperature / (kBinv_Hartree * ms->mu));
    const double mean_speed = sqrt(8. / M_PI) * sigma;

    const size_t iterations = params->gordon_j_max - params->gordon_j_min + 1;
    PRINT0("\nGordon linewidth settings\n");
    PRINT0("  Lines: R(%zu) through R(%zu) (%zu iterations)\n", params->gordon_j_min,
           params->gordon_j_max, iterations);
    PRINT0("  Trajectories per rank per line: %zu%s\n", samples_per_j / ranks,
           samples_per_j % ranks ? " or one more" : "");
    gordon_log_settings(params, trajectory->stop_time, mean_speed);

    Checkpoint *checkpoint = NULL;
    FILE *output = NULL;
    char *table = NULL;
    size_t bytes = 0;
    if (rank == 0) {
        const CheckpointFile files[] = {
            {gordon_linewidth_filename, linewidth_path},
            {DEFAULT_JINI_HISTOGRAM_FILENAME1, histogram_file_path(ms->m1.jini_histogram_filename)},
            {DEFAULT_JFIN_HISTOGRAM_FILENAME1, histogram_file_path(ms->m1.jfin_histogram_filename)},
        };
        checkpoint = checkpoint_create(directory, GORDON_CHECKPOINT_SELECTOR, "Gordon", files,
                                       sizeof(files) / sizeof(files[0]));
        output = open_memstream(&table, &bytes);
        if (!output || gordon_write_header(output, temperature, params->gordon_pressure_torr))
            hawaii_fatal("Cannot prepare Gordon linewidth table");
    }

    int result = 0;
    const double run_start = MPI_Wtime();
    for (size_t iter = 0; iter < iterations; ++iter) {
        const size_t j = params->gordon_j_min + iter;
        const double iteration_start = MPI_Wtime();
        PRINT0("\nITERATION %zu/%zu: R(%zu)\n", iter + 1, iterations, j);
        if (rank == 0) fflush(stdout);
        GordonLineStats local = {0};
        int status = gordon_sample_collisions(trajectory, params, sigma, j, local_samples, &local);
        MPI_Allreduce(MPI_IN_PLACE, &status, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (status < 0) {
            ERROR("Gordon trajectory setup failed with status %d\n", status);
            report_iteration_time(iteration_start, run_start);
            result = 1;
            break;
        }

        GordonLineStats total;
        MPI_Reduce(local.sums, total.sums, GORDON_SUM_COUNT, MPI_DOUBLE, MPI_SUM, 0,
                   MPI_COMM_WORLD);
        MPI_Reduce(local.maxima, total.maxima, GORDON_MAX_COUNT, MPI_DOUBLE, MPI_MAX, 0,
                   MPI_COMM_WORLD);
        MPI_Reduce(local.counts, total.counts, GORDON_COUNT, MPI_UINT64_T, MPI_SUM, 0,
                   MPI_COMM_WORLD);
        flux_merge_angular_histograms(ms);
        if (rank == 0) {
            result = gordon_write_line(output, params, temperature, mean_speed, j, &total);
            if (!result && (fflush(output) != 0 ||
                            !save_gordon_checkpoint(checkpoint, &ms->m1, table, bytes))) {
                ERROR("Cannot publish Gordon checkpoint %zu/%zu for R(%zu): %s\n", iter + 1,
                      iterations, j, strerror(errno));
                result = 1;
            }
            if (!result) {
                PRINT0("  Checkpoint %zu/%zu saved\n", iter + 1, iterations);
                if (ms->m1.jini_histogram_filename &&
                    strcmp(ms->m1.jini_histogram_filename, "stdout") == 0)
                    result |= write_angular_momentum_histogram(&ms->m1, "initial",
                                                               ms->m1.jini_histogram, stdout);
                if (ms->m1.jfin_histogram_filename &&
                    strcmp(ms->m1.jfin_histogram_filename, "stdout") == 0)
                    result |= write_angular_momentum_histogram(&ms->m1, "final",
                                                               ms->m1.jfin_histogram, stdout);
            }
        }
        MPI_Bcast(&result, 1, MPI_INT, 0, MPI_COMM_WORLD);
        report_iteration_time(iteration_start, run_start);
        if (result) break;
    }

    if (output && fclose(output) != 0) result = 1;
    free(table);
    checkpoint_free(checkpoint);
    MPI_Bcast(&result, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (!result) PRINT0("\nLinewidth table written to %s\n", linewidth_path);
    return result;
}

/**
 * @brief Prepare and report a flux-based run, then run the selected observable.
 *
 * Spectrum retains the native pair solver with its optional step projection.
 * Gordon initializes its solver at the first sampled phase point and uses a time limit.
 * The observable supplies the sampling, propagation policy, and estimator.
 * @param temperature Temperature of the sampled ensemble in kelvin.
 * @param directory Project directory for Gordon checkpoints.
 * @param linewidth_path Resolved path for the Gordon two-column table.
 * @param spectrum Optional in-memory spectrum on each rank, owned by the caller.
 */
int run_flux(MoleculeSystem *ms, CalcParams *params, double temperature, FluxObservable observable,
             const char *directory, const char *linewidth_path, SFnc *spectrum) {
    INIT_WRANK;
    INIT_WSIZE;
    const bool gordon = observable == FLUX_OBSERVABLE_GORDON_LINEWIDTHS;
    if (!gordon && observable != FLUX_OBSERVABLE_SPECTRUM)
        hawaii_fatal("Unsupported FLUX observable");
    if (!gordon && _wsize < 2)
        hawaii_fatal("FLUX SPECTRUM requires a receiver and at least one MPI worker");
    const char *output_path = gordon ? linewidth_path : params->sf_filename;
    if (_wrank == 0 && (!output_path || !check_pair_output_paths(ms, output_path, NULL, !gordon)))
        hawaii_fatal("Invalid FLUX output paths");
    if (!gordon)
        validate_poisson_waits(params, &params->average_time_between_collisions, 1,
                               "AVERAGE_TIME_BETWEEN_COLLISIONS");

    Trajectory trajectory = gordon ? init_trajectory_state(ms, params->cvode_tolerance)
                                   : init_trajectory(ms, params->cvode_tolerance);
    trajectory.check_energy_conservation = false;
    if (gordon) trajectory.stop_time = (params->MaxTrajectoryLength - 1) * params->sampling_time;

    PRINT0("\nFlux-based calculation\n");
    PRINT0("  CALCULATION_TYPE = FLUX\n");
    PRINT0("  OBSERVABLE = %s\n", gordon ? "GORDON_LINEWIDTHS" : "SPECTRUM");
    PRINT0("  TEMPERATURE = %.12g K\n", temperature);
    PRINT0("  PAIR_REDUCED_MASS = %.12g a.u.\n", ms->mu);
    PRINT0("  Monomers = %s, %s\n", display_monomer_type(ms->m1.t), display_monomer_type(ms->m2.t));
    PRINT0("  MPI ranks = %d\n", _wsize);
    PRINT0("  TOTAL_TRAJECTORIES = %zu (%s)\n", params->total_trajectories,
           gordon ? "contributions per line across all ranks"
                  : "contributions across all iterations and ranks");
    PRINT0("  R0 = %.12g bohr\n", params->R0);
    PRINT0("  MAXTRAJECTORYLENGTH = %zu\n", params->MaxTrajectoryLength);
    PRINT0("  SAMPLING_TIME = %.12g a.u.\n", params->sampling_time);
    PRINT0("  CVODE BDF: relative tolerance = %.3e, absolute tolerance = %.3e, "
           "internal steps per call = %zu\n",
           trajectory.reltol, trajectory.reltol, trajectory.mxsteps);

    flux_init_angular_histograms(ms, !gordon);
    int result = 0;
    if (gordon) {
        PRINT0("\nLinewidth output: %s\n", output_path);
        result = run_gordon_linewidths(&trajectory, params, temperature, directory, linewidth_path);
    } else {
        SFnc result_spectrum = run_flux_spectrum(&trajectory, params, temperature);
        if (spectrum)
            *spectrum = result_spectrum;
        else
            free_sfnc(result_spectrum);
    }

    free_trajectory(&trajectory);
    if (flux_close_angular_histograms(ms)) result = 1;
    return result;
}

/** @brief Run the shared FLUX spectrum path and return its in-memory result to callers. */
SFnc calculate_flux_spectral_function_and_save(MoleculeSystem *ms, CalcParams *params,
                                               double temperature) {
    SFnc spectrum = {0};
    if (run_flux(ms, params, temperature, FLUX_OBSERVABLE_SPECTRUM, NULL, NULL, &spectrum))
        hawaii_fatal("Cannot complete FLUX spectrum output");
    return spectrum;
}

// ========================================================================================
// Transition frequency sampling for the flux-based spectrum
// ========================================================================================

// Alias method tables for fast O(1) sampling of J quantum number
static double *_tfs_Utable = NULL;
static int    *_tfs_Ktable = NULL;
static int     _tfs_kappamax = 0;
static bool    _tfs_table_generated = false;

static void tfs_generate_J_table(int Jmax, double Temperature, double B_inv_cm, double kB_inv_cm)
{
    if (_tfs_table_generated) {
        INFO("Transition frequency sampling: J table has already been generated. Skipping...\n");
        return;
    }

    PRINT0("Transition frequency sampling: generating J table (Jmax = %d, T = %.2f K, B = %.5f cm-1)\n",
           Jmax, Temperature, B_inv_cm);

    _tfs_kappamax = Jmax;

    _tfs_Utable = (double*) malloc(Jmax * sizeof(double));
    _tfs_Ktable = (int*)    malloc(Jmax * sizeof(int));

    int *overfull_group  = (int*) malloc(Jmax * sizeof(int));
    int *underfull_group = (int*) malloc(Jmax * sizeof(int));

    // Build unnormalized weights: w(kappa) = (2*kappa + 1) * exp(-B*kappa*(kappa-1) / (kB*T))
    // Using recurrence: w(kappa+1)/w(kappa) = (2*kappa+3)/(2*kappa+1) * exp(-2*B*kappa/(kB*T))
    double exp_fact = exp(-2.0 * B_inv_cm / kB_inv_cm / Temperature);
    double cur_exp_fact = exp_fact;

    _tfs_Utable[0] = 1.0;
    double S = _tfs_Utable[0];

    for (int i = 1; i < Jmax; ++i) {
        _tfs_Utable[i] = _tfs_Utable[i-1] * (2.0*i + 3.0) / (2.0*i + 1.0) * cur_exp_fact;
        cur_exp_fact *= exp_fact;
        S += _tfs_Utable[i];
    }

    // Normalize and scale for alias method
    for (int i = 0; i < Jmax; ++i) {
        _tfs_Utable[i] = _tfs_Utable[i] / S * (double)Jmax;
    }

    // Partition into overfull and underfull groups
    int ovf_idx = 0, uvf_idx = 0;
    for (int i = 0; i < Jmax; ++i) {
        if (_tfs_Utable[i] > 1.0) {
            overfull_group[ovf_idx++] = i;
        } else {
            underfull_group[uvf_idx++] = i;
        }
    }

    // Build alias table
    while (ovf_idx > 0 && uvf_idx > 0) {
        int u_idx = underfull_group[uvf_idx - 1];
        int o_idx = overfull_group[ovf_idx - 1];

        _tfs_Ktable[u_idx] = o_idx;
        _tfs_Utable[o_idx] = _tfs_Utable[o_idx] + _tfs_Utable[u_idx] - 1.0;

        if (_tfs_Utable[o_idx] < 1.0) {
            underfull_group[uvf_idx - 1] = o_idx;
            ovf_idx--;
        } else {
            uvf_idx--;
        }
    }

    // Clean up remaining entries (due to floating point, some may be ~1.0)
    for (int i = uvf_idx - 1; i >= 0; --i) {
        _tfs_Utable[underfull_group[i]] = 1.0;
        _tfs_Ktable[underfull_group[i]] = underfull_group[i];
    }
    for (int i = ovf_idx - 1; i >= 0; --i) {
        _tfs_Utable[overfull_group[i]] = 1.0;
        _tfs_Ktable[overfull_group[i]] = overfull_group[i];
    }

    free(overfull_group);
    free(underfull_group);

    _tfs_table_generated = true;
}

static void tfs_free_J_table(void)
{
    free(_tfs_Utable); _tfs_Utable = NULL;
    free(_tfs_Ktable); _tfs_Ktable = NULL;
    _tfs_kappamax = 0;
    _tfs_table_generated = false;
}

// Sample a uniform integer in [0, Nmax] without modulo bias
static int tfs_sample_unbiased(int Nmax)
{
    uint64_t M = (uint64_t)Nmax + 1;
    uint64_t threshold = ((uint64_t)1 << 32) - (((uint64_t)1 << 32) % M);

    for (;;) {
        uint32_t raw = mt_lrand();
        uint64_t val = (uint64_t)raw;
        if (val < threshold) {
            return (int)(val % M);
        }
    }
}

/**
 * @brief Draw a TFS carrier from the Boltzmann table and initialize its linear rotor.
 *
 * @param[in,out] rotor Linear monomer whose canonical phase point is set.
 * @return Angular momentum magnitude in atomic units, J_lower + 1 for the selected line.
 */
static double tfs_sample_J_ptheta_pphi_theta_phi(Monomer *rotor) {
    assert(_tfs_table_generated);

    // Preserve the TFS draw order for seeded runs.
    rotor->qp[IPHI] = 2. * M_PI * mt_drand();
    const double angle = 2.0 * M_PI * mt_drand();
    rotor->qp[ITHETA] = acos(2. * mt_drand() - 1.);

    const int index = tfs_sample_unbiased(_tfs_kappamax - 1);
    const double choice = mt_drand();
    const int carrier_index = choice < _tfs_Utable[index] ? index : _tfs_Ktable[index];
    const double j = (double)(carrier_index + 1);

    linear_rotor_set_tangent_momentum(rotor, j, angle);
    return j;
}

// Compute a reasonable Jmax such that the Boltzmann weight w(Jmax) is negligible
static int tfs_estimate_Jmax(double Temperature, double B_inv_cm, double kB_inv_cm)
{
    // w(kappa) = (2*kappa - 1) * exp(-B*kappa*(kappa-1) / (kB*T))
    // Find kappa where w(kappa)/w_max < threshold
    double threshold = 1e-10;

    // First find the peak: dw/dkappa = 0 gives kappa_peak ~ sqrt(kB*T/(2*B)) + 0.5
    double kappa_peak = sqrt(kB_inv_cm * Temperature / (2.0 * B_inv_cm)) + 0.5;

    // Evaluate w at peak for reference
    int kp = (int)ceil(kappa_peak);
    if (kp < 1) kp = 1;
    double w_peak = (2.0*kp - 1.0) * exp(-B_inv_cm * kp * (kp - 1) / (kB_inv_cm * Temperature));

    // Search upward from peak until w drops below threshold * w_peak
    int kappa = kp;
    for (; kappa < 10000; ++kappa) {
        double w = (2.0*kappa - 1.0) * exp(-B_inv_cm * kappa * (kappa - 1) / (kB_inv_cm * Temperature));
        if (w < threshold * w_peak) break;
    }

    PRINT0("Transition frequency sampling: estimated Jmax = %d (T = %.2f K, B = %.5f cm-1)\n", kappa, Temperature, B_inv_cm);
    return kappa;
}

/** @brief Run transition-frequency sampling and save the FLUX spectrum or the legacy NMZ
 * correlation. */
SFnc calculate_flux_tfs_spectral_function_and_save(MoleculeSystem *ms, CalcParams *params,
                                                   double Temperature) {
    const bool nmz = params->calculation_type == CALCULATION_NMZ_FLUX;
    NmzCorrelation *connected = NULL;
    NmzHistory history = {0};
    assert(dipole_1 != NULL);
    assert(dipole_2 != NULL);
    assert(dipole_1 == dipole_2);

    // Validate system: must be LINEAR_MOLECULE_REQ_INTEGER + ATOM
    if (ms->m1.t != LINEAR_MOLECULE_REQ_INTEGER) {
        PRINT0("ERROR: FLUX_TRANSITION_FREQUENCY_SAMPLING requires 1st monomer to be "
               "LINEAR_MOLECULE_REQ_INTEGER, got %s\n",
               display_monomer_type(ms->m1.t));
        exit(1);
    }
    if (ms->m2.t != ATOM) {
        PRINT0(
            "ERROR: FLUX_TRANSITION_FREQUENCY_SAMPLING requires 2nd monomer to be ATOM, got %s\n",
            display_monomer_type(ms->m2.t));
        exit(1);
    }

    assert(params->MaxTrajectoryLength > 0);
    assert(params->sampling_time > 0);
    assert(params->cvode_tolerance > 0);
    assert(params->total_trajectories > 0);
    assert(params->niterations >= 1);
    assert(params->R0 > 0);
    assert(nmz || params->ApproximateFrequencyMax > 0);
    assert(nmz ? params->cf_filename != NULL : params->sf_filename != NULL);
    if (!nmz && params->average_time_between_collisions_per_j)
        validate_poisson_waits(params, params->average_time_between_collisions_per_j,
                               params->num_average_time_between_collisions_per_j,
                               "AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J");
    if (!nmz && _wrank == 0 && !check_pair_output_paths(ms, params->sf_filename, NULL, true))
        hawaii_fatal("Invalid transition-frequency calculation output paths");

    Arena a = {0};

    assert(ms->m1.torque_cache_len > 0);
    assert(ms->m1.torque_limit > 0);
    ms->m1.apply_requantization = true;

    FILE *fp = NULL;
    if (!nmz && _wrank == 0) {
        fp = file_open_output(params->sf_filename, "w");
        if (fp == NULL) {
            PRINT0("ERROR: Could not open '%s' for writing! Exiting...\n", params->sf_filename);
            exit(1);
        }
    }

    double frequency_step = 1.0 / (params->sampling_time * ATU) / LightSpeed_cm / params->MaxTrajectoryLength;
    double theoretical_frequency_max = 1.0 / (LightSpeed * 100.0 * params->sampling_time * ATU) / 2.0;

    if (!nmz && params->ApproximateFrequencyMax > theoretical_frequency_max) {
        PRINT0("ERROR: Requested maximum frequency (%.3e) should be less than 1/2 of the maximum signal frequency, which is (%.3e)\n",
                params->ApproximateFrequencyMax, theoretical_frequency_max);
        exit(1);
    }

    size_t frequency_array_length = nmz ? 1 : (int)(params->ApproximateFrequencyMax / frequency_step) + 1;
    double max_frequency = frequency_step * (frequency_array_length - 1);

    // Compute rotational constant B from moment of inertia
    double B_inv_cm = Planck / (8.0 * M_PI * M_PI * ms->m1.II[0] * AMU * ALU * ALU) / LightSpeed_cm;
    double kB_inv_cm = Boltzmann / (Planck * LightSpeed_cm);

    // Determine Jmax: from per-J array if provided, otherwise estimate
    int Jmax;
    if (nmz) {
        Jmax = (int)params->nmz_kmax;
    } else if (params->average_time_between_collisions_per_j != NULL) {
        Jmax = (int) params->num_average_time_between_collisions_per_j;
        PRINT0("Jmax = %d (determined from AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J array length)\n", Jmax);
    } else {
        Jmax = tfs_estimate_Jmax(Temperature, B_inv_cm, kB_inv_cm);
    }
    tfs_generate_J_table(Jmax, Temperature, B_inv_cm, kB_inv_cm);

    if (!nmz) {
        PRINT0("\n\n");
        PRINT0("------------------------------------------------------------------------\n");
        PRINT0("Calculating spectral function using the flux-based method\n");
        PRINT0("with TRANSITION FREQUENCY SAMPLING at T = %.2f K\n", Temperature);

        _print0_margin = 4;
        PRINT0("trajectories to be calculated (total_trajectories):                       %zu\n",
               params->total_trajectories);
        PRINT0("# of iterations that the calculation is divided into (niterations):       %zu\n",
               params->niterations);
        PRINT0("maximum length of trajectory (MaxTrajectoryLength):                       %zu "
               "samples\n",
               params->MaxTrajectoryLength);
        PRINT0("sampling time of dipole on trajectory (sampling_time):                    %.2f "
               "a.t.u.\n",
               params->sampling_time);
        PRINT0(
            "initial intermolecular distance (R0):                                     %.2f a.u.\n",
            params->R0);
        PRINT0("CVode tolerance:                                                          %.3e\n",
               params->cvode_tolerance);
        PRINT0(
            "approximate maximum frequency:                                            %.3e cm-1\n",
            params->ApproximateFrequencyMax);
        PRINT0("\n");
        PRINT0(
            "Rotational constant B:                                                    %.5f cm-1\n",
            B_inv_cm);
        PRINT0("Jmax for sampling:                                                        %d\n",
               Jmax);
        PRINT0("Applying requantization to nearest integer for the 1st monomer (%s)\n",
               display_monomer_type(ms->m1.t));
        PRINT0(
            "limiting value of torque (torque_limit):                                  %.3e a.u.\n",
            ms->m1.torque_limit);
        PRINT0("torque cache length to turn on/off the requantization (torque_cache_len): %zu "
               "samples\n",
               ms->m1.torque_cache_len);

        if (params->weight_per_j != NULL) {
            PRINT0("Per-J weights: {");
            for (size_t i = 0; i < params->num_weight_per_j; ++i) {
                PRINT0("%.5e%s", params->weight_per_j[i],
                       (i < params->num_weight_per_j - 1) ? ", " : "");
            }
            PRINT0("}\n");
        }
    }
    // These are the 'default' inertia tensor values, corresponding to centrifugal distortion correction equal to zero
    // for J = 0. When inertia tensor values are corrected to account for centrifugal distortion, the rotational constant B
    // is calculated using these saved inertia tensor values.
    double IIini_m1[3];
    IIini_m1[0] = ms->m1.II[0];
    IIini_m1[1] = ms->m1.II[1];
    IIini_m1[2] = ms->m1.II[2];
    if (ms->m1.DJ > 0) {
        assert(ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER);
        PRINT0("An effective rotational constant (which accounts for centrifugal distortion) will be used. "
               "The following value D for the 1st monomer is provided: %.5e cm-1\n", ms->m1.DJ);
    }

    if (!nmz) {
    setup_nswitch_histogram_for_monomer(&ms->m1);
    setup_nswitch_histogram_for_monomer(&ms->m2);

    setup_jini_histogram_for_monomer(&ms->m1);
    setup_jfin_histogram_for_monomer(&ms->m1);
    setup_jini_histogram_for_monomer(&ms->m2);
    setup_jfin_histogram_for_monomer(&ms->m2);
    }
    gsl_histogram *R_histogram = NULL;

    bool use_poisson_cutoff = (params->average_time_between_collisions_per_j != NULL)
                           || (params->average_time_between_collisions > 0);

    if (use_poisson_cutoff) {
        PRINT0("The trajectory will be cut off based on free path time sampled from a Poisson distribution\n");

        if (params->average_time_between_collisions_per_j != NULL) {
            PRINT0("Using per-J average time between collisions (%zu values provided for kappa = 1..%zu)\n",
                   params->num_average_time_between_collisions_per_j, params->num_average_time_between_collisions_per_j);
        } else {
            PRINT0("average time between collisions (in Poisson distribution): %.3e a.t.u. = %.3e ns\n",
                   params->average_time_between_collisions, params->average_time_between_collisions*ATU*1e9);
        }

        PRINT0("Initializing histogram to store maximum intermolecular distances (R) within the range [%.3e...%.3e] using %d bins\n",
               params->R0, R_HISTOGRAM_MAX, R_HISTOGRAM_BINS);

        R_histogram = gsl_histogram_alloc(R_HISTOGRAM_BINS);
        gsl_histogram_set_ranges_uniform(R_histogram, params->R0, R_HISTOGRAM_MAX);
    } else if (!nmz) {
        PRINT0("The trajectory will be cut off at initial distance R0 = %.3e\n", params->R0);
    }

    if (!nmz) {
    _print0_margin = 0;
    PRINT0("------------------------------------------------------------------------\n");
    PRINT0("\n");

    PRINT0("Theoretical maximum frequency with provided parameters: %.3e cm-1\n", theoretical_frequency_max);
    PRINT0("The frequency step with provided parameters:            %.3e cm-1\n", frequency_step);
    PRINT0("The spectral function will be calculated in the range [0 .. %.3e cm-1] for %zu points\n", max_frequency, frequency_array_length);

    PRINT0("NOTE: Connes apodization will be applied to the time dependence of dipole before applying Fourier transform\n");

    }
    double SF_COEFF = Hartree * pow(ALU, 6) * ATU * params->R0 * params->R0 * params->sampling_time * params->sampling_time * params->pair_symmetry_factor;

    size_t local_ntrajectories = params->total_trajectories / params->niterations / _wsize;

    double *dipx = (double*) malloc(params->MaxTrajectoryLength*sizeof(double));
    assert(dipx != NULL && "ASSERT: not enough memory!\n");
    memset(dipx, 0, params->MaxTrajectoryLength * sizeof(double));

    double *dipy = (double*) malloc(params->MaxTrajectoryLength*sizeof(double));
    assert(dipy != NULL && "ASSERT: not enough memory!\n");
    memset(dipy, 0, params->MaxTrajectoryLength*sizeof(double));

    double *dipz = (double*) malloc(params->MaxTrajectoryLength*sizeof(double));
    assert(dipz != NULL && "ASSERT: not enough memory!\n");
    memset(dipz, 0, params->MaxTrajectoryLength*sizeof(double));

    SFnc sf_iter = {
        .nu          = NULL,
        .data        = (double*) arena_alloc(&a, frequency_array_length*sizeof(double)),
        .len         = frequency_array_length,
        .capacity    = frequency_array_length,
        .ntraj       = 0,
        .Temperature = Temperature,
    };

    SFnc sf_total = {
        .nu          = linspace(0.0, max_frequency, frequency_array_length),
        .data        = (double*) malloc(frequency_array_length*sizeof(double)),
        .len         = frequency_array_length,
        .capacity    = frequency_array_length,
        .ntraj       = 0,
        .Temperature = Temperature,
    };
    memset(sf_total.data, 0, frequency_array_length*sizeof(double));

    String_Builder sb_datetime = {};

    if (nmz) {
        connected = nmz_create(params->nmz_kmax,params->nmz_lags,params->niterations,params->nmz_lag_step);
        if (!connected) hawaii_fatal("cannot allocate NMZ correlation");
        connected->temperature=Temperature;connected->radius=params->R0;connected->escape_radius=params->nmz_escape_radius;
        snprintf(connected->provenance,sizeof(connected->provenance),"%s seed_rank0=%lu ranks=%d inertia=%.17g D_cm=%.17g torque=%.17g cache=%zu sample_dt=%.17g tolerance=%.17g bins=%s population=actual_TFS weights=1",params->nmz_provenance?params->nmz_provenance:"",(unsigned long)ms->seed,_wsize,IIini_m1[0],ms->m1.DJ,ms->m1.torque_limit,ms->m1.torque_cache_len,params->sampling_time,params->cvode_tolerance,params->nmz_triangular?"triangular":"nearest");
        double total=0;
        for(int k=1;k<=Jmax;++k) total+=(2*k+1)*exp(-B_inv_cm*k*(k-1)/(kB_inv_cm*Temperature));
        for(int k=1;k<=Jmax;++k) {
            double prob=(2*k+1)*exp(-B_inv_cm*k*(k-1)/(kB_inv_cm*Temperature))/total;
            double w=k/IIini_m1[0]*(1-2*ms->m1.DJ*(k+1)*(k+1)/B_inv_cm);
            if(w<=0)hawaii_fatal("nonpositive NMZ engine carrier");
            connected->omega[k]=w;connected->omega[Jmax+k]=-w;
            connected->population[k]=connected->population[Jmax+k]=prob;
            connected->s0[k]=connected->s0[Jmax+k]=prob*mu_CO*mu_CO/2;
        }
        PRINT0("NMZ scattering flux: %zu attempts, %zu blocks, %zu lags, kappa 1..%d; no lifetime/window\n",params->total_trajectories,params->niterations,params->nmz_lags,Jmax);
    }

    Trajectory traj = init_trajectory(ms, params->cvode_tolerance);
    traj.check_energy_conservation = false;

    double prelim_M0=0, prelim_M2=0;
    if (!nmz) {
    if (params->partial_partition_function_ratio == 0) {
        PRINT0("\n\n");
        INFO("No value of the ratio of partial partition function (ppf) to full partition function is provided\n");
        PRINT0("Invoking estimation of ppf using adaptive Monte Carlo integration\n");

        double pf_analytic = analytic_full_partition_function_by_V(ms, Temperature);
        PRINT0("Full partition function Q/V = %.12lf\n", pf_analytic);

        assert(params->sampler_Rmin > 0);
        assert(params->sampler_Rmax > 0);

        double hep_ppf, hep_ppf_err;
        c_mpi_perform_integration(ms, INTEGRAND_PF, params, Temperature, 15, 2e6, &hep_ppf, &hep_ppf_err);

        PRINT0("Partial partition function Qp/V = %.12lf\n", hep_ppf);

        double ppf_ratio = hep_ppf / pf_analytic;
        PRINT0("Ratio of partial partition to full partition function: %.5e\n\n", ppf_ratio);

        params->partial_partition_function_ratio = ppf_ratio;
    }

    PRINT0("\n\n");
    PRINT0("Running preliminary calculation of M0 to test the sampler and dipole function...\n");
    PRINT0("The estimate will be based on %zu points\n\n", params->initialM0_npoints);

    double prelim_M0std;
    mpi_calculate_M0(ms, params, Temperature, &prelim_M0, &prelim_M0std);
    PRINT0("M0 = %.10e +/- %.10e [%.10e ... %.10e]\n", prelim_M0, prelim_M0std, prelim_M0 - prelim_M0std, prelim_M0 + prelim_M0std);
    PRINT0("Error: %.3f%%\n\n", prelim_M0std/prelim_M0 * 100.0);

    double prelim_M2std;
    mpi_calculate_M2(ms, params, Temperature, &prelim_M2, &prelim_M2std);
    PRINT0("M2 = %.10e +/- %.10e [%.10e ... %.10e]\n", prelim_M2, prelim_M2std, prelim_M2 - prelim_M2std, prelim_M2 + prelim_M2std);
    PRINT0("Error: %.3f%%\n\n", prelim_M2std/prelim_M2 * 100.0);

    }
    Arena_Mark iter_mark = arena_snapshot(&a);

    for (size_t iter = 0; iter < params->niterations; ++iter) {
        memset(sf_iter.data, 0, frequency_array_length*sizeof(double));

        int cvode_status = 0;
        double t, tout;

if (nmz || _wrank > 0) {
        if(nmz) {
            size_t block_count=params->total_trajectories/params->niterations+(iter<params->total_trajectories%params->niterations);
            local_ntrajectories=block_count/_wsize+((size_t)_wrank<block_count%_wsize);
        }
        for (size_t traj_counter = 0; traj_counter < local_ntrajectories; )
        {
            const char *nmz_failure = NULL;
            if(nmz) {
                connected->counts[iter*6]++;
                history.count=0;
                ms->m1.apply_requantization = true;
            }
            // Sample intermolecular coordinates (same as FLUX)
            q_generator(ms, params);
            ms->intermolecular_qp[IR] = params->R0;

            p_generator(ms, Temperature);

            if (ms->intermolecular_qp[IPR] > 0.0) {
                ms->intermolecular_qp[IPR] = -ms->intermolecular_qp[IPR];
            }

            // Transition frequency sampling for monomer 1:
            // Reset inertia tensor to original values before each trajectory
            // (centrifugal distortion from the previous trajectory may have modified them)
            ms->m1.II[0] = IIini_m1[0];
            ms->m1.II[1] = IIini_m1[1];
            ms->m1.II[2] = IIini_m1[2];

            const double J_sampled = tfs_sample_J_ptheta_pphi_theta_phi(&ms->m1);

            double incoming_radial_speed = -ms->intermolecular_qp[IPR] / ms->mu;

            Array qp0 = arena_create_array(&a, ms->QP_SIZE);
            get_qp_from_ms(ms, &qp0);
            set_initial_condition(&traj, qp0);

            t    = 0.0;
            tout = params->sampling_time;

            ms->m1.req_switch_counter = 0;
            ms->m2.req_switch_counter = 0;

            if(!nmz) ms->m1.torque_cache = (double*) arena_alloc(&a, ms->m1.torque_cache_len*sizeof(double));
            memset(ms->m1.torque_cache, 0, ms->m1.torque_cache_len * sizeof(double));

            double poisson_tmax = -1.0;
            if (params->average_time_between_collisions_per_j != NULL) {
                int kappa = (int)round(J_sampled); // kappa = 1, 2, ..., Jmax
                const double avg_time = params->average_time_between_collisions_per_j[kappa - 1];
                // Sample the time to the next Poisson collision for this carrier, in atomic units.
                poisson_tmax = generate_exponential_wait(avg_time);
            }

            double trajectory_weight = 1.0;
            if (params->weight_per_j != NULL) {
                int kappa = (int) round(J_sampled);  // kappa = 1, 2, ..., Jmax
                assert(kappa >= 1 && kappa <= (int) params->num_weight_per_j);
                trajectory_weight = params->weight_per_j[kappa - 1];
            }

            // TFS has already set the integer angular momentum to J_sampled = J_lower + 1.
            if (ms->m1.DJ > 0.) {
                Monomer *m = &ms->m1;
                m->II[0] = m->II[1] = rotor_effective_inertia(IIini_m1[0], m->DJ, J_sampled + 1.);
            }

            // Save initial angular momentum for histogram (inserted after successful propagation)
            double jini_len_saved;
            {
                double jini[3];
                j_monomer(&ms->m1, jini);
                jini_len_saved = sqrt(jini[0]*jini[0] + jini[1]*jini[1] + jini[2]*jini[2]);
            }

            if(nmz) {
                double d[3],L[3];extract_q_and_write_into_ms(ms);(*dipole_1)(ms->intermediate_q,d);j_monomer(&ms->m1,L);
                if(fabs(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]-mu_CO*mu_CO)>1e-8*mu_CO*mu_CO ||
                   !nmz_history_add(&history,0,d,L,ms->m1.II[0],ms->m1.apply_requantization)) {
                    nmz_failure="invalid_initial_observable";connected->counts[iter*6+2]++;goto nmz_next;
                }
            }
            bool is_requantization_enabled_this_step = false;

            size_t step_counter = 0;
            for ( ; step_counter < params->MaxTrajectoryLength; ++step_counter, tout += params->sampling_time) {
                cvode_status = make_step(&traj, tout, &t);
                if (cvode_status) {
                    printf("CVODE ERROR: status =  %d\n", cvode_status);
                    break;
                }

                // Update inertia tensor when requantization was just enabled and centrifugal distortion is active
                if (is_requantization_enabled_this_step && ms->m1.DJ > 0.) {
                    Monomer *m = &ms->m1;
                    double j[3];
                    j_monomer(m, j);
                    const double jlen = sqrt(j[0] * j[0] + j[1] * j[1] + j[2] * j[2]);
                    m->II[0] = m->II[1] = rotor_effective_inertia(IIini_m1[0], m->DJ, jlen + 1.);
                }

                // Dynamic requantization switching based on torque (same as FLUX)
                {
                    double torq = torque_monomer(&ms->m1);
                    ms->m1.torque_cache[step_counter % ms->m1.torque_cache_len] = torq;

                    is_requantization_enabled_this_step = false;

                    bool all_less_than_limit = true;
                    bool all_more_than_limit = true;
                    for (size_t i = 0; i < ms->m1.torque_cache_len; ++i) {
                        torq = ms->m1.torque_cache[i];
                        if (torq > ms->m1.torque_limit) all_less_than_limit = false;
                        if (torq < ms->m1.torque_limit) all_more_than_limit = false;
                        if (!all_less_than_limit && !all_more_than_limit) break;
                    }

                    if (all_less_than_limit) {
                        if (!ms->m1.apply_requantization) {
                            ms->m1.apply_requantization = true;
                            is_requantization_enabled_this_step = true;
                            ms->m1.req_switch_counter++;
                        }
                    } else if (all_more_than_limit) {
                        if (ms->m1.apply_requantization) {
                            ms->m1.apply_requantization = false;
                            ms->m1.req_switch_counter++;
                        }
                    }
                }

                double dipt[3];
                extract_q_and_write_into_ms(ms);
                (*dipole_1)(ms->intermediate_q, dipt);

                if (nmz && (!isfinite(dipt[0]) || !isfinite(dipt[1]) || !isfinite(dipt[2]) ||
                    fabs(dipt[0]*dipt[0]+dipt[1]*dipt[1]+dipt[2]*dipt[2]-mu_CO*mu_CO)>1e-8*mu_CO*mu_CO)) {cvode_status=-1;break;}
                if (isnan(dipt[0]) || isnan(dipt[1]) || isnan(dipt[2])) {
                    printf("ERROR: one of the components of the dipole is corrupted!\n");
                    printf("The initial phase-point for broken trajectory is:\n");

                    Array qp = arena_create_array(&a, ms->QP_SIZE);
                    get_qp_from_ms(ms, &qp);
                    for (size_t i = 0; i < ms->QP_SIZE; ++i) {
                        printf("%.10e ", qp.data[i]);
                    }
                    printf("\n");
                    continue;
                }

                dipx[step_counter] = dipt[0];
                dipy[step_counter] = dipt[1];
                dipz[step_counter] = dipt[2];

                if(nmz) {
                    double L[3];j_monomer(&ms->m1,L);
                    if(!nmz_history_add(&history,t,dipt,L,ms->m1.II[0],ms->m1.apply_requantization)){cvode_status=-1;break;}
                    /* Continue through boundary recrossings to an explicitly
                     * tested escape radius with an outward, torque-free state. */
                    if(ms->intermolecular_qp[IR]>=params->nmz_escape_radius && ms->intermolecular_qp[IPR]>0 && ms->m1.apply_requantization && torque_monomer(&ms->m1)<ms->m1.torque_limit &&
                       fabs(pes(ms->intermediate_q)) < 1e-4 * 0.5 * pow(ms->intermolecular_qp[IPR],2)/ms->mu) break;
                } else if (ms->intermolecular_qp[IR] > params->R0) break;
            }

            if(nmz) {
                if(cvode_status) {nmz_failure="integration_or_observable";connected->counts[iter*6+2]++;}
                else if(step_counter==params->MaxTrajectoryLength) {nmz_failure="length_limit";connected->counts[iter*6+3]++;}
                else {
                    trajectory_apply_requantization(&traj);
                    double L[3];j_monomer(&ms->m1,L);double k=round(hypot(hypot(L[0],L[1]),L[2]));
                    /* Keep historical (k+1)^2 indexing, but synchronize the
                     * outgoing effective inertia with its snapped free bin. */
                    double Beff=B_inv_cm-2*ms->m1.DJ*(k+1)*(k+1);
                    if(Beff>0)ms->m1.II[0]=ms->m1.II[1]=IIini_m1[0]*B_inv_cm/Beff;
                    double d[3];extract_q_and_write_into_ms(ms);(*dipole_1)(ms->intermediate_q,d);
                    history.count--;
                    if (!nmz_history_add(&history, t, d, L, ms->m1.II[0], 1)) {
                        nmz_failure = "invalid_final_observable";
                        connected->counts[iter * 6 + 2]++;
                        goto nmz_next;
                    }
                    if (!nmz_accumulate(connected, iter, &history,
                                        2 * M_PI * params->R0 * params->R0 * incoming_radial_speed,
                                        params->nmz_triangular)) {
                        nmz_failure = "asymptote_or_quadrature";
                        connected->counts[iter * 6 + 3]++;
                    }
                }
                goto nmz_next;
            }

            if (cvode_status) {
                printf("Caught CVode error. Resampling new conditions...\n");
                continue;
            }

            if (ms->intermolecular_qp[IR] < params->R0) {
                if (!params->allow_truncating_trajectories_at_length_limit) {
                    printf("INFO: trajectory exceeds maximum length. Insufficient memory allocated for storing dipole. "
                            "The Fouier transform of the dipole for this trajectory will be skipped.\n"
                            "Consider increasing MaxTrajectoryLength to include longer trajectories in the cumulative result. Continuing...\n");
                    continue;
                }
            }

            trajectory_apply_requantization(&traj);

            if (poisson_tmax > 0.0) {
                double psi0, ppsi;
                compute_psi_ppsi_for_linear_molecule(ms->m1.qp[IPHI], ms->m1.qp[IPPHI], ms->m1.qp[ITHETA], ms->m1.qp[IPTHETA], &psi0, &ppsi);

                if (fabs(ppsi) < 1e-14) {
                    while ((tout < poisson_tmax) && (step_counter < params->MaxTrajectoryLength)) {
                        dipx[step_counter] = dipx[step_counter - 1];
                        dipy[step_counter] = dipy[step_counter - 1];
                        dipz[step_counter] = dipz[step_counter - 1];
                        step_counter++;
                        tout += params->sampling_time;
                    }
                } else {
                    if (isnan(psi0)) {
                        printf("INFO: caught a NaN value of psi0. Continuing...\n");
                        continue;
                    }

                    double tini = tout;
                    while ((tout < poisson_tmax) && (step_counter < params->MaxTrajectoryLength)) {
                        ms->intermolecular_qp[IR] += ms->intermolecular_qp[IPR]/ms->mu * (tout - tini);
                        double psit = psi0 + ppsi/ms->m1.II[0]*(tout - tini);

                        double dipmol[3];
                        dipmol[0] = mu_CO*cos(psit);
                        dipmol[1] = mu_CO*sin(psit);
                        dipmol[2] = 0.0;

                        double diplab[3];
                        rotate_to_lab_for_linear_molecule(dipmol, diplab);

                        dipx[step_counter] = diplab[0];
                        dipy[step_counter] = diplab[1];
                        dipz[step_counter] = diplab[2];

                        step_counter++;
                        tout += params->sampling_time;
                    }
                }

                if ((tout < poisson_tmax) && !params->allow_truncating_trajectories_at_length_limit) {
                    printf("INFO: trajectory exceeds maximum length. Insufficient memory allocated for storing dipole."
                           "The Fouier transform of the dipole for this trajectory will be skipped.\n"
                           "Consider increasing MaxTrajectoryLength to include longer trajectories in the cumulative result. Continuing...\n");
                    continue;
                }

                while (ms->intermolecular_qp[IR] > R_histogram->range[R_histogram->n]) {
                    int bins_to_add = 10;
                    R_histogram = gsl_histogram_extend_right(R_histogram, bins_to_add);
                }
                gsl_histogram_increment(R_histogram, ms->intermolecular_qp[IR]);
            }

            transform_channel_power(dipx, params->MaxTrajectoryLength, params->sampling_time, ENVELOPE_WINDOW_KAISER, NULL);
            transform_channel_power(dipy, params->MaxTrajectoryLength, params->sampling_time, ENVELOPE_WINDOW_KAISER, NULL);
            transform_channel_power(dipz, params->MaxTrajectoryLength, params->sampling_time, ENVELOPE_WINDOW_KAISER, NULL);

            for (size_t i = 0; i < frequency_array_length; ++i) {
                sf_iter.data[i] += SF_COEFF * incoming_radial_speed *
                                   (dipx[i] + dipy[i] + dipz[i]) * trajectory_weight;
            }

            memset(dipx, 0, params->MaxTrajectoryLength * sizeof(double));
            memset(dipy, 0, params->MaxTrajectoryLength * sizeof(double));
            memset(dipz, 0, params->MaxTrajectoryLength * sizeof(double));

            // All histogram insertions happen at the same point so that
            // jini, jfin and nswitch histograms contain the same number of samples
            if (ms->m1.jini_histogram != NULL) {
                if (jini_len_saved >= ms->m1.jini_histogram->range[ms->m1.jini_histogram->n]) {
                    ms->m1.jini_histogram = gsl_histogram_extend_right(ms->m1.jini_histogram, jini_len_saved - ms->m1.jini_histogram->range[ms->m1.jini_histogram->n] + 1);
                    printf("[%d] INFO: extending histogram of initial angular momentum to [%.3e ... %.3e]\n",
                           _wrank, ms->m1.jini_histogram->range[0], ms->m1.jini_histogram->range[ms->m1.jini_histogram->n]);
                }
                gsl_histogram_increment(ms->m1.jini_histogram, jini_len_saved);
            }

            {
                double jfin[3];
                j_monomer(&ms->m1, jfin);
                double jfinl = sqrt(jfin[0]*jfin[0] + jfin[1]*jfin[1] + jfin[2]*jfin[2]);

                if (ms->m1.jfin_histogram != NULL) {
                    while (jfinl >= ms->m1.jfin_histogram->range[ms->m1.jfin_histogram->n]) {
                        int bins_to_add = 5;
                        ms->m1.jfin_histogram = gsl_histogram_extend_right(ms->m1.jfin_histogram, bins_to_add);
                        printf("[%d] INFO: extending histogram of final angular momentum to [%.3e ... %.3e]\n",
                               _wrank, ms->m1.jfin_histogram->range[0], ms->m1.jfin_histogram->range[ms->m1.jfin_histogram->n]);
                    }
                    gsl_histogram_increment(ms->m1.jfin_histogram, jfinl);
                }
            }

            if (ms->m1.nswitch_histogram.is_allocated) {
                if (ms->m1.req_switch_counter >= ms->m1.nswitch_histogram.h->range[ms->m1.nswitch_histogram.h->n]) {
                    ms->m1.nswitch_histogram.h = gsl_histogram_extend_right(ms->m1.nswitch_histogram.h,
                                                                            ms->m1.req_switch_counter - ms->m1.nswitch_histogram.h->range[ms->m1.nswitch_histogram.h->n] + 1);
                }
                gsl_histogram_increment(ms->m1.nswitch_histogram.h, ms->m1.req_switch_counter);
            }

nmz_next:
            if(nmz_failure) {
                const NmzSample *first=history.count?history.samples:NULL;
                const NmzSample *last=history.count?history.samples+history.count-1:NULL;
                fprintf(stderr,"NMZ rejected: reason=%s rank=%d seed=%lu block=%zu attempt=%zu samples=%zu t=%.17g R=%.17g pR=%.17g J_in=%.17g J_out=%.17g I_in=%.17g I_out=%.17g req_out=%d\n",
                        nmz_failure,_wrank,(unsigned long)ms->seed,iter,traj_counter,history.count,
                        last?last->t:0.,ms->intermolecular_qp[IR],ms->intermolecular_qp[IPR],
                        first?first->angular_momentum:NAN,last?last->angular_momentum:NAN,
                        first?first->inertia:NAN,last?last->inertia:NAN,last?last->requantized:0);
                fflush(stderr);
            }
            if(nmz) arena_rewind(&a,iter_mark);
            traj_counter++;
          }

          if(nmz) continue;
          MPI_Send(sf_iter.data, frequency_array_length, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);

          if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
              send_histogram_and_reset(ms->m1.nswitch_histogram.h);
          }

          MPI_Send(&ms->m1.jini_histogram->n, 1, MPI_INT, 0, 0, MPI_COMM_WORLD);
          MPI_Send(ms->m1.jini_histogram->bin, ms->m1.jini_histogram->n, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);
          gsl_histogram_reset(ms->m1.jini_histogram);

          MPI_Send(&ms->m1.jfin_histogram->n, 1, MPI_INT, 0, 0, MPI_COMM_WORLD);
          MPI_Send(ms->m1.jfin_histogram->bin, ms->m1.jfin_histogram->n, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);
          gsl_histogram_reset(ms->m1.jfin_histogram);

          if (use_poisson_cutoff) {
              MPI_Send(&R_histogram->n, 1, MPI_INT, 0, 0, MPI_COMM_WORLD);
              MPI_Send(R_histogram->bin, R_histogram->n, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);
              gsl_histogram_reset(R_histogram);
          }
} else {
          /* MASTER CODE */
          assert(_wsize > 1);

          MPI_Status status;

          for (int i = 1; i < _wsize; ++i) {
              memset(sf_iter.data, 0, frequency_array_length*sizeof(double));
              MPI_Recv(sf_iter.data, frequency_array_length, MPI_DOUBLE, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);

              for (size_t j = 0; j < frequency_array_length; ++j) {
                  sf_total.data[j] += sf_iter.data[j];
              }

              sf_total.ntraj += local_ntrajectories;

              Arena_Mark recv_mark = arena_snapshot(&a);

              if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
                  recv_histogram_and_append(&a, status.MPI_SOURCE, &ms->m1.nswitch_histogram.h);
              }

              recv_histogram_and_append(&a, status.MPI_SOURCE, &ms->m1.jini_histogram);
              recv_histogram_and_append(&a, status.MPI_SOURCE, &ms->m1.jfin_histogram);

              if (use_poisson_cutoff) {
                  recv_histogram_and_append(&a, status.MPI_SOURCE, &R_histogram);
              }

              arena_rewind(&a, recv_mark);
          }

          double M0_est = compute_Mn_from_sf_using_classical_detailed_balance(sf_total, 0) / sf_total.ntraj;
          double M2_est = compute_Mn_from_sf_using_classical_detailed_balance(sf_total, 2) / sf_total.ntraj;

          PRINT0("ITERATION %zu/%zu: accumulated %d trajectories. Saving temporary result to '%s'\n",
                  iter+1, params->niterations, (int)sf_total.ntraj, params->sf_filename);

          time_t current_rawtime;
          time(&current_rawtime);
          double elapsed_since_begin = difftime(current_rawtime, ms->init_rawtime);

          sb_reset(&sb_datetime);
          sb_append_seconds_as_datetime_string(&sb_datetime, elapsed_since_begin);

          if (iter == 0) {
              INFO("TIME ELAPSED SINCE BEGIN: %s\n", sb_datetime.items);
          } else {
              INFO("TIME ELAPSED SINCE BEGIN: %s, ", sb_datetime.items);

              double elapsed_since_last_iter = difftime(current_rawtime, ms->temp_rawtime);
              sb_reset(&sb_datetime);
              sb_append_seconds_as_datetime_string(&sb_datetime, elapsed_since_last_iter);
              INFO("ELAPSED SINCE LAST ITERATION: %s\n", sb_datetime.items);
          }

          ms->temp_rawtime = current_rawtime;

          INFO("M0 ESTIMATE FROM SF: %.5e, PRELIMINARY M0 ESTIMATE: %.5e, diff: %.3f%%\n",   M0_est, prelim_M0, (M0_est - prelim_M0)/prelim_M0*100.0);
          INFO("M2 ESTIMATE FROM SF: %.5e, PRELIMINARY M2 ESTIMATE: %.5e, diff: %.3f%%\n\n", M2_est, prelim_M2, (M2_est - prelim_M2)/prelim_M2*100.0);

          write_spectral_function_ext(fp, sf_total);

          if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) || (ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER)) {
              double count = gsl_histogram_sum(ms->m1.nswitch_histogram.h);
              INFO("writing normalized histogram of number of angular momentum switches for 1st monomer (# elements = %d):\n", (int) count);

              _print0_suppress_info = true;
              int nchars = write_histogram_ext(ms->m1.nswitch_histogram.fp, ms->m1.nswitch_histogram.h, count);
              _print0_suppress_info = false;

              INFO("wrote %d characters to %s (histogram count = %d)\n\n", nchars, ms->m1.nswitch_histogram.filename, (int) count);
          }

          {
              double count = gsl_histogram_sum(ms->m1.jini_histogram);
              INFO("Writing normalized histogram of initial angular momenta values for 1st monomer: (# elements of %d)\n", (int) count);
              write_histogram_ext(ms->m1.fp_jini_histogram, ms->m1.jini_histogram, count);

              count = gsl_histogram_sum(ms->m1.jfin_histogram);
              INFO("Writing normalized histogram of final angular momenta values for 1st monomer: (# elements of %d)\n", (int) count);
              write_histogram_ext(ms->m1.fp_jfin_histogram, ms->m1.jfin_histogram, count);
          }

          if (use_poisson_cutoff) {
              double count = gsl_histogram_sum(R_histogram);
              INFO("Normalized histogram of final intermolecular distances where trajectories are terminated (# elements = %d):\n",
                     (int) count);

              for (size_t i = 0; i < R_histogram->n; ++i) {
                  if (gsl_histogram_get(R_histogram, i) > 0) {
                    printf("  %.5e %.3e\n", R_histogram->range[i], gsl_histogram_get(R_histogram, i)/count);
                  }
              }
              PRINT0("=======================================\n\n");
          }

          arena_rewind(&a, iter_mark);
      }
    }

    if(nmz) {
        size_t nn=connected->channels*connected->channels;
        MPI_Allreduce(MPI_IN_PLACE,connected->q,(int)(connected->blocks*connected->lags*nn),MPI_C_DOUBLE_COMPLEX,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,connected->s1,(int)(connected->blocks*nn),MPI_C_DOUBLE_COMPLEX,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,connected->counts,(int)(connected->blocks*6),MPI_UINT64_T,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,connected->flux,(int)connected->blocks,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,connected->residence,(int)connected->blocks,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,connected->incoming,(int)(connected->blocks*connected->channels),MPI_UINT64_T,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,connected->outgoing,(int)(connected->blocks*connected->channels),MPI_UINT64_T,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,connected->occupancy,(int)connected->blocks,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE,connected->balance,(int)(connected->blocks*connected->channels),MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        int status=0;uint64_t success=0,failed=0,unresolved=0;
        for(size_t b=0;b<connected->blocks;++b){success+=connected->counts[b*6+1];failed+=connected->counts[b*6+2];unresolved+=connected->counts[b*6+3];}
        if(_wrank==0){
            FILE *out=fopen(params->cf_filename,"w");if(!out)status=1;else{status=!nmz_write(out,connected);if(fclose(out))status=1;}
            PRINT0("NMZ attempts=%zu successful=%llu failed=%llu unresolved=%llu; saved %s\n",params->total_trajectories,(unsigned long long)success,(unsigned long long)failed,(unsigned long long)unresolved,params->cf_filename);
        }
        MPI_Bcast(&status,1,MPI_INT,0,MPI_COMM_WORLD);
        nmz_free(connected);nmz_history_free(&history);free_trajectory(&traj);
        for(int k=0;k<3;++k)ms->m1.II[k]=IIini_m1[k];
        free(dipx);free(dipy);free(dipz);free(sf_total.nu);free(sf_total.data);arena_free(&a);tfs_free_J_table();sb_free(&sb_datetime);
        return (SFnc){.ntraj=(status||failed||unresolved)?-1:(double)success};
    }

    sb_free(&sb_datetime);

    if (R_histogram != NULL) gsl_histogram_free(R_histogram);

    free(dipx);
    free(dipy);
    free(dipz);
    arena_free(&a);

    tfs_free_J_table();

    for (size_t i = 0; i < frequency_array_length; ++i) {
        sf_total.data[i] /= sf_total.ntraj;
    }

    return sf_total;
}

#endif // USE_MPI

int assert_float_is_equal_to(double estimate, double true_value, double abs_tolerance) {
    if ((estimate > (true_value - abs_tolerance)) && (estimate < (true_value + abs_tolerance))) {
        PRINT0("\033[32mASSERTION PASSED:\033[0m Estimate lies within expected bounds from true value!\n");
        return 0; 
    } else {
        PRINT0("\033[31mASSERTION FAILED:\033[0m\n");
        PRINT0("ERROR: Estimate lies outside expected bounds from true value!\n");
        PRINT0("Expected bounds: %.5e...%.5e and received %.5e\n", true_value - abs_tolerance, true_value + abs_tolerance, estimate);
        return 1; 
    }

    UNREACHABLE("assert_float_is_equal_to");
}

double* linspace(double start, double end, size_t n) {
    if (n == 0) return NULL;

    double step;
    if (n == 1) {
        assert(start == end);
        step = 0; 
    } else {
        step = (end - start)/(n - 1);
    }
    
    double *v = (double*) malloc(n*sizeof(double));
    assert(v != NULL);

    for (size_t i = 0; i < n; ++i) {
        v[i] = start + step * i;
    }

    return v;
}

double* arena_linspace(Arena *a, double start, double end, size_t n) {
    if (n == 0) return NULL;

    double step;
    if (n == 1) {
        assert(start == end);
        step = 0; 
    } else {
        step = (end - start)/(n - 1);
    }
    
    double *v = (double*) arena_alloc(a, n*sizeof(double));
    assert(v != NULL);

    for (size_t i = 0; i < n; ++i) {
        v[i] = start + step * i;
    }

    return v;
}

size_t* arena_linspace_size_t(Arena *a, size_t start, size_t end, size_t n) {
    if (n == 0) return NULL;

    size_t step;
    if (n == 1) {
        assert(start == end);
        step = 0; 
    } else {
        step = (end - start)/(n - 1);
    }

    size_t *v = (size_t*) arena_alloc(a, n*sizeof(size_t));
    assert(v != NULL);

    for (size_t i = 0; i < n; ++i) {
        v[i] = start + step * i;
    }
    
    return v;
}

bool write_spectrum(const char *filename, Spectrum sp) {
    FILE *fp = file_open_output(filename, "w");
    if (!fp) return false;

    _print0_suppress_info = true;
    int result = write_spectrum_ext(fp, sp);
    _print0_suppress_info = false;

    if (fclose(fp) != 0 || result < 0) return false;

    INFO("Wrote %d characters to '%s'\n", result, filename);

    return true;
}

int write_spectrum_ext(FILE *fp, Spectrum sp)
{
    // truncate the file to a length of 0, effectively clearing its contents
    int fd = fileno(fp); 
    if (ftruncate(fd, 0) < 0) {
        ERROR("could not truncate file: %s\n", strerror(errno));
        return -1; 
    }
    
    // resets the file position indicator
    rewind(fp);
    
    time_t rawtime;
    struct tm *timeinfo;
    time(&rawtime);
    timeinfo = localtime(&rawtime);
    
    size_t nchars = 0;

    nchars += fprintf(fp, "# HAWAII HYBRID v0.1\n");
    nchars += fprintf(fp, "# Saved on %04d-%02d-%02d %02d:%02d:%02d\n", 
                      timeinfo->tm_year + 1900, timeinfo->tm_mon + 1, timeinfo->tm_mday,
                      timeinfo->tm_hour, timeinfo->tm_min, timeinfo->tm_sec);

    nchars += fprintf(fp, "# TEMPERATURE: %.2f\n", sp.Temperature);
    nchars += fprintf(fp, "# AVERAGE OVER %.2f TRAJECTORIES\n", sp.ntraj); 
    
    if (!sp.normalized) {
        if (sp.ntraj <= 0) {
            ERROR("cannot normalize spectrum: trajectories count is %.2f\n", sp.ntraj);
            exit(1);
        }
    }
    
    for (size_t i = 0; i < sp.len; ++i) {
        if (sp.normalized) {
            nchars += fprintf(fp, "%.10f %.10e\n", sp.nu[i], sp.data[i]);
        } else {
            nchars += fprintf(fp, "%.10f %.10e\n", sp.nu[i], sp.data[i] / sp.ntraj);
        }
    }
   
    // apparently 'fflush' flushes the user-space buffer to the kernel's buffer
    // and kernel may delay the committing its buffer to the filesystem for some reason 
    if (fflush(fp) != 0) {
        ERROR("could not flush the buffer to stream: %s\n", strerror(errno));
        return -1;
    }
   
    // so to force the kernel to commit the buffered data to the filesystem we have to 
    // use 'syncfs' or 'sync' 
    if (syncfs(fd) < 0) {
        ERROR("could not commit filesystem cache to disk\n");
        return -1; 
    }
    
    INFO("wrote %zu characters\n", nchars); 

    return nchars;
}

bool write_correlation_function(const char *filename, CFnc cf) {
    FILE *fp = file_open_output(filename, "w");
    if (!fp) return false;

    _print0_suppress_info = true;
    int result = write_correlation_function_ext(fp, cf);
    _print0_suppress_info = false;

    if (fclose(fp) != 0 || result < 0) return false;

    INFO("Wrote %d characters to '%s'\n", result, filename);

    return true;
}

/** @brief Write the shared CF table, retaining the full sampling grid for rotor-bath spectra. */
static int write_correlation_table(FILE *fp, CFnc cf, const CalcParams *rotor_bath,
                                   double distortion) {
    // truncate the file to a length of 0, effectively clearing its contents
    int fd = fileno(fp); 
    if (ftruncate(fd, 0) < 0) {
        printf("ERROR: could not truncate file: %s\n", strerror(errno));
        return -1; 
    }

    // resets the file position indicator
    rewind(fp);
    
    time_t rawtime;
    struct tm *timeinfo;
    time(&rawtime);
    timeinfo = localtime(&rawtime);

    size_t nchars = 0;

    nchars += fprintf(fp, "# HAWAII HYBRID v0.1\n");
    nchars += fprintf(fp, "# Saved on %04d-%02d-%02d %02d:%02d:%02d\n", 
                      timeinfo->tm_year + 1900, timeinfo->tm_mon + 1, timeinfo->tm_mday,
                      timeinfo->tm_hour, timeinfo->tm_min, timeinfo->tm_sec);

    nchars += fprintf(fp, "# TEMPERATURE: %.2f\n", cf.Temperature);
    // fprintf(fp, "# PAIR STATE: %s\n", pair_state_name(params->ps));
    nchars += fprintf(fp, "# AVERAGE OVER %.2f TRAJECTORIES\n", cf.ntraj);
    nchars += fprintf(fp, "# MAXIMUM TRAJECTORY LENGTH: %zu\n", cf.len);
    if (rotor_bath) {
        nchars +=
            fprintf(fp, "# ROTOR_BATH_GRID %.17g %.17g %.17g %.17g\n", rotor_bath->sampling_time,
                    rotor_bath->rotor_bath_rigid_inertia, distortion, cf.Temperature);
    }

    if (!cf.normalized) {
        if (cf.ntraj <= 0) {
            printf("ERROR: cannot normalize correlation function: trajectories count is %.2f\n",
                    cf.ntraj);
            exit(1);
        }
    }

    for (size_t i = 0; i < cf.len; ++i) {
        if (rotor_bath) {
            nchars += fprintf(fp, "%.17g %.10e\n", i * rotor_bath->sampling_time, cf.data[i]);
        } else if (cf.normalized) {
            nchars += fprintf(fp, "%.2f %.10e\n", cf.t[i], cf.data[i]);
        } else {
            nchars += fprintf(fp, "%.2f %.10e\n", cf.t[i], cf.data[i] / cf.ntraj);
        }
    }

    // apparently 'fflush' flushes the user-space buffer to the kernel's buffer
    // and kernel may delay the committing its buffer to the filesystem for some reason 
    if (fflush(fp) != 0) {
        printf("ERROR: could not flush the buffer to stream: %s\n", strerror(errno));
        return -1;
    }
   
    // so to force the kernel to commit the buffered data to the filesystem we have to 
    // use 'syncfs' or 'sync' 
    if (syncfs(fd) < 0) {
        printf("ERROR: could not commit filesystem cache to disk\n");
        return -1; 
    }
    
    INFO("INFO: wrote %zu characters\n", nchars); 

    return nchars;
}

/** @brief Write a standard correlation table to a caller-owned stream and leave it open. */
int write_correlation_function_ext(FILE *fp, CFnc cf) {
    return write_correlation_table(fp, cf, NULL, 0.);
}

int write_rotor_bath_correlation_ext(FILE *fp, CFnc cf, const CalcParams *params,
                                     double distortion) {
    assert(cf.normalized);
    return write_correlation_table(fp, cf, params, distortion);
}

bool write_spectral_function(const char *filename, SFnc sf) {
    FILE *fp = file_open_output(filename, "w");
    if (!fp) return false;

    _print0_suppress_info = true;
    int result = write_spectral_function_ext(fp, sf);
    _print0_suppress_info = false;

    if (fclose(fp) != 0 || result < 0) return false;

    INFO("Wrote %d characters to '%s'\n", result, filename);

    return true;
}

int write_spectral_function_ext(FILE *fp, SFnc sf) 
{
    // truncate the file to a length of 0, effectively clearing its contents
    int fd = fileno(fp); 
    if (ftruncate(fd, 0) < 0) {
        printf("ERROR: could not truncate file: %s\n", strerror(errno));
        return -1; 
    }
    
    // resets the file position indicator
    rewind(fp);
    
    time_t rawtime;
    struct tm *timeinfo;
    time(&rawtime);
    timeinfo = localtime(&rawtime);

    size_t nchars = 0;

    nchars += fprintf(fp, "# HAWAII HYBRID v0.1\n");
    nchars += fprintf(fp, "# Saved on %04d-%02d-%02d %02d:%02d:%02d\n", 
                      timeinfo->tm_year + 1900, timeinfo->tm_mon + 1, timeinfo->tm_mday,
                      timeinfo->tm_hour, timeinfo->tm_min, timeinfo->tm_sec);

    nchars += fprintf(fp, "# TEMPERATURE: %.2f\n", sf.Temperature);
    nchars += fprintf(fp, "# AVERAGE OVER %.2f TRAJECTORIES\n", sf.ntraj); 
    nchars += fprintf(fp, "# SPECTRAL FUNCTION LENGTH: %zu\n", sf.len);

    for (size_t i = 0; i < sf.len; ++i) {
        if (sf.normalized) {
            nchars += fprintf(fp, "%.10f   %.10e\n", sf.nu[i], sf.data[i]); 
        } else {
            assert(sf.ntraj > 0);
            nchars += fprintf(fp, "%.10f   %.10e\n", sf.nu[i], sf.data[i] / sf.ntraj);
        }
    }

    // apparently 'fflush' flushes the user-space buffer to the kernel's buffer
    // and kernel may delay the committing its buffer to the filesystem for some reason 
    if (fflush(fp) != 0) {
        printf("ERROR: could not flush the buffer to stream: %s\n", strerror(errno));
        return -1;
    }
    
    // so to force the kernel to commit the buffered data to the filesystem we have to 
    // use 'syncfs' or 'sync' 
    if (syncfs(fd) < 0) {
        printf("ERROR: could not commit filesystem cache to disk\n");
        return -1; 
    }

    INFO("wrote %zu characters\n", nchars);

    return nchars;
}

/** @brief Write normalized histogram bins and the contributing count to a caller-owned stream. */
int write_histogram_ext(FILE *fp, gsl_histogram *h, double count) {
    assert(isfinite(count) && count >= 0.);
    const double normalization = count > 0. ? count : 1.;
    int fd = fileno(fp);

    size_t nchars = 0;

    if (fd == 1) {
        for (size_t i = 0; i < h->n; ++i) {
            nchars += fprintf(stdout, "  %.3e %.5e\n", h->range[i],
                              gsl_histogram_get(h, i) / normalization);
        }
        nchars += fprintf(stdout, "=======================================\n");
        nchars += fprintf(stdout, "\n\n");
        
        INFO("wrote %zu characters\n", nchars);
    } else {
        if (ftruncate(fd, 0) < 0) {
            ERROR("could not truncate file: %s\n", strerror(errno));
            return -1; 
        }

        // resets the file position indicator
        rewind(fp);
    
        time_t rawtime;
        struct tm *timeinfo;
        time(&rawtime);
        timeinfo = localtime(&rawtime);

        nchars += fprintf(fp, "# Saved on %04d-%02d-%02d %02d:%02d:%02d\n",
                          timeinfo->tm_year + 1900, timeinfo->tm_mon + 1, timeinfo->tm_mday,
                          timeinfo->tm_hour, timeinfo->tm_min, timeinfo->tm_sec);
        nchars += fprintf(fp, "# count = %.0f\n", count);

        for (size_t i = 0; i < h->n; ++i) {
            nchars +=
                fprintf(fp, "  %.3e %.5e\n", h->range[i], gsl_histogram_get(h, i) / normalization);
        }

        // apparently 'fflush' flushes the user-space buffer to the kernel's buffer
        // and kernel may delay the committing its buffer to the filesystem for some reason
        if (fflush(fp) != 0 || ferror(fp)) {
            ERROR("could not flush the buffer to stream: %s\n", strerror(errno));
            return -1;
        }

        // so to force the kernel to commit the buffered data to the filesystem we have to 
        // use 'syncfs' or 'sync' 
        if (syncfs(fd) < 0) {
            ERROR("could not commit filesystem cache to disk\n");
            return -1; 
        }

        INFO("wrote %zu characters\n", nchars);
        return nchars;
    }

    return ferror(fp) ? -1 : 0;
}

void sb_reserve(String_Builder *sb, size_t n)
/*
 * Ensures sufficient capacity in a String_Builder to accommodate `n` additional characters.
 *
 * This function guarantees that the String_Builder has enough memory allocated to hold at least
 * `sb->count + n` characters. If the current capacity is insufficient, it extends the buffer 
 * until the capacity meets or exceeds the required size.*
 */
{
    size_t new_count = sb->count + n;

    if (new_count > sb->capacity) {
        size_t new_capacity = (sb->capacity == 0) ? INIT_SB_CAPACITY : 2*sb->capacity;
        for ( ; new_count > new_capacity; new_capacity *= 2);

        sb->items = (char*) realloc(sb->items, new_capacity);
        assert((sb->items != NULL) && "ASSERT: not enough memory!\n");
        sb->capacity = new_capacity;
    } 
}

void sb_append(String_Builder *sb, const char *line, size_t n)
/* Appends a sequence of characters (sized string) to the String_Builder.
 *
 * This function appends the first `n` characters from the provided `line` to
 * the String_Builder}. If `n` exceeds the length of `line`, the behavior
 * is undefined (meaning that the garbage will be copied into String_Builder). 
 * The String_Builder automatically resizes its buffer if necessary 
 * to accommodate the new characters.
 */
{
    size_t new_count = sb->count + n;

    if (new_count > sb->capacity) {
        size_t new_capacity = (sb->capacity == 0) ? INIT_SB_CAPACITY : 2 * sb->capacity;
        for ( ; new_count > new_capacity; new_capacity *= 2);

        sb->items = (char*) realloc(sb->items, new_capacity);
        assert((sb->items != NULL) && "ASSERT: not enough memory!\n");
        sb->capacity = new_capacity;
    } 

    strncpy(sb->items + sb->count, line, n);
    sb->count += n;
}

void sb_append_null(String_Builder *sb) {
    size_t new_count = sb->count + 1;

    if (new_count > sb->capacity) {
        size_t new_capacity = (sb->capacity == 0) ? INIT_SB_CAPACITY : 2 * sb->capacity;
        for ( ; new_count > new_capacity; new_capacity *= 2);

        sb->items = (char*) realloc(sb->items, new_capacity);
        assert((sb->items != NULL) && "ASSERT: not enough memory!\n");
        sb->capacity = new_capacity;
    }

    sb->items[sb->count] = '\0';
    sb->count++; 
}

void sb_reset(String_Builder *sb) 
/* 
 * This function effectively clears the content of the String_Builder by setting its length to zero.
 */
{
    sb->count = 0;
}


void sb_append_cstring(String_Builder *sb, const char *line)
/*
 * This function appends a C-style (null-terminated) string 'line' to the String_Builder's buffer. 
 * If the String_Builder does not have sufficient capacity, its storage is automatically extended 
 * to accommodate the new content. If the String_Builder's capacity is zero, it is first resized 
 * to INIT_SB_CAPACITY bytes before any extension occurs.
 */
{
    size_t n = strlen(line);

    size_t new_count = sb->count + n;
    if (new_count > sb->capacity) {
        size_t new_capacity = (sb->capacity == 0) ? INIT_SB_CAPACITY : 2 * sb->capacity;
        for ( ; new_count > new_capacity; new_capacity *= 2);
        
        sb->items = (char*) realloc(sb->items, new_capacity);
        assert((sb->items != NULL) && "ASSERT: not enough memory!\n");
        sb->capacity = new_capacity;
    }

    strcpy(sb->items + sb->count, line);
    sb->count += n;
}

void sb_append_format(String_Builder *sb, const char *format, ...) 
/* 
 * This function takes a format string and a variable number of arguments, formats them according to the specified format, 
 * and appends the resulting string to the provided String_Builder.  
 * If the String_Builder lacks sufficient capacity, its storage is automatically extended to accommodate the new content. 
 * If the String_Builder's capacity is zero, it is first resized to INIT_SB_CAPACITY bytes before any extension occurs.
 */
{
    va_list args;

    va_start(args, format);
    int needed_length = vsnprintf(NULL, 0, format, args);
    va_end(args);

    if (needed_length < 0) {
        printf("ERROR: formatted string is incorrect\n");
        return;
    }
   
    size_t new_count = sb->count + needed_length + 1; 
    if (new_count > sb->capacity) {
        size_t new_capacity = (sb->capacity == 0) ? INIT_SB_CAPACITY : 2 * sb->capacity;
        for ( ; new_count > new_capacity; new_capacity *= 2);

        sb->items = (char*) realloc(sb->items, new_capacity);
        assert((sb->items != NULL) && "ASSERT: not enough memory!\n");
        sb->capacity = new_capacity;
    }    

    va_start(args, format);
    vsnprintf(sb->items + sb->count, needed_length + 1, format, args);
    va_end(args);

    sb->count += needed_length;    
}

void sb_append_seconds_as_datetime_string(String_Builder *sb, int s)
/*
 * Appends a string representation of a time duration in seconds to a String Builder.
 * The string is formatted as a human-readable datetime string (e.g. "1h 2m 3s"). 
 * TODO: we could also accept the format string for the datetime
 */  
{
    int h = s / 3600;
    s = s - h * 3600;

    int m = s / 60;
    s = s - m * 60;

    if (h > 0) {
        sb_append_format(sb, "%dh %dm %ds", h, m, s);
    } else if (m > 0) {
        sb_append_format(sb, "%dm %ds", m, s);
    } else {
        sb_append_format(sb, "%ds", s);
    }
}

void sb_free(String_Builder *sb)
/*
 * This function releases the memory held by the internal buffer of the String_Builder and resets the fields.
 */
{
    free(sb->items);
    sb->items = NULL;
    sb->count = 0;
    sb->capacity = 0;
}

bool read_correlation_function(const char *filename, String_Builder *sb, CFnc *cf) 
{
    bool result = true;
    bool sb_should_be_freed = false;

    FILE *fp = fopen(filename, "r");
    if (fp == NULL) {
        printf("ERROR: could not open the file '%s': %s\n", filename, strerror(errno));
        return_defer(false); 
    }
 
    if (sb == NULL) {
        sb = (String_Builder*) malloc(sizeof(String_Builder));
        memset(sb, 0, sizeof(String_Builder));
        sb_should_be_freed = true;
    }

    char *line = NULL;
    size_t n = 0;
    ssize_t bytes;

    size_t header_lines = 0;

    while ((bytes = getline(&line, &n, fp)) > 0) {
        n = strlen(line);

        if (line[0] != '#') break;
        
        sb_append(sb, line, n);
    
        free(line);
        line = NULL; 

        header_lines++;
    }

    sb_append_null(sb);

    INFO("Reading correlation function from %s\n", filename);
    INFO("# of lines in header: %zu\n", header_lines);

    // rewind the file pointer by one line because we read forward while reading header
    if (bytes <= 0 || fseek(fp, -(long)bytes, SEEK_CUR) != 0) {
        ERROR("No correlation data in '%s'\n", filename);
        return_defer(false);
    }

    size_t INIT_CAPACITY = 4096;

    cf->t    = (double*) malloc(INIT_CAPACITY * sizeof(double));
    cf->data = (double*) malloc(INIT_CAPACITY * sizeof(double));
    cf->len = 0;
    cf->ntraj = 0;
    cf->capacity = INIT_CAPACITY;
    cf->normalized = true;

    parse_number_of_trajectories_from_header(sb->items, &cf->ntraj);
    parse_temperature_from_header(sb->items, &cf->Temperature);

    size_t lineno = header_lines + 1;
    double vt, vc;

    while (fscanf(fp, "%lf %lf", &vt, &vc) == 2) {
        if (cf->len + 1 > cf->capacity) {
            size_t new_capacity = 2 * cf->capacity;

            cf->t = (double*) realloc(cf->t, new_capacity * sizeof(double));
            assert((cf->t != NULL) && "ASSERT: not enough memory!");
            cf->data = (double*) realloc(cf->data, new_capacity * sizeof(double));
            assert((cf->data != NULL) && "ASSERT: not enough memory!");
            cf->capacity = new_capacity;
        }

        if (isnan(vt)) {
            printf("ERROR: could not parse time value on line %zu!\n", lineno);
            return_defer(false); 
        }

        if (isnan(vc)) {
            printf("ERROR: could not parse correlation function value on line %zu!\n", lineno);
            return_defer(false); 
        }
     
        cf->t[cf->len]    = vt;
        cf->data[cf->len] = vc;
        cf->len++;
        lineno++;
    }
    
    INFO("length of data arrays: %zu\n", cf->len);

defer:
    free(line);
    if (fp) fclose(fp);
    if (sb_should_be_freed) {
        sb_free(sb);
        free(sb);
    }
    return result;
}

bool average_correlation_functions(CFnc *average, CFncs cfncs)
{
    INFO("averaging %zu correlation functions...\n", cfncs.count);
    
    for (size_t i = 0; i < cfncs.count; ++i) {
        CFnc *cf = cfncs.items[i]; 
        
        if (cf->ntraj <= 0) {
            PRINT0("ERROR: # of trajectories for correlation function (%zu) is invalid: %.4e\n", i, cf->ntraj);
            return false; 
        } 
    
        if (i == 0) {
            assert(cf->len > 1);
            assert((cf->t[1] - cf->t[0]) > 0.0);
            assert(cf->Temperature > 0);
            assert(cf->normalized == true); // @todo: this case can be handled separately

            if (average->len < cf->len) {
                average->t        = (double*) realloc(average->t, cf->len*sizeof(double));
                average->data     = (double*) realloc(average->data, cf->len*sizeof(double));
                average->len      = cf->len;
                average->capacity = cf->len;
            }

            memset(average->t,    0.0, average->len*sizeof(double));
            memset(average->data, 0.0, average->len*sizeof(double));

            memcpy(average->t, cf->t, cf->len*sizeof(double));
            for (size_t i = 0; i < cf->len; ++i) {
                average->data[i] += cf->ntraj * cf->data[i]; 
            }

            average->ntraj = cf->ntraj;
            average->len = cf->len;
            average->Temperature = cf->Temperature;
        } else {
            assert(cf->normalized == true); // @todo: this case can be handled separately
                                           
            if (cf->len != average->len) {
                PRINT0("ERROR: expected correlation functions to be of equal length, however cf.len = %zu and expected len = %zu\n", cf->len, average->len);
                return false;
            }
        
            if (fabs(cf->Temperature - average->Temperature) > 1e-10) {
                printf("ERROR: it does not make much sense to average correlation functions with mismatching temperatures...\n");
                printf("Got cf.Temperature = %.2e and expected Temperature = %.2e\n", cf->Temperature, average->Temperature);
                return false;
            }
            
            assert(cf->len > 1); 
            double curr_dt = cf->t[1] - cf->t[0]; 
            double average_dt = average->t[1] - average->t[0];
            if (fabs(average_dt - curr_dt) > 1e-12) {
                printf("ERROR: expected the time step for correlation functions to coincide, however timestep for CF(%zu) = %.3e and expected timestep = %.3e\n",
                        i, curr_dt, average_dt);
                return false;
            }
    
            for (size_t i = 0; i < cf->len; ++i) {
                average->data[i] += cf->ntraj * cf->data[i];
            }

            average->ntraj += cf->ntraj;
        }
    }

    for (size_t i = 0; i < average->len; ++i) {
        average->data[i] /= average->ntraj;
    }
    
    // to indicate to 'save_correlation_function' that correlation function data are already
    // normalized by the appropriate number of trajectories
    average->normalized = true;

    return true;
}


int average_correlation_functions__impl(CFnc *average, int arg_count,  ...)
{
    va_list args;
    va_start(args, arg_count);

    INFO("averaging %d correlation functions...\n", arg_count);

    for (int i = 0; i < arg_count; ++i) {
        CFnc cf = va_arg(args, CFnc);
        
        if (cf.ntraj <= 0) {
            printf("ERROR: # of trajectories for correlation function (%d) is invalid: %.4e\n", i, cf.ntraj);
            return -1; 
        } 
    
        if (i == 0) {
            assert(cf.len > 1);
            assert((cf.t[1] - cf.t[0]) > 0.0);
            assert(cf.Temperature > 0);
            assert(cf.normalized == true); // @todo: this case can be handled separately

            if (average->len < cf.len) {
                average->t        = (double*) realloc(average->t, cf.len * sizeof(double));
                average->data     = (double*) realloc(average->data, cf.len * sizeof(double));
                average->len      = cf.len;
                average->capacity = cf.len;
            }

            memset(average->t,    0.0, average->len * sizeof(double));
            memset(average->data, 0.0, average->len * sizeof(double));

            memcpy(average->t, cf.t, cf.len * sizeof(double));
            for (size_t i = 0; i < cf.len; ++i) {
                average->data[i] += cf.ntraj * cf.data[i]; 
            }

            average->ntraj = cf.ntraj;
            average->len = cf.len;
            average->Temperature = cf.Temperature;
        } else {
            if (cf.len != average->len) {
                printf("ERROR: expected correlation functions to be of equal length, however cf.len = %zu and expected len = %zu\n", cf.len, average->len);
                return -1;
            }
        
            if (fabs(cf.Temperature - average->Temperature) > 1e-10) {
                printf("ERROR: it does not make much sense to average correlation functions with mismatching temperatures...\n");
                printf("Got cf.Temperature = %.2e and expected Temperature = %.2e\n", cf.Temperature, average->Temperature);
                return -1;
            }
            
            assert(cf.len > 1); 
            double curr_dt = cf.t[1] - cf.t[0]; 
            double average_dt = average->t[1] - average->t[0];
            if (fabs(average_dt - curr_dt) > 1e-12) {
                printf("ERROR: expected the time step for correlation functions to coincide, however timestep(1) = %.3e and expected timestep = %.3e\n",
                        curr_dt, average_dt);
                return -1;
            }
    
            for (size_t i = 0; i < cf.len; ++i) {
                average->data[i] += cf.ntraj * cf.data[i];
            }

            average->ntraj += cf.ntraj;
        }
    }

    for (size_t i = 0; i < average->len; ++i) {
        average->data[i] /= average->ntraj;
    }
    
    // to indicate to 'save_correlation_function' that correlation function data are already
    // normalized by the appropriate number of trajectories
    average->normalized = true;

    va_end(args);

    return 0;
}

bool read_spectral_function(const char *filename, String_Builder *sb, SFnc *sf) 
{
    bool result = true;
    bool sb_should_be_freed = false;

    FILE *fp = fopen(filename, "r");
    if (fp == NULL) {
        ERROR("could not open the file '%s': %s\n", filename, strerror(errno));
        return_defer(false); 
    }
 
    if (sb == NULL) {
        sb = (String_Builder*) malloc(sizeof(String_Builder));
        memset(sb, 0, sizeof(String_Builder));
        sb_should_be_freed = true;
    }

    char* line = NULL;
    size_t n;

    size_t header_lines = 0;

    while (getline(&line, &n, fp) > 0) {
        n = strlen(line);

        if (line[0] != '#') break;

        sb_append(sb, line, n);

        free(line);
        line = NULL; 

        header_lines++;
    }

    sb_append_null(sb);

    INFO("Reading spectral function from %s\n", filename);
    INFO("# of lines in header: %zu\n", header_lines);

    // rewind the file pointer by one line because we read forward while reading header 
    long pos = ftell(fp);
    fseek(fp, pos - strlen(line), SEEK_SET);

    size_t INIT_CAPACITY = 4096;

    sf->nu   = (double*) realloc(sf->nu, INIT_CAPACITY * sizeof(double));
    sf->data = (double*) realloc(sf->data, INIT_CAPACITY * sizeof(double));
    sf->len = 0;
    sf->ntraj = 0;
    sf->capacity = INIT_CAPACITY;
    sf->normalized = true;

    parse_number_of_trajectories_from_header(sb->items, &sf->ntraj);
    parse_temperature_from_header(sb->items, &sf->Temperature);

    size_t lineno = header_lines + 1;
    double vnu, vsf;

    while (fscanf(fp, "%lf %lf", &vnu, &vsf) == 2) {
        if (sf->len + 1 > sf->capacity) {
            size_t new_capacity = 2 * sf->capacity;

            sf->nu = (double*) realloc(sf->nu, new_capacity * sizeof(double));
            assert((sf->nu != NULL) && "ASSERT: not enough memory!");
            sf->data = (double*) realloc(sf->data, new_capacity * sizeof(double));
            assert((sf->data != NULL) && "ASSERT: not enough memory!");
            sf->capacity = new_capacity;
        }

        if (isnan(vnu)) {
            ERROR("could not parse frequency value on line %zu\n", lineno);
            return_defer(false); 
        }

        if (isnan(vsf)) {
            ERROR("could not parse spectral function value on line %zu\n", lineno);
            return_defer(false); 
        }
     
        sf->nu[sf->len] = vnu;
        sf->data[sf->len] = vsf;
        sf->len++;
        lineno++;
    }
    
    INFO("length of data arrays: %zu\n", sf->len);

defer:
    if (fp) fclose(fp);
    if (sb_should_be_freed) {
        sb_free(sb);
        free(sb);
    }
    return result;
}

bool parse_temperature_from_header(const char *header, double *Temperature) 
{
    regex_t regex = {0};
    bool result = true;

    const char *pattern = "# TEMPERATURE: ([0-9]+\\.[0-9]+)";
    if (regcomp(&regex, pattern, REG_EXTENDED) > 0) {
        ERROR("could not compile regex with pattern '%s': %s\n", pattern, strerror(errno));
        return_defer(false); 
    }

    regmatch_t matches[2];
    int ret = regexec(&regex, header, 2, matches, 0);
    if (ret == 0) {
        // the zeroth element of 'matches' is the whole string '# AVERAGE OVER ...', so we skip it
        int start = matches[1].rm_so; // Start position of the match
        int end = matches[1].rm_eo;   // End position of the match
        int len = end - start;

        char matched_string[len + 1];
        strncpy(matched_string, header + start, len);
        matched_string[len] = '\0';

        *Temperature = strtod(matched_string, NULL);
        INFO("captured temperature: %lf\n", *Temperature);
        return_defer(true);

    } else if (ret == REG_NOMATCH) {
        WARNING("no match found for pattern '%s' in header\n", pattern);
        return_defer(false);

    } else {
        char error[256];
        regerror(ret, &regex, error, sizeof(error));
        ERROR("regex match failed: %s\n", error);
        return_defer(false); 
    }
defer:
    regfree(&regex);
    return result;
}

bool parse_number_of_trajectories_from_header(const char *header, double *ntraj)
{
    regex_t regex = {0};
    bool result = true;

    const char *pattern = "# AVERAGE OVER ([0-9]+\\.[0-9]+) TRAJECTORIES";
    if (regcomp(&regex, pattern, REG_EXTENDED) > 0) {
        ERROR("could not compile regex with pattern '%s': %s\n", pattern, strerror(errno));
        return_defer(false); 
    }

    regmatch_t matches[2];
    int ret = regexec(&regex, header, 2, matches, 0);
    if (ret == 0) {
        // the zeroth element of 'matches' is the whole string '# AVERAGE OVER ...', so we skip it
        int start = matches[1].rm_so; // Start position of the match
        int end = matches[1].rm_eo;   // End position of the match
        int len = end - start;

        char matched_string[len + 1];
        strncpy(matched_string, header + start, len);
        matched_string[len] = '\0';

        *ntraj = strtod(matched_string, NULL);
        INFO("captured number of trajectories: %lf\n", *ntraj);
        return_defer(true);

    } else if (ret == REG_NOMATCH) {
        WARNING("no match found for pattern '%s' in header\n", pattern);
        return_defer(false);

    } else {
        char error[256];
        regerror(ret, &regex, error, sizeof(error));
        ERROR("regex match failed: %s\n", error);
        return_defer(false); 
    }

defer:
    regfree(&regex);
    return result;
}

bool read_spectrum(const char *filename, String_Builder *sb, Spectrum *sp)
{
    bool result = true;
    bool sb_should_be_freed = false;
    
    FILE *fp = fopen(filename, "r");
    if (fp == NULL) {
        ERROR("could not open the file '%s': %s\n", filename, strerror(errno));
        return_defer(false); 
    }
 
    if (sb == NULL) {
        sb = (String_Builder*) malloc(sizeof(String_Builder));
        memset(sb, 0, sizeof(String_Builder));
        sb_should_be_freed = true;
    }
    
    char* line = NULL;
    size_t n;

    size_t header_lines = 0;

    while (getline(&line, &n, fp) > 0) {
        n = strlen(line);

        if (line[0] != '#') break;
        
        sb_append(sb, line, n);
    
        free(line);
        line = NULL; 

        header_lines++;
    }

    sb_append_null(sb);
    
    INFO("Reading spectrum from %s\n", filename);
    INFO("# of lines in header: %zu\n", header_lines);

    // rewind the file pointer by one line because we read forward while reading header 
    long pos = ftell(fp);
    fseek(fp, pos - strlen(line), SEEK_SET);
    
    size_t INIT_CAPACITY = 4096;
    
    sp->nu   = (double*) realloc(sp->nu, INIT_CAPACITY * sizeof(double));
    sp->data = (double*) realloc(sp->data, INIT_CAPACITY * sizeof(double));
    sp->len = 0;
    sp->ntraj = 0;
    sp->capacity = INIT_CAPACITY;
    sp->normalized = true;

    parse_number_of_trajectories_from_header(sb->items, &sp->ntraj);
    parse_temperature_from_header(sb->items, &sp->Temperature);

    size_t lineno = header_lines + 1;
    double vnu, vsp;

    while (fscanf(fp, "%lf %lf", &vnu, &vsp) == 2) {
        if (sp->len + 1 > sp->capacity) {
            size_t new_capacity = 2 * sp->capacity;

            sp->nu = (double*) realloc(sp->nu, new_capacity*sizeof(double));
            assert((sp->nu != NULL) && "ASSERT: not enough memory!");
            sp->data = (double*) realloc(sp->data, new_capacity*sizeof(double));
            assert((sp->data != NULL) && "ASSERT: not enough memory!");
            sp->capacity = new_capacity; 
        }

        if (isnan(vnu)) {
            ERROR("%s:%zu: could not parse frequency value\n", filename, lineno);
            return_defer(false); 
        }

        if (isnan(vsp)) {
            ERROR("%s:%zu: could not parse spectrum value\n", filename, lineno);
            return_defer(false);
        }

        sp->nu[sp->len] = vnu;
        sp->data[sp->len] = vsp;
        sp->len++;
        lineno++;
    }

defer:
    if (fp) fclose(fp);
    if (sb_should_be_freed) {
        sb_free(sb);
        free(sb);
    }
    return result;
}


bool writetxt(const char *filename, double *x, double *y, size_t len, const char *header) 
{
    bool result = true;

    FILE *fp = file_open_output(filename, "wb");
    if (fp == NULL) {
        PRINT0("ERROR: could not open the file '%s': %s\n", filename, strerror(errno));
        return_defer(false); 
    }

    size_t nchars = 0;
    if (header != NULL) {
        const size_t length = strlen(header);
        if (fwrite(header, 1, length, fp) != length) return_defer(false);
        nchars += length;
    }

    for (size_t i = 0; i < len; ++i) {
        const int written = fprintf(fp, "%.3f %.10e\n", x[i], y[i]);
        if (written < 0) return_defer(false);
        nchars += (size_t)written;
    }

    if (fflush(fp) != 0) return_defer(false);

    int fd = fileno(fp); 
    if (syncfs(fd) < 0) {
        PRINT0("ERROR: could not commit filesystem cache to disk\n");
        return_defer(false); 
    }

    INFO("wrote %zu characters to '%s'\n", nchars, filename);

defer:
    if (fp && fclose(fp) != 0) result = false;
    return result;
}

double analytic_full_partition_function_by_V(MoleculeSystem *ms, double Temperature)
{
    double pf_analytic = 0.0;
   // printf("MONOMER TYPES TEST %d %d",ms->m1.t, ROTOR);
   // printf("MONOMER TYPES TEST %d %d",ms->m2.t, LINEAR_MOLECULE);

    if ((ms->m1.t == ATOM) && (ms->m2.t == ATOM)) {
        pf_analytic = pow(2.0*M_PI*ms->mu*Temperature/kBinv_Hartree, 1.5);
    } else if ((ms->m1.t == LINEAR_MOLECULE) && (ms->m2.t == ATOM)) {
        pf_analytic = 4.0*M_PI * pow(2.0*M_PI*Temperature/kBinv_Hartree, 2.5) * pow(ms->mu, 1.5) * ms->m1.II[0];
    } else if ((ms->m1.t == LINEAR_MOLECULE_REQ_HALFINTEGER) && (ms->m2.t == ATOM)) {
        pf_analytic = 4.0*M_PI * pow(2.0*M_PI*Temperature/kBinv_Hartree, 2.5) * pow(ms->mu, 1.5) * ms->m1.II[0];
    } else if ((ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER) && (ms->m2.t == ATOM)) {
        pf_analytic = 4.0*M_PI * pow(2.0*M_PI*Temperature/kBinv_Hartree, 2.5) * pow(ms->mu, 1.5) * ms->m1.II[0];
    } else if ((ms->m1.t == ROTOR) && (ms->m2.t == ATOM)) {
        pf_analytic = 8.0*M_PI*M_PI * pow(2.0*M_PI*Temperature/kBinv_Hartree, 3.0) * pow(ms->mu, 1.5) * sqrt(ms->m1.II[0]*ms->m1.II[1]*ms->m1.II[2]);
    } else if ((ms->m1.t == ROTOR) && (ms->m2.t == LINEAR_MOLECULE)) {
        pf_analytic = 32.0*M_PI*M_PI*M_PI * pow(2.0*M_PI*Temperature/kBinv_Hartree, 4.0) * pow(ms->mu, 1.5) * sqrt(ms->m1.II[0]*ms->m1.II[1]*ms->m1.II[2]) * ms->m2.II[0];
    } else if ((ms->m1.t == ROTOR) && (ms->m2.t == ROTOR)) {
        pf_analytic = 64.0*M_PI*M_PI*M_PI*M_PI * pow(2.0*M_PI*Temperature/kBinv_Hartree, 4.5) * pow(ms->mu, 1.5) * sqrt(ms->m1.II[0]*ms->m1.II[1]*ms->m1.II[2]) * sqrt(ms->m2.II[0]*ms->m2.II[1]*ms->m2.II[2]); 
 
    } else {
        TODO("analytic_full_partition_function_by_V");  
    }

    return pf_analytic;
}

/*
 * Compares the inertia tensors of two monomers. The values are read from the config file, so for
 * two entries of the same species they are normally written out identically; the tolerance only
 * guards against differences in the last digits.
 */
static bool inertia_tensors_match(Monomer *m1, Monomer *m2)
{
    const double rtol = 1e-6;

    for (size_t i = 0; i < 3; ++i) {
        double scale = fmax(fabs(m1->II[i]), fabs(m2->II[i]));
        if (scale == 0.0) continue;
        if (fabs(m1->II[i] - m2->II[i]) > rtol*scale) return false;
    }

    return true;
}

/*
 * Infers whether the two monomers are the same species from their types and inertia tensors.
 *
 * The types are compared modulo `MODULO_BASE`, which strips the requantization scheme and leaves
 * the kind of the monomer. Requantization is a choice of how the dynamics is treated rather than a
 * property of the species, so e.g. ROTOR and ROTOR_REQUANTIZED_ROTATION with equal inertia tensors
 * describe the same molecule and are reported as identical.
 *
 * A pair of atoms is reported as distinct: the only way two atoms could be identical is a
 * homonuclear pair, which has no induced dipole and hence no collision-induced absorption to
 * compute in the first place.
 */
bool detect_identical_monomers(Monomer *m1, Monomer *m2)
{
    int kind1 = m1->t % MODULO_BASE;
    int kind2 = m2->t % MODULO_BASE;

    if (kind1 != kind2) return false;
    if (kind1 == (ATOM % MODULO_BASE)) return false;

    return inertia_tensors_match(m1, m2);
}

/*
 * Establishes the final values of `params->identical_monomers` and `params->pair_symmetry_factor`,
 * preferring the value given in the config file over the inferred one and reporting both.
 */
void resolve_identical_monomers(Monomer *m1, Monomer *m2, CalcParams *params)
{
    bool inferred = detect_identical_monomers(m1, m2);

    PRINT0("Monomers are %s based on their types (%s, %s) and inertia tensors\n",
           inferred ? "inferred to be IDENTICAL" : "inferred to be DISTINCT",
           display_monomer_type(m1->t), display_monomer_type(m2->t));

    if (params->identical_monomers_setting == IDENTICAL_MONOMERS_UNSET) {
        params->identical_monomers = inferred;
    } else {
        bool requested = (params->identical_monomers_setting == IDENTICAL_MONOMERS_YES);

        if (requested != inferred) {
            WARNING("IDENTICAL_MONOMERS is set to %s in the configuration file, which contradicts "
                    "the inferred value (%s). Proceeding with the value provided by the user.\n",
                    requested ? "true" : "false", inferred ? "true" : "false");
        }

        params->identical_monomers = requested;
    }

    /*
     * For a gas of identical molecules the number of distinct pairs is N^2/2 rather than N1*N2,
     * so the correlation function, spectral function and spectral moments all pick up a factor
     * of 1/2.
     */
    params->pair_symmetry_factor = params->identical_monomers ? 0.5 : 1.0;

    PRINT0("Treating the monomers as %s: quantities normalized per density squared "
           "carry a symmetry factor of %.1f\n\n",
           params->identical_monomers ? "IDENTICAL" : "DISTINCT", params->pair_symmetry_factor);
}

gsl_histogram* gsl_histogram_extend_right(gsl_histogram* h, size_t add_bins)
{
    size_t nbins = h->n;
    
    double xmin = h->range[0];
    double xmax = h->range[nbins];
    double dx = h->range[1] - h->range[0];
    
    double new_xmax = xmax + add_bins*dx; 
    
    gsl_histogram *new_h = gsl_histogram_alloc(nbins + add_bins);
    gsl_histogram_set_ranges_uniform(new_h, xmin, new_xmax);
        
    size_t nc = 0; // cursor over the new histogram
    for (size_t i = 0; i < nbins; ++i) {
        new_h->bin[nc++] = gsl_histogram_get(h, i); 
    }

    gsl_histogram_free(h);

    return new_h;
}

/** @brief Include a finite angular momentum magnitude in the running counts, in hbar. */
void flux_record_angular_momentum(gsl_histogram **histogram, double magnitude) {
    if (!*histogram || !isfinite(magnitude)) return;

    const gsl_histogram *current = *histogram;
    const double maximum = current->range[current->n];
    if (magnitude >= maximum) {
        const double width = current->range[1] - current->range[0];
        const double additional = floor((magnitude - maximum) / width) + 5.;
        if (!(additional <= (double)INT_MAX - current->n))
            hawaii_fatal("Angular momentum histogram exceeds the MPI count limit");
        *histogram = gsl_histogram_extend_right(*histogram, (size_t)additional);
    }
    if (gsl_histogram_increment(*histogram, magnitude) != GSL_SUCCESS)
        hawaii_fatal("Cannot count angular momentum %.12g in histogram", magnitude);
}

void free_cfnc(CFnc cf) {
    free(cf.t);
    free(cf.data);
}

void free_cfnc_array(CFncArray ca) { 
    free(ca.t);
    
    for (size_t i = 0; i < ca.ntemp; ++i) {
        free(ca.data[i]);
    }
    
    free(ca.data);
    free(ca.nstar);
}

void free_sfnc(SFnc sf) {
    free(sf.nu);
    free(sf.data);
}

void free_spectrum(Spectrum sp) {
    free(sp.nu);
    free(sp.data);
}

WingParams INIT_WP = {
  .A = 0.1, 
  .B = 0.1, 
  .C = 1.0,
};

double wingmodel(WingParams *wp, double t) {
    return wp->C + wp->A / (1.0 + wp->B * wp->B * t * t);
}

double wingmodel_image(WingParams *wp, double nu) {
    //printf("exp_arg = %.5e\n",1.0/wp->B);
    return wp->A/(2.0*wp->B) * exp(-nu/wp->B);
}

int wingmodel_f(const gsl_vector* x, void* data, gsl_vector* f)
/*
 * [input]  x    : parameters
 * [input]  data : CF
 * [output] f    : Yi - yi = difference between model and CF values
 *
 * MODEL: Lorentzian function shifted upwards by constant: f = c + a /(1 + b^2 x^2)
 * https://mathworld.wolfram.com/LorentzianFunction.html 
 */ 
{
    WingData *wd = (WingData*) data; 
    size_t n  = wd->n;
    double* t = wd->t;
    double* y = wd->y;

    double A = gsl_vector_get(x, 0);
    double B = gsl_vector_get(x, 1);
    double C = gsl_vector_get(x, 2);

    for (size_t k = 0; k < n; ++k) {
        double Yk = C + A / (1.0 + B * B * t[k] * t[k]);
        gsl_vector_set(f, k, Yk - y[k]);
    }

    return GSL_SUCCESS;
}

int wingmodel_df(const gsl_vector* x, void* data, gsl_matrix * J)
/*
 * [input]  x    : parameters
 * [input]  data : CF
 * [output] J    : Jacobian matrix J(i, j) = dfi / dxj
 *                 where fi = (Yi - yi) -- difference between model and CF values
 *                       and the xj are the parameters  
 *
 * MODEL: Lorentzian function shifted upwards by constant: f = c + a /(1 + b^2 x^2)
 * https://mathworld.wolfram.com/LorentzianFunction.html 
 */ 
{
    size_t n = ((WingData*) data)->n;
    double* t = ((WingData*) data)->t;

    double A = gsl_vector_get(x, 0);
    double B = gsl_vector_get(x, 1);

    for (size_t k = 0; k < n; ++k) {
        gsl_matrix_set(J, k, 0,  1.0 / (1.0 + B * B * t[k] * t[k]));
        gsl_matrix_set(J, k, 1, -2.0 * A * B * t[k] * t[k] / (B * B * t[k] * t[k] + 1) / (B * B * t[k] * t[k] + 1));
        gsl_matrix_set(J, k, 2,  1.0);
    }

    return GSL_SUCCESS;
}

void gsl_multifit_callback(const size_t iter, void* params, const gsl_multifit_nlinear_workspace* w)
{
    UNUSED(params);

    gsl_vector* f = gsl_multifit_nlinear_residual(w);
    gsl_vector* x = gsl_multifit_nlinear_position(w);
    double rcond;

    // compute reciprocal condition number of J(x) 
    gsl_multifit_nlinear_rcond(&rcond, w);

    fprintf(stdout, "    [callback] LM iter %2zu: A = %.12f, B = %.12f, C = %.4f, cond(J) = %8.4f, |f(x)| = %.4f\n",
            iter, gsl_vector_get(x, 0), gsl_vector_get(x, 1), gsl_vector_get(x, 2), 1.0 / rcond, gsl_blas_dnrm2(f));
}

void gsl_nonlinear_opt(size_t n, double* x, double* y, WingParams *wing_params)
/*
 * fit wing model to [x, y] data using the Levenberg-Marquardt method
 *
 * based on example from
 * https://www.gnu.org/software/gsl/doc/html/nls.html 
 *
 * WingParams = {A, B, C} : initial parameters provided to LM method
 *                          optimized parameters are written back into array 
 *
 */
{
#define nparams 3 
    // printf("n = %zu\n", n);

    WingData d = {
        .n = n, 
        .t = x, 
        .y = y,
    };

    const gsl_multifit_nlinear_type* T = gsl_multifit_nlinear_trust;

    gsl_multifit_nlinear_fdf fdf;
    fdf.f      = wingmodel_f;
    fdf.df     = wingmodel_df; // set to NULL for finite-difference Jacobian
    fdf.fvv    = NULL; // not using geodesic acceleration
    fdf.n      = n;
    fdf.p      = nparams;
    fdf.params = (void*) &d;
    
    gsl_multifit_nlinear_parameters fdf_params = gsl_multifit_nlinear_default_parameters();
    gsl_multifit_nlinear_workspace* w = gsl_multifit_nlinear_alloc(T, &fdf_params, n, nparams);
    
    double *weights = malloc(n * sizeof(double));
    for (size_t i = 0; i < n; ++i) { 
        weights[i] = 1.0;
    }

    double _wp[nparams] = {wing_params->A, wing_params->B, wing_params->C};
    gsl_vector_view wp = gsl_vector_view_array(_wp, nparams);

    gsl_vector_view wts = gsl_vector_view_array(weights, n);
    gsl_multifit_nlinear_winit(&wp.vector, &wts.vector, &fdf, w); // initialize solver with starting point and weights

    // compute initial cost function
    gsl_vector* f = gsl_multifit_nlinear_residual(w);

    double chisq0;
    gsl_blas_ddot(f, f, &chisq0);

    int status, info;

    const double xtol = 1e-8;
    const double gtol = 1e-8;
    const double ftol = 1e-8;

    const size_t niter_max = 100;
    status = gsl_multifit_nlinear_driver(niter_max, xtol, gtol, ftol, gsl_multifit_callback, NULL, &info, w);

    // covariance of best fit parameters
    gsl_matrix* J = gsl_multifit_nlinear_jac(w);
    gsl_matrix* covar = gsl_matrix_alloc(3, 3);
    gsl_multifit_nlinear_covar(J, 0.0, covar);

    double chisq;
    gsl_blas_ddot(f, f, &chisq); // final cost

    PRINT0("    summary from method '%s/%s'\n", gsl_multifit_nlinear_name(w), gsl_multifit_nlinear_trs_name(w));
    PRINT0("    number of iterations: %zu\n", gsl_multifit_nlinear_niter(w));
    PRINT0("    function evaluations: %zu\n", fdf.nevalf);
    PRINT0("    Jacobian evaluations: %zu\n", fdf.nevaldf);
    PRINT0("    reason for stopping: %s\n", (info == 1) ? "small step size" : "small gradient");
    PRINT0("    initial |f(x)| = %f\n", sqrt(chisq0));
    PRINT0("    final   |f(x)| = %f\n", sqrt(chisq));

    double dof = n - nparams;
    double c = fmax(1.0, sqrt(chisq / dof));
    (void) c;

    // negative value of B does not make much sense
    wing_params->A = gsl_vector_get(w->x, 0);
    wing_params->B = fabs(gsl_vector_get(w->x, 1));
    wing_params->C = gsl_vector_get(w->x, 2);

    PRINT0("chisq / dof = %g\n", chisq / dof);
    //fprintf(stderr, "A = %.10f +/- %.10f\n", wing_params->A, c * sqrt(gsl_matrix_get(covar, 0, 0)));
    //fprintf(stderr, "B = %.10f +/- %.10f\n", wing_params->B, c * sqrt(gsl_matrix_get(covar, 1, 1)));
    //fprintf(stderr, "C = %.10f +/- %.10f\n", wing_params->C, c * sqrt(gsl_matrix_get(covar, 2, 2)));

    PRINT0("optimization status = %s\n", gsl_strerror(status));

    gsl_multifit_nlinear_free(w);
    gsl_matrix_free(covar);

    free(weights);

#undef nparams 
}

WingParams fit_baseline(CFnc *cf, size_t EXT_RANGE_MIN)
// EXT_RANGE_MIN :: leftmost value of `tail` range to fit the parameters of the baseline function

// See paper "Simulation of collision-induced absorption spectra based on classical trajectories and
// ab initio potential and induced dipole surfaces. II. CO2-Ar rototranslational band including true 
// dimer contribution"
//
// we rely on the specific structure of the correlation function (see Fig. 7)
// specifically, we expect it to have a secondary maximum from which it decays to some POSITIVE constant
{
    double CFmin  = FLT_MAX; 
    double CFmax  = FLT_MIN; 

    // auxiliary variable to detect that we traversed the first minimum of the CF
    bool wasnegative = false;

    // secondary maximum: its time coordinate [max2time] and CF value [CFmax2]
    double max2time = 0.0; 
    double CFmax2 = FLT_MIN; 

    for (size_t k = 0; k < cf->len; ++k) {
        if (cf->data[k] > CFmax) CFmax = cf->data[k];
        if (cf->data[k] < CFmin) CFmin = cf->data[k];

        if (cf->data[k] < 0.0) wasnegative = true;
        if (wasnegative && (cf->data[k] > CFmax2)) { CFmax2 = cf->data[k]; max2time = cf->t[k]; }
    } 

    INFO("CFmin    = %.10e\n", CFmin); 
    INFO("CFmax    = %.10e\n", CFmax);
    INFO("max2time = %.10e\n", max2time); 
    INFO("CFmax2   = %.10e\n", CFmax2);

    assert(cf->len > EXT_RANGE_MIN);
    
    size_t itotal = cf->len - EXT_RANGE_MIN + 1;
    double *xdat2 = (double*) malloc(itotal * sizeof(double));
    double *ydat2 = (double*) malloc(itotal * sizeof(double));
   
    // selecting values of `wing tail` and also scaling them  
    for (size_t k = EXT_RANGE_MIN, ind = 0; k < cf->len; ++k, ++ind) {
        xdat2[ind] = cf->t[k] / max2time;
        ydat2[ind] = cf->data[k] / CFmax2;
    }

    WingParams wp = {
        .A = INIT_WP.A, 
        .B = INIT_WP.B, 
        .C = fmax(ydat2[itotal-1], INIT_WP.C)
    }; 
    
    INFO("Initial parameter values: %.5e %.5e %.5e\n", wp.A, wp.B, wp.C);

    gsl_nonlinear_opt(itotal, xdat2, ydat2, &wp);

    if (wp.C < 0) {
        WARNING("!!! WingParams.C is negative! Deal with it. Continuing...\n\n");
    }
    
    INFO("Optimized parameters (before descaling):\n");
    PRINT0("  A = %.6e, B = %.6e, C = %.6e\n", wp.A, wp.B, wp.C);

    // descale parameters after optimization
    wp.A = wp.A * CFmax2;
    wp.B = wp.B / max2time;
    wp.C = wp.C * CFmax2;
    
    INFO("Optimized parameters (after descaling):\n");
    PRINT0("  A = %.6e, B = %.6e, C = %.6e\n", wp.A, wp.B, wp.C);

    free(xdat2);
    free(ydat2);

    return wp; 
}


void kaiser_apodization(Array a, double sampling_time)
/*
 * Python code to compare apodization windows:
 *
 * \python3
 * import numpy as np
 * import matplotlib.pyplot as plt
 * from scipy.special import i0
 * 
 * def blackman_apodization(t): return 0.42 + 0.5 * np.cos(np.pi * t) + 2.0/25.0 * np.cos(2 * np.pi * t)
 * 
 * def connes_apodization(t): return (1.0 - t**2)**2
 * 
 * def kaiser_apodization(t, beta=10.0):
 *     i0_beta = i0(beta)
 *     argument = beta * np.sqrt(1.0 - t * t)
 *     return i0(argument) / i0_beta
 * 
 * if __name__ == "__main__":
 *     N = 100
 *     sampling_time = 0.01
 *     data = np.arange(N) * sampling_time
 * 
 *     blackman = blackman_apodization(data)
 *     connes = connes_apodization(data)
 *     kaiser = kaiser_apodization(data)
 * 
 *     plt.figure(figsize=(12, 8))
 * 
 *     plt.plot(data, blackman, color='k')
 *     plt.plot(data, connes, color='r')
 *     plt.plot(data, kaiser, color='g')
 * 
 *     plt.show()
 *
 */  
{
    // TODO: hardcoded parameter just for testing purposes 
    double beta = 10.0;

    double tmax = sampling_time * (a.n - 1);
    
    double i0_beta = gsl_sf_bessel_I0(beta); 

    for (size_t i = 0; i < a.n; ++i) {
        double tcurr = sampling_time * i;
        double arg = beta * sqrt(1.0 - tcurr/tmax * tcurr/tmax);

        double factor = gsl_sf_bessel_I0(arg) / i0_beta;        
        a.data[i] *= factor;
    }
}

void blackman_apodization(Array a, double sampling_time)
{
    double tmax = sampling_time * a.n;

    for (size_t i = 0; i < a.n; ++i) {
        double tcurr = sampling_time * i;
        double factor = 0.42 + 0.5 * cos(M_PI * tcurr/tmax) + 2.0/25.0 * cos(2.0 * M_PI * tcurr/tmax);
        a.data[i] *= factor; 
    }
}

void connes_apodization(Array a, double sampling_time) 
{
    double tmax = sampling_time * a.n;

    for (size_t i = 0; i < a.n; ++i) {
        double tcurr = sampling_time * i;
        double factor = (1.0 - (tcurr/tmax)*(tcurr/tmax)) * (1.0 - (tcurr/tmax)*(tcurr/tmax));
        a.data[i] *= factor;
    } 
}

double *dct(double *v, size_t len)
/*
 * Implements the Fast Discrete Cosine Transform using the trick of Makhoul (2N + half-sample shift) and FFT, also known as DCT-II. 
 * A new vector with result is allocated and returned. 
 *
 * See original paper:
 * https://ieeexplore.ieee.org/document/1163351  
 * http://eelinux.ee.usm.maine.edu/courses/ele486/docs/makhoul.fastDCT.pdf
 *
 * [a, b, c, d] becomes [a, b, c, d, d, c, b, a]. Take the FFT of that to get [A, B, C, D, 0, D*, C*, B*], then throw away everything but [A, B, C, D] 
 * and make a half-sample shift to get the DCT.

 * Analogous Python code: 
 * import numpy as np
 * import scipy as sp
 *
 * N = 4
 * v = np.array([1.0, 2.0, 3.0, 4.0])
 * f = sp.fft.dct(v)
 *
 * v_mkh = np.zeros(2*N)
 * v_mkh[:N] = v
 * v_mkh[N:] = v[::-1]
 *
 * f_mkh = np.fft.fft(v_mkh)[:N]

 * ce = np.array([np.exp(-1j * np.pi * k / (2.0 * N)) for k in range(N)])
 * f_mkh = (f_mkh * ce).real
 * print(np.allclose(f_mkh, f))
 */
{
    assert(is_power_of_two(len) && "Length of the input array should be a power of 2");

    double *hcx = malloc(2*len * sizeof(double));
    memcpy(hcx, v, len*sizeof(double));
    for (size_t i = 0; i < len; ++i) {
        hcx[len + i] = v[len - 1 - i];
    }

    // performs in-place radix-2 FFT
    // the output is a half-complex sequence (hcx) 
    // See for details: https://www.gnu.org/software/gsl/doc/html/fft.html#c.gsl_fft_halfcomplex_radix2_unpack 
    gsl_fft_real_radix2_transform(&hcx[0], 1, 2*len);
    
    double *v_dct = malloc(len * sizeof(double));

    v_dct[0] = hcx[0];

    for (size_t i = 1; i < len; ++i) {
        double complex cx = (hcx[i] + I*hcx[2*len - i]) * cexp(-I * M_PI * i / (2.0 * len));
        v_dct[i] = creal(cx); 
        
        if (isnan(v_dct[i])) {
            printf("ERROR: dct: the value calculated at i = %zu is NaN! Check the provided array\n", i);
            exit(1);
        }
    }
   
    free(hcx);

    return v_dct; 
}

#define REAL(z, i) ((z)[2*(i)])
#define IMAG(z, i) ((z)[2*(i) + 1])

double *idct(double *v, size_t len)
/*
 * Implements the Inverse Fast Discrete Cosine Transform using the trick of Makhoul (2N + half-sample shift) and IFFT.
 *  A new vector with result is allocated and returned.  
 *
 * See original paper:
 * https://ieeexplore.ieee.org/document/1163351  
 * http://eelinux.ee.usm.maine.edu/courses/ele486/docs/makhoul.fastDCT.pdf 
 * 
 * The packing of input array for IFFT procedure is more clearly demonstrated by the following Python code: 
 * import numpy as np
 * import scipy as sp

 * N = 4
 * v = np.array([1.0, 2.0, 3.0, 4.0])
 * f = sp.fft.dct(v)
 *
 * f_mkh = np.zeros(2*N).astype(complex)
 * f_mkh[:N] = f 
 * f_mkh[N] = 0.0
 * f_mkh[N + 1:] = -f[1:][::-1]

 * ce = np.array([np.exp(1j * np.pi * k / (2.0 * N)) for k in range(2 * N)])
 * f_mkh = f_mkh * ce
 * v_mkh = np.fft.ifft(f_mkh).real[:N]
 * print(np.allclose(v, v_mkh))
 */
{
    assert(is_power_of_two(len) && "Length of the input array should be a power of 2"); 
  
    double *packed_v_mkh = (double*) malloc(4*len * sizeof(double)); 
    memset(packed_v_mkh, 0, 4*len*sizeof(double));

    double complex cx;

    for (size_t k = 0; k < len; ++k) {
        cx = v[k] * cexp(I * M_PI * (double)k / (2.0 * len)) / (2.0 * len);

        if (isnan(creal(cx)) || isnan(cimag(cx))) {
            printf("ERROR: idct: the value calculated at k = %zu is NaN! Check the provided array\n", k);
            exit(1);
        }

        REAL(packed_v_mkh, k) = creal(cx); 
        IMAG(packed_v_mkh, k) = cimag(cx);
    }
     
    for (size_t k = len + 1; k < 2 * len; ++k) {
        size_t i = 2*len - k;
        cx = -v[i] * cexp(I * M_PI * (double)k / (2.0 * len)) / (2.0 * len); 
        REAL(packed_v_mkh, k) = creal(cx); 
        IMAG(packed_v_mkh, k) = cimag(cx); 
        
        if (isnan(creal(cx)) || isnan(cimag(cx))) {
            printf("ERROR: idct: the value calculated at k = %zu is NaN! Check the provided array\n", k);
            exit(1);
        }
    }

    // Note:
    // the length of array passed to gsl_fft_complex_radix2... is equal to number of `complex numbers` in it = 2 * sz
    // even though there are 4 * sz `double numbers` 
    gsl_fft_complex_radix2_backward(packed_v_mkh, 1, 2*len);
    
    double *f = (double*) malloc(len * sizeof(double));
    assert(f != NULL);
    memset(f, 0, len*sizeof(double));

    for (size_t k = 0; k < len; ++k) {
        f[k] = REAL(packed_v_mkh, k);
    } 

    free(packed_v_mkh);

    return f;
}

double* pad_to_power_of_two(double* v, size_t len, size_t* padded_len) 
{
    *padded_len = round_to_next_power_of_two(len);

    double *padded = (double*) malloc(*padded_len * sizeof(double));
    assert(padded != NULL);

    memset(padded, 0, *padded_len * sizeof(double));
    memcpy(padded, v, len * sizeof(double));

    return padded;
}


SFnc idct_cf_to_sf(CFnc cf)
// CF: 
//   t    - a.t.u.
//   data - V (m^6) * (a.u. of dipole)^2
// 
// NOTE: Apodization changes the correlation function
{
    double Xscale = 1.0 / LightSpeed_cm / ATU / 2.0 / M_PI;
    double Yscale = ATU * ADIPMOMU * ADIPMOMU / (4.0 * M_PI * EPSILON0);

    INFO("Applying Connes apodization to CF\n");
    double dt = (cf.t[1] - cf.t[0]); 
    connes_apodization((Array) {.data = cf.data, .n = cf.len }, dt);
    
    INFO("Performing IDCT to transform CF to SF\n");
    SFnc sf = {
        .nu          = (double*) malloc(cf.len * sizeof(double)),
        .data        = idct(cf.data, cf.len),
        .len         = cf.len,
        .capacity    = cf.len,
        .Temperature = cf.Temperature,
        .ntraj       = cf.ntraj,
        .normalized  = cf.normalized,
    };

    double tmax = cf.len * dt;
    for (size_t i = 0; i < cf.len; ++i) {
        sf.nu[i]   = i * M_PI / tmax * Xscale; // cm-1
        sf.data[i] = sf.data[i] * tmax / M_PI * Yscale; // J * m^6 * s
    }
  
    return sf; 
}

CFnc dct_sf_to_cf(SFnc sf)
{
    double Xscale = 1.0 / LightSpeed_cm / ATU / 2.0;
    double Yscale = (4.0 * M_PI * EPSILON0) / ADIPMOMU / ADIPMOMU * LightSpeed_cm / M_PI * 2.0;

    CFnc cf = {
        .t           = NULL, 
        .data        = NULL, 
        .len         = sf.len,
        .Temperature = sf.Temperature,
        .ntraj       = sf.ntraj,
        .normalized  = sf.normalized,
    };

    double numax, nustep;
    
    assert(sf.len > 1); 
    if (is_power_of_two(sf.len)) {
        nustep = sf.nu[1] - sf.nu[0];
        numax  = nustep * (sf.len - 1);
        
        cf.data = dct(sf.data, sf.len);
    } else {
        size_t padded_len;
        double *padded = pad_to_power_of_two(sf.data, sf.len, &padded_len); 
        
        nustep = sf.nu[1] - sf.nu[0];
        numax = nustep * (padded_len - 1);
        INFO("dct_sf_to_cf: padding SF to the length = %zu with numax = %.5e\n", padded_len, numax);

        cf.data = dct(padded, padded_len);
        cf.len = padded_len;
        free(padded);
    }
 
    cf.t = (double*) malloc(cf.len * sizeof(double)); 

    for (size_t i = 0; i < cf.len; ++i) {
        cf.t[i]    = i / numax * Xscale;
        cf.data[i] = cf.data[i] * Yscale;
    }
    
    return cf; 
}

/*
SFnc idct_cf_to_sf(CFnc cf)
{
    double Xscale = 1.0 / LightSpeed_cm / ATU / 2.0;
    // double Yscale = ADIPMOMU * ADIPMOMU / (4.0 * M_PI * EPSILON0) / LightSpeed_cm * M_PI / 2.0;
    double Yscale = ADIPMOMU * ADIPMOMU / (4.0 * M_PI * EPSILON0) / LightSpeed_cm;

    SFnc sf = {
        .nu   = NULL, 
        .data = NULL, 
        .len  = cf.len,
        .Temperature = cf.Temperature,
        .ntraj = cf.ntraj, 
    };

    double tstep, tmax;

    assert(cf.len > 1);
    if (is_power_of_two(cf.len)) {
        tstep = cf.t[1] - cf.t[0];
        tmax = tstep * (cf.len - 1);

        sf.data = idct(cf.data, cf.len);
    } else {
        size_t padded_len;
        double *padded = pad_to_power_of_two(cf.data, cf.len, &padded_len);  

        tstep = cf.t[1] - cf.t[0];
        tmax = tstep * (padded_len - 1);
        
        printf("INFO: idct_sf_to_cf: padding CF to the length = %zu with tmax = %.5e\n", padded_len, tmax); 
        
        sf.data = idct(padded, padded_len);
        sf.len = padded_len;
        free(padded);
    }

    sf.nu = (double*) malloc(sf.len * sizeof(double));

    for (size_t i = 0; i < sf.len; ++i) {
        sf.nu[i]   = i / tmax * Xscale;
        sf.data[i] = sf.data[i] * Yscale;
    }

    return sf;
}
*/

SFnc desymmetrize_schofield_sf(SFnc sf) 
{
    SFnc sfd = {
        .nu          = (double*) malloc(sf.len * sizeof(double)),
        .data        = (double*) malloc(sf.len * sizeof(double)),
        .len         = sf.len,
        .capacity    = sf.len,
        .ntraj       = sf.ntraj,
        .Temperature = sf.Temperature,
        .normalized  = sf.normalized,
    };

    memcpy(sfd.nu, sf.nu, sf.len * sizeof(double));

    for (size_t i = 0; i < sf.len; ++i) {
        double hnukt = Planck * LightSpeed_cm * sf.nu[i] / (Boltzmann * sf.Temperature);
        sfd.data[i] = sf.data[i] * exp(hnukt / 2.0);
    }

    return sfd;
}

Spectrum desymmetrize_schofield_sp(Spectrum sp) 
{
    Spectrum spd = {
        .nu          = (double*) malloc(sp.len * sizeof(double)),
        .data        = (double*) malloc(sp.len * sizeof(double)),
        .len         = sp.len,
        .capacity    = sp.len,
        .ntraj       = sp.ntraj,
        .Temperature = sp.Temperature,
        .normalized  = sp.normalized,
    };

    memcpy(spd.nu, sp.nu, sp.len * sizeof(double));

    for (size_t i = 0; i < sp.len; ++i) {
        double hnukt = Planck * LightSpeed_cm * sp.nu[i] / (Boltzmann * sp.Temperature);
        spd.data[i] = sp.data[i] * exp(hnukt / 2.0);
    }

    return spd;
}

Spectrum inv_desymmetrize_schofield(Spectrum sp)
{
    Spectrum invsp = {
        .nu          = (double*) malloc(sp.len * sizeof(double)),
        .data        = (double*) malloc(sp.len * sizeof(double)),
        .len         = sp.len,
        .capacity    = sp.len,
        .ntraj       = sp.ntraj,
        .Temperature = sp.Temperature,
        .normalized  = sp.normalized,
    };

    memcpy(invsp.nu, sp.nu, sp.len * sizeof(double));

    for (size_t i = 0; i < sp.len; ++i) {
        double hnukt = Planck * LightSpeed_cm * sp.nu[i] / (Boltzmann * sp.Temperature);
        invsp.data[i] = sp.data[i] / exp(hnukt / 2.0);
    }

    return invsp;
}

SFnc desymmetrize_d2_sf(SFnc sf) 
{
    SFnc sfd = {
        .nu          = (double*) malloc(sf.len * sizeof(double)),
        .data        = (double*) malloc(sf.len * sizeof(double)),
        .len         = sf.len,
        .ntraj       = sf.ntraj,
        .Temperature = sf.Temperature,
        .normalized  = sf.normalized,
    };

    memcpy(sfd.nu, sf.nu, sf.len * sizeof(double));

    for (size_t i = 0; i < sf.len; ++i) {
        // separately handling the case of nu = 0.0 cm-1, because the 
        // denominator is zero in this case 
        if (sf.nu[i] < 1e-10) { 
            sfd.data[i] = 0.0;
            continue;
        }

        double hnukt = Planck * LightSpeed_cm * sf.nu[i] / (Boltzmann * sf.Temperature);
        sfd.data[i] = sf.data[i] * hnukt / (1.0 - exp(-hnukt));
    }

    return sfd;
}

Spectrum desymmetrize_d2_sp(Spectrum sp)
{
    Spectrum spd = {
        .nu          = (double*) malloc(sp.len * sizeof(double)),
        .data        = (double*) malloc(sp.len * sizeof(double)),
        .len         = sp.len,
        .ntraj       = sp.ntraj,
        .Temperature = sp.Temperature,
        .normalized  = sp.normalized,
    };
    
    memcpy(spd.nu, sp.nu, sp.len * sizeof(double));
    
    for (size_t i = 0; i < sp.len; ++i) {
        // separately handling the case of nu = 0.0 cm-1, because the 
        // denominator is zero in this case 
        if (sp.nu[i] < 1e-10) { 
            spd.data[i] = 0.0;
            continue;
        }

        double hnukt = Planck * LightSpeed_cm * sp.nu[i] / (Boltzmann * sp.Temperature);
        spd.data[i] = sp.data[i] * hnukt / (1.0 - exp(-hnukt));
    }

    return spd;
}

Spectrum inv_desymmetrize_d2(Spectrum sp)
{
    Spectrum invsp = {
        .nu          = (double*) malloc(sp.len * sizeof(double)),
        .data        = (double*) malloc(sp.len * sizeof(double)),
        .len         = sp.len,
        .capacity    = sp.len,
        .ntraj       = sp.ntraj,
        .Temperature = sp.Temperature,
        .normalized  = sp.normalized,
    };
    
    memcpy(invsp.nu, sp.nu, sp.len * sizeof(double));
    
    for (size_t i = 0; i < sp.len; ++i) {
        // separately handling the case of nu = 0.0 cm-1, because the 
        // denominator is zero in this case 
        if (sp.nu[i] < 1e-10) { 
            invsp.data[i] = 0.0;
            continue;
        }

        double hnukt = Planck * LightSpeed_cm * sp.nu[i] / (Boltzmann * sp.Temperature);
        invsp.data[i] = sp.data[i] * (1.0 - exp(-hnukt)) / hnukt;
    }

    return invsp;
}

SFnc desymmetrize_d1(SFnc sf) 
{
    SFnc sfd = {
        .nu          = (double*) malloc(sf.len * sizeof(double)),
        .data        = (double*) malloc(sf.len * sizeof(double)),
        .len         = sf.len,
        .ntraj       = sf.ntraj,
        .Temperature = sf.Temperature,
        .normalized  = sf.normalized,
    };
    
    memcpy(sfd.nu, sf.nu, sf.len * sizeof(double));
    
    for (size_t i = 0; i < sf.len; ++i) {
        double hnukt = Planck * LightSpeed_cm * sf.nu[i] / (Boltzmann * sf.Temperature);
        sfd.data[i] = sf.data[i] * 2.0 / (1.0 + exp(-hnukt));
    }

    return sfd;

}

CFnc egelstaff_time_transform(CFnc cf, bool frommhold_renormalization) 
{
    assert(cf.Temperature > 0);

    // double cc = HBar / Boltzmann / cf.Temperature / ATU / sqrt(2.0);
    //
    // t -> sqrt( t(t - i*hbar/kT) ) 
    //
    double cc = HBar / Boltzmann / cf.Temperature / ATU / 2.0;
    INFO("Egelstaff time constant: %.5e\n", cc);
  
    assert(cc < cf.t[cf.len - 1]);
    
    gsl_interp_accel *acc = gsl_interp_accel_alloc();
    gsl_spline *spline = gsl_spline_alloc(gsl_interp_cspline, cf.len);
    gsl_spline_init(spline, cf.t, cf.data, cf.len);

    double norm = frommhold_renormalization ? gsl_spline_eval(spline, 0.0, acc) / gsl_spline_eval(spline, cc, acc) : 1.0;
        
    // we don't know the length of the Egelstaff correlation function beforehand
    // because of that we resort to reserving the `sz` elements as a close approximation to CF length
    CFnc cf_egelstaff = {
        .t            = (double*) malloc(cf.len * sizeof(double)),
        .data         = (double*) malloc(cf.len * sizeof(double)),
        .capacity     = cf.len,
        .ntraj        = cf.ntraj,
        .Temperature  = cf.Temperature,
        .normalized   = cf.normalized,
    };
  
    size_t cursor = 0;

    for (size_t i = 0; i < cf.len; ++i) {
        double t_egelstaff = sqrt(cf.t[i]*cf.t[i] + cc*cc);

        if (t_egelstaff <= cf.t[cf.len - 1]) {
            cf_egelstaff.t[cursor]    = cf.t[i];
            cf_egelstaff.data[cursor] = norm * gsl_spline_eval(spline, t_egelstaff, acc);
            cursor++;
        }
    }

    cf_egelstaff.len = cursor;
    
    gsl_spline_free(spline);
    gsl_interp_accel_free(acc);

    return cf_egelstaff; 
}


SFnc desymmetrize_frommhold(SFnc sf)
{
    CFnc cf     = dct_sf_to_cf(sf);
    CFnc cf_egf = egelstaff_time_transform(cf, true);
    
    size_t padded_len = 0; 
    double *padded_t    = pad_to_power_of_two(cf_egf.t, cf_egf.len, &padded_len);
    double *padded_data = pad_to_power_of_two(cf_egf.data, cf_egf.len, &padded_len);
    INFO("padding 't' and 'data' arrays of CF to %zu\n", padded_len);

    free(cf_egf.t);
    free(cf_egf.data);
    cf_egf.t    = padded_t;
    cf_egf.data = padded_data;
    cf_egf.len  = padded_len;

    SFnc sf_egf = idct_cf_to_sf(cf_egf);

    return desymmetrize_schofield_sf(sf_egf);
}

SFnc desymmetrize_egelstaff_from_cf(CFnc cf)
{
    bool frommhold_renormalization = false;
    CFnc cf_egf = egelstaff_time_transform(cf, frommhold_renormalization);

    size_t padded_len = 0; 
    double *padded_t    = pad_to_power_of_two(cf_egf.t, cf_egf.len, &padded_len);
    double *padded_data = pad_to_power_of_two(cf_egf.data, cf_egf.len, &padded_len);
    INFO("padding 't' and 'data' arrays of CF to %zu\n", padded_len);

    free(cf_egf.t);
    free(cf_egf.data);
    cf_egf.t    = padded_t;
    cf_egf.data = padded_data;
    cf_egf.len  = padded_len;

    SFnc sf_egf = idct_cf_to_sf(cf_egf);

    return desymmetrize_schofield_sf(sf_egf);
}

SFnc desymmetrize_frommhold_from_cf(CFnc cf)
{
    bool frommhold_renormalization = true;
    CFnc cf_egf = egelstaff_time_transform(cf, frommhold_renormalization);
    
    size_t padded_len = 0; 
    double *padded_t    = pad_to_power_of_two(cf_egf.t, cf_egf.len, &padded_len);
    double *padded_data = pad_to_power_of_two(cf_egf.data, cf_egf.len, &padded_len);
    INFO("padding 't' and 'data' arrays of CF to %zu\n", padded_len);

    free(cf_egf.t);
    free(cf_egf.data);
    cf_egf.t    = padded_t;
    cf_egf.data = padded_data;
    cf_egf.len  = padded_len;

    SFnc sf_egf = idct_cf_to_sf(cf_egf);

    return desymmetrize_schofield_sf(sf_egf);
}

SFnc desymmetrize_egelstaff(SFnc sf)
{
    CFnc cf     = dct_sf_to_cf(sf); // TODO: does this function work correctly? 
    CFnc cf_egf = egelstaff_time_transform(cf, false);

    size_t padded_len = 0; 
    double *padded_t    = pad_to_power_of_two(cf_egf.t, cf_egf.len, &padded_len);
    double *padded_data = pad_to_power_of_two(cf_egf.data, cf_egf.len, &padded_len);
    INFO("padding 't' and 'data' arrays of CF to %zu\n", padded_len);

    free(cf_egf.t);
    free(cf_egf.data);
    cf_egf.t    = padded_t;
    cf_egf.data = padded_data;
    cf_egf.len  = padded_len;

    SFnc sf_egf = idct_cf_to_sf(cf_egf);

    return desymmetrize_schofield_sf(sf_egf);
}

Spectrum compute_alpha(SFnc sf) 
{
    Spectrum sp = {
        .nu          = (double*) malloc(sf.len * sizeof(double)),
        .data        = (double*) malloc(sf.len * sizeof(double)),
        .len         = sf.len,
        .capacity    = sf.len,
        .ntraj       = sf.ntraj,
        .Temperature = sf.Temperature,
        .normalized  = sf.normalized,
    };

    memcpy(sp.nu, sf.nu, sf.len * sizeof(double));

    for (size_t i = 0; i < sf.len; ++i) {
        double hnukt = Planck * LightSpeed_cm * sp.nu[i] / (Boltzmann * sf.Temperature); 
        sp.data[i] = Moment_SF_Coeff * sp.nu[i] * (1.0 - exp(-hnukt)) * sf.data[i]; 
    }

    return sp;    
}

double integrate_composite_simpson(double *x, double *y, size_t len) 
/*
 * Composite Simpson's 3/8 rule
 */
{
    double h = x[1] - x[0];
    double sum = y[0] + y[len - 1]; 
    
    for (size_t j = 1; j < len - 1; ++j) {
        if (j % 3 == 0) {
            sum += 2.0 * y[j];
        } else {
            sum += 3.0 * y[j];
        }
    } 
    
    return sum * 3.0 * h / 8.0;
} 

bool compute_Mn_from_cf_using_classical_detailed_balance(CFnc cf, size_t n, double *result)
{
    if (n == 0) {
        *result = cf.data[0] * ZeroCoeff / ALU/ALU/ALU;
        if (!cf.normalized) *result /= cf.ntraj;

        return true;
    } else if (n == 2) {
        assert(cf.len >= 1);
        double dt = cf.t[1] - cf.t[0];

        if (cf.len >= 11) {
            *result = -SecondCoeff * (-31752*cf.data[10]+784000*cf.data[9]-9426375*cf.data[8]+73872000*cf.data[7]-
                    427329000*cf.data[6]+1969132032*cf.data[5]-7691922000*cf.data[4]+27349056000*cf.data[3]-99994986000*cf.data[2]+
                    533306592000*cf.data[1]-909151481810*cf.data[0]+533306592000*cf.data[1]-99994986000*cf.data[2]+
                    27349056000*cf.data[3]-7691922000*cf.data[4]+1969132032*cf.data[5]-427329000*cf.data[6]+73872000*cf.data[7]-
                    9426375*cf.data[8]+784000*cf.data[9]-31752*cf.data[10])/(293318625600*dt*dt)/ALU/ALU/ALU;
            if (!cf.normalized) *result /= cf.ntraj;

            return true;
        } else if (cf.len >= 5) {
            *result = -SecondCoeff * (-14350.0*cf.data[0] + 8064.0*2.0*cf.data[1] - 1008.0*2.0*cf.data[2] + \
                    128.0*2.0*cf.data[3] - 9.0*2.0*cf.data[4])/5040.0/dt/dt/ALU/ALU/ALU;
            if (!cf.normalized) *result /= cf.ntraj; 

            return true;
        } else {
            PRINT0("ERROR: length of correlation function (%zu) is too short to estimate M2\n", cf.len);
            return false;
        }
    } else {
        PRINT0("ERROR: estimating spectral moment of order %zu is not implemented\n", n);
        exit(1);
    }
}

double compute_Mn_from_sf_using_classical_detailed_balance(SFnc sf, size_t n)
{
    if (n % 2 == 1) {
        return 0.0;
    }

    double *y = (double*) malloc(sf.len * sizeof(double));
    
    for (size_t i = 0; i < sf.len; ++i) {
        y[i] = sf.data[i] * pow(sf.nu[i], n);
    }
    
    size_t ind = (0.8*sf.len);
    double Mn_part = 2.0*Moment_SF_Coeff * integrate_composite_simpson(sf.nu, y, ind);
    double Mn      = 2.0*Moment_SF_Coeff * integrate_composite_simpson(sf.nu, y, sf.len);

    double r = (Mn - Mn_part)/Mn;
    if (r > 0.01) {
        PRINT0("\n"
               "WARNING: compute_Mn_from_sf_using_classical_detailed_balance: the provided frequency range maybe too short to accurately estimate the %zu-th moment at T = %.2f\n"
               "         Consider extending the frequency range.\n", n, sf.Temperature);
        PRINT0("  M%zu = %.5e for %.0f -- %.3e cm-1 and M%zu = %.5e for %.0f -- %.3e cm-1\n\n",
                n, Mn_part, sf.nu[0], sf.nu[ind], n, Mn, sf.nu[0], sf.nu[sf.len - 1]);
    }
    
    free(y);

    return Mn;
}

double compute_Mn_from_sf_using_quantum_detailed_balance(SFnc sf, size_t n)
{
    double *y = (double*) malloc(sf.len * sizeof(double));

    if (n % 2 == 0) {
        for (size_t i = 0; i < sf.len; ++i) {
            double hnukt = Planck * LightSpeed_cm * sf.nu[i] / (Boltzmann * sf.Temperature); 
            y[i] = sf.data[i] * pow(sf.nu[i], n) * (1.0 + exp(-hnukt)); 
        }
    } else {
        for (size_t i = 0; i < sf.len; ++i) {
            double hnukt = Planck * LightSpeed_cm * sf.nu[i] / (Boltzmann * sf.Temperature); 
            y[i] = sf.data[i] * pow(sf.nu[i], n) * (1.0 - exp(-hnukt));
        }
    }

    size_t ind = (0.8*sf.len);
    double Mn_part = Moment_SF_Coeff * integrate_composite_simpson(sf.nu, y, ind);
    double Mn      = Moment_SF_Coeff * integrate_composite_simpson(sf.nu, y, sf.len);
   
    double r = (Mn - Mn_part)/Mn;
    if (r > 0.01) {
        PRINT0("\n"
               "WARNING: compute_Mn_from_sf_using_quantum_detailed_balance: the provided frequency range maybe too short to accurately estimate the %zu-th moment at T = %.2f\n"
               "         Consider extending the frequency range.\n", n, sf.Temperature);
        PRINT0("  M%zu = %.5e for %.0f -- %.3e cm-1 and M%zu = %.5e for %.0f -- %.3e cm-1\n\n",
                n, Mn_part, sf.nu[0], sf.nu[ind], n, Mn, sf.nu[0], sf.nu[sf.len - 1]);
    }
    
    free(y);

    return Mn;
}

CFnc copy_cfnc(CFnc cf) {
    CFnc cf_copy = {
        .t           = malloc(cf.len*sizeof(double)),
        .data        = malloc(cf.len*sizeof(double)),
        .len         = cf.len,
        .capacity    = cf.len,
        .ntraj       = cf.ntraj,
        .Temperature = cf.Temperature,
        .normalized  = cf.normalized,
    };

    assert(cf_copy.t != NULL && "ASSERT: not enough memory"); 
    assert(cf_copy.data != NULL && "ASSERT: not enough memory");

    memcpy(cf_copy.t, cf.t, cf.len*sizeof(double));
    memcpy(cf_copy.data, cf.data, cf.len*sizeof(double));

    return cf_copy; 
}

SFnc copy_sfnc(SFnc sf) {
    SFnc sf_copy = {
        .nu          = malloc(sf.len*sizeof(double)),
        .data        = malloc(sf.len*sizeof(double)),
        .len         = sf.len,
        .capacity    = sf.len,
        .ntraj       = sf.ntraj,
        .Temperature = sf.Temperature,
        .normalized  = sf.normalized,
    };

    assert(sf_copy.nu != NULL && "ASSERT: not enough memory");
    assert(sf_copy.data != NULL && "ASSERT: not enough memory");

    memcpy(sf_copy.nu, sf.nu, sf.len*sizeof(double));
    memcpy(sf_copy.data, sf.data, sf.len*sizeof(double));

    return sf_copy;
}

Spectrum copy_spectrum(Spectrum sp) {
    Spectrum sp_copy = {
        .nu          = malloc(sp.len*sizeof(double)),
        .data        = malloc(sp.len*sizeof(double)),
        .len         = sp.len,
        .capacity    = sp.len,
        .ntraj       = sp.ntraj,
        .Temperature = sp.Temperature,
        .normalized  = sp.normalized,
    };

    assert(sp_copy.nu != NULL && "ASSERT: not enough memory");
    assert(sp_copy.data != NULL && "ASSERT: not enough memory");

    memcpy(sp_copy.nu, sp.nu, sp.len*sizeof(double));
    memcpy(sp_copy.data, sp.data, sp.len*sizeof(double));

    return sp_copy;
}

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
