#define _GNU_SOURCE

#include <stdlib.h>
#include <stdio.h>
#include <stdbool.h>
#include <inttypes.h>
#include <errno.h>
#include <string.h>
#include <assert.h>
#include <float.h>
#include <ctype.h>
#include <inttypes.h>
#include <dlfcn.h>
#include <unistd.h>
#include <cpuid.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <sys/utsname.h>

#define USE_MPI
#include "hawaii.h"
#include "hep_hawaii.h"
#include "loess.hpp"
#include "nmz.h"
#include "file_utils.h"
#include "gordon.h"
#include "mini_md_diagnostics.h"
#include "mini_md_checkpoint.h"
#include "mini_md_spectrum.h"
#include <limits.h>

#define FLAG_IMPLEMENTATION
#include "flag.h"

#include <gsl/gsl_integration.h>

#ifndef GIT_COMMIT
#define GIT_COMMIT "unknown"
#endif

#ifndef NMZ_SOURCE_SHA
#define NMZ_SOURCE_SHA "unknown"
#endif

#ifndef GIT_BRANCH
#define GIT_BRANCH "unknown"
#endif

#define CSPLINE_IMPLEMENTATION
#include "cspline.h"

// TODO: move INITIAL_J to MANUAL block - so that it would be more explicit and visible 

// TODO: AVERAGE_CFS needs to check that provided CFs are not the same to avoid averaging duplicate

// TODO: renaming mechanism to prevent blindly overwriting the existing file (WRITE_CF, WRITE_SF, WRITE_SPECTRUM) 
//
// TODO: do we need OVER operation on the stack elements? 
//
// TODO: investigate a normalization issue within
//   CFnc dct_sf_to_cf(SFnc sf);

// TODO: investigate the UNREACHABLE
// &INPUT
//  PAIR_STATE = ALL
//  CALCULATION_TYPE = CORRELATION_SINGLE
//  TEMPERATURE = 300
//&END

// TODO: produces incorrect error message
// &INPUT
//   CALCULATION_TYPE = PROCESSING
// &END
// 
// &PROCESSING
//     READ_CF("He-Ar/CF-F/CF-F-He-Ar-1000.0.txt")
//     CF_TO_SF()
//     COMPUTE_M0_QUANTUM_DETAILED_BALANCE()
// $END

// TODO: add 'where_begin' field for token start in the Lexer

// TODO: add type of calculation for running trajectory from specific phase-point 

// TODO: we may want to have some predefined constants like 'l_H2' or 'm_H2'
// and have a library of them (we actually have one in constants.h) instead of specifying them as floats 
// in the input file

typedef enum {
    OVERWRITE_ALWAYS,
    OVERWRITE_FAIL_IF_EXISTS,
    OVERWRITE_POLICY_COUNT,
} OverwritePolicy;
static_assert(OVERWRITE_POLICY_COUNT == 2, "");

const char *OVERWRITE_POLICIES[OVERWRITE_POLICY_COUNT] = {
    [OVERWRITE_ALWAYS]         = "ALWAYS",
    [OVERWRITE_FAIL_IF_EXISTS] = "FAIL_IF_EXISTS",
};

typedef struct {
    const char *project_name;
    const char *output_filename;
    OverwritePolicy overwrite_policy;
} Output_Config;

typedef struct {
    const char *mode;
} CoarInput;

typedef struct {
    const char* project_name;
    const char* output_filename;
    OverwritePolicy overwrite_policy;
    double reduced_mass;
    double pressure_torr;
    bool has_pressure;
    bool has_observable;
    bool has_nmz_escape_radius;
    bool has_cf_burn_in_tolerance;
    bool has_initial_j[2];
    const char *gordon_keyword;
    const char *spectrum_keyword;
    double Temperature;
    double *temperatures;
    size_t num_temperatures;
    const char* so_potential;
    const char* so_dipole_1;
    const char* so_dipole_2;
    const char* so_envelope;
    CoarInput coar;
} InputBlock;

typedef struct {
    const char *input_path;
    int line_number;
    int line_offset;
} Loc;


typedef enum {
    TOKEN_EOF,
    TOKEN_BLOCK,
    TOKEN_KEYWORD,
    TOKEN_STRING,
    TOKEN_DQSTRING,
    TOKEN_INTEGER,
    TOKEN_FLOAT,
    TOKEN_BOOLEAN,
    TOKEN_OCURLY,
    TOKEN_CCURLY,
    TOKEN_OPAREN,
    TOKEN_CPAREN,
    TOKEN_COMMA,
    TOKEN_EQ,
    TOKEN_FUNCALL,
    TOKEN_COUNT, // sentinel value for array size
} Token_Type;

const char *TOKEN_TYPES[TOKEN_COUNT] = {
      [TOKEN_EOF]          = "EOF",
      [TOKEN_BLOCK]        = "BLOCK",
      [TOKEN_KEYWORD]      = "KEYWORD",
      [TOKEN_STRING]       = "STRING",
      [TOKEN_DQSTRING]     = "DOUBLE-QUOTED STRING",
      [TOKEN_INTEGER]      = "INTEGER",
      [TOKEN_FLOAT]        = "FLOAT",
      [TOKEN_BOOLEAN]      = "BOOLEAN",
      [TOKEN_OCURLY]       = "{",
      [TOKEN_CCURLY]       = "}",
      [TOKEN_OPAREN]       = "(",
      [TOKEN_CPAREN]       = ")",
      [TOKEN_COMMA]        = ",",
      [TOKEN_EQ]           = "=",
      [TOKEN_FUNCALL]      = "FUNCTION CALL",
}; 
static_assert(TOKEN_COUNT == 15, "");

const char *PUNCTS[TOKEN_COUNT] = {
    [TOKEN_COMMA]  = ",",
    [TOKEN_OCURLY] = "{",
    [TOKEN_CCURLY] = "}",
    [TOKEN_OPAREN] = "(",
    [TOKEN_CPAREN] = ")",
    [TOKEN_EQ]     = "=",
};

const char *BLOCK_NAMES[] = {
    [0] = "&INPUT",
    [1] = "&MONOMER",
    [2] = "&PROCESSING",
    [3] = "&END",
};
static_assert(sizeof(BLOCK_NAMES)/sizeof(BLOCK_NAMES[0]) == 4, "");

const char *BOOLEAN_AS_STR[] = {
    [0] = "FALSE",
    [1] = "TRUE",
};
static_assert(sizeof(BOOLEAN_AS_STR)/sizeof(BOOLEAN_AS_STR[0]) == 2, "");

typedef enum {
    /* INPUT BLOCK */
    KEYWORD_PROJECT_NAME,
    KEYWORD_OUTPUT_FILENAME,

    KEYWORD_CALCULATION_TYPE,
    KEYWORD_OBSERVABLE,
    KEYWORD_PAIR_STATE,
    KEYWORD_PAIR_REDUCED_MASS,
    KEYWORD_SO_POTENTIAL,
    KEYWORD_SO_DIPOLE,
    KEYWORD_SO_DIPOLE_1,
    KEYWORD_SO_DIPOLE_2,
    KEYWORD_TRANSLATIONAL_ENVELOPE,
    KEYWORD_ENVELOPE_CHANNELS,
    KEYWORD_SO_ENVELOPE,
    KEYWORD_ENVELOPE_WINDOW,
    KEYWORD_ENVELOPE_DIAGNOSTICS,

    KEYWORD_TEMPERATURE,
    KEYWORD_TEMPERATURES,
    KEYWORD_SATELLITE_TEMPERATURES,

    KEYWORD_NITERATIONS,
    KEYWORD_TOTAL_TRAJECTORIES,

    KEYWORD_CVODE_TOLERANCE,
    KEYWORD_SAMPLING_TIME,
    KEYWORD_MAXTRAJECTORYLENGTH,
    KEYWORD_SAMPLER_RMIN,
    KEYWORD_SAMPLER_RMAX,
    KEYWORD_PESMIN,

    KEYWORD_INITIALM0_NPOINTS,
    KEYWORD_INITIALM2_NPOINTS,
    KEYWORD_HEP_M0_NITERATIONS,
    KEYWORD_HEP_M0_NPOINTS,
    KEYWORD_HEP_M2_NITERATIONS,
    KEYWORD_HEP_M2_NPOINTS,
    KEYWORD_HEP_PPF_NITERATIONS,
    KEYWORD_HEP_PPF_NPOINTS,

    KEYWORD_SF_FILENAME,
    KEYWORD_CF_FILENAME,
    KEYWORD_CF_FILENAMES,
    KEYWORD_CF_BURN_IN_TOLERANCE,
    KEYWORD_R0,
    KEYWORD_RCUT,
    KEYWORD_PARTIAL_PARTITION_FUNCTION_RATIO,
    KEYWORD_PARTIAL_PARTITION_FUNCTION_RATIOS,
    KEYWORD_APPROXIMATEFREQUENCYMAX,
    KEYWORD_ODD_J_SPIN_WEIGHT,
    KEYWORD_EVEN_J_SPIN_WEIGHT,
    KEYWORD_IDENTICAL_MONOMERS,
    KEYWORD_ACCELERATE_AVERAGING,
    KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS,
    KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J,
    KEYWORD_WEIGHT_PER_J,
    KEYWORD_NMZ_KMAX,
    KEYWORD_NMZ_LAGS,
    KEYWORD_NMZ_LAG_STEP,
    KEYWORD_NMZ_ESCAPE_RADIUS,
    KEYWORD_NMZ_TRIANGULAR,
    KEYWORD_COAR_MODE,
    KEYWORD_COAR_ESCAPE_RADIUS,
    KEYWORD_PRESSURE,
    KEYWORD_IMPACT_PARAMETER_MAX,

    /* MONOMER BLOCK */
    KEYWORD_MONOMER_TYPE,
    KEYWORD_MASS,
    KEYWORD_DJ,
    KEYWORD_II,

    KEYWORD_INITIAL_J,
    KEYWORD_J_MIN,
    KEYWORD_J_MAX,

    KEYWORD_TORQUE_CACHE_LEN,
    KEYWORD_TORQUE_LIMIT,

    KEYWORD_NSWITCH_HISTOGRAM_BINS,
    KEYWORD_NSWITCH_HISTOGRAM_MAX,
    KEYWORD_NSWITCH_HISTOGRAM_FILENAME,

    KEYWORD_JINI_HISTOGRAM_BINS,
    KEYWORD_JINI_HISTOGRAM_MAX,
    KEYWORD_JINI_HISTOGRAM_FILENAME,

    KEYWORD_JFIN_HISTOGRAM_BINS,
    KEYWORD_JFIN_HISTOGRAM_MAX,
    KEYWORD_JFIN_HISTOGRAM_FILENAME,

    /* PROCESSING BLOCK */
    KEYWORD_SPECTRUM_FREQUENCY_MAX,

    KEYWORD_COUNT,
} Keyword;

// Some defaults values for variables
static int64_t DEFAULT_CF_EXTRAPOLATION_BEGIN_INDEX = 16384; 
static size_t DEFAULT_WINDOW_SIZE_MIN = 21;
static double DEFAULT_WINDOW_SIZE_STEP = 0.1;
static size_t DEFAULT_WINDOW_SIZE_DELAY = 10;
static size_t DEFAULT_WINDOW_SIZE_CAP = 0;

const char *KEYWORDS[KEYWORD_COUNT] = {
    [KEYWORD_PROJECT_NAME] = "PROJECT_NAME",
    [KEYWORD_OUTPUT_FILENAME] = "OUTPUT_FILENAME",
    [KEYWORD_CALCULATION_TYPE] = "CALCULATION_TYPE",
    [KEYWORD_OBSERVABLE] = "OBSERVABLE",
    [KEYWORD_PAIR_STATE] = "PAIR_STATE",
    [KEYWORD_PAIR_REDUCED_MASS] = "PAIR_REDUCED_MASS",
    [KEYWORD_SO_POTENTIAL] = "SO_POTENTIAL",
    [KEYWORD_SO_DIPOLE] = "SO_DIPOLE",
    [KEYWORD_SO_DIPOLE_1] = "SO_DIPOLE.1",
    [KEYWORD_SO_DIPOLE_2] = "SO_DIPOLE.2",
    [KEYWORD_TRANSLATIONAL_ENVELOPE] = "TRANSLATIONAL_ENVELOPE",
    [KEYWORD_ENVELOPE_CHANNELS] = "ENVELOPE_CHANNELS",
    [KEYWORD_SO_ENVELOPE] = "SO_ENVELOPE",
    [KEYWORD_ENVELOPE_WINDOW] = "ENVELOPE_WINDOW",
    [KEYWORD_ENVELOPE_DIAGNOSTICS] = "ENVELOPE_DIAGNOSTICS",
    [KEYWORD_TEMPERATURE] = "TEMPERATURE",
    [KEYWORD_TEMPERATURES] = "TEMPERATURES",
    [KEYWORD_SATELLITE_TEMPERATURES] = "SATELLITE_TEMPERATURES",
    [KEYWORD_NITERATIONS] = "NITERATIONS",
    [KEYWORD_TOTAL_TRAJECTORIES] = "TOTAL_TRAJECTORIES",
    [KEYWORD_CVODE_TOLERANCE] = "CVODE_TOLERANCE",
    [KEYWORD_SAMPLING_TIME] = "SAMPLING_TIME",
    [KEYWORD_MAXTRAJECTORYLENGTH] = "MAXTRAJECTORYLENGTH",
    [KEYWORD_SAMPLER_RMIN] = "SAMPLER_RMIN",
    [KEYWORD_SAMPLER_RMAX] = "SAMPLER_RMAX",
    [KEYWORD_PESMIN] = "PESMIN",
    [KEYWORD_INITIALM0_NPOINTS] = "INITIALM0_NPOINTS",
    [KEYWORD_INITIALM2_NPOINTS] = "INITIALM2_NPOINTS",
    [KEYWORD_HEP_M0_NPOINTS] = "HEP_M0_NPOINTS",
    [KEYWORD_HEP_M0_NITERATIONS] = "HEP_M0_NITERATIONS",
    [KEYWORD_HEP_M2_NPOINTS] = "HEP_M2_NPOINTS",
    [KEYWORD_HEP_M2_NITERATIONS] = "HEP_M2_NITERATIONS",
    [KEYWORD_HEP_PPF_NITERATIONS] = "HEP_PPF_NITERATIONS",
    [KEYWORD_HEP_PPF_NPOINTS] = "HEP_PPF_NPOINTS",
    [KEYWORD_SF_FILENAME] = "SF_FILENAME",
    [KEYWORD_CF_FILENAME] = "CF_FILENAME",
    [KEYWORD_CF_FILENAMES] = "CF_FILENAMES",
    [KEYWORD_CF_BURN_IN_TOLERANCE] = "CF_BURN_IN_TOLERANCE",
    [KEYWORD_R0] = "R0",
    [KEYWORD_RCUT] = "RCUT",
    [KEYWORD_PARTIAL_PARTITION_FUNCTION_RATIO] = "PARTIAL_PARTITION_FUNCTION_RATIO",
    [KEYWORD_PARTIAL_PARTITION_FUNCTION_RATIOS] = "PARTIAL_PARTITION_FUNCTION_RATIOS",
    [KEYWORD_APPROXIMATEFREQUENCYMAX] = "APPROXIMATEFREQUENCYMAX",
    [KEYWORD_ODD_J_SPIN_WEIGHT] = "ODD_J_SPIN_WEIGHT",
    [KEYWORD_EVEN_J_SPIN_WEIGHT] = "EVEN_J_SPIN_WEIGHT",
    [KEYWORD_IDENTICAL_MONOMERS] = "IDENTICAL_MONOMERS",
    [KEYWORD_ACCELERATE_AVERAGING] = "ACCELERATE_AVERAGING",
    [KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS] = "AVERAGE_TIME_BETWEEN_COLLISIONS",
    [KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J] = "AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J",
    [KEYWORD_WEIGHT_PER_J] = "WEIGHT_PER_J",
    [KEYWORD_NMZ_KMAX] = "NMZ_KMAX",
    [KEYWORD_NMZ_LAGS] = "NMZ_LAGS",
    [KEYWORD_NMZ_LAG_STEP] = "NMZ_LAG_STEP",
    [KEYWORD_NMZ_ESCAPE_RADIUS] = "NMZ_ESCAPE_RADIUS",
    [KEYWORD_NMZ_TRIANGULAR] = "NMZ_TRIANGULAR",
    [KEYWORD_COAR_MODE] = "COAR_MODE",
    [KEYWORD_COAR_ESCAPE_RADIUS] = "COAR_ESCAPE_RADIUS",
    [KEYWORD_PRESSURE] = "PRESSURE",
    [KEYWORD_IMPACT_PARAMETER_MAX] = "IMPACT_PARAMETER_MAX",
    /* MONOMER BLOCK */
    [KEYWORD_MONOMER_TYPE] = "MONOMER_TYPE",
    [KEYWORD_MASS] = "MASS",
    [KEYWORD_DJ] = "DJ",
    [KEYWORD_II] = "II",
    [KEYWORD_INITIAL_J] = "INITIAL_J",
    [KEYWORD_J_MIN] = "J_MIN",
    [KEYWORD_J_MAX] = "J_MAX",
    [KEYWORD_TORQUE_CACHE_LEN] = "TORQUE_CACHE_LEN",
    [KEYWORD_TORQUE_LIMIT] = "TORQUE_LIMIT",
    [KEYWORD_NSWITCH_HISTOGRAM_BINS] = "NSWITCH_HISTOGRAM_BINS",
    [KEYWORD_NSWITCH_HISTOGRAM_MAX] = "NSWITCH_HISTOGRAM_MAX",
    [KEYWORD_NSWITCH_HISTOGRAM_FILENAME] = "NSWITCH_HISTOGRAM_FILENAME",
    [KEYWORD_JINI_HISTOGRAM_BINS] = "JINI_HISTOGRAM_BINS",
    [KEYWORD_JINI_HISTOGRAM_MAX] = "JINI_HISTOGRAM_MAX",
    [KEYWORD_JINI_HISTOGRAM_FILENAME] = "JINI_HISTOGRAM_FILENAME",
    [KEYWORD_JFIN_HISTOGRAM_BINS] = "JFIN_HISTOGRAM_BINS",
    [KEYWORD_JFIN_HISTOGRAM_MAX] = "JFIN_HISTOGRAM_MAX",
    [KEYWORD_JFIN_HISTOGRAM_FILENAME] = "JFIN_HISTOGRAM_FILENAME",
    /* PROCESSING BLOCK */
    [KEYWORD_SPECTRUM_FREQUENCY_MAX] = "SPECTRUM_FREQUENCY_MAX",
};
static_assert(KEYWORD_COUNT == 78, "");

Token_Type EXPECT_TOKEN_AFTER_KEYWORD[KEYWORD_COUNT] = {
    [KEYWORD_PROJECT_NAME] = TOKEN_DQSTRING,
    [KEYWORD_OUTPUT_FILENAME] = TOKEN_DQSTRING,
    [KEYWORD_CALCULATION_TYPE] = TOKEN_STRING,
    [KEYWORD_OBSERVABLE] = TOKEN_STRING,
    [KEYWORD_PAIR_STATE] = TOKEN_STRING,
    [KEYWORD_PAIR_REDUCED_MASS] = TOKEN_FLOAT,
    [KEYWORD_SO_POTENTIAL] = TOKEN_DQSTRING,
    [KEYWORD_SO_DIPOLE] = TOKEN_DQSTRING,
    [KEYWORD_SO_DIPOLE_1] = TOKEN_DQSTRING,
    [KEYWORD_SO_DIPOLE_2] = TOKEN_DQSTRING,
    [KEYWORD_TRANSLATIONAL_ENVELOPE] = TOKEN_BOOLEAN,
    [KEYWORD_ENVELOPE_CHANNELS] = TOKEN_INTEGER,
    [KEYWORD_SO_ENVELOPE] = TOKEN_DQSTRING,
    [KEYWORD_ENVELOPE_WINDOW] = TOKEN_STRING,
    [KEYWORD_ENVELOPE_DIAGNOSTICS] = TOKEN_BOOLEAN,
    [KEYWORD_TEMPERATURE] = TOKEN_FLOAT,
    [KEYWORD_TEMPERATURES] = TOKEN_OCURLY,
    [KEYWORD_SATELLITE_TEMPERATURES] = TOKEN_OCURLY,
    [KEYWORD_NITERATIONS] = TOKEN_INTEGER,
    [KEYWORD_TOTAL_TRAJECTORIES] = TOKEN_INTEGER,
    [KEYWORD_CVODE_TOLERANCE] = TOKEN_FLOAT,
    [KEYWORD_SAMPLING_TIME] = TOKEN_FLOAT,
    [KEYWORD_MAXTRAJECTORYLENGTH] = TOKEN_INTEGER,
    [KEYWORD_SAMPLER_RMIN] = TOKEN_FLOAT,
    [KEYWORD_SAMPLER_RMAX] = TOKEN_FLOAT,
    [KEYWORD_PESMIN] = TOKEN_FLOAT,
    [KEYWORD_INITIALM0_NPOINTS] = TOKEN_INTEGER,
    [KEYWORD_INITIALM2_NPOINTS] = TOKEN_INTEGER,
    [KEYWORD_HEP_M0_NPOINTS] = TOKEN_INTEGER,
    [KEYWORD_HEP_M0_NITERATIONS] = TOKEN_INTEGER,
    [KEYWORD_HEP_M2_NPOINTS] = TOKEN_INTEGER,
    [KEYWORD_HEP_M2_NITERATIONS] = TOKEN_INTEGER,
    [KEYWORD_HEP_PPF_NPOINTS] = TOKEN_INTEGER,
    [KEYWORD_HEP_PPF_NITERATIONS] = TOKEN_INTEGER,
    [KEYWORD_SF_FILENAME] = TOKEN_DQSTRING,
    [KEYWORD_CF_FILENAME] = TOKEN_DQSTRING,
    [KEYWORD_CF_FILENAMES] = TOKEN_OCURLY,
    [KEYWORD_CF_BURN_IN_TOLERANCE] = TOKEN_FLOAT,
    [KEYWORD_R0] = TOKEN_FLOAT,
    [KEYWORD_RCUT] = TOKEN_FLOAT,
    [KEYWORD_PARTIAL_PARTITION_FUNCTION_RATIO] = TOKEN_FLOAT,
    [KEYWORD_PARTIAL_PARTITION_FUNCTION_RATIOS] = TOKEN_OCURLY,
    [KEYWORD_APPROXIMATEFREQUENCYMAX] = TOKEN_FLOAT,
    [KEYWORD_ODD_J_SPIN_WEIGHT] = TOKEN_FLOAT,
    [KEYWORD_EVEN_J_SPIN_WEIGHT] = TOKEN_FLOAT,
    [KEYWORD_IDENTICAL_MONOMERS] = TOKEN_BOOLEAN,
    [KEYWORD_ACCELERATE_AVERAGING] = TOKEN_BOOLEAN,
    [KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS] = TOKEN_FLOAT,
    [KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J] = TOKEN_OCURLY,
    [KEYWORD_WEIGHT_PER_J] = TOKEN_OCURLY,
    [KEYWORD_NMZ_KMAX] = TOKEN_INTEGER,
    [KEYWORD_NMZ_LAGS] = TOKEN_INTEGER,
    [KEYWORD_NMZ_LAG_STEP] = TOKEN_FLOAT,
    [KEYWORD_NMZ_ESCAPE_RADIUS] = TOKEN_FLOAT,
    [KEYWORD_NMZ_TRIANGULAR] = TOKEN_BOOLEAN,
    [KEYWORD_COAR_MODE] = TOKEN_DQSTRING,
    [KEYWORD_COAR_ESCAPE_RADIUS] = TOKEN_FLOAT,
    [KEYWORD_PRESSURE] = TOKEN_FLOAT,
    [KEYWORD_IMPACT_PARAMETER_MAX] = TOKEN_FLOAT,
    /* MONOMER BLOCK */
    [KEYWORD_MONOMER_TYPE] = TOKEN_STRING,
    [KEYWORD_MASS] = TOKEN_FLOAT,
    [KEYWORD_DJ] = TOKEN_FLOAT,
    [KEYWORD_II] = TOKEN_OCURLY,
    [KEYWORD_INITIAL_J] = TOKEN_FLOAT,
    [KEYWORD_J_MIN] = TOKEN_INTEGER,
    [KEYWORD_J_MAX] = TOKEN_INTEGER,
    [KEYWORD_TORQUE_CACHE_LEN] = TOKEN_INTEGER,
    [KEYWORD_TORQUE_LIMIT] = TOKEN_FLOAT,
    [KEYWORD_NSWITCH_HISTOGRAM_BINS] = TOKEN_INTEGER,
    [KEYWORD_NSWITCH_HISTOGRAM_MAX] = TOKEN_FLOAT,
    [KEYWORD_NSWITCH_HISTOGRAM_FILENAME] = TOKEN_DQSTRING,
    [KEYWORD_JINI_HISTOGRAM_BINS] = TOKEN_INTEGER,
    [KEYWORD_JINI_HISTOGRAM_MAX] = TOKEN_FLOAT,
    [KEYWORD_JINI_HISTOGRAM_FILENAME] = TOKEN_DQSTRING,
    [KEYWORD_JFIN_HISTOGRAM_BINS] = TOKEN_INTEGER,
    [KEYWORD_JFIN_HISTOGRAM_MAX] = TOKEN_FLOAT,
    [KEYWORD_JFIN_HISTOGRAM_FILENAME] = TOKEN_DQSTRING,
    /* PROCESSING BLOCK */
    [KEYWORD_SPECTRUM_FREQUENCY_MAX] = TOKEN_FLOAT,
};

typedef struct {
    double *items;
    size_t count;
    size_t capacity;
} Satellite_Temperatures;

typedef struct {
    double *items;
    size_t count;
    size_t capacity;
} Temperatures;

typedef struct {
    char **items;
    size_t count;
    size_t capacity;
} CF_Filenames;

typedef struct {
    double *items;
    size_t count;
    size_t capacity;
} AverageTimeBetweenCollisionsPerJ;

typedef struct {
    double *items;
    size_t count;
    size_t capacity;
} WeightPerJ;

typedef struct {
    double *items;
    size_t count;
    size_t capacity;
} Partial_Partition_Function_Ratios;

typedef struct {
    char *input_stream;
    char *parse_point;
    char *eof;
    Token_Type token_type;
    char *token_start;
    size_t token_len;
    String_Builder string_storage;
    bool boolean_value;
    int64_t int_number;
    double double_number;
    Keyword keyword_type;
    Loc loc;
} Lexer;

typedef enum {
    FUNCALL_ARGUMENT_STRING,
    FUNCALL_ARGUMENT_INTEGER,
    FUNCALL_ARGUMENT_FLOAT,
    FUNCALL_ARGUMENT_COUNT,
} Funcall_Argument_Type; 

const char *FUNCALL_ARGUMENT_TYPES[] = {
    "ARGUMENT_STRING",
    "ARGUMENT_INTEGER",
    "ARGUMENT_FLOAT",
};
static_assert(FUNCALL_ARGUMENT_COUNT == 3, "");

typedef struct {
    Funcall_Argument_Type typ;
    const char *name;
    const char *string_storage;
    int64_t int_number;
    double double_number;
    Loc name_loc;
    Loc value_loc;
} Funcall_Argument;

typedef struct {
    Funcall_Argument *items;
    size_t count;
    size_t capacity;
} Funcall_Arguments;

typedef struct {
    const char *name;
    Funcall_Arguments args; 
    Loc loc;
} Funcall;

typedef struct {
    Funcall *items;
    size_t count;
    size_t capacity;
} Funcalls;

static const char *AVAILABLE_FUNCS[] = {
    "READ_NMZ",
    "NMZ_MEMORY",
    "NMZ_SPECTRUM",
    "WRITE_NMZ",
    "ROTOR_BATH_SPECTRUM",
    "READ_CF",        // docs (+), tests (+)
    "READ_SF",        // docs (+), tests (+)
    "READ_SPECTRUM",  // docs (+)
    "WRITE_CF",       // tests (+), docs (+)
    "WRITE_SF",       // tests (+), docs (+)
    "WRITE_SPECTRUM", // tests (+), docs (+)
    "WRITE_FLOAT",
    "PRINT",
    "CF_TO_SF", // docs (+), tests (+)
    // ADD for SPECTRA should work as ADD_SPECTRA
    "ADD",
    "ADD_SPECTRA",                           // tests (+), docs (+)
    "FIT_BASELINE",                          // tests (+), docs (+), is name descriptive enough?
    "SMOOTH",                                // tests (+), docs (+)
    "COMPUTE_Mn_CLASSICAL_DETAILED_BALANCE", // docs (+), tests (+)
    "COMPUTE_Mn_QUANTUM_DETAILED_BALANCE",   // docs (+), tests (+)
    "AVERAGE_CFS",                           // docs (+)
    "D1",                                    // docs (+), tests (+)
    "D2",                                    // docs (+), tests (+)
    "INV_D2",
    "D3",     // docs (+), tests (+)
    "INV_D3", // tests (+)
    "D4",     // docs (+), tests (+)
    "D4a",    // docs (+), tests (+)
    "ALPHA",  // docs (+), tests (+)
    "DUP",    // docs (+), tests (+)
    "DUP2",   // docs (+), tests (+)
    "SWAP",   // tests (+)
    "ROT",    // tests (+)
    "CMP",    // docs (+), tests (+)
    "DROP",   // docs (+), tests (+)
    "DROP2",  // docs (+), tests (+)
    "INT3",   // docs (+)
};

typedef struct {
    double spectrum_frequency_max; 
    Funcalls fs;
} Processing_Params;

typedef union { 
    CFnc cf;
    SFnc sf;
    Spectrum sp;
    double double_number;
    void *nmz;
} Stack_Item; 
 
typedef enum {
    STACK_ITEM_CF = 0,
    STACK_ITEM_SF,
    STACK_ITEM_SPECTRUM,
    STACK_ITEM_FLOAT,
    STACK_ITEM_NMZ, STACK_ITEM_NMZ_MEMORY, STACK_ITEM_NMZ_SPECTRUM,
} Stack_Item_Type;

static const char *STACK_ITEM_TYPES[] = {
    [STACK_ITEM_CF]       = "CF",
    [STACK_ITEM_SF]       = "SF",
    [STACK_ITEM_SPECTRUM] = "SPECTRUM",
    [STACK_ITEM_FLOAT]    = "FLOAT",
    [STACK_ITEM_NMZ] = "NMZ_CORRELATION",
    [STACK_ITEM_NMZ_MEMORY] = "NMZ_MEMORY",
    [STACK_ITEM_NMZ_SPECTRUM] = "NMZ_SPECTRUM",
};

typedef struct {
    Stack_Item item;
    Stack_Item_Type typ;
    Loc loc;
} Tagged_Stack_Item;

typedef struct {
    Tagged_Stack_Item *items; 
    size_t count; 
    size_t capacity;

    // TODO: we could add a FAIL command to fail when the non-zero value
    //       is set by some function
    int return_code; 

    // additional elements
    WingParams wing_params;
} Processing_Stack;

Lexer lexer_new(const char *input_path, const char *input_stream, char *eof)
{
    Lexer l = {0};
    
    l.input_stream = (char*) input_stream;
    l.eof = eof;
    l.parse_point = (char*) input_stream;
    l.loc.line_number = 1;
    l.loc.line_offset = 1;
    l.loc.input_path = input_path;
    memset(&l.string_storage, 0, sizeof(l.string_storage));

    return l;
}

bool is_eof(Lexer *l) {
    return l->parse_point >= l->eof;
}

char peek_char(Lexer *l) {
    if (is_eof(l)) return '\0';
    return *l->parse_point;
}

void skip_char(Lexer *l)
{
    assert(!is_eof(l));
    
    char c = *l->parse_point;
    l->parse_point++;
    l->token_len++;

    l->loc.line_offset++;

    if (c == '\n') {
        l->loc.line_offset = 0;
        l->loc.line_number++;
    } 
}

void skip_whitespaces(Lexer *l) {
    char c;
    while ((c = peek_char(l)) != '\0') {
        if (isspace(c)) {
            skip_char(l);
        } else {
            break;
        }
    }
}

bool skip_prefix(Lexer *l, const char *prefix) {
    if (!prefix) return false;

    char *saved_point = (*l).parse_point;

    while (*prefix) {
        char c = peek_char(l);
        if (c == '\0') {
            (*l).parse_point = saved_point;
            return false;
        }
        if (c != *prefix) {
            (*l).parse_point = saved_point;
            return false;
        }
        skip_char(l);
        prefix++;
    }

    return true;
}

void skip_until(Lexer *l, const char *prefix) {
    while (!is_eof(l) && !skip_prefix(l, prefix)) {
        skip_char(l);
    }
}

bool is_identifier_begin(char c) {
    return isalpha(c) || c == '_';
}

bool is_identifier(char c) {
    return isalnum(c) || c == '_' || c == '.';
}

bool get_token(Lexer *l) {
    while (true) {
        skip_whitespaces(l);

        if (skip_prefix(l, "!")) {
            skip_until(l, "\n");
            continue; 
        }

        break;
    }

    char c = peek_char(l);
    l->token_start = l->parse_point;
    l->token_len = 0;

    if (c == '\0') {
        l->token_type = TOKEN_EOF;
        return false; 
    }

    for (size_t i = 0; i < sizeof(PUNCTS)/sizeof(PUNCTS[0]); ++i) {
        const char *prefix = PUNCTS[i];
        if (skip_prefix(l, prefix)) {
            l->token_type = (Token_Type) i;
            l->token_len = 1;
            break;
        }
    } 

    if (c == '&') { // block begin
        (*l).token_type = TOKEN_BLOCK;
        (*l).string_storage.count = 0;
        
        da_append(&l->string_storage, c);
        skip_char(l); // consume '&'

        for ( c = peek_char(l); c != '\0'; c = peek_char(l)) {
            if (is_identifier(c)) {
                da_append(&l->string_storage, c);
                skip_char(l);
            } else {
                break;
            }
        }

        da_append(&(*l).string_storage, 0);
    }

    if (is_identifier_begin(c)) {
        (*l).token_type = TOKEN_STRING;
        (*l).string_storage.count = 0;
     
        c = peek_char(l); 
        while (is_identifier(c)) { 
            da_append(&l->string_storage, c);
            skip_char(l);
            c = peek_char(l);
        }

        da_append(&l->string_storage, 0);
   
        // looking for a "(" to gather the information that we have a function call  
        {
            char *saved_parse_point = l->parse_point;
            Loc saved_loc = l->loc;
            size_t saved_token_len = l->token_len;     

            // here we may consume new line and completely mess up the location of what is 
            // actually just a string and not a function call 
            skip_whitespaces(l);
            c = peek_char(l);
            if (c == '(') {
                l->token_type = TOKEN_FUNCALL;
            } else {
                l->parse_point = saved_parse_point;
                l->loc         = saved_loc;
                l->token_len   = saved_token_len;
            }
        }

        if (strcasecmp(l->string_storage.items, "true") == 0) {
            l->token_type = TOKEN_BOOLEAN;
            l->boolean_value = true;
        } else if (strcasecmp(l->string_storage.items, "false") == 0) {
            l->token_type = TOKEN_BOOLEAN;
            l->boolean_value = false;
        }

        for (size_t i = 0; i < sizeof(KEYWORDS)/sizeof(KEYWORDS[0]); ++i) {
            if (strcasecmp(l->string_storage.items, KEYWORDS[i]) == 0) {
                l->token_type = TOKEN_KEYWORD;
                l->keyword_type = i; 
            }
        }
    }

    if ((isdigit(c) != 0) || c == '-' || c == '+') {
        bool is_float = false;
        l->int_number = 0;
        l->double_number = 0;

        int sign = 1;
        if (c == '+') {
            skip_char(l);
        } else if (c == '-') {
            sign = -1;
            skip_char(l); 
        }

        const uint64_t magnitude_limit = (uint64_t)INT64_MAX + (sign < 0);
        uint64_t magnitude = 0;
        double large_magnitude = 0.;
        bool integer_overflow = false;
        for (c = peek_char(l); c != '\0'; c = peek_char(l)) {
            if (isdigit(c)) {
                const unsigned digit = (unsigned)(c - '0');
                if (!integer_overflow && magnitude <= (magnitude_limit - digit) / 10) {
                    magnitude = magnitude * 10 + digit;
                } else {
                    if (!integer_overflow) large_magnitude = (double)magnitude;
                    integer_overflow = true;
                    large_magnitude = large_magnitude * 10. + digit;
                }
                skip_char(l);
            } else if (c == '.' || c == 'e' || c == 'E') {
                is_float = true;
                break;
            } else if (c == '_') {
                skip_char(l);
            } else {
                break;
            }
        }

        if (!is_float) {
            if (integer_overflow)
                hawaii_fatal("%s:%d: integer literal is outside the signed 64-bit range",
                             l->loc.input_path, l->loc.line_number);
            l->int_number = sign < 0 && magnitude == (uint64_t)INT64_MAX + 1
                                ? INT64_MIN
                                : sign * (int64_t)magnitude;
            l->token_type = TOKEN_INTEGER;
        } else {
            l->token_type = TOKEN_FLOAT;
            l->double_number = sign * (integer_overflow ? large_magnitude : (double)magnitude);
            if (peek_char(l) == '.') {
                skip_char(l); // consume '.'
                double fraction = 0.0;
                double divisor = 1.0;

                for (c = peek_char(l); isdigit(c); c = peek_char(l)) {
                    fraction = fraction*10.0 + (int)(c - '0');
                    divisor *= 10.0;
                    skip_char(l);
                } 
            
                l->double_number += sign * fraction/divisor;
            } 
            
            if (peek_char(l) == 'e' || peek_char(l) == 'E') {
                skip_char(l); // consume 'e' or 'E'

                int exp_sign = 1;
                c = peek_char(l);

                if (c == '+') {
                    skip_char(l);
                } else if (c == '-') {
                    exp_sign = -1;
                    skip_char(l);
                }

                int exponent_value = 0;
                for (c = peek_char(l); isdigit(c); c = peek_char(l)) {
                    const int digit = c - '0';
                    if (exponent_value > (INT_MAX - digit) / 10)
                        hawaii_fatal("%s:%d: floating-point exponent is outside the integer range",
                                     l->loc.input_path, l->loc.line_number);
                    exponent_value = exponent_value * 10 + digit;
                    skip_char(l);
                }
                
                l->double_number *= pow(10, exp_sign*exponent_value);
            }
        }
    }

    if (c == '"') {
        l->token_type = TOKEN_DQSTRING;
        skip_char(l); // consume beginning '"'
        
        (*l).string_storage.count = 0;
       
        // NOTE: this allows only for one-line strings
        // do not see the use for multi-line strings for now 
        for (c = peek_char(l); (c != '\0') && (c != '"') && (c != '\n'); c = peek_char(l)) {
            da_append(&(*l).string_storage, c);
            skip_char(l);
        }
        
        if (c != '"') {
            ERROR("%s:%d:%d: unfinished string literal", l->loc.input_path, l->loc.line_number, l->loc.line_offset);
            exit(1);
        }

        skip_char(l); // consume finishing '"'
        da_append(&(*l).string_storage, 0);
    }

    // c = peek_char(l);
    // printf("UNKNOWN symbol: %c\n", c); 
    // UNREACHABLE("get_token");

    return true; 
}

char *prefix_with_dir(const char *dir, const char *filename) {
    size_t dir_len = strlen(dir);
    size_t file_len = strlen(filename);

    char *result = malloc(dir_len + 1 + file_len + 1);
    assert(result != NULL);

    memcpy(result, dir, dir_len);
    result[dir_len] = '/';
    memcpy(result + dir_len + 1, filename, file_len);
    result[dir_len + 1 + file_len] = '\0';

    return result;
}                                                                                                                                                                                                

static bool is_generated_zero_pes(const char *value)
{
    if (value == NULL) return false;
    return strcasecmp(value, "GENERATE:ZERO") == 0 ||
           strcasecmp(value, "ZERO") == 0;
}

static bool generate_zero_pes(const char *project_dir, size_t q_size, char **so_path_out)
{
    static const char *source_filename = "generated_zero_pes.c";
    static const char *library_filename = "generated_zero_pes.so";

    char *source_path = prefix_with_dir(project_dir, source_filename);
    char *library_path = prefix_with_dir(project_dir, library_filename);
    bool result = false;

    PRINT0("\n");
    PRINT0("*****************************************************\n");
    PRINT0("Generating requested ZERO potential\n");
    PRINT0("Generalized-coordinate count: %zu\n", q_size);
    PRINT0("Generated source:             %s\n", source_path);
    PRINT0("Generated shared library:     %s\n", library_path);
    PRINT0("Compiler invocation:          cc -shared -fPIC -O2 %s -o %s\n",
           source_path, library_path);
    PRINT0("*****************************************************\n");

    FILE *fp = file_open_output(source_path, "w");

    if (fp == NULL) {
        ERROR("Failed to create generated zero-PES source '%s': %s\n",
              source_path, strerror(errno));
        goto defer;
    }

    int written = fprintf(
        fp,
        "/* Generated by HAWAIIHYBRID. */\n"
        "#include <stddef.h>\n\n"
        "double pes_lab(double *q)\n"
        "{\n"
        "    (void) q;\n"
        "    return 0.0;\n"
        "}\n\n"
        "void dpes_lab(double *q, double *dpesdq)\n"
        "{\n"
        "    (void) q;\n"
        "    for (size_t i = 0; i < %zu; ++i) dpesdq[i] = 0.0;\n"
        "}\n",
        q_size);

    if (written < 0 || fclose(fp) != 0) {
        fp = NULL;
        ERROR("Failed to write generated zero-PES source '%s': %s\n",
              source_path, strerror(errno));
        goto defer;
    }
    fp = NULL;

    if (!file_check_output_path(library_path)) goto defer;

    pid_t compiler_pid = fork();
    if (compiler_pid < 0) {
        ERROR("Failed to start C compiler for generated zero PES: %s\n",
              strerror(errno));
        goto defer;
    }

    if (compiler_pid == 0) {
        execlp("cc", "cc", "-shared", "-fPIC", "-O2", source_path,
               "-o", library_path, (char *) NULL);
        fprintf(stderr, "ERROR: failed to execute 'cc' for generated zero PES: %s\n",
                strerror(errno));
        _exit(127);
    }

    int compiler_status = 0;
    if (waitpid(compiler_pid, &compiler_status, 0) < 0) {
        ERROR("Failed while waiting for zero-PES compiler: %s\n", strerror(errno));
        goto defer;
    }

    if (!WIFEXITED(compiler_status) || WEXITSTATUS(compiler_status) != 0) {
        ERROR("C compiler failed while generating '%s'\n", library_path);
        goto defer;
    }

    INFO("Generated zero PES for %zu generalized coordinates: %s\n",
         q_size, library_path);
    *so_path_out = library_path;
    library_path = NULL;
    result = true;

defer:
    if (fp != NULL) fclose(fp);
    free(source_path);
    free(library_path);
    return result;
}
                                                                                                                                                                                                 
Output_Config setup_output_config(InputBlock *input_block, CalculationType calculation_type) {
    Output_Config oc = {0};
    oc.output_filename = input_block->output_filename;
    oc.overwrite_policy = OVERWRITE_ALWAYS;
                                                                                                                                                                                                 
    if (input_block->project_name != NULL) {
        oc.project_name = input_block->project_name;

    } else if (calculation_type != CALCULATION_PROCESSING) {
        time_t now;
        time(&now);

        struct tm *tm_info = localtime(&now);

        char buf[64];
        snprintf(buf, sizeof(buf), "run_%04d%02d%02d_%02d%02d%02d",
                 tm_info->tm_year + 1900, tm_info->tm_mon + 1, tm_info->tm_mday,
                 tm_info->tm_hour, tm_info->tm_min, tm_info->tm_sec);
        oc.project_name = strdup(buf);
    }
    
    return oc;
}

void prefix_output_filenames(const char *project_name, CalcParams *calc_params, Monomer *m1, Monomer *m2) 
{
    if (calc_params->cf_filename != NULL) calc_params->cf_filename = prefix_with_dir(project_name, calc_params->cf_filename);

    if (calc_params->sf_filename != NULL) calc_params->sf_filename = prefix_with_dir(project_name, calc_params->sf_filename);

    for (size_t i = 0; i < calc_params->num_satellite_temperatures; ++i) {
        if (calc_params->cf_filenames[i] != NULL)
            calc_params->cf_filenames[i] = prefix_with_dir(project_name, calc_params->cf_filenames[i]);
    }

    if (m1->jini_histogram_filename == NULL) m1->jini_histogram_filename = strdup(DEFAULT_JINI_HISTOGRAM_FILENAME1);
    m1->jini_histogram_filename = prefix_with_dir(project_name, m1->jini_histogram_filename);

    if (m1->jfin_histogram_filename == NULL) m1->jfin_histogram_filename = strdup(DEFAULT_JFIN_HISTOGRAM_FILENAME1);
    m1->jfin_histogram_filename = prefix_with_dir(project_name, m1->jfin_histogram_filename);

    if (m1->nswitch_histogram.filename == NULL) m1->nswitch_histogram.filename = strdup(DEFAULT_NSWITCH_HISTOGRAM_FILENAME1);
    m1->nswitch_histogram.filename = prefix_with_dir(project_name, m1->nswitch_histogram.filename);

    if (m2->jini_histogram_filename == NULL) m2->jini_histogram_filename = strdup(DEFAULT_JINI_HISTOGRAM_FILENAME2);
    m2->jini_histogram_filename = prefix_with_dir(project_name, m2->jini_histogram_filename);

    if (m2->jfin_histogram_filename == NULL) m2->jfin_histogram_filename = strdup(DEFAULT_JFIN_HISTOGRAM_FILENAME2);
    m2->jfin_histogram_filename = prefix_with_dir(project_name, m2->jfin_histogram_filename);

    if (m2->nswitch_histogram.filename == NULL) m2->nswitch_histogram.filename = strdup(DEFAULT_NSWITCH_HISTOGRAM_FILENAME2);
    m2->nswitch_histogram.filename = prefix_with_dir(project_name, m2->nswitch_histogram.filename);
}

void print_input_block(InputBlock *input_block) {
    printf("Input Block:\n");
    printf("  reduced_mass = %.5e\n", input_block->reduced_mass);
    printf("  Temperature = %.2e\n", input_block->Temperature);
    
    printf("  num_temperatures = %zu\n", input_block->num_temperatures);
    printf("  temperatures = {");
    for (size_t i = 0; i < input_block->num_temperatures; ++i) {
        printf("%.2e", input_block->temperatures[i]);
        if (i < input_block->num_temperatures - 1) printf(", ");
    }
    printf("}\n");
    
    printf("  so_potential = %s\n", input_block->so_potential);
    printf("  so_dipole_1  = %s\n", input_block->so_dipole_1);
    printf("  so_dipole_2  = %s\n", input_block->so_dipole_2);
    printf("  so_envelope  = %s\n", input_block->so_envelope);
}

void print_monomer(Monomer *monomer) {
    printf("Monomer:\n");
    printf("  t = %s\n", display_monomer_type(monomer->t));
    printf("  I = {%.5e, %.5e, %.5e}\n", monomer->II[0], monomer->II[1], monomer->II[2]);
    printf("  DJ = %.5e\n", monomer->DJ);  
    printf("  torque_cache_len        = %zu\n", monomer->torque_cache_len);
    printf("  torque_limit            = %.5e\n", monomer->torque_limit);
    printf("  jini_histogram_bins     = %zu\n", monomer->jini_histogram_bins);
    printf("  jini_histogram_max      = %.5e\n", monomer->jini_histogram_max);
    printf("  jfin_histogram_bins     = %zu\n", monomer->jfin_histogram_bins);
    printf("  jfin_histogram_max      = %.5e\n", monomer->jfin_histogram_max);
}

void print_params(CalcParams *params) {
    printf("Params:\n");
    printf("  pair state = %s\n", PAIR_STATES[params->ps]);
    printf("  calculation type = %s\n", CALCULATION_TYPES[params->calculation_type]);
    printf("  --- sampling ---\n");
    printf("  sampler_Rmin = %.5e\n", params->sampler_Rmin);
    printf("  sampler_Rmax = %.5e\n", params->sampler_Rmax);
    printf("  pesmin       = %.5e\n", params->pesmin);
    printf("  --- initial spectral moments check ---\n");
    printf("  initialM0_npoints = %zu\n", params->initialM0_npoints);
    printf("  initialM2_npoints = %zu\n", params->initialM2_npoints);
    printf("  partial_partition_function_ratio = %.5e\n", params->partial_partition_function_ratio);
    printf("  --- weights to factor in spin statistics ---\n"); 
    printf("  odd_j_spin_weight  = %.5e\n", params->odd_j_spin_weight);
    printf("  even_j_spin_weight = %.5e\n", params->even_j_spin_weight);
    // the resolved value of `identical_monomers` is reported by `resolve_identical_monomers`
    printf("  identical_monomers = %s\n",
           params->identical_monomers_setting == IDENTICAL_MONOMERS_UNSET ? "not set (will be inferred)" :
           params->identical_monomers_setting == IDENTICAL_MONOMERS_YES   ? "true" : "false");
    printf("  --- trajectory ---\n"); 
    printf("  sampling_time = %.5e\n", params->sampling_time);
    printf("  MaxTrajectoryLength = %zu\n", params->MaxTrajectoryLength);
    printf("  allow_truncating_trajectories_at_length_limit = %d\n", params->allow_truncating_trajectories_at_length_limit);
    printf("  cvode_tolerance = %.5e\n", params->cvode_tolerance);
    printf("  --- iteration parameters  ---\n"); 
    printf("  niterations = %zu\n", params->niterations);
    printf("  total_trajectories = %zu\n", params->total_trajectories); 
    printf("  --- correlation function and correlation function array calculation ONLY --- \n"); 
    printf("  cf_filename = %s\n", params->cf_filename);
    printf("  Rcut = %.5e\n", params->Rcut);
    printf("  accelerate_averaging = %d\n", params->accelerate_averaging);
    printf("  --- flux-based spectral function calculation ONLY --- \n");
    printf("  sf_filename = %s\n", params->sf_filename);
    printf("  translational_envelope = %d\n", params->translational_envelope);
    printf("  envelope_channels = %zu\n", params->envelope_channels);
    printf("  envelope_window = %s\n", params->envelope_window == ENVELOPE_WINDOW_NONE ? "NONE" : "KAISER");
    printf("  envelope_diagnostics = %d\n", params->envelope_diagnostics);
    printf("  ApproximateFrequencyMax = %.5e\n", params->ApproximateFrequencyMax);
    printf("  R0 = %.5e\n", params->R0);
    printf("  average_time_between_collisions = %.5e\n", params->average_time_between_collisions);
    printf("  average_time_between_collisions_per_j = {");
    for (size_t i = 0; i < params->num_average_time_between_collisions_per_j; ++i) {
        printf("%.5e", params->average_time_between_collisions_per_j[i]);
        if (i < params->num_average_time_between_collisions_per_j - 1) printf(", ");
    }
    printf("} (count = %zu)\n", params->num_average_time_between_collisions_per_j);
    printf("  weight_per_j = {");
    for (size_t i = 0; i < params->num_weight_per_j; ++i) {
        printf("%.5e", params->weight_per_j[i]);
        if (i < params->num_weight_per_j - 1) printf(", ");
    }
    printf("} (count = %zu)\n", params->num_weight_per_j);
    printf("  --- correlation function array calculation ONLY --- \n"); 

    printf("  num_satellite_temperatures = %zu\n", params->num_satellite_temperatures);
    printf("  satellite_temperatures = {");
    for (size_t i = 0; i < params->num_satellite_temperatures; ++i) {
        printf("%.2e", params->satellite_temperatures[i]);
        if (i < params->num_satellite_temperatures - 1) printf(", ");
    }
    printf("}\n");

    printf("  cf_filenames = {");
    for (size_t i = 0; i < params->num_satellite_temperatures; ++i) {
        printf("%s", params->cf_filenames[i]);
        if (i < params->num_satellite_temperatures - 1) printf(", ");
    }
    printf("}\n");
 
    printf("  partial_partition_function_ratios = {");
    for (size_t i = 0; i < params->num_satellite_temperatures; ++i) {
        printf("%.5e", params->partial_partition_function_ratios[i]);
        if (i < params->num_satellite_temperatures - 1) printf(", ");
    }    
    printf("}\n");
}

void print_processing_params(Processing_Params *processing_params) {
    printf("Processing_Params:\n");
    printf("  spectrum_frequency_max: %.5e\n", processing_params->spectrum_frequency_max);

    String_Builder sb = {0};
    for (size_t i = 0; i < processing_params->fs.count; ++i) {
        sb_reset(&sb);
        Funcall *f = &processing_params->fs.items[i];

        for (size_t arg_count = 0; arg_count < f->args.count; ++arg_count) {
            Funcall_Argument *arg = &f->args.items[arg_count];

            if (arg->name != NULL) {
                sb_append_format(&sb, "%s=", arg->name);
            }

            switch (arg->typ) {
                case FUNCALL_ARGUMENT_INTEGER: {
                    sb_append_format(&sb, "%zu", arg->int_number);
                    break;
                }
                case FUNCALL_ARGUMENT_STRING: {
                    sb_append_format(&sb, "\"%s\"", arg->string_storage);
                    break;
                }
                case FUNCALL_ARGUMENT_FLOAT: {
                    sb_append_format(&sb, "%.5e", arg->double_number);
                    break;
                }
                case FUNCALL_ARGUMENT_COUNT: UNREACHABLE("print_processing_params"); 
            }

            if (arg_count != f->args.count - 1) sb_append_cstring(&sb, ", "); 
        } 

        printf("  funcall: %s(%.*s)\n", processing_params->fs.items[i].name, (int)sb.count, sb.items);
    }

    sb_free(&sb);
}

bool read_entire_file(const char *path, String_Builder *sb)
{
    bool result = true;

    FILE *fp = fopen(path, "rb");
    if (fp == NULL)                 return_defer(false);
    if (fseek(fp, 0, SEEK_END) < 0) return_defer(false);
    long m = ftell(fp);
    
    if (m < 0)                      return_defer(false);
    if (fseek(fp, 0, SEEK_SET) < 0) return_defer(false);

    sb_reserve(sb, m + 1);
    fread(sb->items + sb->count, m, 1, fp);
    sb->count += m;
    sb->items[sb->count] = '\0';

    if (ferror(fp)) {
       return_defer(false);
    }

defer:
    if (!result) PRINT0("ERROR: Could not read file %s: %s", path, strerror(errno));
    if (fp) fclose(fp);
    return result;
}

void print_lexeme(Lexer *l) {
    switch (l->token_type) {
      case TOKEN_KEYWORD:  PRINT0("KEYWORD: %s\n", l->string_storage.items); break;
      case TOKEN_STRING:   PRINT0("%s: '%s'\n", TOKEN_TYPES[l->token_type], l->string_storage.items); break;
      case TOKEN_BLOCK:    PRINT0("%s: %s\n", TOKEN_TYPES[l->token_type], l->string_storage.items); break;
      case TOKEN_INTEGER:  PRINT0("%s: %"PRId64"\n", TOKEN_TYPES[l->token_type], l->int_number); break;
      case TOKEN_FLOAT:    PRINT0("%s: %.16e\n", TOKEN_TYPES[l->token_type], l->double_number); break;
      case TOKEN_DQSTRING: PRINT0("%s: \"%s\"\n", TOKEN_TYPES[l->token_type], l->string_storage.items); break;
      case TOKEN_BOOLEAN:  PRINT0("%s: %d\n", TOKEN_TYPES[l->token_type], l->boolean_value); break;
      case TOKEN_EOF:      PRINT0("EOF\n"); break;
      case TOKEN_OCURLY:   PRINT0("TOKEN: %s\n", TOKEN_TYPES[l->token_type]); break; 
      case TOKEN_CCURLY:   PRINT0("TOKEN: %s\n", TOKEN_TYPES[l->token_type]); break; 
      case TOKEN_COMMA:    PRINT0("TOKEN: %s\n", TOKEN_TYPES[l->token_type]); break; 
      case TOKEN_EQ:       PRINT0("TOKEN: %s\n", TOKEN_TYPES[l->token_type]); break; 
      case TOKEN_COUNT:    UNREACHABLE("print_lexeme");
      default: {
        PRINT0("TOKEN: %s\n", TOKEN_TYPES[l->token_type]);
        break;
      }
    }
}

void print_lexemes(Lexer *l)
{
    for (; get_token(l); ) {
       print_lexeme(l); 
    } 

    assert(get_token(l) == TOKEN_EOF);
}

void expect_one_of_tokens(Lexer *l, int count, ...) {
    Token_Type t = l->token_type;

    va_list args;
    va_start(args, count);
    
    String_Builder sb = {0};

    for (int i = 0; i < count; ++i) {
        Token_Type expected = va_arg(args, Token_Type);
        if (t == expected) {
            va_end(args);
            return;
        }
    }

    va_start(args, count); // reset va_args

    bool print_boolean_hint = false;

    for (int i = 0; i < count; ++i) {
        Token_Type expected = va_arg(args, Token_Type);
        if (expected == TOKEN_BOOLEAN) {
            print_boolean_hint = true;
        }

        sb_append_format(&sb, "'%s'", TOKEN_TYPES[expected]);

        if (i < count - 1) sb_append_cstring(&sb, " or "); 
    }
    
    va_end(args);

    PRINT0("ERROR: %s:%d:%d: expected one of [%s] but got '%s'\n", 
            l->loc.input_path, l->loc.line_number, l->loc.line_offset,
            sb.items, TOKEN_TYPES[t]);
        
    if (print_boolean_hint) {
        PRINT0("Use TRUE and FALSE for boolean values\n");
    }

    sb_free(&sb); 
    exit(1);
}

void expect_token(Lexer *l, Token_Type expected) 
{
    Token_Type t = l->token_type;

    if (t != expected) {
        switch (t) {
            case TOKEN_KEYWORD:
            case TOKEN_BLOCK:
            case TOKEN_STRING: {
               PRINT0("ERROR: %s:%d:%d: expected token of type %s but got '%s' of type %s\n", 
                        l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len + 1,
                        TOKEN_TYPES[expected], l->string_storage.items, TOKEN_TYPES[t]);
               break; 
           }
           case TOKEN_DQSTRING: {
               PRINT0("ERROR: %s:%d:%d: expected token of type %s but got \"%s\" of type %s\n", 
                        l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len + 1,
                        TOKEN_TYPES[expected], l->string_storage.items, TOKEN_TYPES[t]);
               break; 
           }
           case TOKEN_COMMA:
           case TOKEN_OCURLY:
           case TOKEN_CCURLY:
           case TOKEN_OPAREN:
           case TOKEN_CPAREN:
           case TOKEN_EQ: {
               PRINT0("ERROR: %s:%d:%d: expected token of type %s but got punctuation token \"%s\" \n", 
                        l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len + 1,
                        TOKEN_TYPES[expected], TOKEN_TYPES[t]);
               break; 
           }
           case TOKEN_EOF: {
               PRINT0("ERROR: %s:%d:%d: expected token of type %s but got %s\n", 
                        l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len + 1,
                        TOKEN_TYPES[expected], TOKEN_TYPES[t]);
               break; 
           }
           case TOKEN_BOOLEAN: {
               PRINT0("ERROR: %s:%d:%d: expected token of type %s but got %s of type %s\n", 
                        l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len + 1,
                        TOKEN_TYPES[expected], BOOLEAN_AS_STR[l->boolean_value], TOKEN_TYPES[t]);
               break; 
           }
           case TOKEN_FLOAT: {
               PRINT0("ERROR: %s:%d:%d: expected token of type %s but got %.5e of type %s\n", 
                        l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len + 1,
                        TOKEN_TYPES[expected], l->double_number, TOKEN_TYPES[t]);
               break; 
           }
           case TOKEN_FUNCALL: { 
                PRINT0("ERROR: %s:%d:%d: expected token of type %s but got %s of type %s\n",
                       l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len + 1,
                       TOKEN_TYPES[expected], l->string_storage.items, TOKEN_TYPES[t]);
                break;
           }
           case TOKEN_COUNT: UNREACHABLE("expect_token"); 
           default: { 
               UNREACHABLE("expect_token"); 
           }
        }

        if (expected == TOKEN_BOOLEAN) {
            PRINT0("Use TRUE and FALSE for boolean values\n");
        }

        exit(1);
    }
}

void get_and_expect_token(Lexer *l, Token_Type token) {
    get_token(l);
    expect_token(l, token);
}

/**
 * @brief Read the shared input block before validating options for the selected calculation.
 *
 * Track explicit options separately from defaults so validation can reject unsupported input.
 */
void parse_input_block(Lexer *l, InputBlock *input_block, CalcParams *params) {
    Satellite_Temperatures st = {0};
    Temperatures temperatures = {0};
    CF_Filenames cf_filenames = {0};
    Partial_Partition_Function_Ratios ppfs = {0};
    AverageTimeBetweenCollisionsPerJ atbc_per_j = {0};
    WeightPerJ weight_per_j = {0};

    while (true) {
        get_token(l);
        if ((l->token_type == TOKEN_BLOCK) && (strcasecmp(l->string_storage.items, "&END") == 0)) {
            //print_lexeme(l);
            break; 
        }

        expect_token(l, TOKEN_KEYWORD);
        Keyword keyword_type = l->keyword_type;

        get_and_expect_token(l, TOKEN_EQ);
        
        Token_Type expect_token = EXPECT_TOKEN_AFTER_KEYWORD[keyword_type]; 
        get_and_expect_token(l, expect_token);

        switch (keyword_type) {
            case KEYWORD_SF_FILENAME:
            case KEYWORD_APPROXIMATEFREQUENCYMAX:
            case KEYWORD_NITERATIONS:
            case KEYWORD_IDENTICAL_MONOMERS:
            case KEYWORD_SO_DIPOLE:
            case KEYWORD_SO_DIPOLE_1:
            case KEYWORD_SO_DIPOLE_2:
            case KEYWORD_TRANSLATIONAL_ENVELOPE:
            case KEYWORD_ENVELOPE_CHANNELS:
            case KEYWORD_SO_ENVELOPE:
            case KEYWORD_ENVELOPE_WINDOW:
            case KEYWORD_ENVELOPE_DIAGNOSTICS:
            case KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS:
            case KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J:
            case KEYWORD_WEIGHT_PER_J:
                input_block->spectrum_keyword = KEYWORDS[keyword_type];
                break;
            default:
                break;
        }

        switch (keyword_type) {
            case KEYWORD_PROJECT_NAME: {
                input_block->project_name = strdup(l->string_storage.items);
            } break;

            case KEYWORD_OUTPUT_FILENAME: {
                input_block->output_filename = strdup(l->string_storage.items);
            } break;

            case KEYWORD_CALCULATION_TYPE: {
                if (strcasecmp(l->string_storage.items, "FLUX") == 0) {
                    params->calculation_type = CALCULATION_FLUX;
                } else if (strcasecmp(l->string_storage.items, "CORRELATION_SINGLE") == 0) {
                    params->calculation_type = CALCULATION_CORRELATION_SINGLE;
                } else if (strcasecmp(l->string_storage.items, "CORRELATION_ARRAY") == 0) {
                    params->calculation_type = CALCULATION_CORRELATION_ARRAY;
                } else if (strcasecmp(l->string_storage.items, "CALCULATE_PHASE_SPACE_M0") == 0) {
                    params->calculation_type = CALCULATION_PHASE_SPACE_M0;
                } else if (strcasecmp(l->string_storage.items, "CALCULATE_PHASE_SPACE_M2") == 0) {
                    params->calculation_type = CALCULATION_PHASE_SPACE_M2;
                } else if (strcasecmp(l->string_storage.items, "PROCESSING") == 0) {
                    params->calculation_type = CALCULATION_PROCESSING;
                } else if (strcasecmp(l->string_storage.items,
                                      "FLUX_TRANSITION_FREQUENCY_SAMPLING") == 0) {
                    params->calculation_type = CALCULATION_FLUX_TRANSITION_FREQUENCY_SAMPLING;
                } else if (strcasecmp(l->string_storage.items, "NMZ_FLUX") == 0) {
                    params->calculation_type = CALCULATION_NMZ_FLUX;
                } else if (strcasecmp(l->string_storage.items, "ROTOR_BATH_DYNAMICS") == 0) {
                    params->calculation_type = CALCULATION_ROTOR_BATH_DYNAMICS;
                } else if (strcasecmp(l->string_storage.items, "GORDON_LINEWIDTHS") == 0) {
                    hawaii_fatal("Use CALCULATION_TYPE = FLUX and OBSERVABLE = GORDON_LINEWIDTHS");
                } else if (strcasecmp(l->string_storage.items, "PARTITION_FUNCTION") == 0) {
                    params->calculation_type = CALCULATION_PARTITION_FUNCTION;
                } else if (strcasecmp(l->string_storage.items, "MANUAL") == 0) {
                    params->calculation_type = CALCULATION_MANUAL;
                } else {
                    PRINT0("ERROR: %s:%d:%d: unknown calculation type '%s'\n", 
                            l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len+1, l->string_storage.items);
                    PRINT0("Available calculation types:\n");
                    
                    for (size_t i = 1; i < sizeof(CALCULATION_TYPES)/sizeof(CALCULATION_TYPES[0]); ++i) {
                        PRINT0("  %s\n", CALCULATION_TYPES[i]);
                    }

                    exit(1);
                }

                break;
            }
            case KEYWORD_OBSERVABLE:
                input_block->has_observable = true;
                if (strcasecmp(l->string_storage.items, "SPECTRUM") == 0) {
                    params->flux_observable = FLUX_OBSERVABLE_SPECTRUM;
                } else if (strcasecmp(l->string_storage.items, "GORDON_LINEWIDTHS") == 0) {
                    params->flux_observable = FLUX_OBSERVABLE_GORDON_LINEWIDTHS;
                } else {
                    hawaii_fatal("Unknown OBSERVABLE '%s' for FLUX. Use SPECTRUM or "
                                 "GORDON_LINEWIDTHS",
                                 l->string_storage.items);
                }
                break;
            case KEYWORD_PAIR_STATE: {
                if (strcasecmp(l->string_storage.items, "FREE_AND_METASTABLE") == 0) {
                    params->ps = PAIR_STATE_FREE_AND_METASTABLE;
                } else if (strcasecmp(l->string_storage.items, "BOUND") == 0) {
                    params->ps = PAIR_STATE_BOUND;
                } else if (strcasecmp(l->string_storage.items, "ALL") == 0) {
                    params->ps = PAIR_STATE_ALL;
                } else {
                    PRINT0("ERROR: %s:%d:%d: unknown pair state '%s'\n", 
                            l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len+1, l->string_storage.items);
                    PRINT0("Available pair states:\n");

                    for (size_t i = 0; i < sizeof(PAIR_STATES)/sizeof(PAIR_STATES[0]); ++i) {
                        PRINT0("  %s\n", PAIR_STATES[i]);
                    }

                    exit(1);
                }

                break;
            }
            case KEYWORD_NMZ_KMAX: params->nmz_kmax = l->int_number; break;
            case KEYWORD_NMZ_LAGS:
                if (l->int_number < 0 || (uint64_t)l->int_number > SIZE_MAX)
                    hawaii_fatal("NMZ_LAGS must be a nonnegative representable integer");
                params->nmz_lags = l->int_number;
                break;
            case KEYWORD_NMZ_LAG_STEP: params->nmz_lag_step = l->double_number; break;
            case KEYWORD_NMZ_ESCAPE_RADIUS:
                params->nmz_escape_radius = l->double_number;
                input_block->has_nmz_escape_radius = true;
                break;
            case KEYWORD_NMZ_TRIANGULAR: params->nmz_triangular = l->boolean_value; break;
            case KEYWORD_COAR_MODE:
                input_block->coar.mode = strdup(l->string_storage.items);
                break;
            case KEYWORD_COAR_ESCAPE_RADIUS:
                hawaii_fatal("COAR_ESCAPE_RADIUS is obsolete. ROTOR_BATH_DYNAMICS uses R0 for "
                             "entry and exit");
                break;
            case KEYWORD_PRESSURE:
                input_block->pressure_torr = l->double_number;
                input_block->has_pressure = true;
                break;
            case KEYWORD_IMPACT_PARAMETER_MAX:
                input_block->gordon_keyword = KEYWORDS[keyword_type];
                params->impact_parameter_max = l->double_number;
                break;
            case KEYWORD_PAIR_REDUCED_MASS:
                input_block->reduced_mass = l->double_number;
                break;
            case KEYWORD_SO_POTENTIAL:            input_block->so_potential = strdup(l->string_storage.items); break;
            case KEYWORD_SO_DIPOLE: {
                 input_block->so_dipole_1 = strdup(l->string_storage.items); 
                 input_block->so_dipole_2 = strdup(l->string_storage.items); 
                 break;
            }
            case KEYWORD_SO_DIPOLE_1: input_block->so_dipole_1 = strdup(l->string_storage.items); break; 
            case KEYWORD_SO_DIPOLE_2: input_block->so_dipole_2 = strdup(l->string_storage.items); break;

            case KEYWORD_TRANSLATIONAL_ENVELOPE: params->translational_envelope = l->boolean_value; break;
            case KEYWORD_SO_ENVELOPE: input_block->so_envelope = strdup(l->string_storage.items); break;
            case KEYWORD_ENVELOPE_DIAGNOSTICS: params->envelope_diagnostics = l->boolean_value; break;
            case KEYWORD_ENVELOPE_CHANNELS: {
                if (l->int_number <= 0 || (uint64_t)l->int_number > SIZE_MAX) {
                    hawaii_fatal("ENVELOPE_CHANNELS must be a positive representable integer");
                }
                params->envelope_channels = (size_t)l->int_number;
                break;
            }
            case KEYWORD_ENVELOPE_WINDOW: {
                if (strcasecmp(l->string_storage.items, "KAISER") == 0) {
                    params->envelope_window = ENVELOPE_WINDOW_KAISER;
                } else if (strcasecmp(l->string_storage.items, "NONE") == 0) {
                    params->envelope_window = ENVELOPE_WINDOW_NONE;
                } else {
                    hawaii_fatal("ENVELOPE_WINDOW must be KAISER or NONE");
                }
                break;
            }

            case KEYWORD_TEMPERATURE: input_block->Temperature = l->double_number; break;
            case KEYWORD_TEMPERATURES: {
               while(true) {
                   get_and_expect_token(l, TOKEN_FLOAT);
                   da_append(&temperatures, l->double_number);
   
                   get_token(l); 
                   expect_one_of_tokens(l, 2, TOKEN_COMMA, TOKEN_CCURLY);
                   if (l->token_type == TOKEN_CCURLY) break;
               }

               input_block->temperatures = temperatures.items; 
               input_block->num_temperatures = temperatures.count;
               break;
            }
            case KEYWORD_SATELLITE_TEMPERATURES:  {
               while(true) {
                   get_and_expect_token(l, TOKEN_FLOAT);
                   da_append(&st, l->double_number);
   
                   get_token(l); 
                   expect_one_of_tokens(l, 2, TOKEN_COMMA, TOKEN_CCURLY);
                   if (l->token_type == TOKEN_CCURLY) break;
               }

               params->satellite_temperatures = st.items; 
               params->num_satellite_temperatures = st.count;
               break;
            }
            case KEYWORD_NITERATIONS:             params->niterations = l->int_number; break;
            case KEYWORD_TOTAL_TRAJECTORIES:
                if (l->int_number < 0 || (uint64_t)l->int_number > SIZE_MAX)
                    hawaii_fatal("TOTAL_TRAJECTORIES must be a nonnegative representable integer");
                params->total_trajectories = l->int_number;
                break;
            case KEYWORD_CVODE_TOLERANCE:         params->cvode_tolerance = l->double_number; break;
            case KEYWORD_SAMPLING_TIME:           params->sampling_time = l->double_number; break;
            case KEYWORD_MAXTRAJECTORYLENGTH:
                if (l->int_number < 0 || (uint64_t)l->int_number > SIZE_MAX)
                    hawaii_fatal("MAXTRAJECTORYLENGTH must be a nonnegative representable integer");
                params->MaxTrajectoryLength = l->int_number;
                break;
            case KEYWORD_SAMPLER_RMIN:            params->sampler_Rmin = l->double_number; break;
            case KEYWORD_SAMPLER_RMAX:            params->sampler_Rmax = l->double_number; break;
            case KEYWORD_PESMIN:                  params->pesmin = l->double_number; break;
            case KEYWORD_INITIALM0_NPOINTS:       params->initialM0_npoints = l->int_number; break;
            case KEYWORD_INITIALM2_NPOINTS:       params->initialM2_npoints = l->int_number; break;
            case KEYWORD_HEP_M0_NITERATIONS:      params->hep_m0_niterations = l->int_number; break;
            case KEYWORD_HEP_M0_NPOINTS:          params->hep_m0_npoints = l->int_number; break;
            case KEYWORD_HEP_M2_NITERATIONS:      params->hep_m2_niterations = l->int_number; break;
            case KEYWORD_HEP_M2_NPOINTS:          params->hep_m2_npoints = l->int_number; break;
            case KEYWORD_HEP_PPF_NITERATIONS:     params->hep_ppf_niterations = l->int_number; break;
            case KEYWORD_HEP_PPF_NPOINTS:         params->hep_ppf_npoints = l->int_number; break;
            case KEYWORD_SF_FILENAME:             params->sf_filename = strdup(l->string_storage.items); break;
            case KEYWORD_CF_FILENAME:             params->cf_filename = strdup(l->string_storage.items); break;
            case KEYWORD_CF_BURN_IN_TOLERANCE:
                input_block->has_cf_burn_in_tolerance = true;
                params->rotor_bath_cf_burn_in_tolerance = l->double_number;
                break;
            case KEYWORD_CF_FILENAMES: {
                while (true) {
                    get_and_expect_token(l, TOKEN_DQSTRING);
                    da_append(&cf_filenames, NULL);
                    cf_filenames.items[cf_filenames.count-1] = strdup(l->string_storage.items);

                    get_token(l);
                    expect_one_of_tokens(l, 2, TOKEN_COMMA, TOKEN_CCURLY);
                    if (l->token_type == TOKEN_CCURLY) break;
                } 

                params->cf_filenames = (const char**) cf_filenames.items;
                break;
            }
            case KEYWORD_R0:                      params->R0 = l->double_number; break;
            case KEYWORD_RCUT:                    params->Rcut = l->double_number; break;
            case KEYWORD_PARTIAL_PARTITION_FUNCTION_RATIO: params->partial_partition_function_ratio = l->double_number; break;
            case KEYWORD_PARTIAL_PARTITION_FUNCTION_RATIOS: {
                while (true) {
                   get_and_expect_token(l, TOKEN_FLOAT);
                   da_append(&ppfs, l->double_number);
   
                   get_token(l); 
                   expect_one_of_tokens(l, 2, TOKEN_COMMA, TOKEN_CCURLY);
                   if (l->token_type == TOKEN_CCURLY) break;
                } 

                params->partial_partition_function_ratios = ppfs.items;
                break;
            }
            case KEYWORD_APPROXIMATEFREQUENCYMAX: params->ApproximateFrequencyMax = l->double_number; break;
            case KEYWORD_ODD_J_SPIN_WEIGHT:       params->odd_j_spin_weight = l->double_number; break;
            case KEYWORD_EVEN_J_SPIN_WEIGHT:      params->even_j_spin_weight = l->double_number; break;
            case KEYWORD_IDENTICAL_MONOMERS:      params->identical_monomers_setting = l->boolean_value ? IDENTICAL_MONOMERS_YES : IDENTICAL_MONOMERS_NO; break;
            case KEYWORD_ACCELERATE_AVERAGING:    params->accelerate_averaging = l->boolean_value; break;
            case KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS:
                if (!isfinite(l->double_number) || l->double_number < 0.)
                    hawaii_fatal(
                        "AVERAGE_TIME_BETWEEN_COLLISIONS requires a finite, nonnegative mean");
                params->average_time_between_collisions = l->double_number;
                break;
            case KEYWORD_AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J: {
               while(true) {
                   get_and_expect_token(l, TOKEN_FLOAT);
                   if (!isfinite(l->double_number) || l->double_number < 0.)
                       hawaii_fatal("AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J requires finite, "
                                    "nonnegative means (kappa=%zu)",
                                    atbc_per_j.count + 1);
                   da_append(&atbc_per_j, l->double_number);

                   get_token(l);
                   expect_one_of_tokens(l, 2, TOKEN_COMMA, TOKEN_CCURLY);
                   if (l->token_type == TOKEN_CCURLY) break;
               }

               params->average_time_between_collisions_per_j = atbc_per_j.items;
               params->num_average_time_between_collisions_per_j = atbc_per_j.count;
               break;
            }
            case KEYWORD_WEIGHT_PER_J: {
               while(true) {
                   get_and_expect_token(l, TOKEN_FLOAT);
                   da_append(&weight_per_j, l->double_number);

                   get_token(l);
                   expect_one_of_tokens(l, 2, TOKEN_COMMA, TOKEN_CCURLY);
                   if (l->token_type == TOKEN_CCURLY) break;
               }

               params->weight_per_j = weight_per_j.items;
               params->num_weight_per_j = weight_per_j.count;
               break;
            }
            default: {
                PRINT0("ERROR: %s:%d:%d: keyword '%s' cannot be used within &INPUT block\n",
                       l->loc.input_path, l->loc.line_number,
                       l->loc.line_offset - (int)l->token_len + 1, KEYWORDS[keyword_type]);
                exit(1);
            }
        }
    }

    if (st.count != cf_filenames.count) {
        PRINT0("ERROR: Satellite temperature count (%s = %zu) does not match correlation filename count (%s = %zu)\n",
                KEYWORDS[KEYWORD_SATELLITE_TEMPERATURES], st.count,
                KEYWORDS[KEYWORD_CF_FILENAMES], cf_filenames.count);
        exit(1);
    }

    if (params->weight_per_j != NULL && params->average_time_between_collisions_per_j != NULL) {
        if (params->num_weight_per_j != params->num_average_time_between_collisions_per_j) {
            PRINT0("ERROR: WEIGHT_PER_J array length (%zu) must match AVERAGE_TIME_BETWEEN_COLLISIONS_PER_J array length (%zu)\n",
                   params->num_weight_per_j, params->num_average_time_between_collisions_per_j);
            exit(1);
        }
    }
}

/**
 * @brief Parse a monomer and, for the first monomer, any selected Gordon rotational lines.
 *
 * The optional calculation parameters belong to the first monomer's line selection;
 * the calculation type is checked after reading all configuration blocks.
 * @return Whether this block explicitly specified INITIAL_J.
 */
static bool parse_monomer_block(Lexer *l, Monomer *m, CalcParams *params,
                                const char **gordon_keyword) {
    m->initial_j = -1.0;
    bool has_initial_j = false;

    while (true) {
        get_token(l);
        if ((l->token_type == TOKEN_BLOCK) && (strcasecmp(l->string_storage.items, "&END") == 0)) {
            //print_lexeme(l);
            return has_initial_j;
        }

        expect_token(l, TOKEN_KEYWORD);
        Keyword keyword_type = l->keyword_type;
        Token_Type expect_token = EXPECT_TOKEN_AFTER_KEYWORD[keyword_type]; 

        get_and_expect_token(l, TOKEN_EQ);
        get_and_expect_token(l, expect_token);

        switch (keyword_type) {
            case KEYWORD_MONOMER_TYPE: {
                if (strcasecmp(l->string_storage.items, "ATOM") == 0) {
                    m->t = ATOM;
                } else if (strcasecmp(l->string_storage.items, "LINEAR_MOLECULE") == 0) {
                    m->t = LINEAR_MOLECULE;
                } else if (strcasecmp(l->string_storage.items, "LINEAR_MOLECULE_REQ_INTEGER") == 0) {
                    m->t = LINEAR_MOLECULE_REQ_INTEGER;
                } else if (strcasecmp(l->string_storage.items, "LINEAR_MOLECULE_REQ_HALFINTEGER") == 0) {
                    m->t = LINEAR_MOLECULE_REQ_HALFINTEGER;
                } else if (strcasecmp(l->string_storage.items, "ROTOR") == 0) {
                    m->t = ROTOR;
                } else {
                    PRINT0("ERROR: %s:%d:%d: unknown monomer type '%s'\n", 
                            l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len+1, l->string_storage.items);
                    PRINT0("Available monomer_block types:\n");
                    for (size_t i = 0; i < sizeof(MONOMER_TYPES)/sizeof(MONOMER_TYPES[0]); ++i) {
                        PRINT0(" %s\n", display_monomer_type(MONOMER_TYPES[i])); 
                    }
                    exit(1);
                }
                
                break;
            }
            case KEYWORD_MASS:
                if (!(l->double_number > 0.) || !isfinite(l->double_number))
                    hawaii_fatal("MASS in &MONOMER must be finite and positive in electron masses");
                m->mass = l->double_number;
                break;
            case KEYWORD_DJ: m->DJ = l->double_number; break; 
            case KEYWORD_II: {
               get_and_expect_token(l, TOKEN_FLOAT);
               m->II[0] = l->double_number;
               get_and_expect_token(l, TOKEN_COMMA);
               
               get_and_expect_token(l, TOKEN_FLOAT);
               m->II[1] = l->double_number;
               get_and_expect_token(l, TOKEN_COMMA);
               
               get_and_expect_token(l, TOKEN_FLOAT);
               m->II[2] = l->double_number;

               get_and_expect_token(l, TOKEN_CCURLY);
               break;
            }
            case KEYWORD_INITIAL_J:
                m->initial_j = l->double_number;
                has_initial_j = true;
                break;
            case KEYWORD_J_MIN:
            case KEYWORD_J_MAX: {
                if (!params)
                    hawaii_fatal("%s belongs in the first &MONOMER block", KEYWORDS[keyword_type]);
                if (l->int_number < 0 || l->int_number >= INT_MAX)
                    hawaii_fatal("%s must be an integer between 0 and INT_MAX - 1",
                                 KEYWORDS[keyword_type]);
                const size_t j = (size_t)l->int_number;
                if (keyword_type == KEYWORD_J_MIN) {
                    params->gordon_j_min = j;
                } else {
                    params->gordon_j_max = j;
                }
                *gordon_keyword = KEYWORDS[keyword_type];
                break;
            }
            case KEYWORD_TORQUE_CACHE_LEN:           m->torque_cache_len = l->int_number; break;
            case KEYWORD_TORQUE_LIMIT:               m->torque_limit = l->double_number; break;
            case KEYWORD_NSWITCH_HISTOGRAM_BINS:     m->nswitch_histogram.nbins = l->int_number; break; 
            case KEYWORD_NSWITCH_HISTOGRAM_MAX:      m->nswitch_histogram.max = l->double_number; break; 
            case KEYWORD_NSWITCH_HISTOGRAM_FILENAME: m->nswitch_histogram.filename = strdup(l->string_storage.items); break;
            case KEYWORD_JINI_HISTOGRAM_BINS:        m->jini_histogram_bins = l->int_number; break;
            case KEYWORD_JINI_HISTOGRAM_MAX:         m->jini_histogram_max = l->double_number; break;
            case KEYWORD_JINI_HISTOGRAM_FILENAME:    m->jini_histogram_filename = strdup(l->string_storage.items); break;
            case KEYWORD_JFIN_HISTOGRAM_BINS:        m->jfin_histogram_bins = l->int_number; break;
            case KEYWORD_JFIN_HISTOGRAM_MAX:         m->jfin_histogram_max = l->double_number; break;
            case KEYWORD_JFIN_HISTOGRAM_FILENAME:    m->jfin_histogram_filename = strdup(l->string_storage.items); break;
 
            default: {
                PRINT0("ERROR: %s:%d:%d: keyword '%s' cannot be used within &MONOMER block\n",
                       l->loc.input_path, l->loc.line_number,
                       l->loc.line_offset - (int)l->token_len + 1, KEYWORDS[keyword_type]);
                exit(1);
            } 
        }
    }
}

void stack_push_with_type(Processing_Stack *stack, void *item, Stack_Item_Type typ, Loc *loc); 

void parse_processing_block(Lexer *l, Processing_Params *processing_params) 
{
    while (true) {
        get_token(l);
        if ((l->token_type == TOKEN_BLOCK) && (strcasecmp(l->string_storage.items, "&END") == 0)) {
            //print_lexeme(l);
            return;
        }

        expect_one_of_tokens(l, 3, TOKEN_KEYWORD, TOKEN_FUNCALL, TOKEN_FLOAT);

        switch (l->token_type) {
        case TOKEN_FLOAT: {
            Funcall f = {
                .name = "PUSH_FLOAT",
                .loc = l->loc, 
            };
            Funcall_Argument arg = {
                .typ = FUNCALL_ARGUMENT_FLOAT,
                .double_number = l->double_number,
                .value_loc = l->loc,
            };
            da_append(&f.args, arg);
            da_append(&processing_params->fs, f);
        } break; 

        case TOKEN_KEYWORD: {
            get_and_expect_token(l, TOKEN_EQ);
            get_and_expect_token(l, EXPECT_TOKEN_AFTER_KEYWORD[l->keyword_type]);

            switch (l->keyword_type) {
                case KEYWORD_SPECTRUM_FREQUENCY_MAX: processing_params->spectrum_frequency_max = l->double_number; break; 
                default: {
                    PRINT0("ERROR: %s:%d:%d: keyword '%s' cannot be used within &PROCESSING block\n",
                           l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len+1, l->string_storage.items);
                    exit(1);
                }
            }
        } break;

        case TOKEN_FUNCALL: {
            Funcall f = {0};

            bool funcall_is_available = false;
            for (size_t i = 0; i < sizeof(AVAILABLE_FUNCS)/sizeof(AVAILABLE_FUNCS[0]); ++i) {
                if (strcasecmp(l->string_storage.items, AVAILABLE_FUNCS[i]) == 0) {
                    funcall_is_available = true;
                    break;
                }
            }
            if (!funcall_is_available) {
                PRINT0("ERROR: %s:%d:%d: funcall '%s' is unknown and cannot be used within PROCESSING block\n",
                        l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len+1, l->string_storage.items);

                exit(1); 
            }

            f.name = strdup(l->string_storage.items);
            f.loc = (Loc) {
                .input_path = strdup(l->loc.input_path),
                .line_number = l->loc.line_number,
                .line_offset = l->loc.line_offset-(int)l->token_len+1,
            }; 

            get_and_expect_token(l, TOKEN_OPAREN);
            
            bool finished = false;
            while (!finished) {
                Funcall_Argument arg = {0};

                get_token(l);
                expect_one_of_tokens(l, 6, TOKEN_CPAREN, TOKEN_STRING, TOKEN_COMMA, TOKEN_INTEGER, TOKEN_DQSTRING, TOKEN_FLOAT);
               
                if (l->token_type == TOKEN_STRING) {
                    arg.name = strdup(l->string_storage.items);
                    arg.name_loc = (Loc) {
                        .input_path = strdup(l->loc.input_path),
                        .line_number = l->loc.line_number,
                        .line_offset = l->loc.line_offset-(int)l->token_len+1,
                    };

                    get_and_expect_token(l, TOKEN_EQ);
                    get_token(l);
                } 

                switch (l->token_type) {
                    case TOKEN_INTEGER: {
                      arg.typ = FUNCALL_ARGUMENT_INTEGER;
                      arg.int_number = l->int_number;
                      arg.value_loc = (Loc) {
                          .input_path = strdup(l->loc.input_path),
                          .line_number = l->loc.line_number,
                          .line_offset = l->loc.line_offset-(int)l->token_len+1,
                      };
                      da_append(&f.args, arg);
                      break;
                    }
                    case TOKEN_DQSTRING: {
                      arg.typ = FUNCALL_ARGUMENT_STRING;
                      arg.string_storage = strdup(l->string_storage.items);
                      arg.value_loc = (Loc) {
                          .input_path = strdup(l->loc.input_path),
                          .line_number = l->loc.line_number,
                          .line_offset = l->loc.line_offset-(int)l->token_len+1,
                      };
                      da_append(&f.args, arg);
                      break;
                    }
                    case TOKEN_FLOAT: {
                      arg.typ = FUNCALL_ARGUMENT_FLOAT;
                      arg.double_number = l->double_number;
                      arg.value_loc = (Loc) {
                          .input_path = strdup(l->loc.input_path),
                          .line_number = l->loc.line_number,
                          .line_offset = l->loc.line_offset-(int)l->token_len+1,
                      };
                      da_append(&f.args, arg);
                      break;
                    }
                    case TOKEN_COMMA: {
                      break;
                    }
                    case TOKEN_CPAREN: {
                      finished = true;
                      break;
                    }
                    default: {
                      PRINT0("ERROR: %s:%d:%d: unexpected argument\n",
                              l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len+1);
                      exit(1);
                    } 
                }
            }

            da_append(&processing_params->fs, f);
        } break;

        default: UNREACHABLE("parse_processing_block");
        } 
    }
}

/** @brief Test whether FLUX is configured for Gordon linewidths. */
static bool gordon_linewidths_selected(const CalcParams *params) {
    return params->calculation_type == CALCULATION_FLUX &&
           params->flux_observable == FLUX_OBSERVABLE_GORDON_LINEWIDTHS;
}

void parse_params(Lexer *l, CalcParams *calc_params, InputBlock *input_block, Monomer *m1,
                  Monomer *m2, Processing_Params *processing_params) {
    size_t monomer_blocks_count = 0;
    Monomer *m = m1;

    while (true) { 
        get_token(l);
        if (is_eof(l)) break;

        expect_token(l, TOKEN_BLOCK);

        if (strcasecmp(l->string_storage.items, "&END") == 0) {
            PRINT0("ERROR: %s:%d:%d: found '%s' without corresponding block beginning\n", 
                    l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len+1, l->string_storage.items);
            exit(1);
        } else if (strcasecmp(l->string_storage.items, "&INPUT") == 0) {
            parse_input_block(l, input_block, calc_params);
        } else if (strcasecmp(l->string_storage.items, "&MONOMER") == 0) {
            if (monomer_blocks_count >= 2) {
                PRINT0("ERROR: %s:%d:%d: only two &MONOMER blocks could be defined\n", l->loc.input_path, l->loc.line_number, l->loc.line_offset);
                exit(1);
            }

            input_block->has_initial_j[monomer_blocks_count] = parse_monomer_block(
                l, m, monomer_blocks_count == 0 ? calc_params : NULL, &input_block->gordon_keyword);

            m = m2;
            monomer_blocks_count++; 
        } else if (strcasecmp(l->string_storage.items, "&PROCESSING") == 0) {
            parse_processing_block(l, processing_params);

        } else {
            PRINT0("ERROR: %s:%d:%d: found unknown block name '%s'\n",
                   l->loc.input_path, l->loc.line_number, l->loc.line_offset-(int)l->token_len+1,
                   l->string_storage.items);
            PRINT0("  Expected block names:\n");
            for (size_t i = 0; i < sizeof(BLOCK_NAMES)/sizeof(BLOCK_NAMES[0]); ++i) {
                PRINT0("    %s\n", BLOCK_NAMES[i]);
            }

            exit(1);
        }
    }

    const CalculationType type = calc_params->calculation_type;
    if (type == CALCULATION_NONE) {
        PRINT0("ERROR: Required field missing: '%s'\n", KEYWORDS[KEYWORD_CALCULATION_TYPE]);
        exit(1);
    }
    if (input_block->has_observable && type != CALCULATION_FLUX)
        hawaii_fatal("OBSERVABLE is supported only for CALCULATION_TYPE = FLUX");
    if ((m1->mass > 0. || m2->mass > 0.) && type != CALCULATION_ROTOR_BATH_DYNAMICS)
        hawaii_fatal("MASS in &MONOMER is unsupported for CALCULATION_TYPE = %s. "
                     "It applies to ROTOR_BATH_DYNAMICS",
                     CALCULATION_TYPES[type]);

    if (input_block->has_cf_burn_in_tolerance && type != CALCULATION_ROTOR_BATH_DYNAMICS)
        hawaii_fatal("CF_BURN_IN_TOLERANCE is unsupported for CALCULATION_TYPE = %s",
                     CALCULATION_TYPES[type]);

    const bool gordon = gordon_linewidths_selected(calc_params);
    if (input_block->has_pressure && !gordon && type != CALCULATION_ROTOR_BATH_DYNAMICS) {
        hawaii_fatal("PRESSURE is unsupported for CALCULATION_TYPE = %s. "
                     "Use PRESSURE for ROTOR_BATH_DYNAMICS or OBSERVABLE = GORDON_LINEWIDTHS",
                     CALCULATION_TYPES[type]);
    }
    if (!gordon && type != CALCULATION_PROCESSING && type != CALCULATION_ROTOR_BATH_DYNAMICS &&
        type != CALCULATION_PHASE_SPACE_M0 && type != CALCULATION_PARTITION_FUNCTION) {
        if (calc_params->ps == PAIR_STATE_NONE) {
            PRINT0("ERROR: Required field missing: '%s'\n", KEYWORDS[KEYWORD_PAIR_STATE]);
            exit(1);
        }
        
        if (input_block->Temperature <= 0.0) {
            PRINT0("ERROR: Required field missing: '%s'\n", KEYWORDS[KEYWORD_TEMPERATURE]);
            exit(1);
        }
    }

    if (gordon) {
        if (monomer_blocks_count != 2)
            hawaii_fatal("GORDON_LINEWIDTHS requires two &MONOMER blocks");
        if (input_block->spectrum_keyword)
            hawaii_fatal("%s is not supported for OBSERVABLE = GORDON_LINEWIDTHS",
                         input_block->spectrum_keyword);
    } else if (input_block->gordon_keyword) {
        hawaii_fatal("%s requires CALCULATION_TYPE = FLUX and OBSERVABLE = GORDON_LINEWIDTHS",
                     input_block->gordon_keyword);
    }

    if (calc_params->calculation_type == CALCULATION_NMZ_FLUX) {
        CalcParams *p=calc_params;
        size_t n=2*p->nmz_kmax+1;
        if(!p->nmz_kmax||p->nmz_kmax>128||p->nmz_lags<3||!p->niterations||p->niterations>10000||p->total_trajectories<p->niterations||
           !isfinite(p->nmz_lag_step)||p->nmz_lag_step<=0||!isfinite(p->sampling_time)||p->sampling_time<=0||
           !isfinite(p->R0)||p->R0<=0||!isfinite(p->nmz_escape_radius)||p->nmz_escape_radius<p->R0||
           !p->cf_filename||p->MaxTrajectoryLength<2||!isfinite(p->cvode_tolerance)||p->cvode_tolerance<=0||
           p->nmz_lags>(size_t)INT_MAX/n/n/p->niterations||p->ps!=PAIR_STATE_FREE_AND_METASTABLE||
           p->average_time_between_collisions!=0||p->average_time_between_collisions_per_j||p->weight_per_j||p->translational_envelope) {
            hawaii_fatal("NMZ_FLUX requires scattering states, positive lag/trajectory settings, NMZ_KMAX, NMZ_LAGS, NMZ_LAG_STEP, NMZ_ESCAPE_RADIUS >= R0, CF_FILENAME; no Poisson lifetime, empirical weights or envelope");
        }
    }

    if (calc_params->calculation_type == CALCULATION_PARTITION_FUNCTION) {
        if (calc_params->ps != PAIR_STATE_BOUND) {
            PRINT0("ERROR: PARTITION_FUNCTION only supports PAIR_STATE = BOUND\n");
            exit(1);
        }
        if ((input_block->Temperature <= 0.0) && (input_block->num_temperatures == 0)) {
            PRINT0("ERROR: Required field missing: '%s' or '%s'\n",
                   KEYWORDS[KEYWORD_TEMPERATURE], KEYWORDS[KEYWORD_TEMPERATURES]);
            exit(1);
        }
        if ((calc_params->sampler_Rmin <= 0.0) ||
            (calc_params->sampler_Rmax <= calc_params->sampler_Rmin)) {
            PRINT0("ERROR: PARTITION_FUNCTION requires 0 < SAMPLER_RMIN < SAMPLER_RMAX\n");
            exit(1);
        }
    }
}

void stack_push(Processing_Stack *stack, Tagged_Stack_Item tagged_item) {
    da_append(stack, tagged_item);
}

void stack_push_with_type(Processing_Stack *stack, void *item, Stack_Item_Type typ, Loc *loc) 
{
    Tagged_Stack_Item tagged_item = {
        .typ = typ,
        .loc = *loc, 
    };

    switch (typ) {
    case STACK_ITEM_CF: {
        memcpy(&tagged_item.item.cf, item, sizeof(CFnc)); 
    } break;
    case STACK_ITEM_SF: {
        memcpy(&tagged_item.item.sf, item, sizeof(SFnc)); 
    } break;
    case STACK_ITEM_SPECTRUM: {
        memcpy(&tagged_item.item.sp, item, sizeof(Spectrum)); 
    } break;
    case STACK_ITEM_NMZ: case STACK_ITEM_NMZ_MEMORY: case STACK_ITEM_NMZ_SPECTRUM:
        tagged_item.item.nmz=item; break;
    case STACK_ITEM_FLOAT: {
        memcpy(&tagged_item.item.double_number, item, sizeof(double));
    } break;
    }
    
    da_append(stack, tagged_item); 
}

Tagged_Stack_Item stack_pop_with_type(Processing_Stack *stack, Loc loc) {
    if (stack->count < 1) {
        PRINT0("ERROR: %s:%d:%d: cannot pop from an empty stack\n", 
                loc.input_path, loc.line_number, loc.line_offset);
        exit(1);
    }

    return stack->items[--stack->count];
}

Tagged_Stack_Item *stack_peek_with_type(Processing_Stack *stack, size_t i, Loc loc) {
    if (i >= stack->count) {
        PRINT0("ERROR: %s:%d:%d: cannot peek element %zu on a stack with %zu elements\n", 
                loc.input_path, loc.line_number, loc.line_offset, i, stack->count);
        exit(1);
    }

    return &stack->items[stack->count-1 - i];
}

Tagged_Stack_Item *stack_peek_top_with_type(Processing_Stack *stack) {
    if (stack->count > 0) return &stack->items[stack->count - 1];
    return NULL;
}

void expect_item_on_stack(Loc *pc_loc, Tagged_Stack_Item *tagged_item, Stack_Item_Type expected_type) {
    if (tagged_item->typ != expected_type) {
        PRINT0("ERROR: %s:%d:%d: corrupted stack: expected to find %s but found %s, which is created at\n", 
               pc_loc->input_path, pc_loc->line_number, pc_loc->line_offset, 
               STACK_ITEM_TYPES[expected_type], STACK_ITEM_TYPES[tagged_item->typ]);
        PRINT0("       %s:%d:%d\n", 
                tagged_item->loc.input_path, tagged_item->loc.line_number, tagged_item->loc.line_offset);
        exit(1);
    }
}

bool expect_one_of_items_on_stack(Loc *pc_loc, Tagged_Stack_Item *tagged_item, int count, ...)
{
    va_list args;
    va_start(args, count);

    for (int i = 0; i < count; ++i) {
        Stack_Item_Type expected_typ = va_arg(args, Stack_Item_Type);
        if (tagged_item->typ == expected_typ) {
            va_end(args);
            return true;
        }
    }
    
    // constructing error message 
    va_start(args, count); // reset va_args

    String_Builder sb_expected_types = {0};

    for (int i = 0; i < count; ++i) {
        Stack_Item_Type expected_typ = va_arg(args, Stack_Item_Type);

        sb_append_format(&sb_expected_types, "'%s'", STACK_ITEM_TYPES[expected_typ]);
        if (i < count - 1) sb_append_cstring(&sb_expected_types, " or ");
    }

    va_end(args);

    PRINT0("ERROR: %s:%d:%d: corrupted stack: expected to find one of [%s] but found '%s', which is created at\n",
            pc_loc->input_path, pc_loc->line_number, pc_loc->line_offset,
            sb_expected_types.items, STACK_ITEM_TYPES[tagged_item->typ]);
    PRINT0("       %s:%d:%d\n", tagged_item->loc.input_path, tagged_item->loc.line_number, tagged_item->loc.line_offset);

    sb_free(&sb_expected_types);
    
    return false; 
}

Funcall_Argument shift_funcall_argument(Funcall *func) {
    assert(func->args.count > 0); 
    
    Funcall_Argument arg = func->args.items[0];
    func->args.items++;
    func->args.count--;

    return arg; 
}

void expect_string_funcall_argument(Funcall *func, Funcall_Argument *arg) {
    if ((arg->typ != FUNCALL_ARGUMENT_STRING) || (arg->string_storage == NULL)) {
        ERROR("%s:%d:%d: function call %s expects a string argument but got %s\n",
                func->loc.input_path, func->loc.line_number, func->loc.line_offset, func->name,
                FUNCALL_ARGUMENT_TYPES[arg->typ]);
        exit(1); 
    }
}

void expect_integer_funcall_argument(Funcall *func, Funcall_Argument *arg) {
    if (arg->typ != FUNCALL_ARGUMENT_INTEGER) {
        ERROR("%s:%d:%d: function call %s expects an integer argument but got %s\n", 
              func->loc.input_path, func->loc.line_number, func->loc.line_offset,
              func->name, FUNCALL_ARGUMENT_TYPES[arg->typ]);
        exit(1);
    }
}

void expect_float_funcall_argument(Funcall *func, Funcall_Argument *arg) {
    if (arg->typ != FUNCALL_ARGUMENT_FLOAT) {
        ERROR("%s:%d:%d: function call %s expects an argument of type float but got %s\n", 
              arg->value_loc.input_path, arg->value_loc.line_number, arg->value_loc.line_offset,
              func->name, FUNCALL_ARGUMENT_TYPES[arg->typ]);
        exit(1);
    }
}

void expect_integer_for_funcall_named_argument(Funcall *func, Funcall_Argument *arg) {
    if (arg->typ != FUNCALL_ARGUMENT_INTEGER) {
        ERROR("%s:%d:%d: function call %s expects an integer value for named argument '%s' but got %s\n", 
              arg->value_loc.input_path, arg->value_loc.line_number, arg->value_loc.line_offset,
              func->name, arg->name, FUNCALL_ARGUMENT_TYPES[arg->typ]);
        exit(1);
    }
}

void expect_float_for_funcall_named_argument(Funcall *func, Funcall_Argument *arg) {
    if (arg->typ != FUNCALL_ARGUMENT_FLOAT) {
        ERROR("%s:%d:%d: function call %s expects a floating-point value for named argument '%s' but got %s\n", 
              arg->value_loc.input_path, arg->value_loc.line_number, arg->value_loc.line_offset,
              func->name, arg->name, FUNCALL_ARGUMENT_TYPES[arg->typ]);
        exit(1);
    }
}

void expect_n_funcall_arguments(Funcall *func, size_t narguments) {
    if (func->args.count != narguments) {
        ERROR("%s:%d:%d: function call %s expects %zu arguments but got %zu\n",
              func->loc.input_path, func->loc.line_number, func->loc.line_offset, func->name,
              narguments, func->args.count);
        exit(1);
    }
}

bool execute_read_cf(Funcall *func, Processing_Stack *stack)
/**
 * @brief READ_CF reads a correlation function from a file specified by a string
 * argument.  Expects exactly one string argument (the file path).
 * The correlation function is read into a CFnc structure and pushed onto the processing stack.
 * The file may optionally contain a header with:
 *  - a line "# TEMPERATURE: <value>" (floating-point value, K)
 *  - a line "# AVERAGE OVER <value> TRAJECTORIES" (floating-point value).
 *
 * The time values are in atomic time units. The value units depend on the
 * calculation mode. Equilibrium pair correlations use m^3 times squared
 * atomic dipole units. The rotor-bath autocorrelation is dimensionless.
 */
{
    expect_n_funcall_arguments(func, 1); 
    Funcall_Argument arg = shift_funcall_argument(func);
    expect_string_funcall_argument(func, &arg);
    const char *filename = arg.string_storage; 

    CFnc cf = {0}; 
    if (!read_correlation_function(filename, NULL, &cf)) {
        return false; 
    }

    stack_push_with_type(stack, (void*) &cf, STACK_ITEM_CF, &func->loc);
    return true;
}

bool execute_read_sf(Funcall *func, Processing_Stack *stack) 
/**
 * @brief READ_SF reads a spectral function from a file specified by a string 
 * argument. Expects exactly one string argument (the file path). 
 * The spectral function is read into a SFnc structure and pushed onto the processing stack. 
 * The file may optionally contain a header with:
 *  - a line "# TEMPERATURE: <value>" (floating-point value, K)
 *  - a line "# AVERAGE OVER <value> TRAJECTORIES" (floating-point value).
 *
 * The frequency values are expected to be in cm-1, and spectral function 
 * values are expected in (J * m^6 * s) units.
 */
{
    expect_n_funcall_arguments(func, 1); 
    Funcall_Argument arg = shift_funcall_argument(func);
    expect_string_funcall_argument(func, &arg);
    const char *filename = arg.string_storage; 

    SFnc sf = {0}; 

    if (!read_spectral_function(filename, NULL, &sf)) {
        return false; 
    }

    stack_push_with_type(stack, (void*) &sf, STACK_ITEM_SF, &func->loc);
    return true;
}

bool execute_read_spectrum(Funcall *func, Processing_Stack *stack) 
/**
 * @brief READ_SPECTRUM reads a spectrum from a file specified by a string 
 * argument. Expects exactly one string argument (the file path). 
 * The spectrum is read into a Spectrum structure and pushed onto the processing stack. 
 * The file may optionally contain a header with:
 *  - a line "# TEMPERATURE: <value>" (floating-point value, K)
 *  - a line "# AVERAGE OVER <value> TRAJECTORIES" (floating-point value).
 *
 * The frequency values are expected to be in cm-1, and spectrum values 
 * are expected in (cm-1 Amagat-2) units.
 */
{
    expect_n_funcall_arguments(func, 1); 
    Funcall_Argument arg = shift_funcall_argument(func);
    expect_string_funcall_argument(func, &arg);
    const char *filename = arg.string_storage; 

    Spectrum sp = {0};

    if (!read_spectrum(filename, NULL, &sp)) {
        return false; 
    } 

    stack_push_with_type(stack, (void*) &sp, STACK_ITEM_SPECTRUM, &func->loc);
    return true;
}

bool execute_cf_to_sf(Funcall *func, Processing_Stack *stack)
/**
 * @brief CF_TO_SF converts a correlation function (CFnc) to a spectral function (SFnc)
 * using IDCT. 
 *
 * Expects a correlation function on top of the stack and applies the inverse 
 * dicrete cosine transform (IDCT) to convert it to a spectral function. 
 *
 * If the FIT_BASELINE function was previously called on this CFnc, the function will 
 * account for the correlation function's wing parameters to add the corresponding 
 * Fourier image to the resulting spectral function. 
 */ 
{
    expect_n_funcall_arguments(func, 0); 

    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_CF); 

    CFnc *cf = &tagged_item.item.cf;
    SFnc sf = idct_cf_to_sf(*cf);
    free_cfnc(*cf);

    if ((stack->wing_params.A != 0) || (stack->wing_params.B != 0) || (stack->wing_params.C != 0)) {
        INFO("Adding Fourier-transformed analytic model to the numerical IDCT result\n");

        double Xscale = 1.0/LightSpeed_cm / ATU / 2.0 / M_PI;
        double Yscale = ATU*ADIPMOMU*ADIPMOMU / (4.0*M_PI*EPSILON0);

        stack->wing_params.A = stack->wing_params.A * Yscale * Xscale; 
        stack->wing_params.B = stack->wing_params.B * Xscale; 
        stack->wing_params.C = stack->wing_params.C * Yscale * Xscale;

        INFO("Adding Lorentzian that forms Q-branch to numerical data\n");
        PRINT0("    (nu, cm-1)    (SF value, raw)   (SF value, model)  (SF value, after addition)\n");
        for (size_t i = 0; i < sf.len; ++i) { 
            double wingmodel_image_val = (stack->wing_params.C+stack->wing_params.A)/stack->wing_params.A*wingmodel_image(&stack->wing_params, sf.nu[i]);
            double new_sf_value = sf.data[i] + wingmodel_image_val;

            if (i < 10) {
                PRINT0("%2zu  %12.6e %14.6e %18.6e %17.6e\n", 
                       i, sf.nu[i], sf.data[i], wingmodel_image_val, new_sf_value);
            }

            sf.data[i] = new_sf_value;
        }
    }

    stack_push_with_type(stack, (void*) &sf, STACK_ITEM_SF, &func->loc);
    return true;
} 

bool execute_cmp(Funcall *func, Processing_Stack *stack)
/**
 * @brief CMP compares two top stack elements (CFnc, SFnc, Spectrum or Floats) for equality.
 *
 * CMP performs a deep comparison of the two toptmost stack elements, checking:
 * - metadata: Temperature, length, trajectory count
 * - array contents: element-by-element comparison. For time and frequency values 
 *    an absolute threshold is assume, for CF and SF values a relative threshold is
 *    assumed. 
 *
 * @param reltol Optional: relative tolerance for comparing floats (default: 1e-3)
 *
 * On failure, an error message is printed detailing the differing fields.
 * The processing_stack's (Processing_Stack) `return_code` is set to the result of CMP.
 */
{
    double Temperature_abstol = 1e-2; // K 
    double ntraj_abstol = 1e-3; 
    double time_abstol = 1e-3; // atomic time units
    double freq_abstol = 1e-6; // cm-1
    double value_reltol = 1e-4;

    if (func->args.count > 0) {
        Funcall_Argument arg = shift_funcall_argument(func);
        const char *expected_name = "reltol";
        
        if ((arg.name != NULL) && (strcasecmp(arg.name, expected_name) != 0)) {
            ERROR("%s:%d:%d: function call %s expects a named argument '%s' but got '%s'\n",
                    func->loc.input_path, func->loc.line_number, func->loc.line_offset,
                    func->name, expected_name, arg.name);
            exit(1); 
        }
        
        expect_float_funcall_argument(func, &arg);
        value_reltol = arg.double_number;
    }

    if (stack->count < 2) {
        PRINT0("ERROR: %s:%d:%d: CMP requires at least 2 elements on the stack but found %zu\n",
                func->loc.input_path, func->loc.line_number, func->loc.line_offset, stack->count);
        return false;
    }

    Tagged_Stack_Item tagged_item1 = stack_pop_with_type(stack, func->loc);
    Stack_Item_Type typ1 = tagged_item1.typ;

    Tagged_Stack_Item tagged_item2 = stack_pop_with_type(stack, func->loc);
    Stack_Item_Type typ2 = tagged_item2.typ;

    if (typ1 != typ2) {
        PRINT0("ERROR: %s:%d:%d: CMP failed - incompatible element types (%s and %s)\n", 
                func->loc.input_path, func->loc.line_number, func->loc.line_offset,
                STACK_ITEM_TYPES[typ1], STACK_ITEM_TYPES[typ2]);
        return false;
    }

    bool result = true;
    String_Builder reason = {0};
  
    switch (typ1) {
    case STACK_ITEM_FLOAT: {
        INFO("comparing two floats with the following tolerances:\n");

        _print0_margin += 6;
        PRINT0("value relative tolerance: %.10e\n", value_reltol);
        _print0_margin -= 6;

        double double_number1 = tagged_item1.item.double_number;
        double double_number2 = tagged_item2.item.double_number;
        double r = fabs(double_number1 - double_number2)/fabs(double_number1);

        if (r > value_reltol) { 
            INFO("CMP: comparison between floats failed: %.5e and %.5e differ by %.3f%%, exceeding tolerance %.3f%%\n",
                 double_number1, double_number2, r*100.0, value_reltol*100.0);
            return_defer(false);
        }

        INFO("CMP: floats considered equal: %.5e and %.5e differ by %.3f%% < tolerance %.3f%%\n",
             double_number1, double_number2, r*100.0, value_reltol*100.0);
        return_defer(true);
    } break;

    case STACK_ITEM_CF: {
        INFO("comparing two correlation functions with the following tolerances:\n");

        _print0_margin += 6;
        PRINT0("temperature absolute tolerance: %.10e\n", Temperature_abstol);
        PRINT0("ntraj absolute tolerance:       %.10e\n", ntraj_abstol);
        PRINT0("time absolute tolerance:        %.10e\n", time_abstol);
        PRINT0("value relative tolerance:       %.10e\n", value_reltol);
        _print0_margin -= 6;

        CFnc *cf1 = &tagged_item1.item.cf;
        CFnc *cf2 = &tagged_item2.item.cf;
       
        // 'capacity' field is skipped intentionally because it is not a 'meaningful' field 
        if (cf1->len != cf2->len) {
            result = false; 
            sb_append_format(&reason, "'len' field differs (%zu and %zu)", cf1->len, cf2->len);
        } else if (fabs(cf1->Temperature - cf2->Temperature) > Temperature_abstol) {
            result = false; 
            sb_append_format(&reason, "'Temperature' field differs (%.2f and %.2f)", cf1->Temperature, cf2->Temperature);
        } else if (fabs(cf1->ntraj - cf2->ntraj) > ntraj_abstol) {
            result = false;
            sb_append_format(&reason, "'ntraj' field differs (%.2f and %.2f)", cf1->ntraj, cf2->ntraj);
        } else if (cf1->normalized != cf2->normalized) {
            result = false; 
            sb_append_format(&reason, "'normalized' field differs (%d and %d)", cf1->normalized, cf2->normalized);
        }
        
        if (!result) {
            INFO("CMP returned 'false' (objects are NOT equal): %s\n", reason.items);
            return_defer(false);
        }

        for (size_t i = 0; i < cf1->len; ++i) {
            if (fabs(cf1->t[i] - cf2->t[i]) > time_abstol) {
                result = false;
                sb_append_format(&reason, "times at index %zu differ (%.3e and %.3e)",
                    i, cf1->t[i], cf2->t[i]);
                break;
            }

            if (fabs(cf2->data[i]) != 0.0) {
                double r = fabs(cf1->data[i] - cf2->data[i])/fabs(cf2->data[i]);
                if (r > value_reltol) {
                   result = false;
                   sb_append_format(&reason, "values at index %zu differ (%.3e and %.3e)",
                           i, cf1->data[i], cf2->data[i]);
                   break;
               }
            } else {
                if (fabs(cf1->data[i]) != 0.0) {
                    result = false;
                    sb_append_format(&reason, "values at index %zu differ (%.3e and %.3e)",
                            i, cf1->data[i], cf2->data[i]);
                } 
            } 
        }
        
        if (!result) {
            INFO("CMP: comparison returned 'false' (objects are NOT equal)\n");
            return_defer(result);
        }

        INFO("CMP: comparison returned 'true' (objects are identical)\n");
        return_defer(result);
    } break;

    case STACK_ITEM_SF: {
        INFO("comparing two spectral functions with the following tolerances:\n");

        _print0_margin += 6;
        PRINT0("temperature absolute tolerance: %.10e\n", Temperature_abstol);
        PRINT0("ntraj absolute tolerance:       %.10e\n", ntraj_abstol);
        PRINT0("frequency absolute tolerance:   %.10e\n", freq_abstol);
        PRINT0("value relative tolerance:       %.10e\n", value_reltol);
        _print0_margin -= 6;

        SFnc *sf1 = &tagged_item1.item.sf;
        SFnc *sf2 = &tagged_item2.item.sf;

        if (sf1->len != sf2->len) {
            result = false; 
            sb_append_format(&reason, "'len' field differs (%zu and %zu)", sf1->len, sf2->len);
        } else if (fabs(sf1->Temperature - sf2->Temperature) > Temperature_abstol) {
            result = false; 
            sb_append_format(&reason, "'Temperature' field differs (%.2f and %.2f)", sf1->Temperature, sf2->Temperature);
        } else if (fabs(sf1->ntraj - sf2->ntraj) > ntraj_abstol) {
            result = false;
            sb_append_format(&reason, "'ntraj' field differs (%.2f and %.2f)", sf1->ntraj, sf2->ntraj);
        } else if (sf1->normalized != sf2->normalized) {
            result = false; 
            sb_append_format(&reason, "'normalized' field differs (%d and %d)", sf1->normalized, sf2->normalized);
        }
        
        if (!result) {
            INFO("CMP returned 'false' (objects are NOT equal): %s\n", reason.items);
            return_defer(false);
        }

        for (size_t i = 0; i < sf1->len; ++i) {
            if (fabs(sf1->nu[i] - sf2->nu[i]) > freq_abstol) {
                result = false;
                sb_append_format(&reason, "frequncies at index %zu differ (%.6e and %.6e)",
                    i, sf1->nu[i], sf2->nu[i]);
                break;
            }

            if (fabs(sf2->data[i]) != 0.0) {
                double r = fabs(sf1->data[i] - sf2->data[i])/fabs(sf2->data[i]);
               if (r > value_reltol) {
                   result = false;
                   sb_append_format(&reason, "values at index %zu differ (%.3e and %.3e)",
                           i, sf1->data[i], sf2->data[i]);
                   break;
               }
            } else {
                if (fabs(sf1->data[i]) != 0.0) {
                    result = false;
                    sb_append_format(&reason, "values at index %zu differ (%.3e and %.3e)",
                            i, sf1->data[i], sf2->data[i]);
                } 
            } 
        }

        if (!result) {
            INFO("CMP returned 'false' (objects are NOT equal): %s\n", reason.items);
            return_defer(false);
        }

        INFO("CMP: comparison returned 'true' (objects are identical)\n");
        return_defer(true);
    } break;

    case STACK_ITEM_SPECTRUM: {
        INFO("comparing two spectra with the following tolerances:\n");

        _print0_margin += 6;
        PRINT0("temperature absolute tolerance: %.10e\n", Temperature_abstol);
        PRINT0("ntraj absolute tolerance:       %.10e\n", ntraj_abstol);
        PRINT0("frequency absolute tolerance:   %.10e\n", freq_abstol);
        PRINT0("value relative tolerance:       %.10e\n", value_reltol);
        _print0_margin -= 6;

        Spectrum *sp1 = &tagged_item1.item.sp;
        Spectrum *sp2 = &tagged_item2.item.sp;

        if (sp1->len != sp2->len) {
            result = false;
            sb_append_format(&reason, "'len' field differs (%zu and %zu)", sp1->len, sp2->len);
        } else if (fabs(sp1->Temperature - sp2->Temperature) > Temperature_abstol) {
            result = false; 
            sb_append_format(&reason, "'Temperature' field differs (%.2f and %.2f)", sp1->Temperature, sp2->Temperature);
        } else if (fabs(sp1->ntraj - sp2->ntraj) > ntraj_abstol) {
            result = false;
            sb_append_format(&reason, "'ntraj' field differs (%.2f and %.2f)", sp1->ntraj, sp2->ntraj);
        } else if (sp1->normalized != sp2->normalized) {
            result = false; 
            sb_append_format(&reason, "'normalized' field differs (%d and %d)", sp1->normalized, sp2->normalized);
        }
        
        if (!result) {
            INFO("CMP returned 'false' (objects are NOT equal): %s\n", reason.items);
            return_defer(false);
        }

        for (size_t i = 0; i < sp1->len; ++i) {
            if (fabs(sp1->nu[i] - sp2->nu[i]) > freq_abstol) {
                result = false;
                sb_append_format(&reason, "frequncies at index %zu differ (%.6e and %.6e)",
                    i, sp1->nu[i], sp2->nu[i]);
                break;
            }

            if (fabs(sp2->data[i]) != 0.0) {
                double r = fabs(sp1->data[i] - sp2->data[i])/fabs(sp2->data[i]);

                if (r > value_reltol) {
                   result = false;
                   sb_append_format(&reason, "values at index %zu differ (%.3e and %.3e)",
                           i, sp1->data[i], sp2->data[i]);
                   break;
               }
            } else {
                if (fabs(sp1->data[i]) != 0.0) {
                    result = false;
                    sb_append_format(&reason, "values at index %zu differ (%.3e and %.3e)",
                            i, sp1->data[i], sp2->data[i]);
                    break;
                } 
            } 
        }

        if (!result) {
            INFO("CMP returned 'false' (objects are NOT equal): %s\n", reason.items);
            return_defer(false);
        }

        INFO("CMP: comparison returned 'true' (objects are identical)\n");
        return_defer(true);
    } break;
    default: UNREACHABLE("execute_cmp");
    } 

defer:
    sb_free(&reason);
    return result;
}

static void free_nmz_item(Tagged_Stack_Item *item) {
    if(item->typ==STACK_ITEM_NMZ)nmz_free(item->item.nmz);
    else if(item->typ==STACK_ITEM_NMZ_MEMORY)nmz_memory_free(item->item.nmz);
    else if(item->typ==STACK_ITEM_NMZ_SPECTRUM)nmz_spectrum_free(item->item.nmz);
    item->item.nmz=NULL;
}

bool execute_drop2(Funcall *func, Processing_Stack *stack)
/**
 * @brief DROP2 removes the top two elements from the processing stack.
 *
 * It's equivalent to using DROP DROP. 
 * The operation will fail if there are not enough elements on the stack.
 */
{
    if (stack->count < 2) {
        ERROR("%s:%d:%d: DROP2 requires 2 elements on stack, but only %zu found\n",
              func->loc.input_path, func->loc.line_number, func->loc.line_offset, stack->count);
        return false;
    }
    
    Tagged_Stack_Item top = stack_pop_with_type(stack, func->loc);
    Tagged_Stack_Item below_top = stack_pop_with_type(stack, func->loc);
    if(top.typ>=STACK_ITEM_NMZ)free_nmz_item(&top);
    if(below_top.typ>=STACK_ITEM_NMZ)free_nmz_item(&below_top);

    INFO("Dropping %s originated at %s:%d:%d from the processing stack\n",
         STACK_ITEM_TYPES[top.typ], 
         top.loc.input_path, top.loc.line_number, top.loc.line_offset);
    INFO("Dropping %s originated at %s:%d:%d from the processing stack\n",
         STACK_ITEM_TYPES[below_top.typ], 
         below_top.loc.input_path, below_top.loc.line_number, below_top.loc.line_offset);

    return true;
}

bool execute_drop(Funcall *func, Processing_Stack *stack)
/**
 * @brief DROP removes the top item from the processing stack. 
 * The operation will fail if the stack is empty.
 */
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    if(tagged_item.typ>=STACK_ITEM_NMZ)free_nmz_item(&tagged_item);
    INFO("Dropping %s originated at %s:%d:%d from the processing stack\n",
         STACK_ITEM_TYPES[tagged_item.typ], 
         tagged_item.loc.input_path, tagged_item.loc.line_number, tagged_item.loc.line_offset);

    return true;
}

bool execute_fit_baseline(Funcall *func, Processing_Stack *stack)
/**
 * @brief FIT_BASELINE fits the baseline model of the form C(t) = C + A/(1 + B^2 t^2) 
 * to the correlation function (CFnc) using Levenberg-Marquardt optimization. 
 *
 * The function fits the baseline model to the correlation function (CFnc) on stack top
 * using GSL's Levenberg-Marquardt algorithm. Fitted parameters are saved as wing_params (WingParams) 
 * field of the processing stack (Processing_Stack) to be used by CF_TO_SF function. 
 *
 * @param cf_extrapolation_begin_index Optional: start time for fitting (default: DEFAULT_CF_EXTRAPOLATION_BEGIN_INDEX) 
 *
 * See the paper <a href="https://doi.org/10.1063/5.0060779">"Simulation of collision-induced absorption spectra based on classical trajectories and
 * ab initio potential and induced dipole surfaces. II. CO2-Ar rototranslational band including true 
 * dimer contribution"</a> for details.
 *
 * We rely on the specific structure of the correlation function (see Fig. 7).
 * Specifically, we expect it to have a secondary maximum from which it decays to 
 * some positive constant.
 */
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_CF); 

    int64_t cf_extrapolation_begin_index = DEFAULT_CF_EXTRAPOLATION_BEGIN_INDEX; 

    if (func->args.count > 0) {
        if (func->args.count > 1) {
            ERROR("%s:%d:%d: function call %s expects at most 1 arguments but got %zu\n",
                    func->loc.input_path, func->loc.line_number, func->loc.line_offset, func->name,
                    func->args.count);
            return false; 
        }

        Funcall_Argument arg = shift_funcall_argument(func);

        const char *expected_name = "cf_extrapolation_begin_index"; 
        if ((arg.name != NULL) && (strcasecmp(arg.name, expected_name) != 0)) {
            ERROR("%s:%d:%d: function call %s expects a named argument %s but got %s\n",
                    func->loc.input_path, func->loc.line_number, func->loc.line_offset,
                    func->name, expected_name, arg.name);
            exit(1);
        }

        expect_integer_funcall_argument(func, &arg);
        cf_extrapolation_begin_index = arg.int_number;
    } 

    CFnc *cf = &tagged_item.item.cf;

    INFO("Using points starting from %"PRIu64" (out of %zu points) for CF extrapolation\n", 
         cf_extrapolation_begin_index, cf->len); 

    // I don't want to create an additional Stack_Item for these parameters, so
    // just saving them into Processing_Stack to make them available in the 
    // 'CF_TO_SF' call 
    stack->wing_params = fit_baseline(cf, cf_extrapolation_begin_index);
            
    INFO("Subtracting the analytic model for CF from the numerical data\n");
    PRINT0("       (t, a.t.u.)    (CF value, raw)   (CF value, model)    (CF value, after subtraction)\n");

    for (size_t i = 0; i < cf->len; ++i) {
        double model_value = wingmodel(&stack->wing_params, cf->t[i]); 
        double new_cf_value = cf->data[i] - model_value;

        if (i < 10) {
            PRINT0("  %2zu %14.6e %16.6e %18.6e %18.6e\n", 
                    i, cf->t[i], cf->data[i], model_value, new_cf_value);
        } 
        
        cf->data[i] = new_cf_value;
    }


    stack_push_with_type(stack, (void*) cf, STACK_ITEM_CF, &func->loc);
    return true;
}

bool execute_average_cfs(Funcall *func, Processing_Stack *stack)
/**
 * @brief AVERAGE_CFS averages all correlation functions (CFnc) on the stack.
 * 
 * Computes the element-wise average of all correlation functions from the stack. 
 * All input CFncs must have identical dimensions, perfectly matching time arrays, 
 * and consistent Temperature values. The operation requires valid trajectory counts 
 * for every input CFnc.
 *
 * The averaged CFnc replaces all input CFncs on the stack, with its trajectory count 
 * set to the arithmetic sum of all input trajectory counts. 
 *
 * The operation fails if the trajectory count for one of the CFncs is not set or 
 * the metadata is not compatible with the other ones.
 */
{
    CFncs cfncs = {0};

    // peeking the CFnc elements on the stack to have their valid address in memory
    // to store these addresses in dynamic memory  
    for (size_t i = 0; i < stack->count; ++i) {
        Tagged_Stack_Item *tagged_item = stack_peek_with_type(stack, i, func->loc);
        expect_item_on_stack(&func->loc, tagged_item, STACK_ITEM_CF);

        da_append(&cfncs, &tagged_item->item.cf);

        INFO("Popped CF (i: %zu) from processing stack: ntraj = %.4e\n", cfncs.count, da_last(&cfncs)->ntraj);
    }

    CFnc average = {0};
    if (!average_correlation_functions(&average, cfncs)) {
        PRINT0("ERROR: %s:%d:%d: an error occured during averaging of correlation functions\n",
                func->loc.input_path, func->loc.line_number, func->loc.line_offset);
        return false; 
    }

    for (size_t i = 0; i < cfncs.count; ++i) {
        free_cfnc(*cfncs.items[i]);
    }
    stack->count = 0; // manually resetting the state of the stack instead of 'pop'

    stack_push_with_type(stack, (void*) &average, STACK_ITEM_CF, &func->loc);
    return true;
}

bool execute_dup2(Funcall *func, Processing_Stack *stack)
/**
 * @brief DUP2 duplicates the top two elements on the processing stack keeping their 
 * ordering. 
 *
 * Schematically presenting the top stack elements:
 *   (before) ... a b -- (after) ... a b a b
 *
 * Fails if there are less than 2 elements on stack.
 */
{
    if (stack->count < 2) {
        ERROR("%s:%d:%d: DUP2 requires 2 elements on stack, but only %zu found\n",
               func->loc.input_path, func->loc.line_number, func->loc.line_offset, stack->count);
        return false; 
    }

    Tagged_Stack_Item *below_top = stack_peek_with_type(stack, 1, func->loc); 
    Tagged_Stack_Item *top = stack_peek_top_with_type(stack); 
    
    INFO("Dupicating %s and %s on processing stack\n", 
         STACK_ITEM_TYPES[below_top->typ], STACK_ITEM_TYPES[top->typ]);

    Tagged_Stack_Item *items[2] = {below_top, top};

    for (size_t i = 0; i < 2; ++i) {
        Tagged_Stack_Item *ts_item = items[i];
        switch (ts_item->typ) {
        case STACK_ITEM_NMZ: case STACK_ITEM_NMZ_MEMORY: case STACK_ITEM_NMZ_SPECTRUM:
            ERROR("DUP/DUP2 does not support NMZ objects\n");return false;
        case STACK_ITEM_CF: {
            CFnc cf_copy = copy_cfnc(ts_item->item.cf);
            stack_push(stack, (Tagged_Stack_Item) {
                .item.cf = cf_copy,
                .typ = STACK_ITEM_CF,
                .loc = func->loc,
            });
        } break; 
        case STACK_ITEM_SF: {
            SFnc sf_copy = copy_sfnc(ts_item->item.sf);
            stack_push(stack, (Tagged_Stack_Item) {
                   .item.sf = sf_copy,
                   .typ = STACK_ITEM_SF,
                   .loc = func->loc, 
                   });
        }  break; 
        case STACK_ITEM_SPECTRUM: {
            Spectrum sp_copy = copy_spectrum(ts_item->item.sp);
            stack_push(stack, (Tagged_Stack_Item) {
                      .item.sp = sp_copy,
                      .typ = STACK_ITEM_SPECTRUM,
                      .loc = func->loc, 
                     });
        } break;
        case STACK_ITEM_FLOAT: {
            assert(false);
        } break; 
        }
    }

    return true;
}

bool execute_dup(Funcall *func, Processing_Stack *stack)
/**
 * @brief DUP duplicates the top element of the processing stack.
 *
 * Creates an exact copy of the top stack element and pushes it onto the stack (valid 
 * for all supported types: CFnc, SFnc, and Spectrum).
 *
 * Fails if the stack is empty. 
 */
{
    if (stack->count == 0) {
        ERROR("%s:%d:%d: cannot execute DUP - no elements on stack\n",
              func->loc.input_path, func->loc.line_number, func->loc.line_offset);
        return false;
    }

    Tagged_Stack_Item *tagged_item = stack_peek_top_with_type(stack);

    switch (tagged_item->typ) {
        case STACK_ITEM_NMZ: case STACK_ITEM_NMZ_MEMORY: case STACK_ITEM_NMZ_SPECTRUM:
            ERROR("DUP/DUP2 does not support NMZ objects\n");return false;
    case STACK_ITEM_CF: {
        INFO("Dupicating %s on processing stack\n", STACK_ITEM_TYPES[tagged_item->typ]);
        CFnc cf_copy = copy_cfnc(tagged_item->item.cf);
        stack_push(stack, (Tagged_Stack_Item) {
            .item.cf = cf_copy,
            .typ = STACK_ITEM_CF,
            .loc = func->loc,
        });
    } break;
    case STACK_ITEM_SF: {
        INFO("Dupicating %s on processing stack\n", STACK_ITEM_TYPES[tagged_item->typ]);
        SFnc sf_copy = copy_sfnc(tagged_item->item.sf);
        stack_push(stack, (Tagged_Stack_Item) {
               .item.sf = sf_copy,
               .typ = STACK_ITEM_SF,
               .loc = func->loc, 
               });
    } break; 
    case STACK_ITEM_SPECTRUM: {
        INFO("Dupicating %s on processing stack\n", STACK_ITEM_TYPES[tagged_item->typ]);
        Spectrum sp_copy = copy_spectrum(tagged_item->item.sp);
        stack_push(stack, (Tagged_Stack_Item) {
                  .item.sp = sp_copy,
                  .typ = STACK_ITEM_SPECTRUM,
                  .loc = func->loc, 
                 });
    } break;
    case STACK_ITEM_FLOAT: {
        double double_number = tagged_item->item.double_number;
        INFO("Dupicating %s(%.5e) on processing stack\n", STACK_ITEM_TYPES[tagged_item->typ], double_number);
        stack_push_with_type(stack, (void*) &double_number, STACK_ITEM_FLOAT, &func->loc); 
    } break; 
    }

    return true;
}

bool execute_print(Funcall *func, Processing_Stack *stack)
/**
 * @brief PRINT 
 */
{
    if (stack->count == 0) {
        ERROR("%s:%d:%d: cannot execute PRINT - no elements on stack\n",
              func->loc.input_path, func->loc.line_number, func->loc.line_offset);
        return false;
    }

    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);

    switch (tagged_item.typ) {
    case STACK_ITEM_FLOAT: {
        PRINT0("%s(%.5e)\n",  STACK_ITEM_TYPES[tagged_item.typ], tagged_item.item.double_number); 
    } break;
    default: assert(false);
    }

    return true;
}

bool execute_rot(Funcall *func, Processing_Stack *stack) 
/**
 * @brief ROT rotates the third item to top 
 *
 * Schematically presenting the top stack elements: 
 *    (before) ... a b c -- (after) ... b c a
 *
 * Fails if the stack size is less than 3.
 */
{
    if (stack->count < 3) {
        ERROR("%s:%d:%d: cannot execute ROT - no elements on stack\n",
              func->loc.input_path, func->loc.line_number, func->loc.line_offset);
        return false;
    }

    Tagged_Stack_Item c = stack_pop_with_type(stack, func->loc);
    Tagged_Stack_Item b = stack_pop_with_type(stack, func->loc);
    Tagged_Stack_Item a = stack_pop_with_type(stack, func->loc);

    stack_push(stack, b);
    stack_push(stack, c);
    stack_push(stack, a);
    
    INFO("%s %s %s -> %s %s %s\n", 
         STACK_ITEM_TYPES[a.typ], STACK_ITEM_TYPES[b.typ], STACK_ITEM_TYPES[c.typ], 
         STACK_ITEM_TYPES[b.typ], STACK_ITEM_TYPES[c.typ], STACK_ITEM_TYPES[a.typ]);

    return true;
}


bool execute_swap(Funcall *func, Processing_Stack *stack)
/**
 * @brief SWAP swaps the top element with the one below in the processing stack.
 *
 * Schematically presenting the top stack elements: 
 *    (before) ... a b -- (after) ... b a
 *
 * Fails if the stack size is less than 2.
 */
{
    if (stack->count < 2) {
        ERROR("%s:%d:%d: cannot execute SWAP - no elements on stack\n",
              func->loc.input_path, func->loc.line_number, func->loc.line_offset);
        return false;
    }
    
    Tagged_Stack_Item top = stack_pop_with_type(stack, func->loc); 
    Tagged_Stack_Item below_top = stack_pop_with_type(stack, func->loc); 

    stack_push(stack, top);
    stack_push(stack, below_top);

    INFO("%s %s -> %s %s\n", 
         STACK_ITEM_TYPES[below_top.typ], STACK_ITEM_TYPES[top.typ], 
         STACK_ITEM_TYPES[top.typ], STACK_ITEM_TYPES[below_top.typ]);

    return true;
}

typedef struct {
    CSpline *spline;
    double T;
} Mn_Integrand_Params;

double m0_integrand(double nu, void *params) {
    Mn_Integrand_Params* integrand_params = (Mn_Integrand_Params*) params; 
    CSpline *spl = integrand_params->spline;
    double T = integrand_params->T;
        
    double hnukt = Planck * LightSpeed_cm * nu / (Boltzmann * T);

    double spval;
    if (!cspline_eval(spl, nu, &spval)) {
        PRINT0("Spline evaluation failed for nu = %.5e\n", nu);
        exit(1);
    }

    return spval / nu / (1.0 - exp(-hnukt)); 
}

double m2_integrand(double nu, void *params) {
    Mn_Integrand_Params* integrand_params = (Mn_Integrand_Params*) params; 
    CSpline *spl = integrand_params->spline;
    double T = integrand_params->T;
    
    double hnukt = Planck * LightSpeed_cm * nu / (Boltzmann * T);

    double spval;
    if (!cspline_eval(spl, nu, &spval)) {
        printf("Spline evaluation failed\n");
        exit(1);
    }

    return spval * nu / (1.0 - exp(-hnukt)); 
}

bool execute_compute_mn_classical_detailed_balance(Funcall *func, Processing_Stack *stack, Processing_Params *processing_params)
/**
 * @brief COMPUTE_Mn_CLASSICAL_DETAILED_BALANCE computes n-th spectral moment using classical
 * detailed balance.
 * 
 * Calculates the n-th order spectral moment from either a correlation function (CFnc) 
 * or spectral function (SFnc) on stack top assuming classical detailed balance. Pushes
 * the obtained spectral moment on stack.
 *
 * @param n Required: order of spectral moment (passed as integer argument)
 *
 * The computation for spectral function uses Simpson's method for numerical integration. 
 * If SPECTRUM_FREQUENCY_MAX parameter is set, the spectral function is truncated 
 * at this frequency before conducting the integration.
 */ 
{
    expect_n_funcall_arguments(func, 1);

    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_one_of_items_on_stack(&func->loc, &tagged_item, 3, STACK_ITEM_CF, STACK_ITEM_SF, STACK_ITEM_SPECTRUM);

    int n;
    {
        Funcall_Argument arg = shift_funcall_argument(func);
        const char *expected_name = "n";
        if ((arg.name != NULL) && (strcasecmp(arg.name, expected_name) != 0)) {
            ERROR("%s:%d:%d: function call %s expects a named argument '%s' but got '%s'\n",
                    func->loc.input_path, func->loc.line_number, func->loc.line_offset,
                    func->name, expected_name, arg.name);
            exit(1);
        }
        expect_integer_funcall_argument(func, &arg);
        n = arg.int_number;
    }

    INFO("Spectral moment order: n = %d\n", n); 

    switch (tagged_item.typ) {
    case STACK_ITEM_SF: {
        SFnc *sf = &tagged_item.item.sf;

        if (processing_params->spectrum_frequency_max > 0) {
            assert(sf->len > 1);
            double dnu = sf->nu[1] - sf->nu[0];
            size_t trim_len = (size_t) (processing_params->spectrum_frequency_max / dnu);
            sf->len = (sf->len > trim_len) ? trim_len : sf->len;

            INFO("Truncating spectral function at max frequency = %.4e cm-1 (resulting npoints: %zu)\n", trim_len*dnu, trim_len);
        }

        double Mn = compute_Mn_from_sf_using_classical_detailed_balance(*sf, n);
        INFO("Spectral moment using classical detailed balance [based on SF] = %.5e\n", Mn);
    
        stack_push_with_type(stack, (void*) &Mn, STACK_ITEM_FLOAT, &func->loc);
    } break;
    case STACK_ITEM_CF: {
        CFnc *cf = &tagged_item.item.cf;

        double Mn;
        compute_Mn_from_cf_using_classical_detailed_balance(*cf, n, &Mn);
        INFO("Spectral moment using classical detailed balance [based on CF] = %.5e\n", Mn);
        
        stack_push_with_type(stack, (void*) &Mn, STACK_ITEM_FLOAT, &func->loc);

    } break; 
    case STACK_ITEM_SPECTRUM: {
        Spectrum *sp = &tagged_item.item.sp;
            
        INFO("Using clamped spline for approximating spectral profile (zero derivative on both boundaries)\n"); 

        double left_deriv = 0.0;
        double right_deriv = 0.0;
        CSpline* spl = cspline_init(sp->nu, sp->data, sp->len, left_deriv, right_deriv); 

        /* spline interpolation */
        Mn_Integrand_Params params = {
            .spline = spl,
            .T = sp->Temperature,
        };
        
        double nu_min = 0.0; 
        double nu_max = sp->nu[sp->len - 1]; 
       
        gsl_integration_cquad_workspace *w = gsl_integration_cquad_workspace_alloc(1000);

        double result, error;
        size_t nevals;

        switch (n) {
        case 0: {
            gsl_function F = {
               .function = &m0_integrand,
               .params = &params,
            };

            double relerr = 1e-5;

            gsl_integration_cquad(&F, nu_min, nu_max, 0, relerr, w, &result, &error, &nevals);

            double M0 = 2.0 * result;
            double M0err = 2.0 * error;

            INFO("Using adaptive routine CQUAD (GSL) that utilizes Clenshaw-Curties quadrature rules of increasing degree\n"); 
            INFO("Integrand evaluated %zu times\n", nevals);
            INFO("M0 = %.5e +/- %.5e\n", M0, M0err);

            stack_push_with_type(stack, (void*) &M0, STACK_ITEM_FLOAT, &func->loc);
       } break;
       case 2: {
            gsl_integration_cquad_workspace *w = gsl_integration_cquad_workspace_alloc(1000);

            gsl_function F = {
               .function = &m2_integrand,
               .params = &params,
            };

            double relerr = 1e-7;
            gsl_integration_cquad(&F, nu_min, nu_max, 0, relerr, w, &result, &error, &nevals);

            double M2 = 2.0 * result;
            double M2err = 2.0 * error;

            INFO("Using adaptive routine CQUAD (GSL) that utilizes Clenshaw-Curties quadrature rules of increasing degree\n"); 
            INFO("Integrand evaluated %zu times\n", nevals);
            INFO("M2 = %.5e +/- %.5e\n", M2, M2err);
            
            stack_push_with_type(stack, (void*) &M2, STACK_ITEM_FLOAT, &func->loc);
       } break;

       default: ERROR("Calculating spectral moment from profile is not implemented for n = %d\n", n);
       } 

        cspline_free(params.spline);

        gsl_integration_cquad_workspace_free(w);

    } break;
    default: UNREACHABLE("execute_compute_mn_classical_detailed_balance");
    }

    return true;
}

bool execute_compute_mn_quantum_detailed_balance(Funcall *func, Processing_Stack *stack, Processing_Params *processing_params)
/**
 * @brief COMPUTE_Mn_QUANTUM_DETAILED_BALANCE computes n-th spectral moment using quantum 
 * detailed balance.
 *
 * Calculates the n-th order spectral moment from a spectral function (SFnc) on stack
 * assuming quantum detailed balance. Pushes the obtained spectral moment on stack.
 *
 * @param n Required: order of spectral moment (passed as integer argument)
 *
 * The computation for spectral function uses Simpson's method for numerical integration.
 * If SPECTRUM_FREQUENCY_MAX parameter is set, the spectral function is truncated
 * at this frequency before conducting the integration. 
 */
{
    expect_n_funcall_arguments(func, 1);

    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_SF);

    SFnc *sf = &tagged_item.item.sf;

    int n;
    {
        Funcall_Argument arg = shift_funcall_argument(func);
        const char *expected_name = "n";
        if ((arg.name != NULL) && (strcasecmp(arg.name, expected_name) != 0)) {
            ERROR("%s:%d:%d: function call %s expects a named argument '%s' but got '%s'\n",
                    func->loc.input_path, func->loc.line_number, func->loc.line_offset,
                    func->name, expected_name, arg.name);
            exit(1);
        }
        expect_integer_funcall_argument(func, &arg);
        n = arg.int_number;
    }

    INFO("Spectral moment order: n = %d\n", n); 

    if (processing_params->spectrum_frequency_max > 0) {
        assert(sf->len > 1);
        double dnu = sf->nu[1] - sf->nu[0];
        size_t trim_len = (size_t) (processing_params->spectrum_frequency_max / dnu);
        sf->len = (sf->len > trim_len) ? trim_len : sf->len;

        INFO("Truncating spectral function at max frequency = %.4e cm-1 (resulting npoints: %zu)\n", trim_len*dnu, trim_len);
    }

    double Mn = compute_Mn_from_sf_using_quantum_detailed_balance(*sf, n);
    INFO("Spectral moment using quantum detailed balance [based on SF] = %.5e\n", Mn); 

    stack_push_with_type(stack, (void*) &Mn, STACK_ITEM_FLOAT, &func->loc);

    return true;
}

void execute_int3(Funcall *func, Processing_Stack *stack)
/**
 * @brief INT3 triggers a debug breakpoint interrupt and displays comprehensive 
 * stack information.
 *
 * When called it will halt the program execution and display current stack contents. 
 */ 
{
    (void) func;

    PRINT0("BREAKPOINT INTERRUPT ISSUED\n");
    PRINT0("Stack trace:\n");
    _print0_margin = 4;
    for (size_t i = 0; i < stack->count; ++i) 
    {
        Tagged_Stack_Item *stack_item = &stack->items[i];
        Loc *loc = &stack_item->loc;

        switch (stack_item->typ) {
        case STACK_ITEM_NMZ: case STACK_ITEM_NMZ_MEMORY: case STACK_ITEM_NMZ_SPECTRUM:
            PRINT0("NMZ object\n");break;
        case STACK_ITEM_FLOAT: {
            PRINT0("%zu: %s(%.5e) created at %s:%d:%d\n", 
                    i, STACK_ITEM_TYPES[stack_item->typ], stack_item->item.double_number, 
                    loc->input_path, loc->line_number, loc->line_offset);
        } break;
        case STACK_ITEM_CF: {
            PRINT0("%zu: %s created at %s:%d:%d\n", i, STACK_ITEM_TYPES[stack_item->typ], 
                    loc->input_path, loc->line_number, loc->line_offset);

            CFnc *cf = &stack_item->item.cf; 
            PRINT0("t           = %p\n", cf->t);
            PRINT0("data        = %p\n", cf->data);
            PRINT0("len         = %zu\n", cf->len);
            PRINT0("capacity    = %zu\n", cf->capacity);
            PRINT0("ntraj       = %.6lf\n", cf->ntraj);
            PRINT0("Temperature = %.2lf\n", cf->Temperature);
            PRINT0("normalized  = %d\n\n", cf->normalized); 
        } break; 
        case STACK_ITEM_SF: {
            PRINT0("%zu: %s created at %s:%d:%d\n", i, STACK_ITEM_TYPES[stack_item->typ], 
                    loc->input_path, loc->line_number, loc->line_offset);

            SFnc *sf = &stack_item->item.sf; 
            PRINT0("nu          = %p\n", sf->nu);
            PRINT0("data        = %p\n", sf->data);
            PRINT0("len         = %zu\n", sf->len);
            PRINT0("capacity    = %zu\n", sf->capacity);
            PRINT0("ntraj       = %.6lf\n", sf->ntraj);
            PRINT0("Temperature = %.2lf\n", sf->Temperature);
            PRINT0("normalized  = %d\n\n", sf->normalized);
        } break;
        case STACK_ITEM_SPECTRUM: {
            PRINT0("%zu: %s created at %s:%d:%d\n", i, STACK_ITEM_TYPES[stack_item->typ], 
                    loc->input_path, loc->line_number, loc->line_offset);

            Spectrum *sp = &stack_item->item.sp;
            PRINT0("nu          = %p\n", sp->nu);
            PRINT0("data        = %p\n", sp->data);
            PRINT0("len         = %zu\n", sp->len);
            PRINT0("capacity    = %zu\n", sp->capacity);
            PRINT0("ntraj       = %.6lf\n", sp->ntraj);
            PRINT0("Temperature = %.2lf\n", sp->Temperature);
            PRINT0("normalized  = %d\n\n", sp->normalized); 
        } break;
        } 
    }
}

bool execute_add_spectra(Funcall *func, Processing_Stack *stack)
/**
 * @brief ADD_SPECTRA performs element-wise addition  of multiple spectra (Spectrum) 
 * from the stack.
 *
 * Computes the sum of all spectra from the stack.  All spectra must have consistent 
 * Temperature values. The resulting spectrum replaces all input spectra on the stack with
 * the following properties: 
 * - trajectory count: arithmetic sum of all input trajectory counts
 * - frequency range: [0, min(max_frequency)] of all input spectra
 * - data: element-wise sum of input spectra (using cubic spline interpolation if needed) 
 *
 * If input frequency ranges differ, performs cubic spline interpolation to the
 * target frequency range defined by the smallest maximum frequency. 
 *
 * @param wavenumber_step Optional: output spectrum resolution. Defaults to the largest wavenumber
 *                        step among input spectra 
 *
 * @param n Optional: number of input spectra to process from stack top. Defaults to processing 
 *                    all available spectra from stack top. In this default case, all objects on 
 *                    stack are expected to be spectra (Spectrum).
 */ 
{
    Spectra spectra = {0};

    bool wn_step_is_set = false;
    double wn_step = 0.0;
    int n = -1;

    while (func->args.count > 0) {
        Funcall_Argument arg = shift_funcall_argument(func);

        if (arg.name == NULL) {
            ERROR("%s:%d:%d: function call %s accepts only named arguments\n", 
                  arg.value_loc.input_path, arg.value_loc.line_number, arg.value_loc.line_offset,
                  func->name);
            return false;
        }

        if (strcasecmp(arg.name, "n") == 0) {
            expect_integer_for_funcall_named_argument(func, &arg);
            n = arg.int_number;
        } else if (strcasecmp(arg.name, "wavenumber_step") == 0) {
            expect_float_funcall_argument(func, &arg);
            wn_step = arg.double_number;
            wn_step_is_set = true;
        } else {
            ERROR("%s:%d:%d: function call %s got unexpected named argument %s\n",
                  arg.name_loc.input_path, arg.name_loc.line_number, arg.name_loc.line_offset,
                  func->name, arg.name);
            return false;
        } 
    } 

    size_t spectra_count_to_add = (n < 0) ? stack->count : (size_t)n;
    if (spectra_count_to_add > stack->count) {
        ERROR("requested to add %zu spectra but only %zu found on stack\n",
              spectra_count_to_add, stack->count);
        return false;
    }

    for (size_t i = 0; i < spectra_count_to_add; ++i) {
        Tagged_Stack_Item *tagged_item = stack_peek_with_type(stack, i, func->loc);
        expect_item_on_stack(&func->loc, tagged_item, STACK_ITEM_SPECTRUM);

        da_append(&spectra, &tagged_item->item.sp);

        INFO("popped spectrum (index: %zu) from processing stack\n", spectra.count-1);
    }

    if (spectra.count == 0) {
        ERROR("no spectra found on stack");
        return false; 
    }

    double min_freq_boundary = FLT_MAX;

    Spectrum *curr = NULL;
    Spectrum *prev = NULL;
    for (size_t i = 0; i < spectra.count; ++i) {
        if (i > 0) prev = curr;
        curr = spectra.items[i];

        // Avoids imprecise max frequency estimation from nu[1]-nu[0] difference
        // in low-resolution spectra where step size calculation becomes unreliable
        double s = (curr->nu[curr->len - 1] - curr->nu[0]) / (curr->len - 1);
        double freq_boundary = s * (curr->len - 1);

        if (!wn_step_is_set && (s > wn_step)) wn_step = s;
        if (min_freq_boundary > freq_boundary) min_freq_boundary = freq_boundary; 

        PRINT0("Spectrum(%zu): wavenumber step = %.5e, max frequency = %.5e, # of trajectories = %.4e\n", 
                i, wn_step, freq_boundary, curr->ntraj);

        if ((prev != NULL) && (prev->Temperature != curr->Temperature)) { 
            ERROR("temperature mismatch detected at spectrum (index: %zu) with previous ones. Exiting...", i);
            return false; 
        }
    }

    size_t len = (size_t) ceil(min_freq_boundary/wn_step) + 1;
    while ((len - 1)*wn_step > min_freq_boundary) len--;

    INFO("Resampling spectra using cubic spline interpolation\n");
    INFO("The following parameters will be used for added spectrum:\n");
    PRINT0("  wavenumber step = %.5e cm-1\n", wn_step);
    PRINT0("  wavenumber range  = 0.0 ... %.5e cm-1\n", min_freq_boundary);
    PRINT0("  number of samples = %zu\n", len);               

    Spectrum added = {
        .nu = linspace(0.0, wn_step*(len - 1), len), 
        .data = (double*) malloc(len*sizeof(double)),
        .len = len,
        .capacity = len,
        .ntraj = 0.0,
        .Temperature = curr->Temperature,
        .normalized = true,
    };

    memset(added.data, 0.0, len*sizeof(double));


    for (size_t i = 0; i < spectra.count; ++i) { 
        Spectrum *sp = spectra.items[i];

        gsl_interp_accel *acc = gsl_interp_accel_alloc();
        gsl_spline *spline = gsl_spline_alloc(gsl_interp_cspline, sp->len);
        gsl_spline_init(spline, sp->nu, sp->data, sp->len);

        for (size_t j = 0; j < len; ++j) {
            double nu = j * wn_step;
            added.data[j] += gsl_spline_eval(spline, nu, acc);
        }

        added.ntraj += sp->ntraj;

        gsl_spline_free(spline);
        gsl_interp_accel_free(acc);

        free_spectrum(*sp);
    }

    stack->count -= spectra_count_to_add; // manually resetting the state of the stack instead of pop

    stack_push_with_type(stack, (void*) &added, STACK_ITEM_SPECTRUM, &func->loc);

    return true;
}

bool execute_alpha(Funcall *func, Processing_Stack *stack)
/**
 * @brief ALPHA computes absorption coefficient from spectral function (SFnc).
 *
 * Computes the absorption coefficient using the spectral function on stack top.
 * The computation requires and consumes the input SFnc, using its Temperature field.
 */ 
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_SF);

    SFnc *sf = &tagged_item.item.sf;
    if (sf->Temperature <= 0) {
        ERROR("%s:%d:%d: cannot calculation absorption coefficient at T = %.3e\n",
                func->loc.input_path, func->loc.line_number, func->loc.line_offset, sf->Temperature);
        return false;
    }

    Spectrum sp = compute_alpha(*sf);
    free_sfnc(*sf);

    stack_push_with_type(stack, (void*) &sp, STACK_ITEM_SPECTRUM, &func->loc);
    return true;
}

bool execute_D1(Funcall *func, Processing_Stack *stack)
/**
 * @brief Applies D1 desymmetrization to the spectral function (SFnc) on the 
 * top of the stack.
 */ 
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_SF);

    SFnc *sf = &tagged_item.item.sf;
    SFnc sfd1 = desymmetrize_d1(*sf);
    free_sfnc(*sf);

    stack_push_with_type(stack, (void*) &sfd1, STACK_ITEM_SF, &func->loc); 
    return true;
}

bool execute_D2(Funcall *func, Processing_Stack *stack)
/**
 * @brief Applies D2 desymmetrization to the spectral function (SFnc) or spectrum (Spectrum)
 * on the top of the stack.
 */ 
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_one_of_items_on_stack(&func->loc, &tagged_item, 2, STACK_ITEM_SF, STACK_ITEM_SPECTRUM);

    switch (tagged_item.typ) {
    case STACK_ITEM_SF: {
        SFnc sf = tagged_item.item.sf;
        SFnc sfd2 = desymmetrize_d2_sf(sf);
        free_sfnc(sf);

        stack_push_with_type(stack, (void*) &sfd2, STACK_ITEM_SF, &func->loc); 
    } break;
    case STACK_ITEM_SPECTRUM: {
        Spectrum sp = tagged_item.item.sp;
        Spectrum spd2 = desymmetrize_d2_sp(sp);
        free_spectrum(sp);

        stack_push_with_type(stack, (void*) &spd2, STACK_ITEM_SPECTRUM, &func->loc); 
    } break;

    default: UNREACHABLE("execute_D2");
    }

    return true;
}

bool execute_D3(Funcall *func, Processing_Stack *stack)
/**
 * @brief Applies D3 desymmetrization to the spectral function (SFnc) or spectrum (Spectrum)
 * on the top of the stack.
 */ 
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_one_of_items_on_stack(&func->loc, &tagged_item, 2, STACK_ITEM_SF, STACK_ITEM_SPECTRUM);

    switch (tagged_item.typ) {
    case STACK_ITEM_SF: {
        SFnc sf = tagged_item.item.sf;
        SFnc sfd3 = desymmetrize_schofield_sf(sf);
        free_sfnc(sf);

        stack_push_with_type(stack, (void*) &sfd3, STACK_ITEM_SF, &func->loc);
    } break;

    case STACK_ITEM_SPECTRUM: {
        Spectrum sp = tagged_item.item.sp;
        Spectrum spd3 = desymmetrize_schofield_sp(sp);
        free_spectrum(sp);

        stack_push_with_type(stack, (void*) &spd3, STACK_ITEM_SPECTRUM, &func->loc);
    } break;

    default: UNREACHABLE("execute_D3");
    }

    return true; 
}

bool execute_inv_D2(Funcall *func, Processing_Stack *stack)
/**
 * @brief Applies inverse of D2 desymmetrization to the spectrum (Spectrum) on the top of the stack.
 */
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_SPECTRUM);

    Spectrum sp = tagged_item.item.sp;

    if (sp.Temperature <= 0.0) {
        ERROR("%s:%d:%d: cannot perform inverse D2 at T = %.3e\n", 
              func->loc.input_path, func->loc.line_number, func->loc.line_offset, sp.Temperature);
        exit(1); 
    }

    Spectrum invsp = inv_desymmetrize_d2(sp);
    free_spectrum(sp);

    stack_push_with_type(stack, (void*) &invsp, STACK_ITEM_SPECTRUM, &func->loc);
    return true; 
}

bool execute_inv_D3(Funcall *func, Processing_Stack *stack)
/**
 * @brief Applies inverse of D3 desymmetrization to the spectrum (Spectrum) on the top of the stack.
 */ 
// TODO: allow expecting SF or Spectrum
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_SPECTRUM);

    Spectrum sp = tagged_item.item.sp;

    if (sp.Temperature <= 0.0) {
        ERROR("%s:%d:%d: cannot perform inverse D3 at T = %.3e\n", 
              func->loc.input_path, func->loc.line_number, func->loc.line_offset, sp.Temperature);
        exit(1); 
    }

    Spectrum invsp = inv_desymmetrize_schofield(sp);
    free_spectrum(sp);

    stack_push_with_type(stack, (void*) &invsp, STACK_ITEM_SPECTRUM, &func->loc);
    return true;
}

bool execute_D4(Funcall *func, Processing_Stack *stack)
/**
 * @brief Applies D4 desymmetrization to the correlation function (CFnc) on the 
 * top of the stack producing spectral function (SFnc).
 */ 
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_CF);

    CFnc *cf = &tagged_item.item.cf;
    SFnc sfd4 = desymmetrize_egelstaff_from_cf(*cf);
    free_cfnc(*cf);

    stack_push_with_type(stack, (void*) &sfd4, STACK_ITEM_SF, &func->loc); 
    return true;
}

bool execute_D4a(Funcall *func, Processing_Stack *stack)
/**
 * @brief Applies D4a desymmetrization to the correlation function (CFnc) on the 
 * top of the stack producing spectral function (SFnc). If the FIT_BASELINE function was called 
 * prior to applying D4a desymmetrization for the current CFnc, the parameters of the fitted baseline 
 * are used to add the Lorentizatian lineshape to the resulting spectral function.
 */ 
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_CF);

    CFnc *cf = &tagged_item.item.cf;
    SFnc sfd4a = desymmetrize_frommhold_from_cf(*cf);
    free_cfnc(*cf);
    
    if ((stack->wing_params.A != 0) || (stack->wing_params.B != 0) || (stack->wing_params.C != 0)) {
        INFO("Adding Fourier-transformed analytic model to the numerical IDCT result\n");

        double Xscale = 1.0/LightSpeed_cm / ATU / 2.0 / M_PI;
        double Yscale = ATU*ADIPMOMU*ADIPMOMU / (4.0*M_PI*EPSILON0);

        stack->wing_params.A = stack->wing_params.A * Yscale * Xscale; 
        stack->wing_params.B = stack->wing_params.B * Xscale; 
        stack->wing_params.C = stack->wing_params.C * Yscale * Xscale;

        INFO("Adding Lorentzian that forms Q-branch to numerical data\n");
        PRINT0("    (nu, cm-1)    (SF value, raw)   (SF value, model)  (SF value, after addition)\n");
        for (size_t i = 0; i < sfd4a.len; ++i) { 
            double wingmodel_image_val = (stack->wing_params.C+stack->wing_params.A)/stack->wing_params.A*wingmodel_image(&stack->wing_params, sfd4a.nu[i]);
            double new_sf_value = sfd4a.data[i] + wingmodel_image_val;

            if (i < 10) {
                PRINT0("%2zu  %12.6e %14.6e %18.6e %17.6e\n", 
                       i, sfd4a.nu[i], sfd4a.data[i], wingmodel_image_val, new_sf_value);
            }

            sfd4a.data[i] = new_sf_value;
        }
    }

    stack_push_with_type(stack, (void*) &sfd4a, STACK_ITEM_SF, &func->loc); 
    return true;
}

bool execute_write_cf(Funcall *func, Processing_Stack *stack, Output_Config *oc)
/**
 * @brief Writes correlation function (CFnc) to output file
 *
 * Serializes the correlation function from stack top to a file specified
 * by a string argument. The correlation function is consumed from stack top
 * during the operation. Its metadata (Temperature and trajectory count) is saved in
 * a format expected by READ_CF.
 *
 * The function handles the normlization: if correlation function's normalization flag
 * is false, the data is divided by the trajectory count before writing to file.
 *
 * @param output_filename Required: output filename provided as unnamed string argument
 *
 * Fails if stack is empty or top element is not correlation function (CFnc)
 */
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_CF);
    CFnc *cf = &tagged_item.item.cf;

    expect_n_funcall_arguments(func, 1);
    Funcall_Argument arg = shift_funcall_argument(func);
    expect_string_funcall_argument(func, &arg);
    const char *filename = arg.string_storage;

    if (oc->project_name != NULL)
        filename = prefix_with_dir(oc->project_name, filename);

    if (!write_correlation_function(filename, *cf)) {
        PRINT0("ERROR: could not write to file '%s'\n", filename);
        return false;
    }

    free_cfnc(*cf);
    return true;
}

bool execute_write_sf(Funcall *func, Processing_Stack *stack, Output_Config *oc)
/**
 * @brief Writes spectral function (SFnc) to output file
 *
 * Serializes the spectral function from stack top to a file specified
 * by a string argument. The spectral function is consumed from stack top
 * during the operation. Its metadata (Temperature and trajectory count) is saved in
 * a format expected by READ_SF.
 *
 * The function handles the normlization: if spectral function's normalization flag
 * is false, the data is divided by the trajectory count before writing to file.
 *
 * @param output_filename Required: output filename provided as unnamed string argument
 *
 * Fails if stack is empty or top element is not spectral function (SFnc)
 */
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_SF);
    SFnc *sf = &tagged_item.item.sf;

    expect_n_funcall_arguments(func, 1);
    Funcall_Argument arg = shift_funcall_argument(func);
    expect_string_funcall_argument(func, &arg);
    const char *filename = arg.string_storage;

    if (oc->project_name != NULL)
        filename = prefix_with_dir(oc->project_name, filename);

    if (!write_spectral_function(filename, *sf)) {
        PRINT0("ERROR: could not write to file '%s'\n", filename);
        return false;
    }

    free_sfnc(*sf);
    return true;
}

bool execute_add(Funcall *func, Processing_Stack *stack)
{
    if (stack->count < 2) {
        ERROR("%s:%d:%d: cannot execute ADD - not enough elements on stack (expected 2 but found %zu)\n",
                func->loc.input_path, func->loc.line_number, func->loc.line_offset,
                stack->count);
        return false;
    }

    Tagged_Stack_Item first = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &first, STACK_ITEM_FLOAT);
    
    Tagged_Stack_Item second = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &second, STACK_ITEM_FLOAT);

    double result = first.item.double_number + second.item.double_number;
    
    INFO("%.5e + %.5e = %.5e\n", first.item.double_number, second.item.double_number, result);

    stack_push_with_type(stack, (void*) &result, STACK_ITEM_FLOAT, &func->loc);
    return true;
}

bool execute_write_float(Funcall *func, Processing_Stack *stack, Output_Config *oc)
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_FLOAT);
    double double_number = tagged_item.item.double_number;

    expect_n_funcall_arguments(func, 3);

    const char *filename;
    {
        Funcall_Argument arg = shift_funcall_argument(func);
        expect_string_funcall_argument(func, &arg);
        filename = arg.string_storage;
    }

    if (oc->project_name != NULL)
        filename = prefix_with_dir(oc->project_name, filename);

    const char *mode;
    {
        Funcall_Argument arg = shift_funcall_argument(func);
        expect_string_funcall_argument(func, &arg);
        mode = arg.string_storage;
    }

    const char *format_str;
    {
        Funcall_Argument arg = shift_funcall_argument(func);
        expect_string_funcall_argument(func, &arg);
        format_str = arg.string_storage;
    }
    
    bool ok = (mode[0] == 'w') || (mode[0] == 'a');  

    if (!ok || strlen(mode) > 1) {
        ERROR("%s:%d:%d: recognized modes for writing to file are \"w\" and \"a\" but got \"%s\"",
                func->loc.input_path, func->loc.line_number, func->loc.line_offset, mode);
        return false;
    }

    // TODO: should we apply renaming strategy in case when we are overwriting an existing file?
    FILE *fp = file_open_output(filename, mode);
    if (!fp) {
        ERROR("Cannot open output '%s': %s\n", filename, strerror(errno));
        return false;
    }

    // printf("format_str:\n");
    // for (int i = 0; format_str[i] != '\0'; i++) {
    //     printf("%c\n", format_str[i]);
    // }
    const int nchars = fprintf(fp, format_str, double_number);
    if (fclose(fp) != 0 || nchars < 0) {
        ERROR("Cannot write output '%s'\n", filename);
        return false;
    }

    switch (mode[0]) {
        case 'w':
            INFO("Wrote %d characters to '%s'\n", nchars, filename);
            break;
        case 'a':
            INFO("Appended %d characters to '%s'\n", nchars, filename);
            break;
        default:
            UNREACHABLE("execute_write_float");
    }

    return true; 
}

bool execute_push_float(Funcall *func, Processing_Stack *stack) 
{
    expect_n_funcall_arguments(func, 1); 
    Funcall_Argument arg = shift_funcall_argument(func);
    expect_float_funcall_argument(func, &arg);

    stack_push_with_type(stack, (void*) &arg.double_number, STACK_ITEM_FLOAT, &arg.value_loc);
    INFO("Pushing FLOAT(%.5e)\n", arg.double_number);

    return true;
}


bool execute_write_spectrum(Funcall *func, Processing_Stack *stack, Processing_Params *processing_params, Output_Config *oc)
/**
 * @brief Writes spectrum (Spectrum) to output file
 *
 * Serializes the spectrum from stack top to a file specified by a string argument.
 * The spectrum is consumed from stack top during the operation. Its metadata (Temperature
 * and trajectory count) is saved in a format expected by READ_SPECTRUM.
 *
 * The function handles the normlization: if spectrum's normalization flag
 * is false, the data is divided by the trajectory count before writing to file.
 * If SPECTRUM_FREQUENCY_MAX parameter is set, spectrum is truncated
 * at the specified frequency before saving to file.
 *
 * @param output_filename Required: output filename provided as unnamed string argument
 *
 * Fails if stack is empty or top element is not spectrum (Spectrum)
 */
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_item_on_stack(&func->loc, &tagged_item, STACK_ITEM_SPECTRUM);
    Spectrum *sp = &tagged_item.item.sp;

    expect_n_funcall_arguments(func, 1);
    Funcall_Argument arg = shift_funcall_argument(func);
    expect_string_funcall_argument(func, &arg);
    const char *filename = arg.string_storage;

    if (oc->project_name != NULL)
        filename = prefix_with_dir(oc->project_name, filename);

    if (processing_params->spectrum_frequency_max > 0) {
        assert(sp->len > 1);
        double dnu = sp->nu[1] - sp->nu[0];
        size_t n = (size_t) (processing_params->spectrum_frequency_max / dnu);
        sp->len = (sp->len > n) ? n : sp->len;

        INFO("Truncating spectrum at max frequency = %.4e cm-1 (resulting npoints: %zu)\n", n*dnu, n);
    }

    if (!write_spectrum(filename, *sp)) {
        PRINT0("ERROR: could not write to file '%s'\n", filename);
        return false;
    }

    free_spectrum(*sp);
    return true;
}

bool execute_smooth(Funcall *func, Processing_Stack *stack)
/**
 * @brief Performs the smoothing of spectral function (SFnc) or spectrum (Spectrum) using LOESS algorithm. 
 *
 * Applies LOESS regression to smooth the spectral function (SFnc) or spectrum (Spectrum) on stack top. 
 * The algorithm performs local polynomial fitting across the provided frequency grid. The result replaces
 * input spectral function on stack top.
 *
 * The function uses thread parallelization. 
 *
 * @param grid_npoints Required: number of grid points for smooth function evaluation 
 * @param grid_max Required: upper frequency limit of the evaluation grid (in cm-1) 
 * @param window_size_min Optional: minimum number of points in smoothing window
 * @param window_size_step Optional: window size growth rate (int cm-1/point). Determines how
 *                         window expands with frequency. 
 * @param window_size_delay Optional: Delay before window size begins growing (in points). 
 *                          Maintains consistent window size at lower frequencies.
 * @param windows_size_cap Optional: Cap on window size (in points) [though this option was not found useful in most cases] 
 */ 
{
    Tagged_Stack_Item tagged_item = stack_pop_with_type(stack, func->loc);
    expect_one_of_items_on_stack(&func->loc, &tagged_item, 2, STACK_ITEM_SF, STACK_ITEM_SPECTRUM); 

    size_t grid_npoints = 0;
    double grid_max = 0.0;

    size_t ws_min = DEFAULT_WINDOW_SIZE_MIN;
    double ws_step = DEFAULT_WINDOW_SIZE_STEP;
    size_t ws_delay = DEFAULT_WINDOW_SIZE_DELAY;
    size_t ws_cap = DEFAULT_WINDOW_SIZE_CAP;

    while (func->args.count > 0) {
        Funcall_Argument arg = shift_funcall_argument(func);

        if (arg.name == NULL) {
            ERROR("%s:%d:%d: function call %s accepts only named arguments\n", 
                  arg.value_loc.input_path, arg.value_loc.line_number, arg.value_loc.line_offset,
                  func->name);
            return false;
        }

        if (strcasecmp(arg.name, "grid_npoints") == 0) {
            expect_integer_for_funcall_named_argument(func, &arg);
            grid_npoints = arg.int_number;
        } else if (strcasecmp(arg.name, "grid_max") == 0) {
            expect_float_for_funcall_named_argument(func, &arg);
            grid_max = arg.double_number;
        } else if (strcasecmp(arg.name, "window_size_min") == 0) {
            expect_integer_for_funcall_named_argument(func, &arg);
            ws_min = arg.int_number; 
        } else if (strcasecmp(arg.name, "window_size_step") == 0) {
            expect_float_for_funcall_named_argument(func, &arg);
            ws_step = arg.double_number;
        } else if (strcasecmp(arg.name, "window_size_delay") == 0) {
            expect_integer_for_funcall_named_argument(func, &arg);
            ws_delay = arg.int_number;
        } else if (strcasecmp(arg.name, "window_size_cap") == 0) { 
            expect_integer_for_funcall_named_argument(func, &arg);
            ws_cap = arg.int_number;
        } else {
            PRINT0("ERROR: %s:%d:%d: function call %s got unexpected named argument %s\n",
                    arg.name_loc.input_path, arg.name_loc.line_number, arg.name_loc.line_offset,
                    func->name, arg.name);
            return false;
        } 
    }

    if (grid_npoints == 0) {
        PRINT0("ERROR: %s:%d:%d: number of grid points (grid_npoints) for smoothing must be provided\n",
                func->loc.input_path, func->loc.line_number, func->loc.line_offset);
        exit(1);
    }

    if (grid_max <= 0.0) {
        PRINT0("ERROR: %s:%d:%d: the ending point of the grid (grid_max) for smoothing must be provided\n",
                func->loc.input_path, func->loc.line_number, func->loc.line_offset);
        exit(1);
    }

    Smoothing_Config config = {
        .degree   = 3,
        .ws_min   = ws_min,
        .ws_step  = ws_step,
        .ws_delay = ws_delay,
        .ws_cap   = ws_cap,
    }; 

    INFO("grid_npoints = %zu\n", grid_npoints);
    INFO("grid_max = %.5e cm-1\n", grid_max); 
    INFO("window_size_min = %zu\n", ws_min);
    INFO("window_size_step = %.5e\n", ws_step);
    INFO("window_size_delay = %zu\n", ws_delay);
    INFO("window_size_cap = %zu\n", ws_cap);
   
    switch (tagged_item.typ) {
    case STACK_ITEM_SF: {
        SFnc *sf = &tagged_item.item.sf;

        SFnc smoothed = {
            .nu          = NULL,
            .data        = NULL,
            .len         = grid_npoints,
            .ntraj       = sf->ntraj,
            .Temperature = sf->Temperature,
            .normalized  = sf->normalized,
        };
    
        loess_init(sf->nu, sf->data, sf->len);
        loess_weight = WEIGHT_TRICUBE; 

        smoothed.nu = loess_create_grid(0.0, grid_max, grid_npoints); 
        smoothed.data = loess_apply_smoothing(&config);

        stack_push_with_type(stack, (void*) &smoothed, STACK_ITEM_SF, &func->loc);
    } break;
    case STACK_ITEM_SPECTRUM: {
        Spectrum *sp = &tagged_item.item.sp;
        
        Spectrum smoothed = {
            .nu          = NULL,
            .data        = NULL,
            .len         = grid_npoints,
            .ntraj       = sp->ntraj,
            .Temperature = sp->Temperature,
            .normalized  = sp->normalized,
        };
        
        loess_init(sp->nu, sp->data, sp->len);
        loess_weight = WEIGHT_TRICUBE; 

        smoothed.nu = loess_create_grid(0.0, grid_max, grid_npoints); 
        smoothed.data = loess_apply_smoothing(&config);

        stack_push_with_type(stack, (void*) &smoothed, STACK_ITEM_SPECTRUM, &func->loc);
    } break;
    default: UNREACHABLE("execute_smooth");
    } 

    return true;
}

/* NMZ operations never invoke CF normalization or desymmetrization. Errors
 * return to the driver so trajectory-mode ranks receive the broadcast status. */
static double nmz_argument(Funcall *f,size_t i) {
    if(i>=f->args.count||f->args.items[i].name)return NAN;
    Funcall_Argument *a=&f->args.items[i];
    return a->typ==FUNCALL_ARGUMENT_FLOAT?a->double_number:a->typ==FUNCALL_ARGUMENT_INTEGER?(double)a->int_number:NAN;
}
static const char *nmz_string(Funcall *f,size_t i) {
    return i<f->args.count&&!f->args.items[i].name&&f->args.items[i].typ==FUNCALL_ARGUMENT_STRING?f->args.items[i].string_storage:NULL;
}
static bool execute_nmz(Funcall *f,Processing_Stack *stack,Output_Config *oc) {
    Tagged_Stack_Item *top=stack_peek_top_with_type(stack);void *result=NULL;Stack_Item_Type typ=STACK_ITEM_NMZ;
    if(!strcasecmp(f->name,"READ_NMZ")) {
        const char *path=nmz_string(f,0);if(f->args.count!=1||!path)goto fail;
        FILE *in=fopen(path,"r");if(!in)goto fail;result=nmz_read(in);fclose(in);
    } else if(!strcasecmp(f->name,"NMZ_MEMORY")) {
        double begin=nmz_argument(f,0);if(f->args.count!=1||!top||top->typ!=STACK_ITEM_NMZ||!isfinite(begin)||begin<1||begin>=(double)((NmzCorrelation*)top->item.nmz)->lags||floor(begin)!=begin)goto fail;
        result=nmz_memory(top->item.nmz,(size_t)begin);typ=STACK_ITEM_NMZ_MEMORY;
    } else if(!strcasecmp(f->name,"NMZ_SPECTRUM")) {
        if(f->args.count!=8||!top||top->typ!=STACK_ITEM_NMZ_MEMORY)goto fail;
        double k=nmz_argument(f,0),pressure=nmz_argument(f,1),lo=nmz_argument(f,2),hi=nmz_argument(f,3),points=nmz_argument(f,4),eps=nmz_argument(f,5);
        const char *mode=nmz_string(f,6),*shape=nmz_string(f,7);
        if(!isfinite(k)||k<1||k>128||floor(k)!=k||!isfinite(points)||points<3||points>1000000||floor(points)!=points||!mode||!shape||
           (strcasecmp(mode,"finite")&&strcasecmp(mode,"impact"))||(strcasecmp(shape,"scalar")&&strcasecmp(shape,"matrix")))goto fail;
        result=nmz_spectrum(top->item.nmz,(size_t)k,pressure,lo,hi,(size_t)points,eps,!strcasecmp(mode,"impact"),!strcasecmp(shape,"matrix"));typ=STACK_ITEM_NMZ_SPECTRUM;
        if(result) {
            NmzSpectrum *s=result;
            INFO("NMZ R(%zu): incoming=%llu outgoing=%llu area_in_grid=%.6g minimum=%.6g binary_occupancy=%.6g\n",s->channel-1,(unsigned long long)s->incoming,(unsigned long long)s->outgoing,s->area,s->minimum,s->binary_occupancy);
            if(!s->incoming&&!s->outgoing) INFO("NMZ channel is unobserved: widths and uncertainties are undefined\n");
            if(s->minimum<0) INFO("NMZ negative profile values retained: check sampling, tail fit, closure and regulator convergence\n");
            if(!isfinite(s->left)||!isfinite(s->right)||(s->right-s->left)<8*(hi-lo)/(points-1)) INFO("NMZ half-height width is missing or insufficiently resolved on this grid\n");
        }
    } else {
        const char *path=nmz_string(f,0);if(f->args.count!=1||!path||!top||top->typ<STACK_ITEM_NMZ)goto fail;
        char *full=oc->project_name?prefix_with_dir(oc->project_name,path):strdup(path);FILE *out=fopen(full,"w");free(full);if(!out)goto fail;
        int ok=top->typ==STACK_ITEM_NMZ?nmz_write(out,top->item.nmz):top->typ==STACK_ITEM_NMZ_MEMORY?nmz_memory_write(out,top->item.nmz):nmz_spectrum_write(out,top->item.nmz);
        if(fclose(out))ok=0;
        if(!ok)goto fail;
        return true;
    }
    if(!result)goto fail;
    stack_push_with_type(stack,result,typ,&f->loc);return true;
fail:
    ERROR("%s:%d: %s: invalid NMZ arguments/type/data, unresolved encounters, singular response, or I/O failure\n",f->loc.input_path,f->loc.line_number,f->name);
    return false;
}

/**
 * @brief Process a pooled mini-MD CF or block file into spectrum and HWHM tables.
 *
 * Arguments are input path, spectrum filename, linewidth filename, and the largest
 * lower-state J. Output filenames are in PROJECT_NAME. SPECTRUM_FREQUENCY_MAX
 * sets the upper wavenumber, with 160 cm^-1 used when it is omitted.
 */
static bool execute_rotor_bath_spectrum(const Funcall *func, const Processing_Params *params,
                                        const Output_Config *oc) {
    if (func->args.count != 4) {
        ERROR("ROTOR_BATH_SPECTRUM expects input, spectrum, linewidths and maximum J\n");
        return false;
    }
    const Funcall_Argument *args = func->args.items;
    for (size_t i = 0; i < 3; ++i) {
        if (args[i].name || args[i].typ != FUNCALL_ARGUMENT_STRING || !args[i].string_storage ||
            !*args[i].string_storage) {
            ERROR("ROTOR_BATH_SPECTRUM expects three nonempty positional paths\n");
            return false;
        }
    }
    if (args[3].name || args[3].typ != FUNCALL_ARGUMENT_INTEGER || args[3].int_number < 0 ||
        args[3].int_number >= INT_MAX) {
        ERROR("ROTOR_BATH_SPECTRUM expects a nonnegative maximum J below INT_MAX\n");
        return false;
    }
    const double upper =
        params->spectrum_frequency_max == 0. ? 160. : params->spectrum_frequency_max;
    if (!(upper > 0.) || !isfinite(upper)) {
        ERROR("ROTOR_BATH_SPECTRUM requires a finite positive SPECTRUM_FREQUENCY_MAX\n");
        return false;
    }
    char *spectrum = oc->project_name ? prefix_with_dir(oc->project_name, args[1].string_storage)
                                      : strdup(args[1].string_storage);
    char *widths = oc->project_name ? prefix_with_dir(oc->project_name, args[2].string_storage)
                                    : strdup(args[2].string_storage);
    const bool success = spectrum && widths &&
                         mini_md_process_spectrum(args[0].string_storage, spectrum, widths, upper,
                                                  (size_t)args[3].int_number);
    if (success)
        INFO("Rotor-bath spectrum and linewidths written to '%s' and '%s'\n", spectrum, widths);
    free(spectrum);
    free(widths);
    return success;
}

int run_processing(Processing_Params *processing_params, Output_Config *oc)
{
    Processing_Stack stack = {0};

    int result = 0;

    for (size_t pc = 0; pc < processing_params->fs.count; ++pc) {
        Funcall *func = &processing_params->fs.items[pc];
        const char *funcname = func->name;

        PRINT0("\n");
        PRINT0("[%zu] %s\n", pc+1, funcname);
        _print0_margin = 2;

        bool nmz_command=!strcasecmp(funcname,"READ_NMZ")||!strcasecmp(funcname,"NMZ_MEMORY")||!strcasecmp(funcname,"NMZ_SPECTRUM")||!strcasecmp(funcname,"WRITE_NMZ");
        bool nmz_on_stack=false;
        for(size_t i=0;i<stack.count;++i)if(stack.items[i].typ>=STACK_ITEM_NMZ)nmz_on_stack=true;
        if(nmz_on_stack&&!nmz_command&&strcasecmp(funcname,"DROP")&&strcasecmp(funcname,"DROP2")&&strcasecmp(funcname,"SWAP")&&strcasecmp(funcname,"ROT")) {
            ERROR("%s does not support NMZ stack types; use NMZ operations or drop them first\n",funcname);return_defer(1);
        }
        if(nmz_on_stack&&((!strcasecmp(funcname,"DROP")&&stack.count<1)||((!strcasecmp(funcname,"DROP2")||!strcasecmp(funcname,"SWAP"))&&stack.count<2)||(!strcasecmp(funcname,"ROT")&&stack.count<3)))return_defer(1);
        if(nmz_command) {if(!execute_nmz(func,&stack,oc))return_defer(1);continue;}

        if (strcasecmp(funcname, "ROTOR_BATH_SPECTRUM") == 0) {
            if (!execute_rotor_bath_spectrum(func, processing_params, oc)) return_defer(1);
        } else if (strcasecmp(funcname, "READ_CF") == 0) {
            if (!execute_read_cf(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "READ_SF") == 0) {
            if (!execute_read_sf(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "READ_SPECTRUM") == 0) {
            if (!execute_read_spectrum(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "CF_TO_SF") == 0) {
            if (!execute_cf_to_sf(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "CMP") == 0) {
            stack.return_code = !execute_cmp(func, &stack);

        } else if (strcasecmp(funcname, "DROP") == 0) {
            if (!execute_drop(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "DROP2") == 0) {
            if (!execute_drop2(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "FIT_BASELINE") == 0) {
            if (!execute_fit_baseline(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "AVERAGE_CFS") == 0) {
            if (!execute_average_cfs(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "DUP") == 0) {
            if (!execute_dup(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "DUP2") == 0) {
            if (!execute_dup2(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "SWAP") == 0) {
            if (!execute_swap(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "ROT") == 0) {
            if (!execute_rot(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "PRINT") == 0) {
            if (!execute_print(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "COMPUTE_Mn_CLASSICAL_DETAILED_BALANCE") == 0) {
            if (!execute_compute_mn_classical_detailed_balance(func, &stack, processing_params)) return_defer(1);

        } else if (strcasecmp(funcname, "COMPUTE_Mn_QUANTUM_DETAILED_BALANCE") == 0) {
            if (!execute_compute_mn_quantum_detailed_balance(func, &stack, processing_params)) return_defer(1);

        } else if (strcasecmp(funcname, "INT3") == 0) {
            execute_int3(func, &stack);
            return_defer(1);

        } else if (strcasecmp(funcname, "ADD_SPECTRA") == 0) {
            if (!execute_add_spectra(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "ALPHA") == 0) {
            if (!execute_alpha(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "D1") == 0) {
            if (!execute_D1(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "D2") == 0) {
            if (!execute_D2(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "INV_D2") == 0) {
            if (!execute_inv_D2(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "D3") == 0) {
            if (!execute_D3(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "INV_D3") == 0) {
            if (!execute_inv_D3(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "D4") == 0) {
            if (!execute_D4(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "D4a") == 0) {
            if (!execute_D4a(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "SMOOTH") == 0) {
            if (!execute_smooth(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "WRITE_CF") == 0) {
            if (!execute_write_cf(func, &stack, oc)) return_defer(1);

        } else if (strcasecmp(funcname, "WRITE_SF") == 0) {
            if (!execute_write_sf(func, &stack, oc)) return_defer(1);

        } else if (strcasecmp(funcname, "WRITE_SPECTRUM") == 0) {
            if (!execute_write_spectrum(func, &stack, processing_params, oc)) return_defer(1);

        } else if (strcasecmp(funcname, "WRITE_FLOAT") == 0) {
            if (!execute_write_float(func, &stack, oc)) return_defer(1);

        } else if (strcasecmp(funcname, "PUSH_FLOAT") == 0) {
            if (!execute_push_float(func, &stack)) return_defer(1);

        } else if (strcasecmp(funcname, "ADD") == 0) {
            if (!execute_add(func, &stack)) return_defer(1);

        } else {
            PRINT0("\n\n");
            PRINT0("----------------------------------------\n");
            PRINT0("ERROR: running '%s' is not implemented\n", processing_params->fs.items[pc].name);
            PRINT0("----------------------------------------\n");
            assert(false);
        }

        _print0_margin = 0;
    }

    if (stack.count > 0) {
        PRINT0("\n\n");
        PRINT0("WARNING: Stack is not empty at the end of processing.\n");
        PRINT0("  Stack trace:\n");
        for (size_t i = 0; i < stack.count; ++i) {
            Tagged_Stack_Item *titem = &stack.items[i];
            Loc *loc = &titem->loc;

            switch (stack.items[i].typ) {
            case STACK_ITEM_NMZ: case STACK_ITEM_NMZ_MEMORY: case STACK_ITEM_NMZ_SPECTRUM:
                free_nmz_item(&stack.items[i]);break;
            case STACK_ITEM_CF: {
                PRINT0("    %zu: %s created at %s:%d:%d\n", 
                       i, STACK_ITEM_TYPES[titem->typ], loc->input_path, loc->line_number, loc->line_offset);
                free_cfnc(stack.items[i].item.cf); 
            } break;
            case STACK_ITEM_SF: {
                PRINT0("    %zu: %s created at %s:%d:%d\n", 
                       i, STACK_ITEM_TYPES[titem->typ], loc->input_path, loc->line_number, loc->line_offset);
                free_sfnc(stack.items[i].item.sf); 
            } break;
            case STACK_ITEM_SPECTRUM: {
                PRINT0("    %zu: %s created at %s:%d:%d\n", 
                       i, STACK_ITEM_TYPES[titem->typ], loc->input_path, loc->line_number, loc->line_offset);
                free_spectrum(stack.items[i].item.sp); 
            } break;
            case STACK_ITEM_FLOAT: {
                PRINT0("    %zu: %s(%.5e) created at %s:%d:%d\n",
                      i, STACK_ITEM_TYPES[titem->typ], titem->item.double_number, loc->input_path, loc->line_number, loc->line_offset); 
            } break;
            }
        }

        free(stack.items);
        return 1; 
    }

    free(stack.items);
    return stack.return_code; 

defer:
    for(size_t i=0;i<stack.count;++i)if(stack.items[i].typ>=STACK_ITEM_NMZ)free_nmz_item(&stack.items[i]);
    free(stack.items);
    _print0_margin = 0;
    return result;
}

void *load_symbol(void *handle, const char *symbol_name, bool allow_undefined) 
{
    dlerror();
    void *symbol = dlsym(handle, symbol_name);

    char *err = dlerror();
    if (!allow_undefined && err != NULL) {
        hawaii_fatal("could not load '%s': %s", symbol_name, err);
    }

    return symbol;
}

static void *open_library(const char *filepath, int flags)
{
    if (filepath == NULL || filepath[0] == '\0') {
        hawaii_fatal("Shared library path is missing");
    }
    void *handle = dlopen(filepath, flags);
    if (handle == NULL) {
        hawaii_fatal("could not load library '%s': %s", filepath, dlerror());
    }
    return handle;
}

static void validate_envelope_config(const InputBlock *input, const CalcParams *params)
{
    if (!params->translational_envelope) {
        if (input->so_envelope != NULL || params->envelope_channels != 0 ||
            params->envelope_diagnostics || params->envelope_window != ENVELOPE_WINDOW_KAISER) {
            hawaii_fatal("envelope options require TRANSLATIONAL_ENVELOPE = TRUE");
        }
        return;
    }
    if (params->calculation_type != CALCULATION_FLUX) {
        hawaii_fatal("TRANSLATIONAL_ENVELOPE is supported only for CALCULATION_TYPE = FLUX");
    }
    if (params->envelope_channels == 0 || input->so_envelope == NULL || input->so_envelope[0] == '\0') {
        hawaii_fatal("translational envelopes require ENVELOPE_CHANNELS > 0 and SO_ENVELOPE");
    }
    if (params->average_time_between_collisions > 0 || params->num_average_time_between_collisions_per_j > 0) {
        hawaii_fatal("Poisson continuation is not implemented for translational envelopes");
    }
}

typedef struct {
    void *handle;
    void (*init)(bool log);
    void (*free)(void);
} EnvelopeModule;

static EnvelopeModule setup_envelope(const char *filepath, CalcParams *params)
{
    PRINT0("Loading translational envelope from shared library: %s (%zu channels)\n",
           filepath, params->envelope_channels);
    EnvelopeModule module = { .handle = open_library(filepath, RTLD_NOW | RTLD_LOCAL) };
    params->envelope_callback = (envelopePtr)load_symbol(module.handle, "envelope_lab", false);
    module.init = (void (*)(bool))load_symbol(module.handle, "envelope_init", true);
    module.free = (void (*)(void))load_symbol(module.handle, "envelope_free", true);
    return module;
}

typedef struct {
    void *handle;
    dipolePtr evaluate;
    dipoleInit init;
    dipoleFree free;
} DipoleModule;

typedef struct {
    DipoleModule items[2]; // The driver exposes two dipole slots.
    size_t count;
    bool initialized;
} DipoleModules;

static DipoleModule *load_dipole(DipoleModules *modules, const char *filepath)
{
    void *handle = open_library(filepath, RTLD_LAZY | RTLD_LOCAL);
    for (size_t i = 0; i < modules->count; ++i) {
        if (modules->items[i].handle == handle) {
            // dlopen increments its reference count even for an existing handle.
            dlclose(handle);
            return &modules->items[i];
        }
    }

    assert(modules->count < 2);
    PRINT0("Loading dipole from shared library: %s\n", filepath);
    DipoleModule *module = &modules->items[modules->count++];
    module->handle = handle;
    module->evaluate = (dipolePtr)load_symbol(handle, "dipole_lab", false);
    module->init = (dipoleInit)load_symbol(handle, "dipole_init", true);
    module->free = (dipoleFree)load_symbol(handle, "dipole_free", true);
    return module;
}

static void load_dipoles(DipoleModules *modules, const InputBlock *input,
                         CalculationType calculation_type)
{
    assert(modules->count == 0);
    DipoleModule *first = load_dipole(modules, input->so_dipole_1);
    DipoleModule *second =
        input->so_dipole_2 != NULL ? load_dipole(modules, input->so_dipole_2) : first;
    if ((calculation_type == CALCULATION_FLUX ||
         calculation_type == CALCULATION_FLUX_TRANSITION_FREQUENCY_SAMPLING ||
         calculation_type == CALCULATION_NMZ_FLUX ||
         calculation_type == CALCULATION_ROTOR_BATH_DYNAMICS) &&
        first != second) {
        hawaii_fatal("%s requires one dipole library (SO_DIPOLE)",
                     CALCULATION_TYPES[calculation_type]);
    }
    dipole_1 = first->evaluate;
    dipole_2 = second->evaluate;
}

static void initialize_dipoles(DipoleModules *modules, const InputBlock *input,
                               CalculationType calculation_type)
{
    load_dipoles(modules, input, calculation_type);
    for (size_t i = 0; i < modules->count; ++i) {
        if (modules->items[i].init != NULL) modules->items[i].init(_wrank == 0);
    }
    // A library without an init hook may still allocate lazily during evaluation.
    modules->initialized = true;
}

static void free_dipoles(DipoleModules *modules)
{
    if (modules->initialized) {
        for (size_t i = modules->count; i > 0; --i) {
            if (modules->items[i - 1].free != NULL) modules->items[i - 1].free();
        }
    }
    dipole_1 = dipole_2 = NULL;
    for (size_t i = modules->count; i > 0; --i) {
        dlclose(modules->items[i - 1].handle);
    }
    *modules = (DipoleModules){0};
}

void setup_pes(InputBlock *input_block) 
{
    PRINT0("\n");
    PRINT0("*****************************************************\n");
    PRINT0("Loading potential from shared library: %s\n", input_block->so_potential);

    void *so_handle = open_library(input_block->so_potential, RTLD_LAZY);

    dlerror();
    
    bool allow_undefined = true;
    
    void (*pes_init)(void);
    pes_init = load_symbol(so_handle, "pes_init", allow_undefined);
    
    if (pes_init != NULL) {
        PRINT0("INFO: found init function for pes. Initializing...\n");
        pes_init();
    } else {
        PRINT0("INFO: no 'pes_init' function found\n");
    }
    

    bool must_be_defined = false;
    pes = (pesPtr) load_symbol(so_handle, "pes_lab", must_be_defined);
    dpes = (dpesPtr) load_symbol(so_handle, "dpes_lab", must_be_defined);
    
    PRINT0("Successfully loaded\n");
    PRINT0("*****************************************************\n");
    PRINT0("\n\n");
}

/**
 * @brief Derive distinct mtwist streams while preserving the original rank-zero seed.
 *
 * The old 32-bit mtwist initializer uses seed 4357 for zero. Skip zero in the
 * worker seed cycle so it cannot alias the stream seeded with 4357.
 */
static size_t calculation_rank_seed(uint64_t run_seed, int rank) {
    if (rank == 0) return (size_t)run_seed;
    const uint32_t seed32 = (uint32_t)run_seed;
    const uint64_t effective_seed = seed32 ? seed32 : 4357u;
    const uint64_t offset = UINT64_C(104729) * (uint64_t)rank;
    return 1 + (size_t)((effective_seed - 1 + offset) % UINT32_MAX);
}

/**
 * @brief Set up one native pair and mtwist stream per rank for Mini-MD and Gordon.
 *
 * Resolve the run seed on rank zero and derive each stream with the same rule.
 * Rank zero reports the seeds through the shared logging interface.
 */
static MoleculeSystem setup_mpi_pair(double reduced_mass, Monomer *first, Monomer *second) {
    uint64_t run_seed = 0;
    if (_wrank == 0) run_seed = resolve_random_seed(0);
    MPI_Bcast(&run_seed, 1, MPI_UINT64_T, 0, MPI_COMM_WORLD);
    const size_t seed = calculation_rank_seed(run_seed, _wrank);
    MoleculeSystem system =
        init_ms_from_monomers_with_resolved_seed(reduced_mass, first, second, seed);
    if (_wsize > 1) {
        PRINT0("  MPI rank seeds\n");
        for (int rank = 0; rank < _wsize; ++rank) {
            PRINT0("    Rank %d = %zu\n", rank, calculation_rank_seed(run_seed, rank));
        }
    }
    return system;
}

void usage()
{
    PRINT0("Hawaii Hybrid Driver\n");
    PRINT0("Usage: %s <configuration-file> [OPTIONS]\n", flag_program_name());
    PRINT0("  OPTIONS:\n");
    flag_print_options(stdout); 
}

typedef struct {
    char hostname[256];
    int cores;
    int process_count;

    // we print the information about the system only for the process with rank='first_rank' 
    int first_rank; 
} NodeInfo;

typedef struct {
    NodeInfo *items;
    size_t count;
    size_t capacity;
} NodeInfos;

int compare_node_info(const void *a, const void *b) {
    return strcmp(((NodeInfo*) a)->hostname, ((NodeInfo*) b)->hostname);
}

void collect_and_display_node_info()
{
    char hostname[MPI_MAX_PROCESSOR_NAME];
    int hostname_len;
    MPI_Get_processor_name(hostname, &hostname_len);

    int cores = sysconf(_SC_NPROCESSORS_ONLN);

    // Collecting all hostnames and core counts on rank 0
    char all_hostnames[_wsize][256];
    MPI_Gather(hostname, 256, MPI_CHAR, all_hostnames, 256, MPI_CHAR, 0, MPI_COMM_WORLD);
       
    int all_cores[_wsize];
    MPI_Gather(&cores, 1, MPI_INT, all_cores, 1, MPI_INT, 0, MPI_COMM_WORLD);

    NodeInfos unique_nodes = {0}; 

    if (_wrank == 0) {
        for (int i = 0; i < _wsize; ++i) {
            bool found = false;
            for (size_t j = 0; j < unique_nodes.count; ++j) {
                if (strcmp(unique_nodes.items[j].hostname, all_hostnames[i]) == 0) {
                    unique_nodes.items[j].process_count++;
                    found = true;
                    break;
                }
            }

            if (!found) {
                NodeInfo info = {
                    .process_count = 1,
                    .first_rank = i,
                };

                strcpy(info.hostname, all_hostnames[i]);
                da_append(&unique_nodes, info);
            }
        }

        qsort(unique_nodes.items, unique_nodes.count, sizeof(NodeInfo), compare_node_info);

        PRINT0("Node info:\n");
        for (size_t i = 0; i < unique_nodes.count; ++i) {
            PRINT0("Node: %-20s (%3d processes), first rank = %d\n", 
                   unique_nodes.items[i].hostname, unique_nodes.items[i].process_count, unique_nodes.items[i].first_rank);
        }
        PRINT0("\n");
    }

    // broadcasting the unique_nodes to all processes 
    MPI_Bcast(&unique_nodes.count, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (_wrank > 0) {
        unique_nodes.items = malloc(unique_nodes.count * sizeof(NodeInfo));
        unique_nodes.capacity = unique_nodes.count;
    }

    for (size_t i = 0; i < unique_nodes.count; ++i) {
        MPI_Bcast(unique_nodes.items[i].hostname,    256, MPI_CHAR, 0, MPI_COMM_WORLD);
        MPI_Bcast(&unique_nodes.items[i].cores,         1, MPI_INT,  0, MPI_COMM_WORLD);
        MPI_Bcast(&unique_nodes.items[i].process_count, 1, MPI_INT,  0, MPI_COMM_WORLD);
        MPI_Bcast(&unique_nodes.items[i].first_rank,    1, MPI_INT,  0, MPI_COMM_WORLD);
    }

    for (size_t i = 0; i < unique_nodes.count; ++i) {
        if (_wrank == unique_nodes.items[i].first_rank) {
            String_Builder sb = {0};

            struct utsname sys_info;
            if (uname(&sys_info) == 0) {
                sb_append_format(&sb, "System: %s %s %s\n", sys_info.sysname, sys_info.release, sys_info.machine);
            }

            char cpu_brand[49] = {0};
            unsigned int eax, ebx, ecx, edx;

            for (int i = 0; i < 3; i++) {
                __cpuid(0x80000002 + i, eax, ebx, ecx, edx);
                memcpy(cpu_brand + i * 16, &eax, 4);
                memcpy(cpu_brand + i * 16 + 4, &ebx, 4);
                memcpy(cpu_brand + i * 16 + 8, &ecx, 4);
                memcpy(cpu_brand + i * 16 + 12, &edx, 4);
            }

            sb_append_format(&sb, "CPU Brand String: %s\n", cpu_brand);

            if (!__get_cpuid(0, &eax, &ebx, &ecx, &edx)) {
                sb_append_format(&sb, "cpuid not supported\n");
                continue;
            }
            
            char vendor[13] = {0};
            memcpy(vendor, &ebx, 4);
            memcpy(vendor + 4, &edx, 4);
            memcpy(vendor + 8, &ecx, 4);
            sb_append_format(&sb, "Vendor: %s", vendor);

            char brand[49] = {0};  // 48 chars + null terminator
            if (__get_cpuid_max(0x80000004, NULL) >= 0x80000004) {
                for (int i = 0; i < 3; i++) {
                    __get_cpuid(0x80000002 + i, &eax, &ebx, &ecx, &edx);
                    memcpy(brand + i * 16, &eax, 4);
                    memcpy(brand + i * 16 + 4, &ebx, 4);
                    memcpy(brand + i * 16 + 8, &ecx, 4);
                    memcpy(brand + i * 16 + 12, &edx, 4);
                }

                sb_append_format(&sb, "CPU Brand: %s\n", brand);
            }

            __get_cpuid(1, &eax, &ebx, &ecx, &edx);
            int family = (eax >> 8) & 0xF;
            int model = (eax >> 4) & 0xF;
            int stepping = eax & 0xF;
            sb_append_format(&sb, "Family: %d, Model: %d, Stepping: %d\n", family, model, stepping);

            sb_append_cstring(&sb, "Features: ");
            // CPUID leaf 1
            if (edx & (1 << 23)) sb_append_cstring(&sb, "MMX ");
            if (edx & (1 << 25)) sb_append_cstring(&sb, "SSE ");
            if (edx & (1 << 26)) sb_append_cstring(&sb, "SSE2 ");
            if (edx & (1 << 28)) sb_append_cstring(&sb, "HTT "); // Hyper-Threading 
            
            if (ecx & (1 << 0))  sb_append_cstring(&sb, "SSE3 ");
            if (ecx & (1 << 9))  sb_append_cstring(&sb, "SSSE3 ");
            if (ecx & (1 << 19)) sb_append_cstring(&sb, "SSE4.1 ");
            if (ecx & (1 << 20)) sb_append_cstring(&sb, "SSE4.2 ");
            if (ecx & (1 << 25)) sb_append_cstring(&sb, "AES-NI ");
            if (ecx & (1 << 28)) sb_append_cstring(&sb, "AVX ");
            if (ecx & (1 << 12)) sb_append_cstring(&sb, "FMA3 ");

            // CPUID leaf 7: structured extended features
            if (__get_cpuid_max(0, NULL) >= 7) {
                unsigned int eax7, ebx7, ecx7, edx7;
                __cpuid_count(7, 0, eax7, ebx7, ecx7, edx7);

                if (ebx7 & (1 << 3))  sb_append_cstring(&sb, "BMI1 ");
                if (ebx7 & (1 << 5))  sb_append_cstring(&sb, "AVX2 ");
                if (ebx7 & (1 << 8))  sb_append_cstring(&sb, "BMI2 ");
                if (ebx7 & (1 << 16)) sb_append_cstring(&sb, "AVX-512F ");
                if (ebx7 & (1 << 17)) sb_append_cstring(&sb, "AVX-512DQ ");
                if (ebx7 & (1 << 28)) sb_append_cstring(&sb, "AVX-512CD ");
                if (ebx7 & (1 << 30)) sb_append_cstring(&sb, "AVX-512BW ");
                if (ebx7 & (1 << 31)) sb_append_cstring(&sb, "AVX-512VL ");
            }
            sb_append_cstring(&sb, "\n");

            PRINT0("%s", sb.items);

            sb_free(&sb); 
        }
    }

    PRINT0("\n\n");

    free(unique_nodes.items);
}

static uint64_t nmz_file_hash(const char *path) {
    FILE *f=path?fopen(path,"rb"):NULL;uint64_t h=UINT64_C(14695981039346656037);
    if(!f)return 0;
    int ch;while((ch=fgetc(f))!=EOF){h^=(unsigned char)ch;h*=UINT64_C(1099511628211);}fclose(f);return h;
}

/**
 * @brief Validate molecular and impact settings for the Gordon calculation.
 *
 * R0 and the impact cutoff are in bohr. The collision horizon is in atomic units of time.
 */
static void configure_gordon_linewidths(const InputBlock *input, CalcParams *params,
                                        const Monomer *rotor, const Monomer *atom) {
    if (rotor->t != LINEAR_MOLECULE || atom->t != ATOM || !isfinite(rotor->II[0]) ||
        !(rotor->II[0] > 0.) || rotor->II[0] != rotor->II[1] || rotor->II[2] != 0. ||
        rotor->DJ != 0.) {
        hawaii_fatal("GORDON_LINEWIDTHS requires a rigid LINEAR_MOLECULE with II={I,I,0} "
                     "and an ATOM");
    }
    if (!input->so_potential || !*input->so_potential || !isfinite(input->Temperature) ||
        !(input->Temperature > 0.) || !isfinite(input->reduced_mass) ||
        !(input->reduced_mass > 0.)) {
        hawaii_fatal("GORDON_LINEWIDTHS requires SO_POTENTIAL, positive TEMPERATURE and "
                     "positive PAIR_REDUCED_MASS");
    }
    if (params->ps != PAIR_STATE_NONE && params->ps != PAIR_STATE_FREE_AND_METASTABLE)
        hawaii_fatal("GORDON_LINEWIDTHS uses PAIR_STATE = FREE_AND_METASTABLE");

    if (input->has_initial_j[0] || input->has_initial_j[1])
        hawaii_fatal("GORDON_LINEWIDTHS uses J_MIN and J_MAX. INITIAL_J is unsupported");
    if (params->gordon_j_min > params->gordon_j_max)
        hawaii_fatal("GORDON_LINEWIDTHS requires J_MIN <= J_MAX");
    if (params->total_trajectories < 2)
        hawaii_fatal("GORDON_LINEWIDTHS requires TOTAL_TRAJECTORIES >= 2 per line");

    if (params->MaxTrajectoryLength < 2 || !(params->sampling_time > 0.) ||
        !isfinite(params->sampling_time) ||
        !isfinite((params->MaxTrajectoryLength - 1) * params->sampling_time)) {
        hawaii_fatal("GORDON_LINEWIDTHS requires MAXTRAJECTORYLENGTH >= 2 and positive "
                     "SAMPLING_TIME defining a finite encounter duration");
    }
    params->gordon_pressure_torr = input->has_pressure ? input->pressure_torr : 748.;
    if (!isfinite(params->gordon_pressure_torr) || params->gordon_pressure_torr < 0. ||
        !isfinite(params->R0) || !isfinite(params->impact_parameter_max) ||
        !(params->impact_parameter_max > 0. && params->impact_parameter_max < params->R0) ||
        !isfinite(params->cvode_tolerance) || !(params->cvode_tolerance > 0.)) {
        hawaii_fatal("GORDON_LINEWIDTHS requires nonnegative PRESSURE in Torr, "
                     "0 < IMPACT_PARAMETER_MAX < R0, and positive CVODE_TOLERANCE");
    }
}

/**
 * @brief Validate the rotor-bath model and configure its sampling and lag grids.
 */
static void configure_rotor_bath_dynamics(InputBlock *input, CalcParams *params,
                                          const Monomer *molecule, const Monomer *atom) {
    if (input->coar.mode) {
        hawaii_fatal("COAR_MODE is unsupported for ROTOR_BATH_DYNAMICS");
    }
    if (input->has_nmz_escape_radius) {
        hawaii_fatal("NMZ_ESCAPE_RADIUS is unsupported for ROTOR_BATH_DYNAMICS. Use R0 for "
                     "entry and exit");
    }
    if (!input->has_pressure || !isfinite(input->pressure_torr) || input->pressure_torr < 0.)
        hawaii_fatal("ROTOR_BATH_DYNAMICS requires finite nonnegative PRESSURE in Torr");
    if (!(input->Temperature > 0.) || !isfinite(input->Temperature))
        hawaii_fatal("ROTOR_BATH_DYNAMICS requires finite positive TEMPERATURE");
    if (molecule->t != LINEAR_MOLECULE_REQ_INTEGER || atom->t != ATOM) {
        hawaii_fatal("ROTOR_BATH_DYNAMICS requires LINEAR_MOLECULE_REQ_INTEGER and ATOM");
    }
    if (!(molecule->mass > 0.))
        hawaii_fatal("ROTOR_BATH_DYNAMICS requires MASS in the first &MONOMER block (rotor)");
    if (!(atom->mass > 0.))
        hawaii_fatal("ROTOR_BATH_DYNAMICS requires MASS in the second &MONOMER block (bath atom)");
    if (!(molecule->II[0] > 0.) || !isfinite(molecule->II[0]) ||
        molecule->II[0] != molecule->II[1] || !isfinite(molecule->DJ) ||
        molecule->torque_cache_len == 0 || !(molecule->torque_limit > 0.) ||
        !isfinite(molecule->torque_limit)) {
        hawaii_fatal(
            "ROTOR_BATH_DYNAMICS requires positive II, finite DJ and valid torque settings");
    }
    if (input->has_initial_j[1]) {
        hawaii_fatal("ROTOR_BATH_DYNAMICS accepts INITIAL_J in the first &MONOMER block");
    }
    if (input->has_initial_j[0] && (!(molecule->initial_j >= 1.) || molecule->initial_j > INT_MAX ||
                                    molecule->initial_j != floor(molecule->initial_j))) {
        hawaii_fatal("ROTOR_BATH_DYNAMICS requires integer INITIAL_J >= 1 when specified");
    }
    if (!(params->R0 > 0.) || !isfinite(params->R0) || !(params->sampling_time > 0.) ||
        !isfinite(params->sampling_time) || !(params->cvode_tolerance > 0.) ||
        !isfinite(params->cvode_tolerance)) {
        hawaii_fatal("ROTOR_BATH_DYNAMICS requires finite positive R0, SAMPLING_TIME and "
                     "CVODE_TOLERANCE");
    }
    if (!input->has_initial_j[0] && input->pressure_torr > 0. &&
        (!(params->sampler_Rmin > 0.) || !(params->sampler_Rmin < params->R0))) {
        hawaii_fatal("ROTOR_BATH_DYNAMICS thermal start at positive pressure requires "
                     "0 < SAMPLER_RMIN < R0 in bohr");
    }
    if (params->MaxTrajectoryLength < 2)
        hawaii_fatal("ROTOR_BATH_DYNAMICS requires MAXTRAJECTORYLENGTH >= 2");
    if (!isfinite((params->MaxTrajectoryLength - 1) * params->sampling_time))
        hawaii_fatal("MAXTRAJECTORYLENGTH and SAMPLING_TIME must define a finite history duration");

    if (!(params->rotor_bath_cf_burn_in_tolerance > 0.) ||
        !isfinite(params->rotor_bath_cf_burn_in_tolerance)) {
        hawaii_fatal("CF_BURN_IN_TOLERANCE must be finite and positive");
    }
    const double smaller = fmin(molecule->mass, atom->mass);
    const double mu = smaller / (1. + smaller / fmax(molecule->mass, atom->mass));
    if (input->reduced_mass == 0.)
        input->reduced_mass = mu;
    else if (!isfinite(input->reduced_mass) ||
             fabs(input->reduced_mass - mu) > 8 * DBL_EPSILON * mu)
        hawaii_fatal("PAIR_REDUCED_MASS disagrees with the MASS values in &MONOMER");

    params->rotor_bath_pressure_bar = input->pressure_torr * TORR_TO_BAR;
    params->rotor_bath_molecule_mass = molecule->mass;
    params->rotor_bath_atom_mass = atom->mass;
    params->rotor_bath_rigid_inertia = molecule->II[0];
}

/** @brief Recognize a correlation checkpoint produced before processing begins. */
static bool reads_correlation_checkpoint(const CalcParams *params, const char *path) {
    if (params->calculation_type != CALCULATION_CORRELATION_SINGLE || !params->cf_filename)
        return false;

    const char *extension = strrchr(path, '.');
    if (!extension || strcmp(extension, ".txt") != 0) return false;
    const char *number = extension;
    while (number > path && isdigit((unsigned char)number[-1])) {
        --number;
    }
    if (number == extension || number - path < 5 || strncmp(number - 5, ".iter", 5) != 0)
        return false;

    errno = 0;
    const uintmax_t iteration = strtoumax(number, NULL, 10);
    if (errno == ERANGE || !iteration || iteration > params->niterations) return false;

    String_Builder checkpoint = {0};
    sb_append_format(&checkpoint, "%s.iter%04zu.txt", params->cf_filename, (size_t)iteration);
    const bool matches = file_paths_overlap(checkpoint.items, path);
    sb_free(&checkpoint);
    return matches;
}

/** @brief Protect external processing inputs and declare its outputs in command order. */
static bool register_processing_paths(FileOutputs *outputs, const CalcParams *params,
                                      const Processing_Params *processing,
                                      const Output_Config *oc) {
    for (size_t i = 0; i < processing->fs.count; ++i) {
        const Funcall *function = &processing->fs.items[i];
        const char *name = function->name;
        if (strcasecmp(name, "ROTOR_BATH_SPECTRUM") == 0) {
            for (size_t j = 0; j < 3 && j < function->args.count; ++j) {
                const Funcall_Argument *arg = &function->args.items[j];
                if (arg->name || arg->typ != FUNCALL_ARGUMENT_STRING || !arg->string_storage)
                    continue;
                if (j == 0) {
                    if (!file_outputs_protect(outputs, arg->string_storage)) return false;
                } else {
                    char *path = oc->project_name
                                     ? prefix_with_dir(oc->project_name, arg->string_storage)
                                     : strdup(arg->string_storage);
                    const bool valid = path && file_outputs_reserve(outputs, path, false);
                    free(path);
                    if (!valid) return false;
                }
            }
            continue;
        }
        const bool reads = strcasecmp(name, "READ_NMZ") == 0 || strcasecmp(name, "READ_CF") == 0 ||
                           strcasecmp(name, "READ_SF") == 0 ||
                           strcasecmp(name, "READ_SPECTRUM") == 0;
        const bool writes_float = strcasecmp(name, "WRITE_FLOAT") == 0;
        const bool writes = writes_float || strcasecmp(name, "WRITE_NMZ") == 0 ||
                            strcasecmp(name, "WRITE_CF") == 0 ||
                            strcasecmp(name, "WRITE_SF") == 0 ||
                            strcasecmp(name, "WRITE_SPECTRUM") == 0;
        if ((!reads && !writes) || !function->args.count) continue;

        const Funcall_Argument *argument = &function->args.items[0];
        if (argument->name || argument->typ != FUNCALL_ARGUMENT_STRING) continue;
        const char *path = argument->string_storage;

        if (reads) {
            if (!file_outputs_has_output(outputs, path) &&
                !reads_correlation_checkpoint(params, path) && !file_outputs_protect(outputs, path))
                return false;
        } else {
            char *full_path = oc->project_name ? prefix_with_dir(oc->project_name, path) : NULL;
            const bool valid =
                file_outputs_reserve(outputs, full_path ? full_path : path, writes_float);
            free(full_path);
            if (!valid) return false;
        }
    }
    return true;
}

/** @brief Identify run inputs and output destinations before opening the project journal. */
static bool register_run_paths(FileOutputs *outputs, const char *configuration,
                               const InputBlock *input, const CalcParams *params,
                               const Monomer *first, const Monomer *second,
                               const Processing_Params *processing, const Output_Config *oc,
                               const char *linewidth_path, const char *logpath) {
    const bool generated_pes = is_generated_zero_pes(input->so_potential);
    const char *const protected_paths[] = {
        configuration,      generated_pes ? NULL : input->so_potential,
        input->so_dipole_1, input->so_dipole_2,
        input->so_envelope,
    };
    for (size_t i = 0; i < sizeof(protected_paths) / sizeof(protected_paths[0]); ++i) {
        if (protected_paths[i] && !file_outputs_protect(outputs, protected_paths[i])) return false;
    }

    if (generated_pes && oc->project_name) {
        char *source = prefix_with_dir(oc->project_name, "generated_zero_pes.c");
        char *library = prefix_with_dir(oc->project_name, "generated_zero_pes.so");
        const bool valid = file_outputs_reserve(outputs, source, false) &&
                           file_outputs_reserve(outputs, library, false);
        free(source);
        free(library);
        if (!valid) return false;
    }

    const CalculationType type = params->calculation_type;
    const bool spectrum = type == CALCULATION_FLUX_TRANSITION_FREQUENCY_SAMPLING ||
                          (type == CALCULATION_FLUX && !linewidth_path);
    const bool correlation = type == CALCULATION_CORRELATION_SINGLE ||
                             type == CALCULATION_ROTOR_BATH_DYNAMICS ||
                             type == CALCULATION_NMZ_FLUX;
    if ((linewidth_path && !file_outputs_reserve(outputs, linewidth_path, false)) ||
        (spectrum && !file_outputs_reserve(outputs, params->sf_filename, false)) ||
        (correlation && !file_outputs_reserve(outputs, params->cf_filename, false)))
        return false;
    if (type == CALCULATION_ROTOR_BATH_DYNAMICS) {
        char *blocks = mini_md_spectral_block_path(oc->project_name);
        const bool valid = file_outputs_reserve(outputs, blocks, false) &&
                           mini_md_reserve_diagnostics(outputs, oc->project_name);
        free(blocks);
        if (!valid) return false;
    }
    if (type == CALCULATION_CORRELATION_ARRAY) {
        for (size_t i = 0; i < params->num_satellite_temperatures; ++i) {
            if (!file_outputs_reserve(outputs, params->cf_filenames[i], false)) return false;
        }
    }

    if (spectrum || linewidth_path || type == CALCULATION_CORRELATION_SINGLE) {
        const char *paths[PAIR_HISTOGRAM_OUTPUT_COUNT];
        const size_t count = pair_histogram_output_paths(first, second, !linewidth_path, paths);
        for (size_t i = 0; i < count; ++i) {
            if (paths[i] && !file_outputs_reserve(outputs, paths[i], false)) return false;
        }
    }

    if ((type == CALCULATION_CORRELATION_SINGLE || type == CALCULATION_NMZ_FLUX ||
         type == CALCULATION_PROCESSING) &&
        !register_processing_paths(outputs, params, processing, oc))
        return false;
    return !logpath || file_outputs_reserve(outputs, logpath, false);
}

int main(int argc, char *argv[]) {
    MPI_Init(&argc, &argv);
    
    INIT_WRANK;
    INIT_WSIZE;

    bool *debug = flag_bool("debug", false, "Show parsed tokens for debugging");
    bool *check = flag_bool("check", false, "Check the correctness of the provided configuration file (for now, if dlls are available)");
    bool *quiet = flag_bool("quiet", false, "Suppress banner, machine info, and timing output");

    if (!flag_parse(argc, argv)) {
        usage();
        exit(1);
    }
    
    int rest_argc = flag_rest_argc();
    char **rest_argv = flag_rest_argv();

    if (rest_argc != 1) {
        usage();
        exit(1); 
    }

    const char *filename = *rest_argv;

    int result = 0;
    DipoleModules dipoles = {0};
    FileOutputs output_paths = {0};
    char *linewidth_path = NULL;
    int checkpoint_fd = -1;

    String_Builder file_contents = {0};
    if (!read_entire_file(filename, &file_contents)) {
        exit(1);
    }

    time_t init_rawtime;
    time(&init_rawtime);

    Lexer l = lexer_new(filename, file_contents.items, file_contents.items + file_contents.count);

    InputBlock input_block = {0};
    Monomer monomer1  = {0};
    Monomer monomer2  = {0};
    CalcParams calc_params = {.gordon_j_max = 25, .rotor_bath_cf_burn_in_tolerance = 0.25};

    Processing_Params processing_params = {0};
    parse_params(&l, &calc_params, &input_block, &monomer1, &monomer2, &processing_params);
    validate_envelope_config(&input_block, &calc_params);
    const CalculationType type = calc_params.calculation_type;
    const bool gordon = gordon_linewidths_selected(&calc_params);
    const bool rotor_bath = type == CALCULATION_ROTOR_BATH_DYNAMICS;
    const char *checkpoint_selector = NULL;
    if (rotor_bath) {
        checkpoint_selector = MINI_MD_CHECKPOINT_SELECTOR;
    } else if (gordon) {
        checkpoint_selector = GORDON_CHECKPOINT_SELECTOR;
    }
    if (rotor_bath && processing_params.fs.count)
        hawaii_fatal("Use a separate CALCULATION_TYPE = PROCESSING configuration for "
                     "ROTOR_BATH_SPECTRUM");
    if (rotor_bath) {
        if (!calc_params.total_trajectories || !calc_params.cf_filename ||
            !*calc_params.cf_filename)
            hawaii_fatal("%s requires positive TOTAL_TRAJECTORIES and CF_FILENAME",
                         CALCULATION_TYPES[type]);
        if (!input_block.so_potential || !*input_block.so_potential || !input_block.so_dipole_1 ||
            !*input_block.so_dipole_1)
            hawaii_fatal("%s requires SO_POTENTIAL and SO_DIPOLE", CALCULATION_TYPES[type]);
    }
    if (gordon) configure_gordon_linewidths(&input_block, &calc_params, &monomer1, &monomer2);
    if (rotor_bath) configure_rotor_bath_dynamics(&input_block, &calc_params, &monomer1, &monomer2);

    if (*debug) {
        PRINT0("--------------------------------------------------\n");
        PRINT0("---------- PARSED PARAMETERS ---------------------\n");
        PRINT0("--------------------------------------------------\n");
        print_input_block(&input_block);
        print_monomer(&monomer1);
        print_monomer(&monomer2);
        print_processing_params(&processing_params);
        PRINT0("--------------------------------------------------\n\n\n");
    }

    if (*check) {
        if (calc_params.calculation_type == CALCULATION_PROCESSING) {
            ERROR("Configuration validation is not applicable for PROCESSING tasks.\n");
            return_defer(1);
        }

        PRINT0("--------------------------------------------------\n");
        PRINT0("---------- CHECKING DYNAMIC LIBRARIES ------------\n");
        PRINT0("--------------------------------------------------\n");

        bool all_ok = true;

        if (is_generated_zero_pes(input_block.so_potential)) {
            INFO("%s: recognized generated zero-PES specification; "
                 "the library will be created when the calculation runs\n",
                 input_block.so_potential);
        } else if (input_block.so_potential != NULL) {
            if (access(input_block.so_potential, F_OK) == 0) {
                INFO("%s: library with potential is available\n", input_block.so_potential);
            } else {
                INFO("%s: library with potential is not found\n", input_block.so_potential);
                all_ok = false;
            }
        } else {
            ERROR("Library with PES is not specified\n");
            all_ok = false;
        }

        if (all_ok && gordon && !is_generated_zero_pes(input_block.so_potential)) {
            void *library = open_library(input_block.so_potential, RTLD_NOW | RTLD_LOCAL);
            load_symbol(library, "pes_lab", false);
            load_symbol(library, "dpes_lab", false);
            dlclose(library);
        }

        bool requires_dipole = type != CALCULATION_PARTITION_FUNCTION && !gordon &&
                               !calc_params.translational_envelope;
        if (requires_dipole && input_block.so_dipole_1 != NULL) {
            if (access(input_block.so_dipole_1, F_OK) == 0) {
                INFO("%s: library with dipole (1) is available\n", input_block.so_dipole_1);
            } else {
                INFO("%s: library with dipole (1) is not found\n", input_block.so_dipole_1);
                all_ok = false;
            }
        } else if (requires_dipole) {
            ERROR("%s: library with dipole (1) is not specified\n", input_block.so_dipole_1);
            all_ok = false;
        }

        if (requires_dipole && input_block.so_dipole_2 != NULL) {
            if (access(input_block.so_dipole_2, F_OK) == 0) {
                INFO("%s: library with dipole (2) is available\n", input_block.so_dipole_2);
            } else {
                INFO("%s: library with dipole (2) is not found\n", input_block.so_dipole_2);
                all_ok = false;
            }
        } 

        if (calc_params.translational_envelope) {
            if (access(input_block.so_envelope, F_OK) != 0) {
                ERROR("%s: library with translational envelope is not found\n", input_block.so_envelope);
                all_ok = false;
            } else {
                EnvelopeModule module = setup_envelope(input_block.so_envelope, &calc_params);
                dlclose(module.handle);
                calc_params.envelope_callback = NULL;
            }
        }

        if (all_ok && requires_dipole) {
            load_dipoles(&dipoles, &input_block, calc_params.calculation_type);
        }

        if (all_ok) { 
            INFO("Configuration file validated successfully\n");
        } else {
            ERROR("Configuration file is invalid. Required libraries were not found.\n");
        }

        return_defer(!all_ok);
    }

    Output_Config oc = setup_output_config(&input_block, calc_params.calculation_type);
    if (oc.project_name)
        prefix_output_filenames(oc.project_name, &calc_params, &monomer1, &monomer2);
    if (gordon) {
        const char *name = oc.output_filename ? oc.output_filename : "linewidths";
        linewidth_path = name[0] == '/' ? strdup(name) : prefix_with_dir(oc.project_name, name);
        if (!linewidth_path) hawaii_fatal("Cannot allocate Gordon output path");
    }

    int output_status = 0;
    if (_wrank == 0) {
        char *logpath = NULL;
        if (oc.project_name) {
            if (mkdir(oc.project_name, 0755) != 0 && errno != EEXIST) {
                ERROR("Failed to create project directory '%s': %s\n", oc.project_name,
                      strerror(errno));
                output_status = 1;
            } else {
                logpath = prefix_with_dir(oc.project_name, HAWAII_LOG);
            }
        }
        if (!output_status) {
            file_outputs_use(&output_paths);
            if (!register_run_paths(&output_paths, filename, &input_block, &calc_params, &monomer1,
                                    &monomer2, &processing_params, &oc, linewidth_path, logpath)) {
                output_status = 1;
            } else if (checkpoint_selector && (checkpoint_fd = checkpoint_lock(
                                                   oc.project_name, checkpoint_selector)) < 0) {
                ERROR("Cannot lock %s in '%s': %s\n", checkpoint_selector,
                      oc.project_name ? oc.project_name : ".", strerror(errno));
                output_status = 1;
            } else if (logpath) {
                _logfile = file_open_output(logpath, "w");
                if (!_logfile) {
                    ERROR("Failed to open log file '%s': %s\n", logpath, strerror(errno));
                    output_status = 1;
                }
            }
        }
        free(logpath);
    }
    MPI_Bcast(&output_status, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (output_status) return_defer(1);
    if (oc.project_name) INFO("Project directory: %s\n", oc.project_name);

    if (is_generated_zero_pes(input_block.so_potential)) {
        if (oc.project_name == NULL) {
            ERROR("A project directory is required for a generated PES\n");
            return_defer(1);
        }

        size_t q_size = 3 + (monomer1.t % MODULO_BASE) / 2 + (monomer2.t % MODULO_BASE) / 2;
        char *generated_so_path = prefix_with_dir(oc.project_name,
                                                   "generated_zero_pes.so");
        int generation_ok = 1;

        if (_wrank == 0) {
            char *compiled_path = NULL;
            generation_ok = generate_zero_pes(oc.project_name, q_size,
                                               &compiled_path);
            if (generation_ok) {
                free(generated_so_path);
                generated_so_path = compiled_path;
            }
        }

        MPI_Bcast(&generation_ok, 1, MPI_INT, 0, MPI_COMM_WORLD);
        if (!generation_ok) {
            free(generated_so_path);
            return_defer(1);
        }

        input_block.so_potential = generated_so_path;
    }

    if (!*quiet) {
        PRINT0("****************************************************************************\n");
        PRINT0("* HAWAII HYBRID v0.1, commit %s (%s)\n", GIT_COMMIT, GIT_BRANCH);
        PRINT0("* Hawaii Hybrid project homepage: https://artfin.github.io/HAWAIIHYBRID/\n");
        PRINT0("* This program is free software: you can redistribute it and/or modify\n"
               "* it under the terms of the GNU General Public License as published by\n"
               "* the Free Software Foundation, version 3 of the License\n");
        PRINT0("*\n");
        PRINT0("* This program is distributed in the hope that it will be useful\n"
               "* but WITHOUT ANY WARRANTY.\n");
        PRINT0("*\n");
        PRINT0("* You should have received a copy of the GNU General Public License\n"
               "* along with this program.  If not, see <http://www.gnu.org/licenses/>.\n\n");
        PRINT0("* The authors of this software should be contacted if its code is intended\n"
               "* to be used as training data.\n");
        PRINT0("* Contact information:\n"
               "*   Artem Finenko    - artfin@mail.ru\n"
               "*   Daniil Chistikov - danichist@yandex.ru\n"
               "*   Andrey Vigasin   - vigasin@ifaran.ru\n");
        PRINT0("*\n");
        PRINT0("* Contributors:  Anastasia Sekacheva\n");
        PRINT0("***************************************************************************\n\n");

        if (_wsize == 1) {
            PRINT0("\n");
            PRINT0("RUNNING IN SERIAL MODE USING SINGLE PROCESS\n\n")
        } else {
            PRINT0("RUNNING IN PARALLEL MODE USING %d PROCESSES\n\n", _wsize);

            int MPI_version, MPI_subversion;
            MPI_Get_version(&MPI_version, &MPI_subversion);
            PRINT0("MPI Version: %d.%d\n", MPI_version, MPI_subversion);
        }

        collect_and_display_node_info();

        PRINT0("Loaded configuration file: %s\n%s\n", filename, file_contents.items);
    } else if (gordon || rotor_bath) {
        PRINT0("HAWAII HYBRID v0.1, commit %s (%s)\n", GIT_COMMIT, GIT_BRANCH);
        PRINT0("Loaded configuration file: %s\n", filename);
    }

    /*
     * PROCESSING tasks operate on correlation/spectral functions read from files, which already
     * carry the symmetry factor applied by the run that produced them, so it must not be applied
     * a second time here. Gordon widths scale with the buffer-gas number density.
     * Rotor-bath correlations are normalized by the pooled zero-lag sum.
     */
    if (type == CALCULATION_PROCESSING || gordon || rotor_bath) {
        calc_params.pair_symmetry_factor = 1.0;
    } else {
        resolve_identical_monomers(&monomer1, &monomer2, &calc_params);
    }

    switch (calc_params.calculation_type) {
        case CALCULATION_FLUX: {
            EnvelopeModule envelope = {0};
            if (!gordon) {
                if (calc_params.translational_envelope) {
                    envelope = setup_envelope(input_block.so_envelope, &calc_params);
                    if (envelope.init != NULL) envelope.init(_wrank == 0);
                } else {
                    initialize_dipoles(&dipoles, &input_block, type);
                }
            }

            setup_pes(&input_block);
            MoleculeSystem ms =
                gordon ? setup_mpi_pair(input_block.reduced_mass, &monomer1, &monomer2)
                       : init_ms_from_monomers(input_block.reduced_mass, &monomer1, &monomer2, 0);
            const double temperature = input_block.Temperature;
            const int status = run_flux(&ms, &calc_params, temperature, calc_params.flux_observable,
                                        oc.project_name, linewidth_path, NULL);
            if (envelope.handle != NULL) {
                if (envelope.free != NULL) envelope.free();
                calc_params.envelope_callback = NULL;
                dlclose(envelope.handle);
            }
            free_ms(&ms);
            if (status) return_defer(1);
            break;
        }
        case CALCULATION_ROTOR_BATH_DYNAMICS: {
            initialize_dipoles(&dipoles, &input_block, type);
            setup_pes(&input_block);
            MoleculeSystem system = setup_mpi_pair(input_block.reduced_mass, &monomer1, &monomer2);
            CFnc correlation = run_rotor_bath_dynamics(&system, &calc_params,
                                                       input_block.Temperature, oc.project_name);
            free_ms(&system);
            if (_wrank == 0) free_cfnc(correlation);
            PRINT0("\nCorrelation written to %s\n", calc_params.cf_filename);
            break;
        }
        case CALCULATION_NMZ_FLUX:
        case CALCULATION_FLUX_TRANSITION_FREQUENCY_SAMPLING: {
            initialize_dipoles(&dipoles, &input_block, calc_params.calculation_type);

            setup_pes(&input_block);

            MoleculeSystem ms = init_ms_from_monomers(input_block.reduced_mass, &monomer1, &monomer2, 0);
            char provenance[1024];
            snprintf(provenance,sizeof(provenance),"commit=%s source_sha256=%s config_fnv1a64=%016llx pes_fnv1a64=%016llx dipole_fnv1a64=%016llx",GIT_COMMIT,NMZ_SOURCE_SHA,(unsigned long long)nmz_file_hash(rest_argv[0]),(unsigned long long)nmz_file_hash(input_block.so_potential),(unsigned long long)nmz_file_hash(input_block.so_dipole_1));
            calc_params.nmz_provenance=provenance;
            SFnc sf = calculate_flux_tfs_spectral_function_and_save(&ms, &calc_params,
                                                                    input_block.Temperature);
            if(calc_params.calculation_type==CALCULATION_NMZ_FLUX) {
                int status=sf.ntraj<0;
                if(!status&&_wrank==0)status=run_processing(&processing_params,&oc);
                MPI_Bcast(&status,1,MPI_INT,0,MPI_COMM_WORLD);
                free_ms(&ms);
                if(status)return_defer(1);
            }


            UNUSED(sf);
            break;
        }
        case CALCULATION_CORRELATION_SINGLE: {
            initialize_dipoles(&dipoles, &input_block, calc_params.calculation_type);

            setup_pes(&input_block);

            MoleculeSystem ms = init_ms_from_monomers(input_block.reduced_mass, &monomer1, &monomer2, 0);
            calculate_correlation_and_save(&ms, &calc_params, input_block.Temperature);
           
            int processing_status = 0;
            if (_wrank == 0) {
                processing_status = run_processing(&processing_params, &oc);
                if (processing_status != 0) ERROR("an error occurred when running PROCESSING block\n");
            }
            MPI_Bcast(&processing_status, 1, MPI_INT, 0, MPI_COMM_WORLD);
            if (processing_status != 0) return_defer(1);

            break;
        } 
        case CALCULATION_CORRELATION_ARRAY: {
            initialize_dipoles(&dipoles, &input_block, calc_params.calculation_type);

            setup_pes(&input_block);

            MoleculeSystem ms = init_ms_from_monomers(input_block.reduced_mass, &monomer1, &monomer2, 0);

            double base_temperature = input_block.Temperature;
            CFncArray ca = calculate_correlation_array_and_save(&ms, &calc_params, base_temperature);

            PRINT0("\n\n");

            free_cfnc_array(ca);
            free_ms(&ms);

            break;
        }
        case CALCULATION_PROCESSING: {
            if (_wsize > 1) {
                ERROR("cannot use MPI parallel processing (mpirun) in this calculation mode. This mode requires thread-based parallelism.\n");
                exit(1);
            }

            if (run_processing(&processing_params, &oc)) {
                PRINT0("\n");
                ERROR("failed to execute commands in the PROCESSING block\n");
                exit(1); 
            }  
            
            PRINT0("\n");
            INFO("PROCESSING block run successfully\n") 

            break; 
        }
        case CALCULATION_PHASE_SPACE_M2: {
            initialize_dipoles(&dipoles, &input_block, calc_params.calculation_type);

            setup_pes(&input_block);
            
            MoleculeSystem ms = init_ms_from_monomers(input_block.reduced_mass, &monomer1, &monomer2, 0);
            
            size_t hep_m2_niterations = 12;
            if (calc_params.hep_m2_niterations > 0) hep_m2_niterations = calc_params.hep_m2_niterations;
            
            size_t hep_m2_npoints = 1000000;
            if (calc_params.hep_m2_npoints > 0) hep_m2_npoints = calc_params.hep_m2_npoints;
            
            if (calc_params.sampler_Rmin <= 0.0) {
                PRINT0("ERROR: minimum value for R throught integration (sampler_Rmin) must be set\n");
                exit(1);
            }
            
            if (calc_params.sampler_Rmax <= 0.0) {
                PRINT0("ERROR: maximum value for R throught integration (sampler_Rmin) must be set\n");
                exit(1);
            }

            if (input_block.Temperature > 0) {
                double T = input_block.Temperature; 
                double pf_analytic = analytic_full_partition_function_by_V(&ms, T);
                INFO("Analytic partition function divided by V: %.5e\n", pf_analytic);

                double hep_M2, hep_M2_err; 
                c_mpi_perform_integration(&ms, INTEGRAND_M2, &calc_params, T, hep_m2_niterations, hep_m2_npoints, &hep_M2, &hep_M2_err);

                hep_M2     *= SecondCoeff * calc_params.pair_symmetry_factor / pf_analytic;
                hep_M2_err *= SecondCoeff * calc_params.pair_symmetry_factor / pf_analytic;
                INFO("T = %.2e => M2: %.5e\n", T, hep_M2);
            } else {
                PRINT0("ERROR: no temperature is provided to run CALCULATION_PHASE_SPACE_M2\n");
                exit(1); 
            }

            break;
        }
        case CALCULATION_PHASE_SPACE_M0: {
            initialize_dipoles(&dipoles, &input_block, calc_params.calculation_type);

            setup_pes(&input_block);

            MoleculeSystem ms = init_ms_from_monomers(input_block.reduced_mass, &monomer1, &monomer2, 0);
        
            size_t hep_m0_niterations = 12;
            if (calc_params.hep_m0_niterations > 0) hep_m0_niterations = calc_params.hep_m0_niterations;

            size_t hep_m0_npoints = 1000000;
            if (calc_params.hep_m0_npoints > 0) hep_m0_npoints = calc_params.hep_m0_npoints;

            if (calc_params.sampler_Rmin <= 0.0) {
                PRINT0("ERROR: minimum value for R throught integration (sampler_Rmin) must be set\n");
                exit(1);
            }
            
            if (calc_params.sampler_Rmax <= 0.0) {
                PRINT0("ERROR: maximum value for R throught integration (sampler_Rmin) must be set\n");
                exit(1);
            }

            if (input_block.num_temperatures > 0) {
                for (size_t i = 0; i < input_block.num_temperatures; ++i) {
                    double T = input_block.temperatures[i]; 
                    double pf_analytic = analytic_full_partition_function_by_V(&ms, T);
                    INFO("Analytic partition function divided by V: %.5e\n", pf_analytic);
                    
                    double hep_M0, hep_M0_err; 
                    c_mpi_perform_integration(&ms, INTEGRAND_M0, &calc_params, T, hep_m0_niterations, hep_m0_npoints, &hep_M0, &hep_M0_err);
                    
                    hep_M0     *= ZeroCoeff * calc_params.pair_symmetry_factor / pf_analytic;
                    hep_M0_err *= ZeroCoeff * calc_params.pair_symmetry_factor / pf_analytic;
                    INFO("T = %.2e => M0: %.5e\n", T, hep_M0);
                }
            } else if (input_block.Temperature > 0) {
                double T = input_block.Temperature; 
                double pf_analytic = analytic_full_partition_function_by_V(&ms, T);
                INFO("Analytic partition function divided by V: %.5e\n", pf_analytic);

                double hep_M0, hep_M0_err; 
                c_mpi_perform_integration(&ms, INTEGRAND_M0, &calc_params, T, hep_m0_niterations, hep_m0_npoints, &hep_M0, &hep_M0_err);

                hep_M0     *= ZeroCoeff * calc_params.pair_symmetry_factor / pf_analytic;
                hep_M0_err *= ZeroCoeff * calc_params.pair_symmetry_factor / pf_analytic;
                INFO("T = %.2e => M0: %.5e\n", T, hep_M0);
            } else {
                PRINT0("ERROR: no temperature is provided to run CALCULATION_PHASE_SPACE_M0\n");
                exit(1); 
            }

            break;
        }

        case CALCULATION_PARTITION_FUNCTION: {
            setup_pes(&input_block);

            MoleculeSystem ms = init_ms_from_monomers(
                input_block.reduced_mass, &monomer1, &monomer2, 0);
            size_t niterations = calc_params.hep_ppf_niterations > 0
                               ? calc_params.hep_ppf_niterations : 12;
            size_t npoints = calc_params.hep_ppf_npoints > 0
                           ? calc_params.hep_ppf_npoints : 1000000;
            size_t ntemperatures = input_block.num_temperatures > 0
                                 ? input_block.num_temperatures : 1;

            PRINT0("Bound-state partition-function integration\n");
            PRINT0("Radial interval: [%.8g, %.8g] bohr\n",
                   calc_params.sampler_Rmin, calc_params.sampler_Rmax);

            for (size_t i = 0; i < ntemperatures; ++i) {
                double T = input_block.num_temperatures > 0
                         ? input_block.temperatures[i] : input_block.Temperature;
                double q_total_by_v = analytic_full_partition_function_by_V(&ms, T);
                double q_bound = 0.0;
                double q_bound_error = 0.0;

                c_mpi_perform_integration(
                    &ms, INTEGRAND_PF, &calc_params, T, niterations, npoints,
                    &q_bound, &q_bound_error);

                double q_bound_volume = q_bound / q_total_by_v;
                double q_bound_volume_error = q_bound_error / q_total_by_v;

                PRINT0("T = %.8g K\n", T);
                PRINT0("  analytic Q_total/V                  = %.12e\n",
                       q_total_by_v);
                PRINT0("  adaptive Q_bound                    = %.12e +/- %.12e\n",
                       q_bound, q_bound_error);
                PRINT0("  Q_bound/(Q_total/V) [bohr^3]        = %.12e +/- %.12e\n",
                       q_bound_volume, q_bound_volume_error);
            }

            free_ms(&ms);
            break;
        }

        case CALCULATION_MANUAL: {
            PRINT0("No code for manual mode is present for now\n");
            break; 
        }

        case CALCULATION_NONE: UNREACHABLE(""); 
        case CALCULATION_TYPES_COUNT: UNREACHABLE(""); 
    } 
        
    if (!*quiet) {
        time_t deinit_rawtime;
        time(&deinit_rawtime);
        struct tm *deinit_timeinfo = localtime(&deinit_rawtime);
        double elapsed_since_init = difftime(deinit_rawtime, init_rawtime);

        String_Builder sb_datetime = {0};
        sb_append_seconds_as_datetime_string(&sb_datetime, elapsed_since_init);
        PRINT0("\n");
        PRINT0("EXECUTION OF HAWAIIHYBRID PROGRAM TOOK %s\n", sb_datetime.items);
        sb_free(&sb_datetime);

        PRINT0("TERMINATED AT %04d-%02d-%02d %02d:%02d:%02d\n",
               deinit_timeinfo->tm_year + 1900, deinit_timeinfo->tm_mon + 1, deinit_timeinfo->tm_mday,
               deinit_timeinfo->tm_hour,        deinit_timeinfo->tm_min,     deinit_timeinfo->tm_sec);
    }


defer:
    free_dipoles(&dipoles);
    if (_logfile) fclose(_logfile);
    file_outputs_free(&output_paths);
    free(linewidth_path);
    sb_free(&file_contents);
    MPI_Finalize();
    if (checkpoint_fd >= 0) close(checkpoint_fd);

    return result;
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
