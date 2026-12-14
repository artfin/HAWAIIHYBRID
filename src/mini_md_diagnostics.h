#ifndef MINI_MD_DIAGNOSTICS_H_
#define MINI_MD_DIAGNOSTICS_H_

#include "file_utils.h"
#include "mini_md_bath.h"

typedef struct MiniMdDiagnostics MiniMdDiagnostics;

enum { MINI_MD_DIAGNOSTIC_FILE_COUNT = 5 };
extern const char *const MINI_MD_DIAGNOSTIC_FILES[MINI_MD_DIAGNOSTIC_FILE_COUNT];

/** @brief Reserve the rotor-bath diagnostic output paths under PROJECT_NAME. */
bool mini_md_reserve_diagnostics(FileOutputs *outputs, const char *directory);

/** @brief Allocate a rank's sufficient statistics for the common time grid. */
MiniMdDiagnostics *mini_md_create_diagnostics(size_t points, bool participates);

/** @brief Observe an accepted node after departures and before arrivals, in atomic units. */
void mini_md_observe_diagnostics(MiniMdDiagnostics *diagnostics, size_t node,
                                 const MiniMdBath *bath, size_t entered, OrbitalVector initial_p,
                                 bool production);

/** @brief Reset a rank-local buffer for the next independent history. */
void mini_md_reset_diagnostics(MiniMdDiagnostics *diagnostics);

/** @brief Send a history's time-grid and histogram statistics to rank zero. */
void mini_md_send_diagnostics(const MiniMdDiagnostics *diagnostics, int tag);

/** @brief Merge the finished worker history into rank zero's checkpoint totals. */
void mini_md_receive_diagnostics(MiniMdDiagnostics *diagnostics, int worker, int tag);

/** @brief Write the complete pooled statistics into a private checkpoint directory. */
bool mini_md_write_diagnostics(const MiniMdDiagnostics *diagnostics, double step, size_t histories,
                               const char *directory);

/** @brief Release the rank's accumulated time-grid and histogram statistics. */
void mini_md_free_diagnostics(MiniMdDiagnostics *diagnostics);

#endif
