#ifndef MINI_MD_CHECKPOINT_H_
#define MINI_MD_CHECKPOINT_H_

#include "checkpoint.h"
#include "mini_md_diagnostics.h"

#define MINI_MD_CHECKPOINT_SELECTOR "rotor-bath-checkpoint"

/** @brief Describe the correlation, block sums and diagnostics of one Mini-MD checkpoint. */
Checkpoint *mini_md_create_checkpoint(const char *directory, const char *correlation_path);

/** @brief Publish the files for the same number of accepted histories. */
bool mini_md_write_checkpoint(Checkpoint *checkpoint, CFnc correlation, const CalcParams *params,
                              double distortion, const MiniMdDiagnostics *diagnostics,
                              double *const *groups, size_t planned_groups);

#endif
