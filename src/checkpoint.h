#ifndef HAWAII_CHECKPOINT_H
#define HAWAII_CHECKPOINT_H

#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>

typedef struct Checkpoint Checkpoint;

/** @brief A snapshot member and its optional stable path outside the snapshot. */
typedef struct {
    const char *filename;
    const char *alias;
} CheckpointFile;

/** @brief Acquire an exclusive project lock for the lifetime of a checkpoint run. */
int checkpoint_lock(const char *directory, const char *selector);

/** @brief Describe the files published together through a project-local selector. */
Checkpoint *checkpoint_create(const char *directory, const char *selector, const char *label,
                              const CheckpointFile *files, size_t count);

/** @brief Create a private directory for writing one complete set of results. */
char *checkpoint_start(const Checkpoint *checkpoint);

/** @brief Open a new file inside a private snapshot directory. */
FILE *checkpoint_open_file(const char *snapshot, const char *filename);

/** @brief Atomically switch the selector after all files have been written and closed. */
bool checkpoint_publish(Checkpoint *checkpoint, char *snapshot);

/** @brief Remove an unpublished snapshot and release its owned path. */
void checkpoint_discard(const Checkpoint *checkpoint, char *snapshot);

/** @brief Release the writer, keeping its most recent published snapshot. */
void checkpoint_free(Checkpoint *checkpoint);

#endif
