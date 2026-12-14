#ifndef HAWAII_FILE_UTILS_H
#define HAWAII_FILE_UTILS_H

#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    char *path;
    bool repeatable;
} FileOutputPath;

/** @brief Owned input protection and output declarations for one driver run. */
typedef struct {
    char **inputs;
    size_t input_count;
    FileOutputPath *outputs;
    size_t output_count;
} FileOutputs;

/** @brief Select the process's run context, or NULL for independent writers. */
void file_outputs_use(FileOutputs *outputs);

/** @brief Protect an input path. A missing optional path needs no entry. */
bool file_outputs_protect(FileOutputs *outputs, const char *path);

/** @brief Declare a writer, permitting an exact repeat only for repeatable destinations. */
bool file_outputs_reserve(FileOutputs *outputs, const char *path, bool repeatable);

/** @brief Check whether a path aliases a declared output. */
bool file_outputs_has_output(const FileOutputs *outputs, const char *path);

/** @brief Declare a dynamically derived destination in the active run. */
bool file_reserve_output(const char *path);

/** @brief Release the owned paths and clear an active context. */
void file_outputs_free(FileOutputs *outputs);

/** @brief Check whether two paths name the same existing or prospective file. */
bool file_paths_overlap(const char *first, const char *second);

/** @brief Validate a regular output path and check for aliases of process files. */
bool file_check_output_path(const char *path);

/** @brief Check distinct output paths for aliases, allowing optional NULL entries. */
bool file_check_output_paths(const char *const *paths, size_t count);

/** @brief Open a checked output using a write or append mode, preserving errno on failure. */
FILE *file_open_output(const char *path, const char *mode);

/** @brief Open a private temporary sibling for publication by rename. */
FILE *file_open_temporary_output(const char *path, char **temporary_path);

#ifdef __cplusplus
}
#endif

#endif
