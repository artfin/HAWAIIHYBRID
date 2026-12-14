#define _POSIX_C_SOURCE 200809L

#include "file_utils.h"

#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

static FileOutputs *active_outputs;

/** @brief Use the supplied context for all output operations in this process. */
void file_outputs_use(FileOutputs *outputs) {
    active_outputs = outputs;
}

/** @brief Compare two filesystem identities. */
static bool same_file(const struct stat *first, const struct stat *second) {
    return first->st_dev == second->st_dev && first->st_ino == second->st_ino;
}

/** @brief Check whether a pathname resolves to the identified file. */
static bool path_names_file(const char *path, const struct stat *file) {
    struct stat candidate;
    return path && stat(path, &candidate) == 0 && same_file(&candidate, file);
}

/** @brief Identify a parent directory, including the root for absolute paths. */
static bool stat_parent(const char *path, const char *slash, struct stat *parent) {
    if (!slash) return stat(".", parent) == 0;
    char directory[PATH_MAX];
    const size_t size = (size_t)(slash - path) + 1;
    if (size >= sizeof(directory)) return false;
    memcpy(directory, path, size);
    directory[size] = '\0';
    return stat(directory, parent) == 0;
}

/**
 * @brief Check for existing inode aliases and for equal names within the same directory.
 *
 * Parent identity detects equivalent spellings before the file exists, including
 * relative components and symlinks to its directory.
 */
bool file_paths_overlap(const char *first, const char *second) {
    if (!first || !second) return false;
    if (strcmp(first, second) == 0) return true;

    struct stat target;
    if (stat(first, &target) == 0 && path_names_file(second, &target)) return true;

    const char *first_slash = strrchr(first, '/');
    const char *second_slash = strrchr(second, '/');
    const char *first_name = first_slash ? first_slash + 1 : first;
    const char *second_name = second_slash ? second_slash + 1 : second;
    if (strcmp(first_name, second_name) != 0) return false;

    struct stat first_parent, second_parent;
    return stat_parent(first, first_slash, &first_parent) &&
           stat_parent(second, second_slash, &second_parent) &&
           same_file(&first_parent, &second_parent);
}

/** @brief Report a rejected output and return its error through errno. */
static bool reject_output(const char *path, const char *reason, int error) {
    fprintf(stderr, "Output path '%s' %s\n", path ? path : "", reason);
    errno = error;
    return false;
}

/** @brief Check the identity of an existing or newly opened output. */
static bool check_output_file(const char *path, const struct stat *file) {
    if (path_names_file("/proc/self/exe", file))
        return reject_output(path, "aliases the running executable", EACCES);

    struct stat stream;
    if ((fstat(STDOUT_FILENO, &stream) == 0 && same_file(&stream, file)) ||
        (fstat(STDERR_FILENO, &stream) == 0 && same_file(&stream, file))) {
        return reject_output(path, "aliases a redirected standard output stream", EACCES);
    }
    if (!S_ISREG(file->st_mode)) return reject_output(path, "must name a regular file", EINVAL);
    return true;
}

/** @brief Reject aliases of other declared files, including outputs yet to be made. */
static bool check_registered_paths(const FileOutputs *outputs, const char *path) {
    if (!outputs) return true;
    for (size_t i = 0; i < outputs->input_count; ++i) {
        if (file_paths_overlap(path, outputs->inputs[i]))
            return reject_output(path, "aliases a protected input", EACCES);
    }
    for (size_t i = 0; i < outputs->output_count; ++i) {
        const char *other = outputs->outputs[i].path;
        if (strcmp(path, other) != 0 && file_paths_overlap(path, other))
            return reject_output(path, "aliases another output of the run", EACCES);
    }
    return true;
}

/** @brief Recheck the opened inode against run inputs and other output paths. */
static bool check_registered_file(const char *path, const struct stat *file) {
    if (!active_outputs) return true;
    for (size_t i = 0; i < active_outputs->input_count; ++i) {
        if (path_names_file(active_outputs->inputs[i], file))
            return reject_output(path, "aliases a protected input", EACCES);
    }
    for (size_t i = 0; i < active_outputs->output_count; ++i) {
        const char *other = active_outputs->outputs[i].path;
        if (strcmp(path, other) != 0 && path_names_file(other, file))
            return reject_output(path, "aliases another output of the run", EACCES);
    }
    return true;
}

/** @brief Check a file and its registered aliases before it is opened or published. */
static bool check_output_path(const FileOutputs *outputs, const char *path) {
    if (!path || !*path) return reject_output(path, "must name a file", EINVAL);
    if (!check_registered_paths(outputs, path)) return false;

    struct stat file;
    if (stat(path, &file) == 0) return check_output_file(path, &file);
    const int error = errno;
    if (error != ENOENT) return reject_output(path, strerror(error), error);
    if (lstat(path, &file) == 0 && S_ISLNK(file.st_mode))
        return reject_output(path, "has an unresolved symlink target", ENOENT);
    return true;
}

/** @brief Check an output before it is opened or published. */
bool file_check_output_path(const char *path) {
    return check_output_path(active_outputs, path);
}

/** @brief Check a group of outputs before opening any of them. */
bool file_check_output_paths(const char *const *paths, size_t count) {
    for (size_t i = 0; i < count; ++i) {
        const char *path = paths[i];
        if (!path) continue;
        if (!file_check_output_path(path)) return false;
        for (size_t j = 0; j < i; ++j) {
            if (file_paths_overlap(path, paths[j]))
                return reject_output(path, "aliases another output of the run", EACCES);
        }
    }
    return true;
}

/** @brief Check whether a path aliases any output already declared in this run. */
bool file_outputs_has_output(const FileOutputs *outputs, const char *path) {
    if (!outputs) return false;
    for (size_t i = 0; i < outputs->output_count; ++i) {
        if (file_paths_overlap(path, outputs->outputs[i].path)) return true;
    }
    return false;
}

/** @brief Record a protected run input without duplicating its declaration. */
bool file_outputs_protect(FileOutputs *outputs, const char *path) {
    if (!path || !*path) return true;
    if (file_outputs_has_output(outputs, path))
        return reject_output(path, "aliases another output of the run", EACCES);
    for (size_t i = 0; i < outputs->input_count; ++i) {
        if (strcmp(path, outputs->inputs[i]) == 0) return true;
    }

    if (outputs->input_count >= SIZE_MAX / sizeof(*outputs->inputs))
        return reject_output(path, "could not be registered", ENOMEM);
    char *copy = strdup(path);
    if (!copy) return reject_output(path, "could not be registered", ENOMEM);
    char **inputs = realloc(outputs->inputs, (outputs->input_count + 1) * sizeof(*inputs));
    if (!inputs) {
        free(copy);
        return reject_output(path, "could not be registered", ENOMEM);
    }
    outputs->inputs = inputs;
    outputs->inputs[outputs->input_count++] = copy;
    return true;
}

/** @brief Record an output and reject a second writer for the same destination. */
bool file_outputs_reserve(FileOutputs *outputs, const char *path, bool repeatable) {
    if (!check_output_path(outputs, path)) return false;
    for (size_t i = 0; i < outputs->output_count; ++i) {
        const FileOutputPath *known = &outputs->outputs[i];
        if (strcmp(path, known->path) == 0) {
            if (repeatable && known->repeatable) return true;
            return reject_output(path, "aliases another output of the run", EACCES);
        }
    }

    if (outputs->output_count >= SIZE_MAX / sizeof(*outputs->outputs))
        return reject_output(path, "could not be registered", ENOMEM);
    char *copy = strdup(path);
    if (!copy) return reject_output(path, "could not be registered", ENOMEM);
    FileOutputPath *paths = realloc(outputs->outputs, (outputs->output_count + 1) * sizeof(*paths));
    if (!paths) {
        free(copy);
        return reject_output(path, "could not be registered", ENOMEM);
    }
    outputs->outputs = paths;
    outputs->outputs[outputs->output_count++] = (FileOutputPath){copy, repeatable};
    return true;
}

/** @brief Register an output derived during computation, such as a checkpoint. */
bool file_reserve_output(const char *path) {
    return active_outputs ? file_outputs_reserve(active_outputs, path, false)
                          : file_check_output_path(path);
}

/** @brief Release this run's input and output declarations. */
void file_outputs_free(FileOutputs *outputs) {
    if (active_outputs == outputs) active_outputs = NULL;
    for (size_t i = 0; i < outputs->input_count; ++i) {
        free(outputs->inputs[i]);
    }
    for (size_t i = 0; i < outputs->output_count; ++i) {
        free(outputs->outputs[i].path);
    }
    free(outputs->inputs);
    free(outputs->outputs);
    *outputs = (FileOutputs){0};
}

/**
 * @brief Open a regular output and verify its descriptor before truncation.
 *
 * Use ordinary stdio write, append, and exclusive-create modes. Opening without
 * O_TRUNC lets us validate a destination that changed since the path check.
 */
FILE *file_open_output(const char *path, const char *mode) {
    if (!mode || (mode[0] != 'w' && mode[0] != 'a') || mode[1 + strspn(mode + 1, "b+xe")] != '\0') {
        reject_output(path, "has an invalid output mode", EINVAL);
        return NULL;
    }
    if (!file_check_output_path(path)) return NULL;

    const bool append = mode[0] == 'a';
    const bool update = strchr(mode, '+') != NULL;
    const bool exclusive = strchr(mode, 'x') != NULL;
    const int flags = (update ? O_RDWR : O_WRONLY) | O_CREAT | O_CLOEXEC | O_NONBLOCK |
                      (append ? O_APPEND : 0) | (exclusive ? O_EXCL : 0);
    const int fd = open(path, flags, 0666);
    if (fd < 0) return NULL;

    struct stat file;
    FILE *stream = NULL;
    if (fstat(fd, &file) == 0 && check_output_file(path, &file) &&
        check_registered_file(path, &file)) {
        if (append || ftruncate(fd, 0) == 0) {
            const char stream_mode[] = {mode[0], update ? '+' : '\0', '\0'};
            stream = fdopen(fd, stream_mode);
        }
    }
    if (!stream) {
        const int error = errno;
        close(fd);
        errno = error;
    }
    return stream;
}

/** @brief Create a checked temporary sibling and return its owned filename on success. */
FILE *file_open_temporary_output(const char *path, char **temporary_path) {
    *temporary_path = NULL;
    if (!file_check_output_path(path)) return NULL;
    const size_t size = strlen(path) + sizeof(".tmp.XXXXXX");
    char *name = malloc(size);
    if (!name) return NULL;
    snprintf(name, size, "%s.tmp.XXXXXX", path);

    const int fd = mkstemp(name);
    FILE *output = fd < 0 ? NULL : fdopen(fd, "w");
    if (!output) {
        const int error = errno;
        if (fd >= 0) {
            close(fd);
            unlink(name);
        }
        free(name);
        errno = error;
        return NULL;
    }
    *temporary_path = name;
    return output;
}
