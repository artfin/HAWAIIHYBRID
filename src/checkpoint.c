#define _GNU_SOURCE
#include "checkpoint.h"
#include "file_utils.h"
#include "hawaii.h"

#include <fcntl.h>
#include <libgen.h>
#include <limits.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>

typedef struct {
    const char *filename;
    char *alias;
    char *target;
} CheckpointMember;

typedef struct {
    char *link;
    char *backup;
    bool installed;
} PendingAlias;

struct Checkpoint {
    char *directory;
    char *selector;
    char *snapshot_template;
    char *published;
    size_t count;
    CheckpointMember *members;
};

/** @brief Allocate a path in a project or snapshot directory. */
static char *checkpoint_path(const char *directory, const char *name) {
    char *path = NULL;
    if (asprintf(&path, "%s/%s", directory ? directory : ".", name) < 0)
        hawaii_fatal("Cannot allocate checkpoint path");
    return path;
}

int checkpoint_lock(const char *directory, const char *selector) {
    char *name = NULL;
    if (asprintf(&name, ".%s.lock", selector) < 0) hawaii_fatal("Cannot allocate checkpoint lock");
    char *path = checkpoint_path(directory, name);
    free(name);
    int lock = -1;
    if (file_reserve_output(path)) {
        lock = open(path, O_WRONLY | O_CREAT | O_CLOEXEC | O_NOFOLLOW, 0600);
        if (lock >= 0 && flock(lock, LOCK_EX | LOCK_NB) != 0) {
            const int error = errno;
            close(lock);
            errno = error;
            lock = -1;
        }
    }
    free(path);
    return lock;
}

/** @brief Accept an empty selector or a symlink with the generated snapshot naming scheme. */
static bool available_selector(const Checkpoint *checkpoint, bool *present) {
    struct stat info;
    if (lstat(checkpoint->selector, &info) != 0) {
        *present = false;
        return errno == ENOENT;
    }
    *present = true;
    if (!S_ISLNK(info.st_mode)) return false;

    char target[PATH_MAX];
    const char *name = strrchr(checkpoint->snapshot_template, '/') + 1;
    const size_t length = strlen(name);
    const ssize_t read = readlink(checkpoint->selector, target, sizeof(target));
    return length < sizeof(target) && read == (ssize_t)length &&
           memcmp(target, name, length - 6) == 0 && !memchr(target, '/', length);
}

/** @brief Use a relative target for public links beside the selector. */
static char *alias_target(const Checkpoint *checkpoint, const char *selector, const char *path,
                          const char *filename) {
    char *copy = strdup(path);
    if (!copy) hawaii_fatal("Cannot allocate checkpoint output path");
    char *parent = realpath(dirname(copy), NULL);
    free(copy);
    if (!parent) return NULL;
    char *selected = realpath(checkpoint->selector, NULL);
    const bool inside_snapshot = selected && strcmp(parent, selected) == 0;
    const bool in_project = strcmp(parent, checkpoint->directory) == 0;
    free(selected);
    free(parent);
    if (inside_snapshot || file_paths_overlap(path, checkpoint->selector)) {
        errno = EINVAL;
        return NULL;
    }
    return checkpoint_path(in_project ? selector : checkpoint->selector, filename);
}

Checkpoint *checkpoint_create(const char *directory, const char *selector, const char *label,
                              const CheckpointFile *files, size_t count) {
    Checkpoint *checkpoint = calloc(1, sizeof(*checkpoint));
    if (!checkpoint) hawaii_fatal("Cannot allocate checkpoint writer");
    checkpoint->directory = realpath(directory ? directory : ".", NULL);
    if (!checkpoint->directory)
        hawaii_fatal("Cannot resolve %s checkpoint directory '%s': %s", label,
                     directory ? directory : ".", strerror(errno));
    checkpoint->selector = checkpoint_path(checkpoint->directory, selector);
    if (asprintf(&checkpoint->snapshot_template, "%s/.%s.XXXXXX", checkpoint->directory, selector) <
        0)
        hawaii_fatal("Cannot allocate checkpoint snapshot template");
    bool present;
    if (!available_selector(checkpoint, &present))
        hawaii_fatal("%s checkpoint path is occupied: '%s'", label, checkpoint->selector);

    checkpoint->count = count;
    checkpoint->members = calloc(count, sizeof(*checkpoint->members));
    if (!checkpoint->members) hawaii_fatal("Cannot allocate checkpoint members");
    for (size_t i = 0; i < count; ++i) {
        CheckpointMember *member = &checkpoint->members[i];
        member->filename = files[i].filename;
        if (!files[i].alias) continue;
        member->alias = strdup(files[i].alias);
        if (!member->alias) hawaii_fatal("Cannot allocate checkpoint alias");
        member->target = alias_target(checkpoint, selector, member->alias, member->filename);
        if (!member->target)
            hawaii_fatal("Cannot publish %s checkpoint output '%s': %s", label, member->alias,
                         strerror(errno));
    }
    return checkpoint;
}

char *checkpoint_start(const Checkpoint *checkpoint) {
    char *snapshot = strdup(checkpoint->snapshot_template);
    if (!snapshot) return NULL;
    if (mkdtemp(snapshot)) return snapshot;
    free(snapshot);
    return NULL;
}

FILE *checkpoint_open_file(const char *snapshot, const char *filename) {
    char *path = checkpoint_path(snapshot, filename);
    FILE *file = file_open_output(path, "wbx");
    free(path);
    return file;
}

void checkpoint_discard(const Checkpoint *checkpoint, char *snapshot) {
    if (!snapshot) return;
    for (size_t i = 0; i < checkpoint->count; ++i) {
        char *path = checkpoint_path(snapshot, checkpoint->members[i].filename);
        if (unlink(path) != 0 && errno != ENOENT)
            WARNING("Cannot remove checkpoint member '%s': %s\n", path, strerror(errno));
        free(path);
    }
    if (rmdir(snapshot) != 0)
        WARNING("Cannot remove checkpoint directory '%s': %s\n", snapshot, strerror(errno));
    free(snapshot);
}

/** @brief Claim a unique sibling name before creating an alias, selector or backup. */
static char *temporary_name(const char *path) {
    char *temporary = NULL;
    if (asprintf(&temporary, "%s.tmp.XXXXXX", path) < 0) return NULL;
    const int fd = mkstemp(temporary);
    if (fd >= 0) {
        close(fd);
        if (unlink(temporary) == 0) return temporary;
    }
    free(temporary);
    return NULL;
}

/** @brief Prepare a symlink whose final name can be installed by rename. */
static char *temporary_link(const char *path, const char *target) {
    char *link = temporary_name(path);
    if (link && symlink(target, link) == 0) return link;
    free(link);
    return NULL;
}

/** @brief Check whether a public alias already follows the selector. */
static bool alias_matches(const CheckpointMember *member) {
    char target[PATH_MAX];
    const ssize_t length = readlink(member->alias, target, sizeof(target));
    return length >= 0 && (size_t)length == strlen(member->target) &&
           memcmp(target, member->target, (size_t)length) == 0;
}

/** @brief Prepare a new alias and preserve any existing entry for rollback. */
static bool prepare_alias(const CheckpointMember *member, PendingAlias *pending) {
    if (!member->alias || alias_matches(member)) return true;
    if (!file_check_output_path(member->alias)) return false;
    pending->link = temporary_link(member->alias, member->target);
    if (!pending->link) return false;
    struct stat info;
    if (lstat(member->alias, &info) != 0) return errno == ENOENT;

    char *backup = temporary_name(member->alias);
    if (!backup) return false;
    if (linkat(AT_FDCWD, member->alias, AT_FDCWD, backup, 0) != 0) {
        free(backup);
        return false;
    }
    pending->backup = backup;
    return true;
}

/** @brief Restore previous paths on a failed publication and release temporary names. */
static void finish_alias(const CheckpointMember *member, PendingAlias *pending, bool commit) {
    bool cleanup_backup = true;
    if (!commit && pending->installed) {
        if (pending->backup) {
            cleanup_backup = rename(pending->backup, member->alias) == 0;
            if (!cleanup_backup)
                WARNING("Cannot restore checkpoint alias '%s'. Backup: '%s'\n", member->alias,
                        pending->backup);
        } else if (unlink(member->alias) != 0) {
            WARNING("Cannot remove checkpoint alias '%s': %s\n", member->alias, strerror(errno));
        }
    }
    if (pending->link) unlink(pending->link);
    if (pending->backup && cleanup_backup) unlink(pending->backup);
    free(pending->link);
    free(pending->backup);
}

/** @brief Flush snapshot directory entries before exposure or cleanup. */
static bool sync_directory(const char *path) {
    const int fd = open(path, O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0) return false;
    const bool success = fsync(fd) == 0;
    close(fd);
    return success;
}

bool checkpoint_publish(Checkpoint *checkpoint, char *snapshot) {
    PendingAlias *aliases = calloc(checkpoint->count, sizeof(*aliases));
    char *selector = NULL;
    bool had_selector;
    bool success =
        aliases && sync_directory(snapshot) && available_selector(checkpoint, &had_selector);
    for (size_t i = 0; success && i < checkpoint->count; ++i) {
        success = prepare_alias(&checkpoint->members[i], &aliases[i]);
    }
    if (success) {
        selector = temporary_link(checkpoint->selector, strrchr(snapshot, '/') + 1);
        success = selector != NULL;
    }

    // The first snapshot can be exposed before the aliases so an interrupted run
    // never leaves dangling output links. Later publishes switch one existing selector.
    bool installed_selector = false;
    if (success && !had_selector) {
        installed_selector = rename(selector, checkpoint->selector) == 0;
        success = installed_selector;
    }
    for (size_t i = 0; success && i < checkpoint->count; ++i) {
        if (!aliases[i].link) continue;
        aliases[i].installed = rename(aliases[i].link, checkpoint->members[i].alias) == 0;
        success = aliases[i].installed;
    }
    if (success && had_selector) success = rename(selector, checkpoint->selector) == 0;

    const int error = errno;
    if (aliases) {
        for (size_t i = 0; i < checkpoint->count; ++i) {
            finish_alias(&checkpoint->members[i], &aliases[i], success);
        }
    }
    if (selector) unlink(selector);
    free(selector);
    free(aliases);

    if (!success) {
        if (!installed_selector || unlink(checkpoint->selector) == 0)
            checkpoint_discard(checkpoint, snapshot);
        else
            free(snapshot);
        errno = error;
        return false;
    }

    char *previous = checkpoint->published;
    checkpoint->published = snapshot;
    if (sync_directory(checkpoint->directory)) {
        checkpoint_discard(checkpoint, previous);
    } else {
        WARNING("Cannot sync checkpoint directory '%s': %s\n", checkpoint->directory,
                strerror(errno));
        free(previous);
    }
    return true;
}

void checkpoint_free(Checkpoint *checkpoint) {
    if (!checkpoint) return;
    for (size_t i = 0; i < checkpoint->count; ++i) {
        free(checkpoint->members[i].alias);
        free(checkpoint->members[i].target);
    }
    free(checkpoint->members);
    free(checkpoint->directory);
    free(checkpoint->selector);
    free(checkpoint->snapshot_template);
    free(checkpoint->published);
    free(checkpoint);
}
