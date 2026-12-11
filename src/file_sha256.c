#define _GNU_SOURCE

#include "file_sha256.h"
#include "hawaii.h"

#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <spawn.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

/**
 * @brief Fingerprint a calculation input or output file with the project's SHA-256 utility.
 *
 * Pass the file as standard input. This keeps paths out of shell commands and
 * makes the digest output independent of filename escaping.
 */
void compute_file_sha256(const char *path, char hex[FILE_SHA256_HEX_SIZE]) {
    int input = open(path, O_RDONLY | O_CLOEXEC);
    int channel[2];
    if (input < 0 || pipe2(channel, O_CLOEXEC) < 0) {
        hawaii_fatal("Cannot prepare SHA-256 for %s: %s", path, strerror(errno));
    }

    posix_spawn_file_actions_t actions;
    int error = posix_spawn_file_actions_init(&actions);
    if (error) {
        hawaii_fatal("Cannot initialize sha256sum: %s", strerror(error));
    }
    error = posix_spawn_file_actions_adddup2(&actions, input, STDIN_FILENO);
    if (!error) {
        error = posix_spawn_file_actions_adddup2(&actions, channel[1], STDOUT_FILENO);
    }
    pid_t child;
    if (!error) {
        char *arguments[] = {"sha256sum", NULL};
        error = posix_spawnp(&child, arguments[0], &actions, NULL, arguments, environ);
    }
    posix_spawn_file_actions_destroy(&actions);
    close(input);
    close(channel[1]);
    if (error) {
        hawaii_fatal("Cannot run sha256sum for %s: %s", path, strerror(error));
    }

    FILE *pipe_output = fdopen(channel[0], "r");
    if (!pipe_output) {
        hawaii_fatal("Cannot read sha256sum output: %s", strerror(errno));
    }
    char line[80] = {0};
    bool have_digest = fgets(line, sizeof(line), pipe_output) != NULL;
    fclose(pipe_output);
    int status;
    pid_t waited;
    do {
        waited = waitpid(child, &status, 0);
    } while (waited < 0 && errno == EINTR);
    if (!have_digest || waited < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0 ||
        line[FILE_SHA256_HEX_SIZE - 1] != ' ') {
        hawaii_fatal("Cannot calculate SHA-256 for %s", path);
    }
    for (size_t i = 0; i < FILE_SHA256_HEX_SIZE - 1; ++i) {
        if (!isxdigit((unsigned char)line[i])) {
            hawaii_fatal("Invalid SHA-256 for %s", path);
        }
    }
    memcpy(hex, line, FILE_SHA256_HEX_SIZE - 1);
    hex[FILE_SHA256_HEX_SIZE - 1] = '\0';
}
