#include <stdio.h>
#include <assert.h>
#include <stdbool.h>
#include <stdlib.h>
#include "../tests/support/registry.h"

#define NOB_STRIP_PREFIX
#define NOB_IMPLEMENTATION
#include "nob.h"

#define FLAG_IMPLEMENTATION
#include "flag.h"

// the result of test recording will be saved using this template
#define OUT_FILENAME_TEMPLATE "./tests/%s.out"
// the temporary result when a test is just replayed is saved using this template
#define TMP_FILENAME_TEMPLATE "./tests/%s.out.tmp"

// TODO: allow stripping off '.conf' extension when specifying the test name

typedef enum {
    Success,
    Fail,
    Error,
} Status;

const char *STATUS_AS_STR[] = {
    [Success] = "Success",
    [Fail]    = "Fail",
    [Error]   = "Error",
};

typedef struct {
    const char *name;
    Status run_status; // whether running was successful
    size_t expected_comparisons; // nonzero: validate CMP results instead of snapshot text
    Status result_status; // whether the result of running was correct 
} Report;

typedef struct {
    Report *items;
    size_t count;
    size_t capacity;
} Reports;


Report EXPECTED_TESTS_STATUS[] = {
    { .name = "empty-processing.conf",                         .run_status = Success },
    { .name = "read-cf.conf",                                  .run_status = Fail },
    { .name = "read-sf.conf",                                  .run_status = Fail },
    { .name = "convert-cf-to-sf.conf",                         .run_status = Success, .expected_comparisons = 4 },
    { .name = "cf-to-sf-argtype.conf",                         .run_status = Fail },
    { .name = "string-literal.conf",                           .run_status = Fail },
    { .name = "naked-drop.conf",                               .run_status = Fail },
    { .name = "naked-dup.conf",                                .run_status = Fail },
    { .name = "cmp.conf",                                      .run_status = Fail },
    { .name = "fit-baseline-nargs.conf",                       .run_status = Fail },
    { .name = "average-cfs.conf",                              .run_status = Fail },
    { .name = "compute-classical-moments.conf",                .run_status = Success },
    { .name = "compute-classical-moments-with-truncation.conf",.run_status = Success },
    { .name = "compute-classical-moments-nargs.conf",          .run_status = Fail },
    { .name = "compute-classical-moments-argname.conf",        .run_status = Fail },
    { .name = "compute-classical-moments-argtype.conf",        .run_status = Fail },
    { .name = "compute-quantum-moments.conf",                  .run_status = Fail },
    { .name = "compute-quantum-moments-with-truncation.conf",  .run_status = Success },
    { .name = "compute-quantum-moments-nargs.conf",            .run_status = Fail },
    { .name = "compute-quantum-moments-argname.conf",          .run_status = Fail },
    { .name = "compute-quantum-moments-argtype.conf",          .run_status = Fail },
    { .name = "compute-alpha.conf",                            .run_status = Fail },
    { .name = "desymmetrizations.conf",                        .run_status = Success },
    { .name = "d1-argtype-sp.conf",                            .run_status = Fail },
    { .name = "write-cf.conf",                                 .run_status = Success },
    { .name = "write-sf.conf",                                 .run_status = Success },
    { .name = "write-sp.conf",                                 .run_status = Success },
    { .name = "add-spectra.conf",                              .run_status = Success },
    { .name = "dup2.conf",                                     .run_status = Fail },
    { .name = "drop2.conf",                                    .run_status = Fail },
    { .name = "smooth.conf",                                   .run_status = Success, .expected_comparisons = 1 },
    { .name = "inv-d3.conf",                                   .run_status = Success },
    { .name = "inv-d2.conf",                                   .run_status = Success },
    { .name = "swap.conf",                                     .run_status = Success },
    { .name = "rot.conf",                                      .run_status = Success },
    { .name = "identical-monomers-inferred.conf",              .run_status = Success },
    { .name = "identical-monomers-inferred-distinct-type.conf",.run_status = Success },
    { .name = "identical-monomers-inferred-distinct-inertia.conf", .run_status = Success },
    { .name = "identical-monomers-override-agrees.conf",       .run_status = Success },
    { .name = "identical-monomers-override-mismatch-false.conf",.run_status = Success },
    { .name = "identical-monomers-override-mismatch-true.conf",.run_status = Success },
    { .name = "identical-monomers-requantized-variant.conf",   .run_status = Success },
    { .name = "identical-monomers-requantized-both.conf",      .run_status = Success },
};

#define TEST_COUNT sizeof(EXPECTED_TESTS_STATUS)/sizeof(EXPECTED_TESTS_STATUS[0])
static_assert(TEST_COUNT == 43, "");

// Deletes a single visited entry. Walking in post order means the leaves are visited first, so a
// directory is always empty by the time it is reached, and `delete_file` (which is `remove()` on
// POSIX) is enough to remove it.
bool delete_walk_entry(Walk_Entry entry)
{
    return delete_file(entry.path);
}

// Removes a directory and everything inside it. A path that does not exist is not an error: this
// is called unconditionally, including for tests that never create a project directory.
bool remove_directory_recursively(const char *path)
{
    if (!file_exists(path)) return true;

    return walk_dir(path, delete_walk_entry, .post_order = true);
}

Status run_test(const char *test_name) {
    int status = regression_snapshot(test_name);
    if (!remove_directory_recursively(temp_sprintf("./tests/%s.project", test_name)))
        return Error;
    return status == 0 ? Success : status >= 125 ? Error : Fail;
}

void usage(void)
{
    printf("Hawaii Hybrid Testing Tool\n");
    printf("Usage: %s [OPTIONS]\n", flag_program_name());
    printf("  OPTIONS:\n");
    flag_print_options(stdout); 
}


Status expected_run_status(const char *test_name) {
    for (size_t j = 0; j < TEST_COUNT; ++j) {
        if (strcmp(EXPECTED_TESTS_STATUS[j].name, test_name) == 0)
            return EXPECTED_TESTS_STATUS[j].run_status;
    }
    return Success;
}

void print_reports(Reports *reports) {
    printf("Reports:\n");
    printf("\t%-40s\t%-10s\t%s\n", "Test Name", "Run", "Result");
    for (size_t i = 0; i < reports->count; ++i) {
        Report *report = &reports->items[i];
        Status expected_run = expected_run_status(report->name);

        printf("%2zu \t%-40s\t", i+1, report->name);

        if (report->run_status == expected_run) {
            printf("\e[32m%-10s\e[0m\t", STATUS_AS_STR[report->run_status]);
        } else {
            printf("\e[31m%-10s\e[0m\t", STATUS_AS_STR[report->run_status]);
        }

        if (report->result_status == Success) {
            printf("\e[32m%s\e[0m", STATUS_AS_STR[report->result_status]);
        } else {
            printf("\e[31m%s\e[0m", STATUS_AS_STR[report->result_status]);
        }

        printf("\n");
    }
}

// Recorded tests and numerical regressions share one selection and exit status.
static bool is_configuration(const char *name)
{
    for (size_t i = 0; i < TEST_COUNT; ++i) {
        if (strcmp(name, EXPECTED_TESTS_STATUS[i].name) == 0) return true;
    }
    return false;
}

static bool is_regression(const char *name)
{
    for (size_t i = 0; i < regression_count(); ++i) {
        if (strcmp(name, regression_name(i)) == 0) return true;
    }
    return false;
}

static size_t expected_comparisons(const char *name)
{
    for (size_t i = 0; i < TEST_COUNT; ++i) {
        if (strcmp(name, EXPECTED_TESTS_STATUS[i].name) == 0)
            return EXPECTED_TESTS_STATUS[i].expected_comparisons;
    }
    return 0;
}

// These configurations already compare their numerical results with reference
// spectra using CMP's tolerances. Validate every comparison, since a later CMP
// can overwrite the driver's return code after an earlier comparison failed.
static bool validate_comparisons(const char *name, String_Builder *output, size_t expected)
{
    sb_append_null(output);
    size_t commands = 0, passed = 0, completed = 0;
    bool failed = false;
    char *save = NULL;
    for (char *line = strtok_r(output->items, "\n", &save); line;
         line = strtok_r(NULL, "\n", &save)) {
        while (*line == ' ' || *line == '\t') ++line;
        size_t length = strlen(line);
        while (length && (line[length-1] == ' ' || line[length-1] == '\r' || line[length-1] == '\t'))
            line[--length] = '\0';
        size_t step;
        char operation[64], extra;
        if (sscanf(line, "[%zu] %63s %c", &step, operation, &extra) == 2 &&
            strcmp(operation, "CMP") == 0) ++commands;
        if (strcmp(line, "INFO: CMP: comparison returned 'true' (objects are identical)") == 0)
            ++passed;
        if (strcmp(line, "INFO: PROCESSING block run successfully") == 0) ++completed;
        if (strstr(line, "objects are NOT equal") || strstr(line, "ERROR:")) failed = true;
    }
    bool ok = !failed && commands == expected && passed == expected && completed == 1;
    if (!ok) {
        fprintf(stderr, "%s: expected %zu successful CMP checks and one completion; "
                "found %zu commands, %zu successes, %zu completions, errors=%s\n",
                name, expected, commands, passed, completed, failed ? "yes" : "no");
    }
    return ok;
}

static bool replay_configuration(const char *name, Reports *reports)
{
    Report report = {
        .name = name,
        .run_status = run_test(name),
        .result_status = Fail,
    };
    String_Builder actual = {0}, expected = {0};
    const char *tmp = temp_sprintf(TMP_FILENAME_TEMPLATE, name);
    const char *out = temp_sprintf(OUT_FILENAME_TEMPLATE, name);
    size_t comparisons = expected_comparisons(name);
    if (read_entire_file(tmp, &actual)) {
        if (comparisons) {
            if (report.run_status == Success && validate_comparisons(name, &actual, comparisons))
                report.result_status = Success;
        } else if (read_entire_file(out, &expected) && actual.count == expected.count &&
                   (actual.count == 0 || memcmp(actual.items, expected.items, actual.count) == 0)) {
            report.result_status = Success;
        }
    }
    da_append(reports, report);
    sb_free(actual);
    sb_free(expected);
    return report.run_status == expected_run_status(name) && report.result_status == Success;
}

int main(int argc, char *argv[])
{
    bool *replay = flag_bool("replay", false, "Run all tests or selected test names");
    bool *record = flag_bool("record", false, "Record selected exact-output configuration tests only");
    bool *diff = flag_bool("diff", false, "Replay selected exact-output tests and show output differences");
    bool *list = flag_bool("list", false, "List all registered tests");
    bool *help = flag_bool("help", false, "Print this help message");
    if (!flag_parse(argc, argv)) {
        usage();
        return 1;
    }
    if (*help) {
        usage();
        return 0;
    }
    if (*list) {
        for (size_t i = 0; i < TEST_COUNT; ++i) puts(EXPECTED_TESTS_STATUS[i].name);
        for (size_t i = 0; i < regression_count(); ++i) puts(regression_name(i));
        return 0;
    }
    if ((int)*replay + (int)*record + (int)*diff != 1) {
        usage();
        return 1;
    }
    int n = flag_rest_argc();
    char **names = flag_rest_argv();
    if (!*replay && n == 0) {
        fprintf(stderr, "Select configuration tests to record or diff.\n");
        return 1;
    }
    // Validate the entire selection before running or overwriting any baseline.
    for (int i = 0; i < n; ++i) {
        if (!*replay && expected_comparisons(names[i])) {
            fprintf(stderr, "%s uses numerical validation; use -replay, not -record or -diff.\n", names[i]);
            return 1;
        }
        if (!is_configuration(names[i]) && !(*replay && is_regression(names[i]))) {
            fprintf(stderr, "Unknown or unsupported test for this operation: %s\n", names[i]);
            return 1;
        }
    }

    Reports reports = {0};
    bool ok = true;
    size_t count = n ? (size_t)n : TEST_COUNT + regression_count();
    for (size_t i = 0; i < count; ++i) {
        const char *name = n ? names[i] : i < TEST_COUNT ?
            EXPECTED_TESTS_STATUS[i].name : regression_name(i - TEST_COUNT);
        if (is_regression(name)) {
            printf("RUN %s\n", name);
            fflush(stdout);
            bool passed = regression_run(name) == 0;
            printf("%s %s\n", passed ? "PASS" : "FAIL", name);
            ok = passed && ok;
        } else if (*record) {
            Status status = run_test(name);
            if (status != expected_run_status(name)) {
                fprintf(stderr, "Unexpected exit status; refusing to record %s\n", name);
                ok = false;
                continue;
            }
            if (rename(temp_sprintf(TMP_FILENAME_TEMPLATE, name),
                       temp_sprintf(OUT_FILENAME_TEMPLATE, name)) != 0) {
                perror("record");
                ok = false;
            }
        } else {
            printf("RUN %s\n", name);
            fflush(stdout);
            bool passed = replay_configuration(name, &reports);
            ok = passed && ok;
            printf("%s %s\n", passed ? "PASS" : "FAIL", name);
            if (*diff) {
                Cmd cmd = {0};
                cmd_append(&cmd, "diff", "--color",
                           temp_sprintf(OUT_FILENAME_TEMPLATE, name),
                           temp_sprintf(TMP_FILENAME_TEMPLATE, name));
                if (!nob_cmd_run_sync_and_reset(&cmd)) ok = false;
                da_free(cmd);
            }
        }
    }
    if (reports.count) print_reports(&reports);
    da_free(reports);
    printf("%s\n", ok ? "All selected tests passed" : "One or more tests failed");
    return ok ? 0 : 1;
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

