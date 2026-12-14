#include "regression.hpp"
#include "registry.h"

using namespace regression;

extern "C" {
int test_nmz_controls(int, char **);
int test_nmz_driver(int, char **);
int test_gordon_scattering(int, char **);
int test_gordon_solver(int, char **);
int test_gordon_driver(int, char **);
int test_flux_sampling(int, char **);
int test_linear_atoms(int, char **);
int test_linear_atoms_static(int, char **);
int test_rotor_distortion(int, char **);
int test_linear_atoms_driver(int, char **);
int test_envelopes(int, char **);
int test_dipoles(int, char **);
int test_checkpoints(int, char **);
int test_model_correlation(int, char **);
int test_h2ar_hawaii(int, char **);
int test_h2ar_envelope(int, char **);
int test_h2ar_components(int, char **);
int test_h2ar_envelope_abi(int, char **);
}

namespace {
int example(const char *name) {
    auto root = fs::current_path();
    auto work = workspace(name);
    return process({(root / "examples" / (std::string(name) + ".exe")).string()},
                   root, work / "run.log", 600);
}

int phase(int, char **) { return example("phase_space_integration_co2_ar"); }
int trajectory(int, char **) { return example("trajectory_co2_ar"); }

struct Test {
    const char *name;
    int (*run)(int, char **);
};

const Test tests[] = {
    {"nmz-controls", test_nmz_controls},
    {"nmz-driver", test_nmz_driver},
    {"gordon-scattering", test_gordon_scattering},
    {"gordon-solver", test_gordon_solver},
    {"gordon-driver", test_gordon_driver},
    {"flux-sampling", test_flux_sampling},
    {"linear-atoms", test_linear_atoms},
    {"linear-atoms-static", test_linear_atoms_static},
    {"rotor-distortion", test_rotor_distortion},
    {"linear-atoms-driver", test_linear_atoms_driver},
    {"translational-envelopes", test_envelopes},
    {"dipole-lifecycle", test_dipoles},
    {"correlation-checkpoints", test_checkpoints},
    {"h2ar-correlation", test_model_correlation},
    {"h2ar-cartesian", test_h2ar_hawaii},
    {"h2ar-envelope", test_h2ar_envelope},
    {"h2ar-components", test_h2ar_components},
    {"h2ar-envelope-abi", test_h2ar_envelope_abi},
    {"phase-space-co2-ar", phase},
    {"trajectory-co2-ar", trajectory},
};
} // namespace

extern "C" size_t regression_count(void) {
    return sizeof(tests) / sizeof(tests[0]);
}

extern "C" const char *regression_name(size_t index) {
    return tests[index].name;
}

extern "C" int regression_run(const char *name) {
    for (const auto &test : tests) {
        if (std::string(name) != test.name) continue;

        // Isolate callbacks, environment changes, and crashes between suites.
        fflush(nullptr);
        pid_t pid = fork();
        if (pid < 0) return 1;
        if (pid == 0) {
            int status = 1;
            try {
                std::string lib = (fs::current_path() / "build/h2ar-isotropic").string();
                char *argv[] = {const_cast<char *>(name), lib.data(), nullptr};
                status = test.run(2, argv);
            } catch (const std::exception &error) {
                fprintf(stderr, "FAIL %s: %s\n", name, error.what());
            }
            fflush(nullptr);
            _exit(status ? 1 : 0);
        }

        int status = 0;
        while (waitpid(pid, &status, 0) < 0) {
            if (errno != EINTR) return 1;
        }
        return WIFEXITED(status) ? WEXITSTATUS(status) : 1;
    }
    return 1;
}

extern "C" int regression_snapshot(const char *name) {
    try {
        auto root = fs::current_path();
        // Historical snapshots contain stdout only; keep stderr visible.
        return process({(root / "driver.exe").string(), "-quiet",
                        "./tests/" + std::string(name)},
                       root, root / "tests" / (std::string(name) + ".out.tmp"),
                       60, false);
    } catch (const std::exception &error) {
        fprintf(stderr, "%s\n", error.what());
        return 125;
    }
}
