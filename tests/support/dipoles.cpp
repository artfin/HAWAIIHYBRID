#include "regression.hpp"
#include <map>
#include <regex>

using namespace regression;

namespace {
enum class Libraries { Shared, Alias, Distinct, FreeOnly };
struct Case {
    const char *name, *mode, *output;
    Libraries libraries = Libraries::Shared;
};
const Case cases[] = {
    {"flux", "FLUX", "spectrum.txt"},
    {"tfs", "FLUX_TRANSITION_FREQUENCY_SAMPLING", "spectrum.txt"},
    {"correlation", "CORRELATION_SINGLE", "correlation.txt"},
    {"correlation-array", "CORRELATION_ARRAY", "correlation.txt"},
    {"m0", "CALCULATE_PHASE_SPACE_M0", ""},
    {"m2", "CALCULATE_PHASE_SPACE_M2", ""},
    {"flux-alias", "FLUX", "spectrum.txt", Libraries::Alias},
    {"correlation-distinct", "CORRELATION_SINGLE", "correlation.txt", Libraries::Distinct},
    {"free-only", "CORRELATION_SINGLE", "correlation.txt", Libraries::FreeOnly},
};

void replace(std::string &text, const std::string &marker, const std::string &value) {
    for (size_t p = 0; (p = text.find(marker, p)) != std::string::npos; p += value.size()) {
        text.replace(p, marker.size(), value);
    }
}

void configuration(const fs::path &root, const fs::path &dir, const Case &test,
                   const fs::path &alias) {
    fs::create_directory(dir);
    auto config = read(root / "tests/dipoles/lifecycle.conf");
    bool tfs = std::string(test.mode) == "FLUX_TRANSITION_FREQUENCY_SAMPLING";
    std::string dipoles = "SO_DIPOLE = \"@LIBDIR@/dipole1.so\"";
    if (test.libraries == Libraries::Alias || test.libraries == Libraries::Distinct) {
        auto second = test.libraries == Libraries::Alias ? alias.string() : "@LIBDIR@/dipole2.so";
        dipoles = "SO_DIPOLE.1 = \"@LIBDIR@/dipole1.so\"\nSO_DIPOLE.2 = \"" + second + "\"";
    } else if (test.libraries == Libraries::FreeOnly) {
        // An omitted second slot aliases the first; free is independent of init.
        dipoles = "SO_DIPOLE.1 = \"@LIBDIR@/dipole-free-only.so\"";
    }
    replace(config, "@DIPOLES@", dipoles);
    replace(config, "@LIBDIR@", (root / "build/test-support").string());
    replace(config, "@MODE@", test.mode);
    replace(config, "@PES@", tfs ? "dipole-pes5.so" : "valid3.so");
    replace(config, "@LENGTH@", std::string(test.mode).find("FLUX") == 0 ? "512" : "16");
    replace(config, "@MONOMER@", tfs ?
            "MONOMER_TYPE = LINEAR_MOLECULE_REQ_INTEGER\nII = {1000.0,1000.0,0.0}\n"
            "TORQUE_CACHE_LEN = 3\nTORQUE_LIMIT = 0.0001" : "MONOMER_TYPE = ATOM");
    replace(config, "@ARRAY@", std::string(test.mode) == "CORRELATION_ARRAY" ?
            "SATELLITE_TEMPERATURES = {195.0}\nPARTIAL_PARTITION_FUNCTION_RATIOS = {1.0}\n"
            "CF_FILENAMES = {\"correlation.txt\"}" : "");
    require(config.find('@') == std::string::npos, "Unresolved dipole fixture placeholder");
    write(dir / "input.conf", config);
}

void events(const fs::path &dir, const Case &test, bool check) {
    std::vector<int> ids = test.libraries == Libraries::Distinct ? std::vector<int>{1, 2} :
                          std::vector<int>{test.libraries == Libraries::FreeOnly ? 3 : 1};
    for (int id : ids) {
        bool evaluated = false;
        for (int rank : {0, 1}) {
            auto path = dir / ("dipole-" + std::to_string(id) + "-rank-" + std::to_string(rank) + ".log");
            auto actual = read(path);
            std::string expected = "load\n";
            if (!check) {
                if (id != 3) expected += rank == 0 ? "init log=1\n" : "init log=0\n";
                // Monte Carlo integrations and trajectory modes distribute work differently.
                if (actual.find("evaluate\n") != std::string::npos) {
                    expected += "evaluate\n";
                    evaluated = true;
                }
                expected += "free\n";
            }
            expected += "unload\n";
            require(actual == expected, "Dipole lifecycle order/count mismatch: " + path.string());
        }
        require(check || evaluated, "Dipole was never evaluated: " + std::to_string(id));
    }
}
} // namespace

extern "C" int test_dipoles(int, char **) {
    auto root = fs::current_path();
    auto work = workspace("dipoles");
    auto alias = work / "dipole-alias.so";
    fs::create_symlink(root / "build/test-support/dipole1.so", alias);
    setenv("HAWAII_SEED", "0", 1);
    setenv("OMP_NUM_THREADS", "1", 1);
    std::map<std::string, Rows> results;

    for (const auto &test : cases) {
        auto dir = work / test.name;
        configuration(root, dir, test, alias);
        require(mpi(root, dir, 2) == 0, std::string(test.name) + ": driver failed; see " + (dir / "run.log").string());
        events(dir, test, false);
        if (*test.output) {
            auto result = data(dir / "output" / test.output);
            require(result.headers == 1 && result.count > 0 && !result.rows.empty(), "Missing numerical output");
            require(std::any_of(result.rows.begin(), result.rows.end(), [](const auto &row) { return row[1] > 0; }),
                    "Zero dipole result");
            results[test.name] = result.rows;
        } else {
            auto log = read(dir / "run.log");
            std::smatch match;
            auto moment = std::string(test.name) == "m0" ? "M0" : "M2";
            require(std::regex_search(log, match, std::regex(std::string("=> ") + moment + ": ([^\\s]+)")),
                    "Missing moment result");
            double value = std::stod(match[1]);
            require(std::isfinite(value) && value > 0, "Invalid moment result");
        }
        printf("PASS dipole/%s\n", test.name);
        fflush(stdout);
    }
    compare(results.at("flux"), results.at("flux-alias"), 1, "Symlink dipole alias");
    // The engine sums both cross terms; dipole2 = 2*dipole1 gives 4*C11.
    compare(results.at("correlation"), results.at("correlation-distinct"), 4, "Distinct dipole cross correlation");

    const Case processing_error{"processing-error", "CORRELATION_SINGLE", "correlation.txt"};
    auto failed = work / processing_error.name;
    configuration(root, failed, processing_error, alias);
    write(failed / "input.conf", read(failed / "input.conf") + "\n&PROCESSING\n CMP()\n&END\n");
    require(mpi(root, failed, 2) != 0, "Empty-stack processing error unexpectedly succeeded");
    auto log = read(failed / "run.log");
    require(log.find("CMP requires at least 2 elements") != std::string::npos &&
            log.find("error occurred when running PROCESSING block") != std::string::npos,
            "Missing recoverable processing error; see " + (failed / "run.log").string());
    events(failed, processing_error, false);
    printf("PASS dipole/processing-error-cleanup\n");

    const Case distinct_flux{"flux-distinct-error", "FLUX", "", Libraries::Distinct};
    failed = work / distinct_flux.name;
    configuration(root, failed, distinct_flux, alias);
    require(mpi(root, failed, 2) != 0, "FLUX accepted two distinct dipole modules");
    require(read(failed / "run.log").find("requires one dipole library") != std::string::npos,
            "Missing distinct-dipole validation error; see " + (failed / "run.log").string());
    for (int id : {1, 2}) {
        bool loaded = false;
        for (int rank : {0, 1}) {
            auto path = failed / ("dipole-" + std::to_string(id) + "-rank-" + std::to_string(rank) + ".log");
            // MPI_Abort may terminate another rank before it finishes loading.
            if (!fs::exists(path)) continue;
            auto trace = read(path);
            loaded = loaded || trace.find("load\n") == 0;
            require(trace.find("init") == std::string::npos &&
                        trace.find("evaluate") == std::string::npos &&
                        trace.find("free") == std::string::npos,
                    "Invalid FLUX combination invoked a dipole hook");
        }
        require(loaded, "Distinct-dipole validation did not load both modules");
    }
    printf("PASS dipole/distinct-flux-before-init\n");
    fflush(stdout);

    const char *launcher = getenv("HAWAII_TEST_MPI");
    if (launcher == nullptr) launcher = "mpirun";
    for (const auto &test : cases) {
        if (test.libraries != Libraries::Alias && test.libraries != Libraries::Distinct) continue;
        auto dir = work / (std::string(test.name) + "-check");
        configuration(root, dir, test, alias);
        require(process({launcher, "--oversubscribe", "-np", "2", (root / "driver.exe").string(),
                         "-check", (dir / "input.conf").string()}, dir, dir / "run.log") == 0,
                "Dipole library check failed; see " + (dir / "run.log").string());
        events(dir, test, true);
        require(!fs::exists(dir / "output"), "Library check started a calculation");
        printf("PASS dipole/%s-check\n", test.name);
    }
    return 0;
}
