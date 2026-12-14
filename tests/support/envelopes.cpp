#include "regression.hpp"
#include <map>
#include <regex>

using namespace regression;

namespace {
struct Case {
    const char *name, *seed, *error;
    long long channels;
    const char *window;
    bool diagnostics, rotors;
};
const Case cases[] = {
#include "envelope_cases.inc"
};

void configuration(const fs::path &root, const fs::path &dir, const char *fixture,
                   const char *envelope = nullptr) {
    fs::create_directory(dir);
    auto config = read(root / "tests/envelopes" / (std::string(fixture) + ".conf"));
    if (envelope != nullptr) {
        const std::string field = "SO_ENVELOPE = ";
        auto begin = config.find(field);
        require(begin != std::string::npos, "Fixture has no SO_ENVELOPE");
        auto end = config.find('\n', begin);
        config.replace(begin, end - begin, field + "\"@LIBDIR@/" + envelope + "\"");
    }
    const std::string marker = "@LIBDIR@", libs = (root / "build/test-support").string();
    for (size_t p = 0; (p = config.find(marker, p)) != std::string::npos; p += libs.size()) {
        config.replace(p, marker.size(), libs);
    }
    write(dir / "input.conf", config);
}

void lifecycle(const fs::path &root, const fs::path &work, const Rows &reference) {
    const char *launcher = getenv("HAWAII_TEST_MPI");
    if (launcher == nullptr) launcher = "mpirun";
    setenv("HAWAII_SEED", "0", 1);
    auto dir = work / "lifecycle";
    configuration(root, dir, "three-none", "lifecycle.so");
    require(mpi(root, dir, 2) == 0, "Envelope lifecycle calculation failed; see " + (dir / "run.log").string());
    for (int rank : {0, 1}) {
        auto events = read(dir / ("envelope-lifecycle-" + std::to_string(rank) + ".log"));
        auto expected = std::string("load\ninit log=") + (rank == 0 ? "1\n" : "0\n");
        // Rank zero coordinates the workers; only rank one evaluates trajectories.
        if (rank == 1) expected += "evaluate\n";
        expected += "free\nunload\n";
        require(events == expected, "Envelope lifecycle order/count mismatch on rank " + std::to_string(rank));
    }
    compare(reference, data(dir / "output/spectrum.txt").rows, 1, "Envelope lifecycle hooks");

    auto check = work / "lifecycle-check";
    configuration(root, check, "three-none", "lifecycle.so");
    require(process({launcher, "--oversubscribe", "-np", "2", (root / "driver.exe").string(),
                     "-check", (check / "input.conf").string()}, check, check / "run.log") == 0,
            "Envelope library check failed; see " + (check / "run.log").string());
    for (int rank : {0, 1}) {
        require(read(check / ("envelope-lifecycle-" + std::to_string(rank) + ".log")) == "load\nunload\n",
                "Library check called an envelope hook/evaluator on rank " + std::to_string(rank));
    }
    require(!fs::exists(check / "output"), "Library check started a calculation");
    printf("PASS envelope/lifecycle-and-check\n");

    auto bad = work / "worker-loader-failure";
    configuration(root, bad, "three-none", "missing.so");
    auto good = work / "master-loader-success";
    configuration(root, good, "three-none");
    // Different configurations in one MPI world make only the worker fail to
    // load envelope_lab. The failure must retain its rank and terminate the job.
    int status = process({launcher, "--oversubscribe", "-np", "1", (root / "driver.exe").string(),
                          (good / "input.conf").string(), ":", "-np", "1", (root / "driver.exe").string(),
                          (bad / "input.conf").string()}, bad, bad / "run.log", 20);
    auto log = read(bad / "run.log");
    require(status != 0 && std::regex_search(log, std::regex("ERROR \\[1\\]:[^\\n]*envelope_lab")),
            "Worker loader failure lost its rank/message; see " + (bad / "run.log").string());
    auto spectrum = bad / "output/spectrum.txt";
    require(!fs::exists(spectrum) || data(spectrum).rows.empty(), "Loader failure wrote a spectrum");

    // Check mode must resolve the required callback, not merely dlopen a file.
    status = process(mpi_command(root, 1, {"-check", (bad / "input.conf").string()}), bad,
                     bad / "check.log", 20);
    require(status != 0 && read(bad / "check.log").find("envelope_lab") != std::string::npos,
            "Library check accepted a missing envelope callback");
    printf("PASS envelope/worker-loader-failure\n");
    fflush(stdout);
}

double field(const std::string &record, const std::string &key) {
    std::regex pattern("\\\"" + key + "\\\"\\s*:\\s*([^,}]+)");
    std::smatch match;
    require(std::regex_search(record, match, pattern), "Missing diagnostic field " + key);
    double value = std::stod(match[1]);
    require(std::isfinite(value), "Nonfinite diagnostic " + key);
    return value;
}

void diagnostics(const std::string &log, const Case &test) {
    std::regex pattern("ENVELOPE_DIAGNOSTIC (\\{[^\\n]*?\\})");
    int seen[2] = {}, count = 0;
    for (std::sregex_iterator it(log.begin(), log.end(), pattern), end; it != end; ++it) {
        ++count;
        std::string record = (*it)[1];
        double rank = field(record, "rank");
        require(rank == 0 || rank == 1, "Wrong diagnostic rank");
        ++seen[int(rank)];
        require(field(record, "channels") == test.channels, "Wrong diagnostic channels");
        std::regex window("\\\"window\\\"\\s*:\\s*\\\"" + std::string(test.window) + "\\\"");
        require(std::regex_search(record, window), "Wrong diagnostic window");
        double raw = field(record, "raw_power");
        double weighted = field(record, "windowed_power");
        double fft = field(record, "fft_power");
        require(raw >= 0 && weighted >= 0 && fft >= 0 &&
                field(record, "M0_conversion_per_trajectory") >= 0, "Negative diagnostic power");
        require(std::abs(weighted - fft) <= 1e-9 * std::max(std::abs(weighted), std::abs(fft)),
                "Weighted Parseval identity");
        require(weighted <= raw * (1 + 1e-9), "Window increased power");
        if (std::string(test.window) == "none") {
            require(raw == weighted, "NONE window changed power");
        }
        if (rank > 0) {
            require(raw > 0 && weighted > 0, "Zero worker power");
            if (std::string(test.window) == "kaiser") {
                require(weighted < raw, "Kaiser did not change power");
            }
        }
    }
    require(test.diagnostics ? (seen[0] == 1 && seen[1] == 1 && count == 2) : count == 0,
            "Missing, duplicate, or unexpected diagnostics");
}

/** @brief Verify spectrum counts across non-divisible worker and iteration budgets. */
void trajectory_budget(const fs::path &root, const fs::path &work) {
    const std::string old_budget = "NITERATIONS = 1\nTOTAL_TRAJECTORIES = 8";
    const std::string new_budget = "NITERATIONS = 3\nTOTAL_TRAJECTORIES = 5";
    setenv("HAWAII_SEED", "0", 1);
    Rows implicit_spectrum;
    for (bool explicit_spectrum : {false, true}) {
        auto dir = work / (explicit_spectrum ? "spectrum-explicit" : "spectrum-default");
        configuration(root, dir, "cartesian-default");
        auto input_path = dir / "input.conf";
        auto config = read(input_path);
        auto start = config.find(old_budget);
        require(start != std::string::npos, "Missing spectrum fixture budget");
        config.replace(start, old_budget.size(), new_budget);
        if (explicit_spectrum) config.insert(config.find('\n') + 1, "OBSERVABLE = SPECTRUM\n");
        write(input_path, config);

        // With rank zero receiving, two workers share three iterations and five trajectories.
        require(mpi(root, dir, 3) == 0,
                "Spectrum trajectory budget failed; see " + (dir / "run.log").string());
        auto result = data(dir / "output/spectrum.txt");
        require(result.headers == 1 && result.count == 5, "Wrong non-divisible spectrum count");
        require(!result.rows.empty(), "Missing non-divisible spectrum");
        if (!explicit_spectrum) {
            implicit_spectrum = result.rows;
        } else {
            compare(implicit_spectrum, result.rows, 1, "Default and explicit spectrum observable");
        }
    }
    printf("PASS envelope/spectrum-trajectory-budget\n");
}
} // namespace

extern "C" int test_envelopes(int, char **) {
    auto root = fs::current_path();
    auto work = workspace("envelopes");
    std::map<std::string, Rows> spectra;
    setenv("OMP_NUM_THREADS", "1", 1);
    setenv("OPENBLAS_NUM_THREADS", "1", 1);
    setenv("MKL_NUM_THREADS", "1", 1);

    for (const auto &test : cases) {
        auto dir = work / test.name;
        configuration(root, dir, test.name);
        setenv("HAWAII_SEED", test.seed, 1);
        int status = mpi(root, dir, 2);
        auto log = read(dir / "run.log");
        auto path = dir / "output/spectrum.txt";

        if (*test.error) {
            require(status != 0 && lower(log).find(lower(test.error)) != std::string::npos,
                    std::string(test.name) + ": expected failure missing; see " +
                    (dir / "run.log").string());
            if (fs::exists(path)) {
                require(data(path).rows.empty(), "Failed calculation wrote spectrum");
            }
        } else {
            require(status == 0, std::string(test.name) + ": driver failed; see " +
                    (dir / "run.log").string());
            require(!std::regex_search(log, std::regex("CVODE ERROR|Caught CVode error|corrupted")),
                    "Propagation error");
            auto result = data(path);
            require(result.headers == 1 && result.count == 8, "Wrong accepted count");
            require(result.rows.size() >= 8 && result.rows.size() <= 257, "Wrong spectral dimensions");
            require(result.rows[0][0] == 0, "Frequency grid does not start at zero");
            double peak = 0;
            for (size_t i = 0; i < result.rows.size(); ++i) {
                require(result.rows[i][1] >= 0 && (!i || result.rows[i][0] > result.rows[i-1][0]),
                        "Invalid spectrum/grid");
                peak = std::max(peak, result.rows[i][1]);
            }
            require(peak > 0, "Zero spectrum");
            spectra[test.name] = result.rows;
            diagnostics(log, test);

            if (test.rotors) {
                for (int monomer : {1, 2}) {
                    for (auto stage : {"jini", "jfin"}) {
                        auto histogram = data(dir / "output" /
                            (std::string(stage) + ".dat." + std::to_string(monomer)), "# count = ");
                        require(histogram.headers == 1 && histogram.count == 8 &&
                                    !histogram.rows.empty(),
                                "Missing rotor samples");
                        double sum = 0;
                        for (auto row : histogram.rows) {
                            require(row[1] >= 0, "Negative histogram");
                            sum += row[1];
                        }
                        require(std::abs(sum - 1) < 1e-5, "Rotor histogram normalization");
                    }
                }
            }
        }
        printf("PASS envelope/%s\n", test.name);
        fflush(stdout);
    }

    // Channel k has amplitude k+1, so its power contributes (k+1)^2.
    for (auto relation : {std::pair<const char *, double>{"two-none", 5},
                          {"three-none", 14}, {"five-none", 55}}) {
        compare(spectra.at("one-none"), spectra.at(relation.first), relation.second, relation.first);
    }
    for (auto relation : {std::pair<const char *, const char *>{"five-none", "five-none-repeat"},
                          {"five-none", "five-no-diagnostics"},
                          {"three-kaiser", "three-default-window"},
                          {"three-kaiser", "cartesian-default"},
                          {"cartesian-default", "cartesian-disabled"}}) {
        compare(spectra.at(relation.first), spectra.at(relation.second), 1, relation.second);
    }
    require(spectra.at("five-none") == spectra.at("five-none-repeat"), "Seed zero not exactly repeatable");
    require(spectra.at("five-none") != spectra.at("five-none-other-seed"), "Seed did not change spectrum");
    require(spectra.at("three-none") != spectra.at("three-kaiser"), "Window did not change spectrum");
    lifecycle(root, work, spectra.at("three-none"));
    trajectory_budget(root, work);
    return 0;
}
