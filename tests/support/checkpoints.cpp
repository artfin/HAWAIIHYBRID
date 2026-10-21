#include "regression.hpp"

using namespace regression;

extern "C" int test_checkpoints(int, char **) {
    auto root = fs::current_path();
    auto work = workspace("checkpoints");
    setenv("HAWAII_TEST_REFERENCE_PES",
           (root / "build/h2ar-isotropic/observable_01.so").c_str(), 1);
    setenv("OMP_NUM_THREADS", "1", 1);

    const char *names[] = {"bound", "free_and_metastable", "failed_gradient"};
    // Independently integrated 3 <= R <= 20 bohr sector volumes at 195 K.
    const double norms[] = {263.41027150362464, 33369.972557108056};
    const int totals[] = {16, 32};

    for (int c = 0; c < 3; ++c) {
        auto dir = work / names[c];
        fs::create_directory(dir);
        auto config = read(root / "tests/correlation" / (std::string(names[c]) + ".conf"));
        for (size_t p = 0; (p = config.find("@ROOT@", p)) != std::string::npos;
             p += root.string().size()) {
            config.replace(p, 6, root.string());
        }
        write(dir / "input.conf", config);
        int status = mpi(root, dir, 3);
        auto log = read(dir / "run.log");
        auto folder = dir / names[c];
        std::vector<fs::path> checkpoints;
        if (fs::exists(folder)) {
            for (const auto &entry : fs::directory_iterator(folder)) {
                if (entry.path().filename().string().find("correlation.txt.iter") == 0 &&
                    entry.path().extension() == ".txt") {
                    checkpoints.push_back(entry.path());
                }
            }
        }
        std::sort(checkpoints.begin(), checkpoints.end());
        auto final = folder / "correlation.txt";

        if (c == 2) {
            require(status != 0, "Injected trajectory failure succeeded");
            for (auto message : {"TEST: injecting NaN potential gradient",
                                 "correlation trajectory failed", "aborting before accumulation"}) {
                require(log.find(message) != std::string::npos,
                        std::string("Missing failure diagnostic: ") + message +
                        "; see " + (dir / "run.log").string());
            }
            require(checkpoints.empty(), "Failed trajectory wrote checkpoint");
            require(!fs::exists(final) || fs::file_size(final) == 0,
                    "Failed trajectory accumulated data");
        } else {
            require(status == 0, "Correlation failed; see " + (dir / "run.log").string());
            require(checkpoints == std::vector<fs::path>{folder / "correlation.txt.iter0001.txt",
                                                        folder / "correlation.txt.iter0002.txt"},
                    "Wrong checkpoint set");
            Data last;
            for (int i = 0; i < 3; ++i) {
                auto result = data(i == 2 ? final : checkpoints[i]);
                require(result.headers == 1 && result.rows.size() == 32,
                        "Wrong correlation dimensions or count header");
                for (size_t j = 0; j < 32; ++j) {
                    require(result.rows[j][0] == j * 200., "Wrong correlation time grid");
                }
                // The coordinator does not sample. Preserve the driver's current
                // integer allocation: total / iterations / ranks per worker.
                int count = (totals[c] / 2 / 3) * 2 * (i == 2 ? 2 : i + 1);
                require(result.count == count, "Wrong cumulative trajectory count");
                double expected = norms[c] * std::pow(5.29177210903e-11, 3);
                require(std::abs(result.rows[0][1] - expected) <= 1e-10 * std::abs(expected),
                        "Wrong checkpoint normalization");
                if (i == 2) {
                    require(result.count == last.count && result.rows == last.rows,
                            "Final output differs from last checkpoint");
                }
                last = result;
            }
        }
        printf("PASS correlation/%s\n", names[c]);
        fflush(stdout);
    }
    return 0;
}
