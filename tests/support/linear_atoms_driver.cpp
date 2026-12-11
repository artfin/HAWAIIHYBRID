#include "regression.hpp"
#include "../../src/vector3.h"

#include <cmath>
#include <cstring>

using namespace regression;

/** @brief Run the laboratory rotor-bath trace through the driver and check its numeric output. */
extern "C" int test_linear_atoms_driver(int, char **) {
    const auto root = fs::current_path(), work = workspace("linear-atoms-driver");
    const auto reject = [&](const std::string &label, const std::string &config,
                            const std::string &diagnostic, int ranks = 1) {
        const auto input = work / (label + ".conf"), log = work / (label + ".log");
        write(input, config);
        require(process(mpi_command(root, ranks, {"-check", input.string()}), work, log) != 0 &&
                    read(log).find(diagnostic) != std::string::npos,
                "Expected the rotor-bath driver to reject " + label);
    };
    reject("linear-n-atoms", "&INPUT\nCALCULATION_TYPE = LINEAR_N_ATOMS\n&END\n",
           "unknown calculation type 'LINEAR_N_ATOMS'");

    require(setenv("HAWAII_SEED", "927101", 1) == 0, "Cannot set ROTOR_BATH_DYNAMICS test seed");
    std::string configuration = read(root / "example_configs/rotor-bath-coar-297K-trace.conf");
    const auto substitute = [](std::string &config, const std::string &before,
                               const std::string &after) {
        const auto pos = config.find(before);
        require(pos != std::string::npos, "Missing ROTOR_BATH_DYNAMICS input setting " + before);
        config.replace(pos, before.size(), after);
    };
    substitute(configuration, "\"build/potv_coar_cached.so\"", "\"GENERATE:ZERO\"");
    substitute(configuration, "\"build/perm_dipole_coar.so\"",
               "\"" + (root / "build/perm_dipole_coar.so").string() + "\"");
    const auto with_options = [](std::string config, const std::string &options) {
        config.insert(config.find("&INPUT") + 6, "\n" + options);
        return config;
    };
    const auto trace = [&](const std::string &label, const std::string &config) {
        const auto dir = work / label;
        fs::create_directory(dir);
        write(dir / "input.conf", config);
        require(mpi(root, dir, 1) == 0, "Laboratory trace failed: " + label);
        return read(dir / "run_coar_stationary_trace/stationary.bin");
    };

    std::string free_config = configuration;
    substitute(free_config, "MAXTRAJECTORYLENGTH = 30001", "MAXTRAJECTORYLENGTH = 42");
    substitute(free_config, "PRESSURE_BAR = 0.9972513157894737", "PRESSURE_BAR = 0.0");
    substitute(free_config, "DJ = 6.12109e-6", "DJ = 0.0");
    const auto free_trace = trace("free", free_config);
    double rows[42][9];
    require(free_trace.size() == sizeof(rows), "Laboratory trace has the wrong output grid");
    std::memcpy(rows, free_trace.data(), sizeof(rows));
    const Vector3 origin = {rows[0][3], rows[0][5], rows[0][7]};
    const double norm = vector3_dot(origin, origin);
    require(norm > 0., "Free-rotor dipole is zero");
    for (size_t i = 0; i < 42; ++i) {
        const double *row = rows[i];
        require(std::abs(row[0] - 1.) < 1e-12 && row[1] == 0. && row[2] == 0.,
                "Unexpected angular momentum or active atoms in the free-rotor trace");
        require(row[4] == 0. && row[6] == 0. && row[8] == 0.,
                "Laboratory trace has nonzero reserved columns");
        const Vector3 dipole = {row[3], row[5], row[7]};
        const double expected = std::cos(i * 200. / 57079.668371);
        require(std::abs(vector3_dot(dipole, origin) / norm - expected) < 1e-12,
                "Laboratory dipole autocorrelation disagrees with free rotation");
    }

    const auto active = trace("active", configuration);
    require(active.size() == 30001 * 9 * sizeof(double),
            "Unexpected number of active trace samples");
    bool overlapping = false;
    for (size_t offset = 0; offset < active.size(); offset += 9 * sizeof(double)) {
        double row[9];
        std::memcpy(row, active.data() + offset, sizeof(row));
        overlapping |= row[1] >= 2.;
        require(row[4] == 0. && row[6] == 0. && row[8] == 0.,
                "Expected Cartesian dipole components with zero reserved columns");
    }
    require(overlapping, "Expected simultaneous interaction with multiple atoms");
    const auto metadata = read(work / "active/run_coar_stationary_trace/stationary.bin.json");
    require(metadata.find("\"inflow\": \"conditional\"") != std::string::npos &&
                metadata.find("\"requantized\": true") != std::string::npos,
            "Expected the requantized rotor and conditional reservoir in the trace metadata");
    require(metadata.find("\"records\": 30001,") != std::string::npos &&
                metadata.find("\"stride\": 1,") != std::string::npos &&
                metadata.find("\"sample_step_au\": 200,") != std::string::npos,
            "Expected one recorded dipole per simulation grid point");

    for (const std::string mode :
         {"joint", "serial_delay", "stationary", "stationary_lab", "stationary_conditional",
          "two_entries", "two_entries_stratified"}) {
        reject(mode, with_options(configuration, " COAR_MODE = \"" + mode + "\"\n"),
               "COAR_MODE is unsupported for ROTOR_BATH_DYNAMICS");
    }
    reject("explicit-inflow", with_options(configuration, " COAR_INFLOW = \"conditional\"\n"),
           "expected token of type KEYWORD but got 'COAR_INFLOW'");
    reject("explicit-stride", with_options(configuration, " COAR_LAG_STRIDE = 5\n"),
           "expected token of type KEYWORD but got 'COAR_LAG_STRIDE'");
    auto rigid_config = free_config;
    substitute(rigid_config, "MONOMER_TYPE = LINEAR_MOLECULE_REQ_INTEGER",
               "MONOMER_TYPE = LINEAR_MOLECULE");
    reject("classical-rotor", rigid_config, "requires LINEAR_MOLECULE_REQ_INTEGER and ATOM");
    reject("mpi", configuration, "requires one trajectory and one MPI rank", 2);
    substitute(free_config, "MAXTRAJECTORYLENGTH = 42", "MAXTRAJECTORYLENGTH = 1");
    reject("short-history", free_config, "MAXTRAJECTORYLENGTH >= 2");
    substitute(configuration, "TOTAL_TRAJECTORIES = 1", "TOTAL_TRAJECTORIES = 2");
    reject("multiple-trajectories", configuration, "requires one trajectory and one MPI rank");
    return 0;
}
