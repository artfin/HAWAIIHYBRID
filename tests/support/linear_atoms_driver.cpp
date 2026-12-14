#include "regression.hpp"

#include <cmath>
#include <iterator>

using namespace regression;

/** @brief Check the rotor-bath correlation and the shared CF file format through the driver. */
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
    // Keep the fixed-J regression independent of the production history budget.
    std::string configuration = R"conf(&INPUT
 PROJECT_NAME = "run_coar_rotor_bath"
 CALCULATION_TYPE = ROTOR_BATH_DYNAMICS
 TEMPERATURE = 297.0
 PRESSURE = 748.0
 SO_POTENTIAL = "GENERATE:ZERO"
 SO_DIPOLE = "build/perm_dipole_coar.so"
 R0 = 40.0
 TOTAL_TRAJECTORIES = 1
 CVODE_TOLERANCE = 1e-8
 SAMPLING_TIME = 200.0
 MAXTRAJECTORYLENGTH = 30001
 CF_FILENAME = "rotor-bath.cf"
&END

&MONOMER
 MONOMER_TYPE = LINEAR_MOLECULE_REQ_INTEGER
 MASS = 51031.60750791766
 II = {57079.668371, 57079.668371, 0.0}
 DJ = 6.12109e-6
 INITIAL_J = 1.0
 TORQUE_CACHE_LEN = 3
 TORQUE_LIMIT = 5e-7
&END

&MONOMER
 MONOMER_TYPE = ATOM
 MASS = 72846.96804261858
&END
)conf";
    const auto substitute = [](std::string &config, const std::string &before,
                               const std::string &after) {
        const auto pos = config.find(before);
        require(pos != std::string::npos, "Missing ROTOR_BATH_DYNAMICS input setting " + before);
        config.replace(pos, before.size(), after);
    };
    substitute(configuration, "\"build/perm_dipole_coar.so\"",
               "\"" + (root / "build/perm_dipole_coar.so").string() + "\"");
    const auto with_options = [](std::string config, const std::string &options) {
        config.insert(config.find("&INPUT") + 6, "\n" + options);
        return config;
    };
    const auto correlation = [&](const std::string &label, const std::string &config,
                                 int ranks = 1) {
        const auto dir = work / label;
        fs::create_directory(dir);
        write(dir / "input.conf", config);
        require(mpi(root, dir, ranks) == 0, "Rotor-bath correlation failed: " + label);
        const auto output = dir / "run_coar_rotor_bath";
        for (const auto &file : fs::directory_iterator(output)) {
            if (file.path().filename() == "rotor-bath-blocks.bin") continue;
            require(file.path().extension() != ".bin" && file.path().extension() != ".json",
                    "Found a raw rotor-bath trace or trace metadata");
        }
        return data(output / "rotor-bath.cf");
    };
    const auto journal_for = [&](const std::string &label) {
        return read(work / label / "run_coar_rotor_bath/hawaii.log");
    };

    std::string free_config = configuration;
    substitute(free_config, "MAXTRAJECTORYLENGTH = 30001", "MAXTRAJECTORYLENGTH = 36");
    substitute(free_config, "PRESSURE = 748.0", "PRESSURE = 0.0");
    substitute(free_config, "DJ = 6.12109e-6", "DJ = 0.0");
    const auto free_correlation =
        correlation("free", with_options(free_config, " PAIR_REDUCED_MASS = 30009.207522540324\n"));
    require(free_correlation.count == 1. && free_correlation.rows.size() == 19,
            "Free-rotor correlation has the wrong history count or lag grid");
    for (size_t i = 0; i < free_correlation.rows.size(); ++i) {
        const auto &[lag, value] = free_correlation.rows[i];
        require(lag == i * 200., "Free-rotor lag grid differs from SAMPLING_TIME");
        require(std::abs(value - std::cos(lag / 57079.668371)) < 6e-11,
                "Dipole autocorrelation disagrees with free rotation");
    }
    require(
        journal_for("free").find("mode=free_rotation burn_in=0 time_au=0 retained=36 origins=18") !=
            std::string::npos,
        "The zero-pressure rotor must retain the full grid and use common origins");
    const auto idle = correlation("mpi-idle", free_config, 3);
    require(idle.count == 1. && idle.rows == free_correlation.rows &&
                journal_for("mpi-idle").find("ITERATION 1/1: Rotor-bath history (rank 0)") !=
                    std::string::npos,
            "Idle ranks must not duplicate or alter the sole rotor-bath history");

    // Observe the sampled dipole projections so each history's zero-lag weight is known.
    auto projected = free_config;
    substitute(projected, "TOTAL_TRAJECTORIES = 1", "TOTAL_TRAJECTORIES = 3");
    substitute(projected, (root / "build/perm_dipole_coar.so").string(),
               (root / "build/test-support/rotor-bath-projection.so").string());
    require(setenv("HAWAII_SEED", "4294967295", 1) == 0, "Cannot set MPI pooling seed");
    const auto pooled = correlation("mpi-pooling", projected, 2);
    require(setenv("HAWAII_SEED", "927101", 1) == 0, "Cannot restore rotor-bath test seed");
    const auto pool_journal = journal_for("mpi-pooling");
    const auto first = pool_journal.find("ITERATION 1/3: Rotor-bath history (rank 0)");
    const auto second = pool_journal.find("ITERATION 2/3: Rotor-bath history (rank 1)");
    const auto third = pool_journal.find("ITERATION 3/3: Rotor-bath history (rank 0)");
    require(first < second && second < third && third != std::string::npos &&
                pool_journal.find("  MPI rank seeds\n    Rank 0 = 4294967295\n"
                                  "    Rank 1 = 104729\n") != std::string::npos,
            "MPI mini-MD did not preserve global iteration order and distinct seeds");
    require(pooled.count == 3. && pooled.rows.size() == free_correlation.rows.size(),
            "The MPI correlation must count the histories across all ranks");
    const auto first_checkpoint = pool_journal.find("Checkpoint 1/3 saved\n");
    const auto second_checkpoint = pool_journal.find("Checkpoint 2/3 saved\n");
    const auto last_checkpoint = pool_journal.find("Checkpoint 3/3 saved\n");
    require(first < first_checkpoint && first_checkpoint < second && second < second_checkpoint &&
                second_checkpoint < third && third < last_checkpoint &&
                last_checkpoint != std::string::npos,
            "Each MPI history must publish its checkpoint before the next iteration report");
    const auto pool_output = work / "mpi-pooling/run_coar_rotor_bath";
    for (const auto *name : {"rotor-bath.cf", "rotor-bath-blocks.bin", "ar-count.dat", "energy.dat",
                             "momentum.dat", "ar-active-hist.dat", "ar-inside-hist.dat"}) {
        require(fs::equivalent(pool_output / name, pool_output / "rotor-bath-checkpoint" / name),
                "Mini-MD checkpoint members must share the same published snapshot");
    }
    constexpr size_t samples_per_history = 36;
    const size_t origins = samples_per_history - pooled.rows.size() + 1;
    std::vector<double> expected_sums(pooled.rows.size(), 0.);
    std::array<double, 2> zero_lag{};
    for (size_t rank = 0; rank < 2; ++rank) {
        const auto sample_file =
            work / "mpi-pooling" / ("rotor-projection-rank-" + std::to_string(rank) + ".dat");
        std::istringstream sample_stream(read(sample_file));
        const std::vector<double> samples{std::istream_iterator<double>(sample_stream), {}};
        const size_t assigned = rank == 0 ? 2 : 1;
        require(samples.size() == assigned * samples_per_history,
                "MPI rotor-bath history remainder was distributed incorrectly");
        for (size_t start = 0; start < samples.size(); start += samples_per_history) {
            for (size_t origin = start; origin < start + origins; ++origin) {
                zero_lag[rank] += samples[origin] * samples[origin];
                for (size_t lag = 0; lag < pooled.rows.size(); ++lag) {
                    expected_sums[lag] += samples[origin] * samples[origin + lag];
                }
            }
        }
    }
    require(std::abs(zero_lag[0] / 2. - zero_lag[1]) > 1e-6,
            "The projection fixture must give unequal zero-lag power per history on the ranks");
    for (size_t lag = 0; lag < pooled.rows.size(); ++lag) {
        require(pooled.rows[lag][0] == lag * 200. &&
                    std::abs(pooled.rows[lag][1] - expected_sums[lag] / expected_sums[0]) < 6e-11,
                "The MPI correlation disagrees with the pooled raw dipole sums");
    }

    const auto unavailable_output = work / "mpi-unavailable-output";
    fs::create_directory(unavailable_output);
    auto failed_config = free_config;
    substitute(failed_config, "TOTAL_TRAJECTORIES = 1", "TOTAL_TRAJECTORIES = 2");
    substitute(failed_config, "CF_FILENAME = \"rotor-bath.cf\"",
               "CF_FILENAME = \"missing/rotor-bath.cf\"");
    write(unavailable_output / "input.conf", failed_config);
    require(mpi(root, unavailable_output, 2) != 0 &&
                journal_for("mpi-unavailable-output")
                        .find("Cannot publish Mini-MD checkpoint output") != std::string::npos &&
                !fs::exists(unavailable_output / "run_coar_rotor_bath/rotor-bath-checkpoint") &&
                !fs::exists(unavailable_output / "run_coar_rotor_bath/missing/rotor-bath.cf"),
            "The driver must reject an unavailable checkpoint destination");

    const auto thermal_starts = [&](const std::string &label) {
        const std::string marker = "# ROTOR_BATH_THERMAL_START atoms=";
        std::vector<std::array<size_t, 2>> starts;
        std::istringstream messages(journal_for(label));
        for (std::string line; std::getline(messages, line);) {
            if (line.compare(0, marker.size(), marker) != 0) continue;
            const auto kappa = line.find(" kappa=", marker.size());
            require(kappa != std::string::npos, "Missing initial thermal angular momentum");
            starts.push_back(
                {std::stoul(line.substr(marker.size())), std::stoul(line.substr(kappa + 7))});
        }
        return starts;
    };
    auto thermal_free = free_config;
    substitute(thermal_free, " INITIAL_J = 1.0\n", "");
    substitute(thermal_free, "TOTAL_TRAJECTORIES = 1", "TOTAL_TRAJECTORIES = 16");
    const auto thermal_free_cf = correlation("thermal-free", thermal_free);
    const auto free_starts = thermal_starts("thermal-free");
    require(free_starts.size() == 16 && thermal_free_cf.count == 16.,
            "Expected a thermal rotor draw for every free history");
    require(std::any_of(free_starts.begin(), free_starts.end(),
                        [&](const auto &start) { return start[1] != free_starts.front()[1]; }),
            "Thermal rotor momenta must vary across histories");
    for (const auto &[lag, value] : thermal_free_cf.rows) {
        double sum = 0.;
        for (const auto &[atoms, kappa] : free_starts) {
            require(atoms == 0, "A zero-pressure bath must start empty");
            sum += std::cos(kappa * lag / 57079.668371);
        }
        require(std::abs(value - sum / free_starts.size()) < 6e-11,
                "Thermal free-rotor correlation disagrees with the sampled angular momenta");
    }

    auto invalid_j = free_config;
    substitute(invalid_j, "INITIAL_J = 1.0", "INITIAL_J = -1.0");
    reject("explicit-negative-initial-j", invalid_j, "integer INITIAL_J >= 1 when specified");

    auto active_config = configuration;
    substitute(active_config, " INITIAL_J = 1.0\n", "");
    reject("missing-initial-radius", active_config, "0 < SAMPLER_RMIN < R0");
    // Exercise three-window confirmation with actual rotational transitions on the Pedersen PES.
    active_config = with_options(active_config, " SAMPLER_RMIN = 3.0\n"
                                                " CF_BURN_IN_TOLERANCE = 1.3\n");
    substitute(active_config, "GENERATE:ZERO", (root / "build/potv_coar_cached.so").string());
    substitute(active_config, "PRESSURE = 748.0", "PRESSURE = 750.0616827041698"); // 1 bar
    substitute(active_config, "MAXTRAJECTORYLENGTH = 30001", "MAXTRAJECTORYLENGTH = 200001");
    require(setenv("HAWAII_SEED", "927105", 1) == 0, "Cannot set active rotor-bath seed");
    const auto active = correlation("active", active_config);
    require(active.count == 1. && active.rows.size() == 100001 &&
                active.rows.front() == std::array<double, 2>{0., 1.} &&
                active.rows.back()[0] == 20000000.,
            "Unexpected active rotor-bath correlation grid or normalization");
    const auto log = read(work / "active/run.log");
    const auto journal = journal_for("active");
    for (const auto *report : {&log, &journal}) {
        require(report->find("  PRESSURE = 750.061682704 Torr\n") != std::string::npos,
                "Expected the rotor-bath pressure in Torr");
        require(report->find("Run provenance\n") == std::string::npos &&
                    report->find("  Correlation output = ") == std::string::npos,
                "Rotor-bath reported a redundant provenance block");
        require(report->find("HAWAII HYBRID v0.1, commit ") != std::string::npos &&
                    report->find("Generator seed is set to 927105\n") != std::string::npos &&
                    report->find("Loaded configuration file: ") != std::string::npos &&
                    report->find("Loading potential from shared library: ") != std::string::npos &&
                    report->find("Loading dipole from shared library: ") != std::string::npos &&
                    report->find("Correlation written to ") != std::string::npos,
                "Rotor-bath startup or completion lost the commit, seed or paths");
        require(report->find("sha256=") == std::string::npos &&
                    report->find("SHA-256") == std::string::npos,
                "Rotor-bath provenance still contains a checksum");
        const auto iteration = report->find("ITERATION 1/1: Rotor-bath history");
        const auto elapsed = report->find("  Iteration wall time: ", iteration);
        const auto total = report->find("  Total wall time: ", elapsed);
        require(iteration < elapsed && elapsed < total && total != std::string::npos,
                "Expected a timed progress report for the rotor-bath history");
    }
    const std::string window_marker = "# ROTOR_BATH_BURN_IN_WINDOW end_step=";
    const std::string cutoff_marker = "# ROTOR_BATH_BURN_IN mode=automatic burn_in=";
    require(log.find(window_marker) != std::string::npos &&
                log.find(cutoff_marker) != std::string::npos,
            "Rotor-bath window diagnostics must also appear on stdout");
    const auto checking = journal.find("status=checking");
    const auto confirmed = journal.find("status=confirmed", checking);
    const auto window = journal.rfind(window_marker, confirmed);
    const auto cutoff = journal.find(cutoff_marker, confirmed);
    require(checking < confirmed && window != std::string::npos && confirmed < cutoff &&
                cutoff != std::string::npos && thermal_starts("active").size() == 1,
            "Expected the positive-pressure thermal history to confirm an automatic cutoff");
    const auto confirmed_at = std::stoull(journal.substr(window + window_marker.size()));
    const auto retained_from = std::stoull(journal.substr(cutoff + cutoff_marker.size()));
    require(retained_from == confirmed_at + 1,
            "Production sampling must start at the grid point after confirmation");
    const auto diagnostics_dir = work / "active/run_coar_rotor_bath";
    for (const auto name : {"ar-count.dat", "energy.dat", "momentum.dat"}) {
        std::istringstream stream(read(diagnostics_dir / name));
        size_t node = 0;
        for (std::string row; std::getline(stream, row);) {
            if (row.empty() || row.front() == '#') continue;
            std::istringstream values(row);
            double time;
            size_t histories;
            require(static_cast<bool>(values >> time >> histories) && time == 200. * node &&
                        histories == 1,
                    "Rotor-bath diagnostics did not use the full dipole sampling grid");
            ++node;
        }
        require(node == 200001, "Missing rotor-bath diagnostic time nodes");
    }
    const auto expected_count = "# count = " + std::to_string(200001 - retained_from) + "\n";
    for (const auto name : {"ar-active-hist.dat", "ar-inside-hist.dat"}) {
        require(read(diagnostics_dir / name).find(expected_count) != std::string::npos,
                "Rotor-bath population histogram did not exclude burn-in");
    }
    const auto peak = journal.find(" peak=");
    require(peak != std::string::npos && std::stoul(journal.substr(peak + 6)) >= 2,
            "Expected simultaneous interaction with multiple atoms");
    require(journal.find("# STATIONARY_RESERVOIR conditional=1") != std::string::npos &&
                journal.find("# STATIONARY_ENERGY ") != std::string::npos &&
                log.find("# STATIONARY_RESERVOIR") == std::string::npos &&
                log.find("# STATIONARY_ENERGY") == std::string::npos &&
                log.find("# ROTOR_BATH_HISTORY") == std::string::npos,
            "Expected detailed reservoir and energy records only in the journal");

    const auto processing = work / "processing";
    fs::create_directory(processing);
    write(processing / "input.conf",
          "&INPUT\n CALCULATION_TYPE = PROCESSING\n PROJECT_NAME = \"checked\"\n&END\n"
          "&PROCESSING\n READ_CF(\"../active/run_coar_rotor_bath/rotor-bath.cf\")\n"
          " WRITE_CF(\"roundtrip.cf\")\n&END\n");
    require(mpi(root, processing, 1) == 0, "READ_CF rejected the rotor-bath output");
    const auto roundtrip = data(processing / "checked/roundtrip.cf");
    require(roundtrip.count == active.count && roundtrip.rows == active.rows,
            "The standard CF reader and writer changed the rotor-bath result");
    write(processing / "input.conf",
          "&INPUT\n CALCULATION_TYPE = PROCESSING\n PROJECT_NAME = \"checked\"\n&END\n"
          "&PROCESSING\n SPECTRUM_FREQUENCY_MAX = 160.0\n"
          " ROTOR_BATH_SPECTRUM(\"../thermal-free/run_coar_rotor_bath/rotor-bath-blocks.bin\", "
          "\"spectrum.dat\", \"widths.dat\", 0)\n"
          " ROTOR_BATH_SPECTRUM(\"../thermal-free/run_coar_rotor_bath/rotor-bath.cf\", "
          "\"pooled-spectrum.dat\", \"pooled-widths.dat\", 0)\n&END\n");
    require(mpi(root, processing, 1) == 0, "Native processing rejected rotor-bath files");
    const auto first_spectrum_row = [&](const char *name) {
        std::istringstream file(read(processing / "checked" / name));
        std::string row;
        do {
            require(static_cast<bool>(std::getline(file, row)), "Missing rotor-bath spectrum");
        } while (row.empty() || row.front() == '#');
        std::istringstream fields(row);
        double wavenumber, density;
        std::string error;
        require(static_cast<bool>(fields >> wavenumber >> density >> error) && wavenumber == 0.,
                "Unexpected initial rotor-bath spectrum row");
        return std::array<double, 2>{density, std::stod(error)};
    };
    const auto grouped_spectrum = first_spectrum_row("spectrum.dat");
    const auto pooled_spectrum = first_spectrum_row("pooled-spectrum.dat");
    require(
        std::abs(grouped_spectrum[0] - pooled_spectrum[0]) < 1e-10 && grouped_spectrum[1] > 0. &&
            std::isnan(pooled_spectrum[1]),
        "The driver must derive spectral errors from the groups and preserve the pooled result");

    auto trapped_config = configuration;
    substitute(trapped_config, "MAXTRAJECTORYLENGTH = 30001", "MAXTRAJECTORYLENGTH = 124001");
    const auto trapped = work / "trapped-rotation";
    fs::create_directory(trapped);
    write(trapped / "input.conf", trapped_config);
    require(mpi(root, trapped, 1) != 0, "An unrelaxed finite-pressure rotor produced a CF");
    const auto trapped_log = read(trapped / "run.log");
    require(journal_for("trapped-rotation").find("status=few_transitions") != std::string::npos &&
                trapped_log.find("burn-in unresolved") != std::string::npos &&
                !fs::exists(trapped / "run_coar_rotor_bath/rotor-bath.cf"),
            "The automatic cutoff must report an unconfirmed bath and leave CF unpublished");

    for (const std::string mode :
         {"joint", "serial_delay", "stationary", "stationary_lab", "stationary_conditional",
          "two_entries", "two_entries_stratified"}) {
        reject(mode, with_options(configuration, " COAR_MODE = \"" + mode + "\"\n"),
               "COAR_MODE is unsupported for ROTOR_BATH_DYNAMICS");
    }
    reject("explicit-inflow", with_options(configuration, " COAR_INFLOW = \"conditional\"\n"),
           "expected token of type KEYWORD but got 'COAR_INFLOW'");
    reject("explicit-stride", with_options(configuration, " CF_SAMPLE_STRIDE = 5\n"),
           "expected token of type KEYWORD but got 'CF_SAMPLE_STRIDE'");
    reject("coar-escape-radius", with_options(configuration, " COAR_ESCAPE_RADIUS = 60.0\n"),
           "ROTOR_BATH_DYNAMICS uses R0 for entry and exit");
    reject("nmz-escape-radius", with_options(configuration, " NMZ_ESCAPE_RADIUS = 60.0\n"),
           "NMZ_ESCAPE_RADIUS is unsupported for ROTOR_BATH_DYNAMICS");
    reject("obsolete-pressure", with_options(configuration, " PRESSURE_BAR = 1.0\n"),
           "expected token of type KEYWORD but got 'PRESSURE_BAR'");
    reject("obsolete-coar-seed", with_options(configuration, " COAR_SEED = 927105\n"),
           "expected token of type KEYWORD but got 'COAR_SEED'");
    auto missing_pressure = free_config;
    substitute(missing_pressure, " PRESSURE = 0.0\n", "");
    reject("missing-pressure", missing_pressure, "requires finite nonnegative PRESSURE in Torr");
    auto negative_pressure = free_config;
    substitute(negative_pressure, "PRESSURE = 0.0", "PRESSURE = -1.0");
    reject("negative-pressure", negative_pressure, "requires finite nonnegative PRESSURE in Torr");
    reject("inapplicable-pressure",
           "&INPUT\n CALCULATION_TYPE = PROCESSING\n PRESSURE = 1.0\n&END\n",
           "PRESSURE is unsupported for CALCULATION_TYPE = PROCESSING");
    for (const std::string key : {"MOLECULE_MASS", "ATOM_MASS"}) {
        reject("obsolete-" + key, with_options(free_config, " " + key + " = 1.0\n"),
               "expected token of type KEYWORD but got '" + key + "'");
    }
    reject("mass-in-input", with_options(free_config, " MASS = 1.0\n"),
           "keyword 'MASS' cannot be used within &INPUT block");
    reject("inapplicable-mass",
           "&MONOMER\n MONOMER_TYPE = ATOM\n MASS = 1.0\n&END\n"
           "&INPUT\n CALCULATION_TYPE = PROCESSING\n&END\n",
           "MASS in &MONOMER is unsupported for CALCULATION_TYPE = PROCESSING");
    auto missing_rotor_mass = free_config;
    substitute(missing_rotor_mass, " MASS = 51031.60750791766\n", "");
    reject("missing-rotor-mass", missing_rotor_mass, "requires MASS in the first &MONOMER block");
    auto missing_atom_mass = free_config;
    substitute(missing_atom_mass, " MASS = 72846.96804261858\n", "");
    reject("missing-atom-mass", missing_atom_mass, "requires MASS in the second &MONOMER block");
    auto zero_mass = free_config;
    substitute(zero_mass, "MASS = 72846.96804261858", "MASS = 0.0");
    reject("zero-mass", zero_mass, "MASS in &MONOMER must be finite and positive");
    reject("inconsistent-reduced-mass", with_options(free_config, " PAIR_REDUCED_MASS = 1.0\n"),
           "PAIR_REDUCED_MASS disagrees with the MASS values in &MONOMER");
    auto rigid_config = free_config;
    substitute(rigid_config, "MONOMER_TYPE = LINEAR_MOLECULE_REQ_INTEGER",
               "MONOMER_TYPE = LINEAR_MOLECULE");
    reject("classical-rotor", rigid_config, "requires LINEAR_MOLECULE_REQ_INTEGER and ATOM");
    auto invalid = free_config;
    substitute(invalid, "MAXTRAJECTORYLENGTH = 36", "MAXTRAJECTORYLENGTH = 1");
    reject("short-history", invalid, "MAXTRAJECTORYLENGTH >= 2");
    reject("obsolete-burn-in-setting", with_options(free_config, " CF_BURN_IN_SAMPLES = 6\n"),
           "expected token of type KEYWORD but got 'CF_BURN_IN_SAMPLES'");
    reject("obsolete-lag-setting", with_options(free_config, " CF_MAX_LAG_STEPS = 24\n"),
           "expected token of type KEYWORD but got 'CF_MAX_LAG_STEPS'");
    return 0;
}
