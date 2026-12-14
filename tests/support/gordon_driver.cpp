#include "regression.hpp"

using namespace regression;

namespace {

/** @brief Check the globally merged count and normalized Gordon histogram masses. */
void check_histogram(const fs::path &path, size_t count) {
    const auto histogram = data(path, "# count = ");
    require(histogram.headers == 1 && histogram.count == count,
            "Incorrect Gordon histogram count: " + path.string());
    double mass = 0.;
    for (const auto &bin : histogram.rows) {
        mass += bin[1];
    }
    require(std::abs(mass - (count > 0)) < 1e-5,
            "Incorrect Gordon histogram normalization: " + path.string());
}

/** @brief Locate a single report entry in the expected order. */
size_t check_entry(const std::string &report, const std::string &label, size_t after) {
    const size_t position = report.find(label);
    require(position != std::string::npos && position >= after &&
                report.find(label, position + label.size()) == std::string::npos,
            "Missing, repeated or misplaced Gordon report entry: " + label);
    return position;
}

/** @brief Check that a wall-time report entry follows the result and uses seconds. */
size_t check_wall_time(const std::string &block, const std::string &label, size_t after) {
    const size_t position = check_entry(block, label, after);
    const size_t end = block.find('\n', position);
    require(end != std::string::npos && end >= position + label.size() + 2 &&
                block.compare(end - 2, 2, " s") == 0,
            "Missing seconds unit in Gordon report entry: " + label);
    return position;
}

/** @brief Check that each announced line has a result, a sample count and a duration. */
void check_report(const std::string &report, bool short_horizon) {
    require(report.find("Treating the monomers as") == std::string::npos,
            "Gordon reports an inapplicable pair symmetry factor");
    const size_t title = check_entry(report, "Flux-based calculation", 0);
    const size_t type = report.find("CALCULATION_TYPE = FLUX", title);
    const size_t observable = report.find("OBSERVABLE = GORDON_LINEWIDTHS", type);
    require(type != std::string::npos && observable != std::string::npos,
            "Missing calculation type or observable in the flux-based setup report");

    const size_t first = check_entry(report, "ITERATION 1/2: R(0)", observable);
    const std::string second_heading = "ITERATION 2/2: R(1)";
    size_t next = report.size();
    if (short_horizon) {
        require(report.find(second_heading) == std::string::npos,
                "Gordon continued to a second line after an unconstrained result");
    } else {
        next = check_entry(report, second_heading, first);
    }

    const size_t completed = short_horizon ? 1 : 2;
    for (size_t line = 0; line < completed; ++line) {
        const size_t start = line == 0 ? first : next;
        const size_t end = line == 0 ? next : report.size();
        const auto block = report.substr(start, end - start);
        const size_t contributions = check_entry(block, "  Contributions: 7 ", 0);
        size_t result;
        if (short_horizon) {
            check_entry(block,
                        "  Contributions: 7 (resolved 0, timeouts 7, solver failures 0, "
                        "phase unresolved 0)",
                        contributions);
            const size_t failure =
                check_entry(block, "no constrained optical weights", contributions);
            result = check_entry(block, "  HWHM bounds:", failure);
            require(block.find("Checkpoint") == std::string::npos,
                    "An unconstrained line reported a saved checkpoint");
        } else {
            const size_t width = check_entry(block, "  HWHM:", contributions);
            result =
                check_entry(block, "  Checkpoint " + std::to_string(line + 1) + "/2 saved", width);
        }
        const size_t elapsed = check_wall_time(block, "  Iteration wall time: ", result);
        check_wall_time(block, "  Total wall time: ", elapsed);
    }
}

} // namespace

/** @brief Exercise Gordon publication and MPI accounting with short driver runs. */
extern "C" int test_gordon_driver(int, char **) {
    const auto root = fs::current_path(), work = workspace("gordon-driver");
    require(setenv("HAWAII_SEED", "20261212", 1) == 0, "Cannot set Gordon test seed");
    const auto run = [&](const fs::path &driver_root, const fs::path &dir, const std::string &pes,
                         const std::string &output, bool short_horizon, int ranks) {
        fs::create_directory(dir);
        const auto input = dir / "input.conf";
        const std::string time_grid =
            short_horizon ? " MAXTRAJECTORYLENGTH = 2\n SAMPLING_TIME = 1.0\n"
                          : " MAXTRAJECTORYLENGTH = 25001\n SAMPLING_TIME = 200.0\n";
        write(input, "&INPUT\n PROJECT_NAME = \"output\"\n OUTPUT_FILENAME = \"" + output +
                         "\"\n CALCULATION_TYPE = FLUX\n OBSERVABLE = GORDON_LINEWIDTHS\n"
                         " PAIR_REDUCED_MASS = 30009.207522540324\n SO_POTENTIAL = \"" +
                         pes +
                         "\"\n TEMPERATURE = 297.0\n PRESSURE = 380.0\n TOTAL_TRAJECTORIES = 7\n"
                         " R0 = 28.3458918694\n IMPACT_PARAMETER_MAX = 22.6767134955\n"
                         " CVODE_TOLERANCE = 1.0e-11\n" +
                         time_grid +
                         "&END\n&MONOMER\n MONOMER_TYPE = LINEAR_MOLECULE\n"
                         " II = {57079.668371, 57079.668371, 0.0}\n J_MIN = 0\n J_MAX = 1\n"
                         " JINI_HISTOGRAM_FILENAME = \"initial.dat\"\n"
                         " JFIN_HISTOGRAM_FILENAME = \"final.dat\"\n"
                         " JINI_HISTOGRAM_MAX = 0.8\n JFIN_HISTOGRAM_MAX = 0.8\n"
                         "&END\n&MONOMER\n MONOMER_TYPE = ATOM\n&END\n");
        return process(mpi_command(driver_root, ranks, {"-quiet", input.string()}), dir,
                       dir / "run.out");
    };
    const std::string zero = "GENERATE:ZERO";
    const std::string isotropic = (root / "build/h2ar-isotropic/hawaii_pes.so").string();
    const auto check_widths = [&](const fs::path &dir, const std::string &pes) {
        require(run(root, dir, pes, "linewidths", false, 2) == 0,
                "Gordon calculation failed: " + (dir / "run.out").string());
        const auto journal = read(dir / "output/hawaii.log");
        const auto out = read(dir / "run.out");
        check_report(out, false);
        check_report(journal, false);
        const auto configuration = read(dir / "input.conf");
        require(journal.find(configuration) == std::string::npos &&
                    out.find(configuration) == std::string::npos,
                "Quiet mode must suppress the full configuration in both streams");
        require(journal.find("SHA-256") == std::string::npos &&
                    out.find("SHA-256") == std::string::npos,
                "Gordon printed a fingerprint");
        require(journal.find("Run provenance\n") == std::string::npos &&
                    out.find("Run provenance\n") == std::string::npos,
                "Gordon reported a redundant provenance block");
        for (const auto *report : {&journal, &out}) {
            require(report->find("HAWAII HYBRID v0.1, commit ") != std::string::npos &&
                        report->find("Loaded configuration file: ") != std::string::npos &&
                        report->find("MPI rank seeds") != std::string::npos,
                    "The quiet Gordon report lost the commit, configuration path or MPI seeds");
        }
        check_histogram(dir / "output/initial.dat", 14);
        check_histogram(dir / "output/final.dat", 14);
        require(!fs::exists(dir / "output/jini.dat.2") && !fs::exists(dir / "output/jfin.dat.2"),
                "Gordon reported angular momentum histograms for the atom");
        const auto output = dir / "output";
        const auto checkpoint = output / "gordon-checkpoint";
        const auto linewidths = output / "linewidths";
        require(fs::equivalent(linewidths, checkpoint / "linewidths") &&
                    fs::equivalent(output / "initial.dat", checkpoint / "jini.dat.1") &&
                    fs::equivalent(output / "final.dat", checkpoint / "jfin.dat.1"),
                "Gordon result aliases refer to different snapshots");
        const auto table = read(linewidths);
        const std::string header = "# Gordon linewidths at T = 297 K, buffer pressure = 380 Torr\n"
                                   "# J_lower  HWHM (cm^-1)\n";
        require(table.compare(0, header.size(), header) == 0 &&
                    table.find('#', header.size()) == std::string::npos,
                "Expected a Gordon header identifying the columns and gas conditions");
        const auto widths = data(linewidths);
        require(widths.rows.size() == 2, "Expected a two-column Gordon linewidth table");
        for (size_t j = 0; j < widths.rows.size(); ++j) {
            const auto [line, width] = widths.rows[j];
            require(line == j && width >= 0. && width < 1e-7,
                    "Expected the Gordon linewidth to vanish for an isotropic PES");
        }
        return table;
    };
    const auto good = work / "zero";
    const auto previous = check_widths(good, zero);
    const auto valid_configuration = read(good / "input.conf");
    const auto previous_initial = read(good / "output/initial.dat");
    const auto previous_final = read(good / "output/final.dat");
    const auto previous_snapshot = fs::read_symlink(good / "output/gordon-checkpoint");
    check_widths(work / "isotropic", isotropic);

    const auto check_timeout = [&](const fs::path &dir) {
        require(run(root, dir, zero, "linewidths", true, 2) != 0,
                "A Gordon calculation with only timeouts unexpectedly succeeded");
        check_report(read(dir / "run.out"), true);
        check_report(read(dir / "output/hawaii.log"), true);
        for (const auto &entry : fs::directory_iterator(dir / "output")) {
            require(entry.path().filename().string().find(".tmp.") == std::string::npos,
                    "The failed Gordon run retained a temporary output");
        }
    };
    const auto fresh_failure = work / "timeouts";
    check_timeout(fresh_failure);
    for (const auto *name : {"linewidths", "initial.dat", "final.dat", "gordon-checkpoint"}) {
        require(!fs::exists(fresh_failure / "output" / name),
                "An unconstrained first line published part of a Gordon checkpoint");
    }
    check_timeout(good);
    require(read(good / "output/linewidths") == previous &&
                read(good / "output/initial.dat") == previous_initial &&
                read(good / "output/final.dat") == previous_final &&
                fs::read_symlink(good / "output/gordon-checkpoint") == previous_snapshot,
            "An unconstrained first line replaced a previously published checkpoint");

    const auto partial = work / "partial";
    fs::create_directory(partial);
    auto partial_configuration = valid_configuration;
    const std::string full_grid = " MAXTRAJECTORYLENGTH = 25001\n SAMPLING_TIME = 200.0\n";
    const auto grid = partial_configuration.find(full_grid);
    require(grid != std::string::npos, "Missing Gordon time grid in checkpoint fixture");
    // At this seed two free encounters for R(0) leave before 103000 a.u.
    // Every encounter of R(1) needs more than 106000 a.u.
    partial_configuration.replace(grid, full_grid.size(),
                                  " MAXTRAJECTORYLENGTH = 2\n SAMPLING_TIME = 103000.0\n");
    const auto partial_path = partial / "input.conf";
    write(partial_path, partial_configuration);
    require(setenv("HAWAII_SEED", "927101", 1) == 0, "Cannot set partial Gordon checkpoint seed");
    const int partial_status = process(mpi_command(root, 2, {"-quiet", partial_path.string()}),
                                       partial, partial / "run.out");
    require(setenv("HAWAII_SEED", "20261212", 1) == 0, "Cannot restore Gordon test seed");
    const auto partial_report = read(partial / "run.out");
    const auto saved = partial_report.find("Checkpoint 1/2 saved");
    const auto next_line = partial_report.find("ITERATION 2/2: R(1)");
    const auto rejected = partial_report.find("Gordon R(1) has no constrained optical weights");
    require(partial_status != 0 && saved < next_line && next_line < rejected &&
                rejected != std::string::npos &&
                partial_report.find("Checkpoint 2/2 saved") == std::string::npos,
            "The second line must leave the first Gordon checkpoint published");
    const auto partial_output = partial / "output";
    const auto partial_table = data(partial_output / "linewidths");
    require(partial_table.rows.size() == 1 && partial_table.rows[0][0] == 0,
            "The partial checkpoint must hold exactly the first linewidth");
    check_histogram(partial_output / "initial.dat", 7);
    check_histogram(partial_output / "final.dat", 2);

    const auto reject_option = [&](const char *name, const char *before, const char *option,
                                   const char *message) {
        const auto dir = work / name;
        fs::create_directory(dir);
        auto configuration = valid_configuration;
        const auto position = configuration.find(before);
        require(position != std::string::npos, "Missing Gordon input insertion point");
        configuration.insert(position, option);
        const auto path = dir / "input.conf";
        write(path, configuration);
        require(process(mpi_command(root, 1, {"-quiet", path.string()}), dir, dir / "run.out") !=
                        0 &&
                    read(dir / "run.out").find(message) != std::string::npos,
                "The Gordon driver accepted an unsupported keyword");
    };
    reject_option("burn-in", " R0 = ", " CF_BURN_IN_TOLERANCE = 0.25\n",
                  "CF_BURN_IN_TOLERANCE is unsupported for CALCULATION_TYPE = FLUX");
    reject_option("initial-j", " J_MIN = ", " INITIAL_J = -1.0\n",
                  "GORDON_LINEWIDTHS uses J_MIN and J_MAX. INITIAL_J is unsupported");

    const auto histogram_alias = work / "histogram-alias";
    require(run(root, histogram_alias, zero, "./initial.dat", false, 1) != 0 &&
                read(histogram_alias / "run.out").find("aliases another output") !=
                    std::string::npos &&
                !fs::exists(histogram_alias / "output/initial.dat"),
            "The Gordon driver did not reject a linewidth path shared with a histogram");

    const auto alias = work / "executable-alias";
    fs::create_directory(alias);
    const auto executable = alias / "driver.exe";
    const auto hard_link = alias / "driver-hard-link";
    fs::copy_file(root / "driver.exe", executable);
    fs::create_hard_link(executable, hard_link);
    require(run(alias, alias, zero, hard_link.string(), false, 1) != 0 &&
                read(alias / "run.out").find("aliases the running executable") != std::string::npos,
            "The Gordon driver did not reject an output alias of its running executable");
    require(fs::equivalent(hard_link, executable) && read(executable) == read(root / "driver.exe"),
            "The Gordon driver modified its executable or replaced its hard-link alias");
    return 0;
}
