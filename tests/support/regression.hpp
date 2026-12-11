#pragma once

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>

namespace regression {
namespace fs = std::filesystem;

inline void require(bool ok, const std::string &message) {
    if (!ok) throw std::runtime_error(message);
}

inline std::string read(const fs::path &path) {
    std::ifstream in(path);
    require(bool(in), "Cannot read " + path.string());
    return {std::istreambuf_iterator<char>(in), {}};
}

inline void write(const fs::path &path, const std::string &text) {
    std::ofstream out(path);
    out << text;
    require(bool(out), "Cannot write " + path.string());
}

inline fs::path workspace(const char *name) {
    auto base = fs::temp_directory_path() / (std::string("hawaii-") + name + "-XXXXXX");
    std::string path = base.string();
    require(mkdtemp(path.data()) != nullptr, "mkdtemp failed");
    require(path.find_first_of("\"\n") == std::string::npos, "Unsupported quote/newline in work path");
    printf("Regression artifacts: %s\n", path.c_str());
    fflush(stdout);
    return path;
}

// Each command owns a process group, including all MPI ranks. A timeout is a
// harness failure, never an acceptable nonzero status for a negative test.
inline int process(const std::vector<std::string> &args, const fs::path &cwd,
                   const fs::path &log, int seconds = 60, bool merge_stderr = true) {
    fflush(nullptr);
    pid_t pid = fork();
    require(pid >= 0, "fork failed");
    if (pid == 0) {
        if (setsid() < 0 || chdir(cwd.c_str()) < 0) _exit(125);
        int fd = open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
        if (fd < 0 || dup2(fd, 1) < 0 || (merge_stderr && dup2(fd, 2) < 0)) _exit(125);
        close(fd);
        std::vector<char *> argv;
        for (const auto &arg : args) argv.push_back(const_cast<char *>(arg.c_str()));
        argv.push_back(nullptr);
        execvp(argv[0], argv.data());
        perror("execvp");
        _exit(127);
    }

    auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(seconds);
    int status = 0;
    for (;;) {
        pid_t result = waitpid(pid, &status, WNOHANG);
        if (result == pid) break;
        if (result < 0 && errno != EINTR) throw std::runtime_error("waitpid failed");
        if (std::chrono::steady_clock::now() >= deadline) {
            kill(-pid, SIGTERM);
            usleep(100000);
            kill(-pid, SIGKILL);
            while (waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
            throw std::runtime_error("Timeout; see " + log.string());
        }
        usleep(10000);
    }
    return WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status);
}

inline std::vector<std::string> mpi_command(const fs::path &root, int ranks,
                                            const std::vector<std::string> &driver_arguments) {
    require(root.string().find_first_of("\"\n") == std::string::npos,
            "Unsupported quote/newline in configuration path");
    const char *launcher = getenv("HAWAII_TEST_MPI");
    std::vector<std::string> command = {launcher ? launcher : "mpirun", "--oversubscribe", "-np",
                                        std::to_string(ranks), (root / "driver.exe").string()};
    command.insert(command.end(), driver_arguments.begin(), driver_arguments.end());
    return command;
}

inline int mpi(const fs::path &root, const fs::path &dir, int ranks) {
    return process(mpi_command(root, ranks, {(dir / "input.conf").string()}), dir, dir / "run.log");
}

using Rows = std::vector<std::array<double, 2>>;
struct Data {
    Rows rows;
    double count = -1;
    int headers = 0;
};

inline Data data(const fs::path &path, const std::string &prefix = "# AVERAGE OVER ") {
    std::istringstream input(read(path));
    std::string line;
    Data result;
    while (std::getline(input, line)) {
        if (line.compare(0, prefix.size(), prefix) == 0) {
            std::istringstream header(line.substr(prefix.size()));
            std::string suffix;
            require(bool(header >> result.count) && std::isfinite(result.count),
                    "Invalid count header: " + path.string());
            if (prefix == "# AVERAGE OVER ") {
                require(bool(header >> suffix) && suffix == "TRAJECTORIES",
                        "Invalid trajectory count header: " + path.string());
            }
            require(!(header >> suffix), "Trailing count header data: " + path.string());
            ++result.headers;
        }
        if (line.empty() || line[0] == '#') continue;
        std::istringstream row(line);
        double x, y;
        std::string extra;
        if (!(row >> x)) {
            require(row.eof(), "Malformed row: " + path.string());
            continue;
        }
        require(bool(row >> y) && !(row >> extra) && std::isfinite(x) && std::isfinite(y),
                "Invalid row: " + path.string());
        result.rows.push_back({x, y});
    }
    return result;
}

inline std::string lower(std::string text) {
    for (auto &c : text) c = std::tolower(static_cast<unsigned char>(c));
    return text;
}

inline void compare(const Rows &left, const Rows &right, double factor,
                    const std::string &name) {
    require(left.size() == right.size(), name + ": dimensions differ");
    double scale = 0, error = 0;
    for (size_t i = 0; i < left.size(); ++i) {
        require(left[i][0] == right[i][0], name + ": grids differ");
        scale = std::max(scale, std::abs(factor * left[i][1]));
        error = std::max(error, std::abs(factor * left[i][1] - right[i][1]));
    }
    require(scale > 0 && error <= 1e-9 * scale, name + ": spectrum relation failed");
}
} // namespace regression
