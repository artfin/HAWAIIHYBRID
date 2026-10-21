#include "translational_components.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <dlfcn.h>
#include <string>
#include <vector>

using Envelope = int (*)(const double *, size_t, double *);

extern "C" int test_h2ar_envelope_abi(int argc, char **argv)
{
    if (argc != 2) return 2;
    const char *names[] = {"01", "21", "23", "45"};
    const double sentinel = 1234567.;
    double worst = 0.;
    using Pes = double (*)(double *);
    using Gradient = void (*)(double *, double *);
    void *pes_handle = dlopen((std::string(argv[1])+"/envelope_pes.so").c_str(), RTLD_NOW | RTLD_LOCAL);
    void *reference_handle = dlopen((std::string(argv[1])+"/hawaii_pes.so").c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!pes_handle || !reference_handle) { std::puts(dlerror()); return 1; }
    auto pes = reinterpret_cast<Pes>(dlsym(pes_handle, "pes_lab"));
    auto gradient = reinterpret_cast<Gradient>(dlsym(pes_handle, "dpes_lab"));
    auto reference_pes = reinterpret_cast<Pes>(dlsym(reference_handle, "pes_lab"));
    auto reference_gradient = reinterpret_cast<Gradient>(dlsym(reference_handle, "dpes_lab"));
    if (!pes || !gradient || !reference_pes || !reference_gradient) return 1;
    for (double r : {4., 6., 12., 20., 40.}) {
        double q[3] = {.2, .7, r}, molecular_q[5] = {.2, .7, r, 1., 2.};
        double guarded[5] = {sentinel, 0., 0., 0., sentinel}, reference[5];
        gradient(q, guarded+1);
        reference_gradient(molecular_q, reference);
        if (guarded[0] != sentinel || guarded[4] != sentinel || pes(q) != reference_pes(molecular_q)) return 1;
        for (size_t k=0; k<3; ++k)
            if (!std::isfinite(guarded[k+1]) || guarded[k+1] != reference[k]) return 1;
    }
    dlclose(pes_handle);
    dlclose(reference_handle);
    for (int component = 0; component < 4; ++component) {
        std::string path = std::string(argv[1]) + "/envelope_" + names[component] + ".so";
        void *handle = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
        if (!handle) { std::puts(dlerror()); return 1; }
        dlerror();
        auto envelope = reinterpret_cast<Envelope>(dlsym(handle, "envelope_lab"));
        const char *error = dlerror();
        if (error) { std::puts(error); return 1; }
        const size_t channels = 2*h2ar_component_L(component) + 1;
        for (double r : {4., 6., 12., 20., 21., 40.}) {
            for (int n = 0; n < 12; ++n) {
                std::array<double, 5> q = {{.31*n, M_PI*n/11., r, .73, 1.21}};
                const auto before = q;
                std::vector<double> output(channels + 2, sentinel), expected(channels);
                if (envelope(q.data(), channels, output.data() + 1) != 0) return 1;
                if (output.front() != sentinel || output.back() != sentinel || q != before) return 1;
                h2ar_translational_component(q.data(), component, expected.data());
                double norm = 0., difference = 0.;
                for (size_t k = 0; k < channels; ++k) {
                    if (!std::isfinite(output[k + 1])) return 1;
                    norm += expected[k]*expected[k];
                    difference += std::pow(output[k + 1] - expected[k], 2);
                }
                worst = std::max(worst, std::sqrt(difference/std::max(norm, 1e-60)));
                for (size_t invalid : {size_t(0), channels - 1, channels + 1}) {
                    std::fill(output.begin(), output.end(), sentinel);
                    if (envelope(q.data(), invalid, output.data() + 1) == 0) return 1;
                    if (!std::all_of(output.begin(), output.end(),
                                     [=](double value) { return value == sentinel; })) return 1;
                }
                if (envelope(nullptr, channels, output.data() + 1) == 0 ||
                    envelope(q.data(), channels, nullptr) == 0) return 1;
                if (!std::all_of(output.begin(), output.end(),
                                 [=](double value) { return value == sentinel; })) return 1;
            }
        }
        dlclose(handle);
    }
    std::printf("{\"envelope_abi_max_relative_error\":%.12g,\"status\":\"passed\"}\n", worst);
    return worst > 1e-13;
}
