#include "gordon_scattering.h"
#include "regression.hpp"

#include <array>
#include <cmath>

namespace {

using Direction = std::array<double, 3>;
using regression::require;

constexpr double pi = 3.14159265358979323846;
constexpr double tolerance = 1e-12;

/** @brief Evaluate an optical-loss analytic reference to floating-point accuracy. */
void require_close(double actual, double expected, const char *message) {
    require(std::abs(actual - expected) < tolerance, message);
}

/** @brief Form a dipole at a given phase in a plane tilted around the x axis. */
Direction rotor_axis(double phase, double tilt) {
    return {std::cos(phase), std::cos(tilt) * std::sin(phase), std::sin(tilt) * std::sin(phase)};
}

/** @brief Reverse a dipole direction without changing the physical rotor state. */
Direction inverted_dipole(Direction axis) {
    return {-axis[0], -axis[1], -axis[2]};
}

/** @brief An instantaneous plane switch on either ray leaves no phase lag. */
void check_instantaneous_turns() {
    constexpr double tilt = .9;
    constexpr double theta = .2;
    constexpr double time = 4.2;
    constexpr double final_speed = 1.3;
    const Direction initial_l{0., 0., 1.};
    const Direction final_l{0., -final_speed * std::sin(tilt), final_speed * std::cos(tilt)};
    const Direction initial_axis = rotor_axis(-theta, 0.);
    const double expected = 1. - (2. - final_speed) * std::pow(std::cos(tilt / 2.), 2.);

    for (double node_angle : {0., pi}) {
        const double switch_time = theta + node_angle;
        const double final_phase = node_angle + final_speed * (time - switch_time);
        const Direction final_axis = rotor_axis(final_phase, tilt);
        GordonScattering result{};
        require(gordon_scattering(initial_axis.data(), final_axis.data(), initial_l.data(),
                                  final_l.data(), 1., time, &result) == GORDON_SCATTERING_OK,
                "An instantaneous turn must have a resolved phase on either ray");
        require_close(result.phase, 0., "Instantaneous turn acquired a rotational phase lag");
        require_close(result.weight, expected, "Instantaneous turn acquired a phase loss");
    }

    const double final_phase = pi + final_speed * (time - theta - pi) + .37;
    const Direction final_axis = rotor_axis(final_phase, tilt);
    const Direction reversed_initial = inverted_dipole(initial_axis);
    const Direction reversed_final = inverted_dipole(final_axis);
    GordonScattering ordinary{}, reversed{};
    require(gordon_scattering(initial_axis.data(), final_axis.data(), initial_l.data(),
                              final_l.data(), 1., time, &ordinary) == GORDON_SCATTERING_OK &&
                gordon_scattering(reversed_initial.data(), reversed_final.data(), initial_l.data(),
                                  final_l.data(), 1., time, &reversed) == GORDON_SCATTERING_OK,
            "Dipole inversion must leave the encounter resolved");
    require_close(ordinary.phase, .37, "Wrong phase for the smaller lag on the opposite ray");
    require_close(ordinary.phase, reversed.phase, "Dipole inversion changed the chosen phase");
    require_close(ordinary.weight, reversed.weight, "Dipole inversion changed the optical loss");
}

/** @brief Free rotation and a collision with zero rotor torque have the same dipole endpoints. */
void check_torque_free_limit() {
    const Direction angular_momentum{0., 0., 2.};
    const Direction initial_axis = rotor_axis(.23, 0.);
    constexpr double inertia = 1.7;
    for (double time : {1.1, 14.2}) {
        const Direction final_axis = rotor_axis(.23 + 2. * time / inertia, 0.);
        GordonScattering result{};
        require(gordon_scattering(initial_axis.data(), final_axis.data(), angular_momentum.data(),
                                  angular_momentum.data(), inertia, time,
                                  &result) == GORDON_SCATTERING_OK,
                "Torque-free rotation must have a resolved phase");
        require_close(result.phase, 0., "Torque-free rotation acquired a phase lag");
        require_close(result.weight, 0., "Torque-free rotation acquired an optical loss");
        require_close(result.weight_upper, 0., "Torque-free rotation acquired an uncertain loss");
    }
}

/** @brief Small perturbations of almost parallel normals must not select a narrow phase. */
void check_nearly_parallel_planes() {
    constexpr double time = 2.7;
    constexpr double final_speed = 1.4;
    const double final_phase = final_speed * time + 1.;
    const Direction initial_l{0., 0., 1.};
    const Direction initial_axis{1., 0., 0.};
    const double expected_lower = 1. - .6 * std::cos(1.);
    const double expected_upper = 1. - .6 * std::cos(1. + (final_speed - 1.) * time);

    for (const auto &[tilt, azimuth] : {std::array<double, 2>{0., .2}, {1e-12, .2}, {1e-12, 2.5}}) {
        const Direction final_l{final_speed * std::sin(tilt) * std::sin(azimuth),
                                -final_speed * std::sin(tilt) * std::cos(azimuth),
                                final_speed * std::cos(tilt)};
        // Rotate the dipole into the final plane about a node at the given azimuth.
        const Direction at_node = rotor_axis(final_phase - azimuth, tilt);
        const Direction final_axis{at_node[0] * std::cos(azimuth) - at_node[1] * std::sin(azimuth),
                                   at_node[0] * std::sin(azimuth) + at_node[1] * std::cos(azimuth),
                                   at_node[2]};
        GordonScattering result{};
        require(gordon_scattering(initial_axis.data(), final_axis.data(), initial_l.data(),
                                  final_l.data(), 1., time,
                                  &result) == GORDON_SCATTERING_UNDEFINED_PHASE,
                "Nearly parallel unequal-frequency planes must retain phase bounds");
        require(std::isnan(result.phase), "An unresolved phase must not report a selected value");
        require_close(result.weight_lower, expected_lower, "Wrong lower loss bound near parallel");
        require_close(result.weight_upper, expected_upper, "Wrong upper loss bound near parallel");
        require_close(result.weight, .5 * (expected_lower + expected_upper),
                      "Wrong midpoint of the loss interval near parallel");
    }
}

} // namespace

/** @brief Check the Gordon optical loss independently of the trajectory driver. */
extern "C" int test_gordon_scattering(int, char **) {
    check_instantaneous_turns();
    check_torque_free_limit();
    check_nearly_parallel_planes();
    return 0;
}
