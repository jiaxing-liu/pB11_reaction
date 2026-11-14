#include "fusion_boundary_segment.h"
#include "fusion_flux_boundary.h"
#include "fusion_prompt_orbit.h"
#include "fusion_prompt_reduce.h"

#include <cmath>
#include <stdexcept>

namespace {

constexpr double kElectronCharge = 1.602176634e-19;
constexpr double kProtonMass = 1.67262192369e-27;
constexpr double kSpeedOfLight = 299792458.0;
constexpr double kPi = 3.1415926535897932384626433832795;

struct Geometry {
    double coeff[3];
    int segments;
    double geometry_tolerance_m;
    double angular_tolerance_m2;
};

void check(bool condition, const char* message) {
    if (!condition)
        throw std::runtime_error(message);
}

int point_callback(void* context, const double* x_m, int* classification) {
    auto* geometry = static_cast<Geometry*>(context);
    const double R_m = std::hypot(x_m[0], x_m[1]);
    fusion_flux_boundary_value_v1 value{};
    const int status = fusion_c_flux_boundary(
        1, geometry->coeff, geometry->segments, R_m, x_m[2],
        geometry->geometry_tolerance_m, geometry->angular_tolerance_m2,
        &value);
    if (status != 0)
        return status;
    *classification = value.classification;
    return 0;
}

int segment_callback(void* context, const double* start_m, const double* end_m,
                     double fraction_tolerance,
                     fusion_boundary_segment_value_v1* value) {
    auto* geometry = static_cast<Geometry*>(context);
    if (std::hypot(start_m[0], start_m[1]) >= 1.1)
        return 998; // violates the callback's required inside-start contract
    return fusion_c_boundary_segment(
        1, geometry->coeff, geometry->segments, start_m, end_m,
        geometry->geometry_tolerance_m, geometry->angular_tolerance_m2,
        fraction_tolerance, 20000, value);
}

int uniform_Bz_callback(void*, const double*, double* B_T) {
    B_T[0] = 0.0;
    B_T[1] = 0.0;
    B_T[2] = 0.8;
    return 0;
}

fusion_orbit_state_v1 state(double R_m, double proper_speed_m_s) {
    return {{R_m, 0.0, 0.0}, {0.0, proper_speed_m_s, 0.0}};
}

double exact_event_time(double R0_m, double rho_m, double omega_s_inv) {
    const auto radial = [R0_m, rho_m](double theta) {
        return std::hypot(R0_m + rho_m * (1.0 - std::cos(theta)),
                          rho_m * std::sin(theta));
    };
    double lo = 0.0;
    double hi = kPi;
    check(radial(lo) < 1.1 && radial(hi) > 1.1,
          "analytic LCFS event bracket exists");
    for (int iteration = 0; iteration < 120; ++iteration) {
        const double mid = 0.5 * (lo + hi);
        if (radial(mid) < 1.1)
            lo = mid;
        else
            hi = mid;
    }
    return 0.5 * (lo + hi) / omega_s_inv;
}

} // namespace

int main() {
    try {
        constexpr double kinetic_energy_J = 0.6e6 * kElectronCharge;
        const double proper_speed =
            std::sqrt(kinetic_energy_J / kProtonMass) *
            std::sqrt(2.0 + kinetic_energy_J /
                                (kProtonMass * kSpeedOfLight * kSpeedOfLight));
        const double gamma = std::hypot(1.0, proper_speed / kSpeedOfLight);
        const double velocity = proper_speed / gamma;
        const double omega =
            kElectronCharge * 0.8 / (gamma * kProtonMass);
        const double gyroradius = velocity / omega;

        // EXL-50U candidate LCFS: R0=0.7 m, a=0.4 m, circular in R-Z.
        Geometry geometry{{0.7, 0.4, 0.4}, 4096, 1.0e-11, 1.0e-12};
        fusion_prompt_options_v1 options{};
        options.horizon_s = 2.0 * 2.0 * kPi / omega;
        options.initial_dt_s = (2.0 * kPi / omega) / 32.0;
        options.geometry_time_budget_s = 1.0e-6;
        options.event_time_tolerance_s = 1.0e-6;
        options.event_position_tolerance_m = 1.0e-2;
        options.final_position_tolerance_m = 1.0e-2;
        options.final_u_relative_tolerance = 1.0e-8;
        options.min_levels = 2;
        options.max_levels = 8;
        options.max_steps_per_level = 10000;

        fusion_orbit_state_v1 retained_state = state(0.70, proper_speed);
        fusion_orbit_state_v1 event_state = state(0.99, proper_speed);
        fusion_prompt_result_v1 retained{};
        fusion_prompt_result_v1 event{};
        check(fusion_c_prompt_orbit(
                  kProtonMass, kElectronCharge, &retained_state, &options,
                  uniform_Bz_callback, point_callback, segment_callback,
                  &geometry, &retained) == 0,
              "retained LCFS orbit call succeeds");
        check(fusion_c_prompt_orbit(
                  kProtonMass, kElectronCharge, &event_state, &options,
                  uniform_Bz_callback, point_callback, segment_callback,
                  &geometry, &event) == 0,
              "event LCFS orbit call succeeds");
        check(retained.outcome == FUSION_PROMPT_RETAINED,
              "center orbit remains inside candidate LCFS");
        check(event.outcome == FUSION_PROMPT_EVENT,
              "outer orbit produces a candidate LCFS event");

        const double exact_time = exact_event_time(0.99, gyroradius, omega);
        check(event.event_time_lo_s <= exact_time &&
                  exact_time <= event.event_time_hi_s,
              "event bracket contains analytic first crossing");
        check(event.estimated_time_spread_s <= 1.0e-8,
              "event time spread is bounded");

        const fusion_prompt_weight_v1 items[2]{
            {1.0, kinetic_energy_J, 0, retained.outcome},
            {1.0, kinetic_energy_J, 0, event.outcome}};
        fusion_prompt_totals_v1 totals{};
        check(fusion_c_prompt_reduce(2, items, &totals) == 0,
              "LCFS orbit classification reduction succeeds");
        check(totals.total_number == 2.0 &&
                  totals.total_energy_J == 2.0 * kinetic_energy_J,
              "LCFS orbit classification N/E closes");
        check(totals.number[0] == 0.0 && totals.number[1] == 1.0 &&
                  totals.number[2] == 1.0,
              "LCFS orbit retained/event counts close");
        check(totals.number_fraction_defined == 1 &&
                  totals.number_fraction_low == 0.5 &&
                  totals.number_fraction_high == 0.5,
              "LCFS orbit loss classification has no unresolved weight");
        fusion_prompt_classification_rate_v1 rates{};
        check(fusion_c_prompt_classification_rate(options.horizon_s, &totals,
                                                  &rates) == 0,
              "LCFS orbit classification rate conversion succeeds");
        const double expected_rate = 0.5 / options.horizon_s;
        check(rates.number_defined == 1 && rates.energy_defined == 1 &&
                  std::abs(rates.number_rate_low_s_inv - expected_rate) <
                      1.0e-12 * expected_rate &&
                  std::abs(rates.number_rate_high_s_inv - expected_rate) <
                      1.0e-12 * expected_rate,
              "LCFS orbit finite-horizon rate bounds close");

        return 0;
    } catch (const std::exception& error) {
        return (std::fprintf(stderr, "FAIL: %s\n", error.what()), 1);
    }
}
