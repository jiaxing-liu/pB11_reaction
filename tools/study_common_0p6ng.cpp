#include "fusion_coupled_thermal.h"
#include "fusion_nuclear_data.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using R = long double;
// Keep the exact decimal literals used by the public model at its inclusive
// cutoff boundaries.  Reconstructing keV/MeV through multiplication can round
// the .001 MeV cutoff one ULP below the accepted endpoint.
constexpr double kKeVJ = 1.602176634e-16;
constexpr double kMeVJ = 1.602176634e-13;
constexpr double kAtomicMass = 1.66053906892e-27;

struct Setting {
    const char *name;
    double ip_ma;
};

struct CaseResult {
    double ip_ma = 0.0;
    double n_g_m3 = 0.0;
    double ne_target_m3 = 0.0;
    double ne_ratio = 0.0;
    double te_initial_keV = 0.0;
    double ti_initial_keV = 0.0;
    double te_final_keV = 0.0;
    double ti_final_keV = 0.0;
    R events_total = 0.0;
    R q_j_m3 = 0.0;
    R neutron_energy_j_m3 = 0.0;
    R fast_energy_j_m3 = 0.0;
    R max_energy_relative_residual = 0.0;
    R neutron_number_m3 = 0.0;
};

void require(bool condition, const char *message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

CaseResult run_case(const Setting &setting, const std::string &fuel, int steps,
                    int cells, double duration_s) {
    require(steps > 0 && cells >= 100 && duration_s > 0.0,
            "invalid common-0p6nG run dimensions");
    const double pi = std::acos(-1.0);
    const double n_g = (setting.ip_ma / (pi * 0.40 * 0.40)) * 1.0e20;
    const double ne = 0.6 * n_g;
    const double carbon_density = 0.001 * ne;
    const double fuel_ne = ne - 6.0 * carbon_density;
    require(std::isfinite(ne) && ne > 0.0 && fuel_ne > 0.0,
            "invalid common-0p6nG density");

    double thermal_number[6]{};
    double ti_keV = 20.0;
    if (fuel == "dt") {
        thermal_number[1] = fuel_ne / 2.0;
        thermal_number[2] = fuel_ne / 2.0;
    } else if (fuel == "dd") {
        thermal_number[1] = fuel_ne;
    } else if (fuel == "dhe3") {
        thermal_number[1] = fuel_ne / 3.0;
        thermal_number[3] = fuel_ne / 3.0;
    } else if (fuel == "pb") {
        thermal_number[0] = fuel_ne / 6.0;
        thermal_number[5] = fuel_ne / 6.0;
        ti_keV = 100.0;
    } else {
        throw std::runtime_error("unknown fuel: " + fuel);
    }

    const double te_keV = 5.0;
    double z2[6] = {1.0, 1.0, 1.0, 4.0, 4.0, 25.0};
    fusion_inert_ion_v1 carbon{carbon_density, 12.0 * kAtomicMass, 36.0};
    fusion_coupled_thermal_options_v1 options{};
    options.birth = {2.5 * kMeVJ, 40.0, .09184 * kMeVJ, .001 * kMeVJ,
                     .76, 0.0, .051, 1, 1, 0, 0, 13, 0, 16, 12, 8, 8};
    options.birth.nq = 8;
    options.birth.ncos = 8;
    options.max_source_rate_error = 1.0e-5;
    options.max_source_debit_error = 1.0e-5;
    options.handoff_max_L1 = 1.0e-3;
    options.handoff_max_mean_error = 1.0e-3;
    options.handoff_enabled = 1;
    if (fuel == "dt") {
        options.channels[3] = 1;
    } else if (fuel == "dd") {
        options.channels[1] = options.channels[2] = options.channels[3] =
            options.channels[4] = 1;
    } else if (fuel == "dhe3") {
        options.channels[4] = 1;
    } else {
        options.channels[0] = 1;
    }

    R thermal_ions = carbon_density;
    for (double value : thermal_number) {
        thermal_ions += value;
    }
    double electron_energy = 1.5 * ne * te_keV * kKeVJ;
    double ion_energy = 1.5 * static_cast<double>(thermal_ions) * ti_keV * kKeVJ;
    const double initial_electron_energy = electron_energy;
    const double initial_ion_energy = ion_energy;
    std::vector<double> edges(static_cast<std::size_t>(cells) + 1U);
    std::vector<double> old_s(6U * static_cast<std::size_t>(cells));
    std::vector<double> old_t(old_s.size());
    std::vector<double> trial_s(old_s.size());
    std::vector<double> trial_t(old_s.size());
    std::vector<double> external_birth(old_s.size());
    std::vector<double> escape(old_s.size());
    std::vector<double> logs(6U * 8U, 15.0);
    const int low = cells / 3;
    const double first_keV = fuel == "pb" ? 1.0e-18 : 1.0e-10;
    edges[0] = 0.0;
    for (int j = 1; j <= low; ++j) {
        edges[static_cast<std::size_t>(j)] =
            first_keV * kKeVJ * std::pow(100.0 / first_keV,
                                          double(j - 1) / double(low - 1));
    }
    for (int j = low + 1; j <= cells; ++j) {
        edges[static_cast<std::size_t>(j)] =
            (100.0 + 24900.0 * double(j - low) / double(cells - low)) * kKeVJ;
    }

    R q_total = 0.0;
    R neutron_energy = 0.0;
    R neutron_number = 0.0;
    R max_residual = 0.0;
    std::array<R, 5> events{};
    const double dt_s = duration_s / double(steps);
    for (int step = 1; step <= steps; ++step) {
        double trial_number[6]{};
        fusion_coupled_thermal_v1 result{};
        const int status = fusion_c_coupled_thermal_trial(
            dt_s, &options, cells, edges.data(), thermal_number, electron_energy,
            ion_energy, ne, z2, 1, &carbon, logs.data(), old_s.data(), old_t.data(),
            external_birth.data(), escape.data(), trial_number, trial_s.data(),
            trial_t.data(), &result);
        if (status != 0) {
            char message[192];
            std::snprintf(message, sizeof(message),
                          "common-0p6nG trial failed fuel=%s setting=%s step=%d status=%d",
                          fuel.c_str(), setting.name, step, status);
            throw std::runtime_error(message);
        }
        std::copy(trial_number, trial_number + 6, thermal_number);
        electron_energy = result.electron_energy_J_m3;
        ion_energy = result.ion_energy_J_m3;
        old_s.swap(trial_s);
        old_t.swap(trial_t);
        thermal_ions = carbon_density;
        for (double value : thermal_number) {
            thermal_ions += value;
        }
        for (int channel = 0; channel < 5; ++channel) {
            fusion_nuclear_channel_v1 metadata{};
            require(fusion_c_nuclear_channel(channel, &metadata) == 0,
                    "nuclear channel metadata");
            const R amount = result.ledger.events_m3[channel];
            events[static_cast<std::size_t>(channel)] += amount;
            q_total += amount * metadata.q_J;
        }
        neutron_energy += result.ledger.neutron_energy_J_m3;
        neutron_number += result.ledger.neutron_number_m3;
        R fast_energy = 0.0;
        for (int species = 0; species < 6; ++species) {
            for (int cell = 0; cell < cells; ++cell) {
                const std::size_t index = static_cast<std::size_t>(species) * cells + cell;
                const R population = R(old_s[index]) + R(old_t[index]);
                fast_energy += population *
                               (R(edges[static_cast<std::size_t>(cell)]) +
                                R(edges[static_cast<std::size_t>(cell + 1)])) /
                               2.0L;
            }
        }
        const R residual =
            (R(electron_energy) + R(ion_energy) + fast_energy + neutron_energy -
             R(initial_electron_energy) - R(initial_ion_energy) - q_total) /
            (R(initial_electron_energy) + R(initial_ion_energy) + q_total);
        max_residual = std::max(max_residual, std::abs(residual));
    }

    R final_fast_energy = 0.0;
    for (int species = 0; species < 6; ++species) {
        for (int cell = 0; cell < cells; ++cell) {
            const std::size_t index = static_cast<std::size_t>(species) * cells + cell;
            final_fast_energy +=
                (R(old_s[index]) + R(old_t[index])) *
                (R(edges[static_cast<std::size_t>(cell)]) +
                 R(edges[static_cast<std::size_t>(cell + 1)])) /
                2.0L;
        }
    }
    CaseResult result;
    result.ip_ma = setting.ip_ma;
    result.n_g_m3 = n_g;
    result.ne_target_m3 = ne;
    result.ne_ratio = ne / (0.6 * n_g);
    result.te_initial_keV = te_keV;
    result.ti_initial_keV = ti_keV;
    result.te_final_keV = electron_energy / (1.5 * ne * kKeVJ);
    result.ti_final_keV =
        ion_energy / (1.5 * static_cast<double>(thermal_ions) * kKeVJ);
    result.events_total = std::accumulate(events.begin(), events.end(), R(0.0));
    result.q_j_m3 = q_total;
    result.neutron_energy_j_m3 = neutron_energy;
    result.fast_energy_j_m3 = final_fast_energy;
    result.max_energy_relative_residual = max_residual;
    result.neutron_number_m3 = neutron_number;
    require(std::isfinite(result.ne_ratio) && std::abs(result.ne_ratio - 1.0) < 1.0e-14,
            "common-0p6nG density ratio");
    require(std::isfinite(static_cast<double>(max_residual)) && max_residual < 1.0e-9,
            "common-0p6nG energy residual");
    return result;
}

} // namespace

int main(int argc, char **argv) {
    try {
        const int steps = argc > 1 ? std::stoi(argv[1]) : 16;
        const int cells = argc > 2 ? std::stoi(argv[2]) : 800;
        const double duration_s = argc > 3 ? std::stod(argv[3]) : 0.01;
        require(steps > 0 && cells >= 100 && duration_s > 0.0,
                "usage: study_common_0p6ng [steps] [cells] [duration_s]");
        const std::array<Setting, 3> settings{{{"ip050", 0.50},
                                                 {"ip075", 0.75},
                                                 {"ip100", 1.00}}};
        const std::array<std::string, 4> fuels{{"pb", "dd", "dhe3", "dt"}};
        std::puts("setting,ip_ma,fuel,n_g_m3,ne_target_m3,ne_over_0p6nG,steps,cells,duration_s,te_initial_keV,ti_initial_keV,te_final_keV,ti_final_keV,events_total_m3,q_j_m3,neutron_energy_j_m3,neutron_number_m3,fast_energy_j_m3,max_energy_relative_residual");
        for (const Setting &setting : settings) {
            for (const std::string &fuel : fuels) {
                const CaseResult result =
                    run_case(setting, fuel, steps, cells, duration_s);
                std::printf(
                    "%s,%.17g,%s,%.17g,%.17g,%.17g,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17Lg,%.17Lg,%.17Lg,%.17Lg,%.17Lg,%.17Lg\n",
                    setting.name, result.ip_ma, fuel.c_str(), result.n_g_m3,
                    result.ne_target_m3, result.ne_ratio, steps, cells, duration_s,
                    result.te_initial_keV, result.ti_initial_keV, result.te_final_keV,
                    result.ti_final_keV, result.events_total, result.q_j_m3,
                    result.neutron_energy_j_m3, result.neutron_number_m3,
                    result.fast_energy_j_m3, result.max_energy_relative_residual);
            }
        }
        return 0;
    } catch (const std::exception &error) {
        std::fprintf(stderr, "ERROR %s\n", error.what());
        return 1;
    }
}
