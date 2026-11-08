#include "fusion_kinetics.h"
#include "fusion_pb_source_bridge.h"
#include "fusion_rate_model.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr double kev = 1.602176634e-16;
constexpr double mev = 1.602176634e-13;

void check(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}

double rel(double a, double b) {
    return std::abs(a - b) / std::max({1.0, std::abs(a), std::abs(b)});
}

bool zero_ledger(const fusion_kinetic_ledger_v1 &x) {
    const double *p = &x.initial_number_m3;
    for (int i = 0; i < 12; ++i)
        if (p[i] != 0.0) return false;
    return true;
}
}

int main() {
    try {
        constexpr int cells = 240;
        constexpr int baths = 2;
        constexpr int node_count = 2;
        const double q = 0.09184 * mev;
        std::vector<double> edges(cells + 1);
        for (int i = 0; i <= cells; ++i)
            edges[i] = 12.0 * mev * static_cast<double>(i) / cells;
        fusion_pb_source_energy_node_v1 nodes[node_count] = {
            {148.0 * kev, 8.68 * mev, 1.0e45},
            {320.0 * kev, 8.95 * mev, 0.7e45},
        };
        std::vector<double> birth(cells, 0.0);
        fusion_pb_source_energy_v1 source{};
        int status = fusion_c_pb_source_energy_grid(
            FUSION_ENDPOINT_S, FUSION_PB_LOW_TB, node_count, nodes, q, 0.051,
            1.0, 0.20, 13, 0, 0.001 * mev, 0.76, 0.43, 8, 8, cells,
            edges.data(), birth.data(), &source);
        check(status == PB11_STATUS_OK, "pB source bridge returns OK");
        check(source.reaction_weight > 0.0 && source.node_count == node_count,
              "source bridge has a positive reaction measure");

        const double mapped_number = source.source.mapped_number;
        const double mapped_energy = source.source.mapped_energy_J;
        const double spill_number = source.source.below_number + source.source.above_number;
        const double spill_energy = source.source.below_energy_J + source.source.above_energy_J;
        check(rel(mapped_number + spill_number, 3.0 * source.reaction_weight) < 4e-12,
              "bridge number ledger closes before FP");
        check(rel(mapped_energy + spill_energy,
                  source.available_energy_weighted_J) < 4e-12,
              "bridge energy ledger closes before FP");

        std::vector<double> old(cells, 0.0), trial(cells, -1.0);
        for (int i = 0; i < cells; ++i)
            old[i] = (i < 4 ? 2.0e15 / (i + 1) : 0.0);
        const double bath_kT[baths] = {10.0 * kev, 20.0 * kev};
        std::vector<double> diffusion(static_cast<std::size_t>(baths) * (cells - 1), 1.0e-35);
        std::vector<double> escape(cells, 1.0e-2);
        double heat[baths] = {-1.0, -1.0};
        fusion_kinetic_ledger_v1 ledger{};
        const double dt = 1.0e-3;
        status = fusion_c_energy_fp_trial(
            cells, baths, dt, edges.data(), old.data(), bath_kT,
            diffusion.data(), birth.data(), escape.data(), 0.5, trial.data(),
            heat, &ledger);
        check(status == PB11_STATUS_OK, "pB mapped source enters FP trial");
        check(std::all_of(trial.begin(), trial.end(),
                          [](double x) { return std::isfinite(x) && x >= 0.0; }),
              "FP trial population is finite and nonnegative");
        check(rel(ledger.born_number_m3, dt * mapped_number) < 5e-11,
              "FP born particle ledger equals mapped source only");
        check(rel(ledger.born_energy_J_m3, dt * mapped_energy) < 5e-11,
              "FP born energy ledger equals mapped source only");
        check(std::isfinite(heat[0]) && std::isfinite(heat[1]),
              "FP bath heat is finite");
        const double particle_rhs = ledger.initial_number_m3 + ledger.born_number_m3 -
                                    ledger.escaped_number_m3 - ledger.thermalized_number_m3;
        const double energy_rhs = ledger.initial_energy_J_m3 + ledger.born_energy_J_m3 -
                                  ledger.escaped_energy_J_m3 - ledger.thermalized_energy_J_m3 -
                                  heat[0] - heat[1];
        check(rel(ledger.final_number_m3, particle_rhs) < 2e-10,
              "FP particle ledger closes with escape and thermalization");
        check(rel(ledger.final_energy_J_m3, energy_rhs) < 2e-10,
              "FP energy ledger closes with bath heat");
        check(std::isfinite(ledger.particle_balance_error_m3) &&
                  std::isfinite(ledger.energy_balance_error_J_m3),
              "FP balance diagnostics are finite");

        std::vector<double> trial_again(cells, -1.0);
        double heat_again[baths] = {-1.0, -1.0};
        fusion_kinetic_ledger_v1 ledger_again{};
        status = fusion_c_energy_fp_trial(
            cells, baths, dt, edges.data(), old.data(), bath_kT,
            diffusion.data(), birth.data(), escape.data(), 0.5,
            trial_again.data(), heat_again, &ledger_again);
        check(status == PB11_STATUS_OK && trial == trial_again &&
                  heat[0] == heat_again[0] && heat[1] == heat_again[1] &&
                  std::memcmp(&ledger, &ledger_again, sizeof(ledger)) == 0,
              "repeated source-to-FP trial is byte-identical");

        double bad_bath[baths] = {bath_kT[0], -1.0};
        std::fill(trial_again.begin(), trial_again.end(), 1.0);
        heat_again[0] = 1.0;
        heat_again[1] = 1.0;
        fusion_kinetic_ledger_v1 bad_ledger{};
        bad_ledger.initial_number_m3 = -1.0;
        status = fusion_c_energy_fp_trial(
            cells, baths, dt, edges.data(), old.data(), bad_bath,
            diffusion.data(), birth.data(), escape.data(), 0.5,
            trial_again.data(), heat_again, &bad_ledger);
        check(status == PB11_STATUS_OUT_OF_RANGE,
              "invalid bath temperature rejects FP trial");
        check(std::all_of(trial_again.begin(), trial_again.end(),
                          [](double x) { return x == 0.0; }) &&
                  heat_again[0] == 0.0 && heat_again[1] == 0.0 &&
                  zero_ledger(bad_ledger),
              "rejected FP trial clears all outputs");
        std::cout << "PASS: pB mapped CM source couples to FP trial with explicit spill and ledger closure\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
