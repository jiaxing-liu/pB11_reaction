#include "fusion_kinetics.h"
#include "fusion_pb_lab_source_bridge.h"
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
        constexpr int cells = 256;
        constexpr int baths = 2;
        std::vector<double> edges(cells + 1);
        for (int i = 0; i <= cells; ++i)
            edges[i] = 12.0 * mev * static_cast<double>(i) / cells;

        fusion_pb_lab_event_node_v1 nodes[2]{};
        const double q = 91.84 * kev;
        nodes[0].product0_direction[2] = 1.0;
        nodes[0].intermediate_q_J = q;
        nodes[0].secondary_cosine = 0.0;
        nodes[0].secondary_azimuth = 0.0;
        nodes[0].reaction_weight = 1.0e20;
        nodes[1].reactant_a_momentum_kg_m_s[0] = 1.0e-20;
        nodes[1].reactant_b_momentum_kg_m_s[0] = -1.0e-20;
        nodes[1].product0_direction[0] = 1.0;
        nodes[1].intermediate_q_J = q;
        nodes[1].secondary_cosine = -0.25;
        nodes[1].secondary_azimuth = 0.7;
        nodes[1].reaction_weight = 0.5e20;

        std::vector<double> birth(cells, 0.0);
        fusion_pb_lab_source_v1 source{};
        int status = fusion_c_pb_lab_source_grid(
            FUSION_REACTANT_CLASSICAL_BUDGET, 2, nodes, cells, edges.data(),
            birth.data(), &source);
        check(status == PB11_STATUS_OK, "laboratory source bridge returns OK");
        check(source.reaction_weight > 0.0 && source.node_count == 2,
              "laboratory source has explicit reaction measure");

        const double mapped_number = source.source.mapped_number_m3_s;
        const double mapped_energy = source.source.mapped_energy_W_m3;
        const double total_number = mapped_number + source.source.below_number_m3_s +
                                    source.source.above_number_m3_s;
        const double total_energy = mapped_energy + source.source.below_energy_W_m3 +
                                    source.source.above_energy_W_m3;
        check(rel(total_number, 3.0 * source.reaction_weight) < 4e-12,
              "laboratory source number ledger closes before FP");
        check(rel(total_energy, source.output_product_lab_energy_J) < 4e-12,
              "laboratory source energy ledger closes before FP");
        check(rel(source.output_product_lab_energy_J,
                  source.expected_product_lab_energy_J) < 1e-10,
              "laboratory event and mapped energy ledgers agree");

        std::vector<double> old(cells, 0.0), trial(cells, -1.0);
        for (int i = 0; i < cells; ++i)
            old[i] = (i < 4 ? 2.0e15 / (i + 1) : 0.0);
        const double bath_kT[baths] = {10.0 * kev, 20.0 * kev};
        std::vector<double> diffusion(static_cast<std::size_t>(baths) * (cells - 1),
                                      1.0e-35);
        std::vector<double> escape(cells, 1.0e-2);
        double heat[baths] = {-1.0, -1.0};
        fusion_kinetic_ledger_v1 ledger{};
        const double dt = 1.0e-3;
        status = fusion_c_energy_fp_trial(
            cells, baths, dt, edges.data(), old.data(), bath_kT,
            diffusion.data(), birth.data(), escape.data(), 0.5, trial.data(),
            heat, &ledger);
        check(status == PB11_STATUS_OK, "laboratory source enters FP trial");
        check(std::all_of(trial.begin(), trial.end(),
                          [](double x) { return std::isfinite(x) && x >= 0.0; }),
              "laboratory source FP state is finite and nonnegative");
        check(rel(ledger.born_number_m3, dt * mapped_number) < 5e-11,
              "FP born number equals mapped laboratory source");
        check(rel(ledger.born_energy_J_m3, dt * mapped_energy) < 5e-11,
              "FP born energy equals mapped laboratory source");

        const double particle_rhs = ledger.initial_number_m3 + ledger.born_number_m3 -
                                    ledger.escaped_number_m3 - ledger.thermalized_number_m3;
        const double energy_rhs = ledger.initial_energy_J_m3 + ledger.born_energy_J_m3 -
                                  ledger.escaped_energy_J_m3 - ledger.thermalized_energy_J_m3 -
                                  heat[0] - heat[1];
        check(rel(ledger.final_number_m3, particle_rhs) < 2e-10,
              "FP particle ledger closes after laboratory source");
        check(rel(ledger.final_energy_J_m3, energy_rhs) < 2e-10,
              "FP energy ledger closes after laboratory source");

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
              "repeated laboratory source FP trial is byte-identical");

        fusion_pb_lab_event_node_v1 bad = nodes[0];
        bad.product0_direction[2] = 2.0;
        std::fill(birth.begin(), birth.end(), 1.0);
        source.source.input_number_m3_s = -1.0;
        status = fusion_c_pb_lab_source_grid(
            FUSION_REACTANT_CLASSICAL_BUDGET, 1, &bad, cells, edges.data(),
            birth.data(), &source);
        check(status == PB11_STATUS_OUT_OF_RANGE,
              "invalid laboratory event rejects before FP");
        check(std::all_of(birth.begin(), birth.end(),
                          [](double x) { return x == 0.0; }) &&
                  source.source.input_number_m3_s == 0.0,
              "rejected laboratory source clears all outputs");

        std::cout << "PASS: pB laboratory source couples to FP with explicit spill and ledger closure\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
