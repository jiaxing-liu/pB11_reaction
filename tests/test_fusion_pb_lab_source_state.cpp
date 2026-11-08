#include "fusion_kinetics.h"
#include "fusion_network.h"
#include "fusion_pb_lab_source_bridge.h"
#include "fusion_source_state.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr double kev = 1.602176634e-16;
constexpr double mev = 1.602176634e-13;
constexpr int cells = 256;
constexpr int species = FUSION_SPECIES_COUNT;
constexpr int baths = 7;
constexpr int alpha = FUSION_HELIUM4;

void check(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}

double rel(double a, double b) {
    return std::abs(a - b) / std::max({1.0, std::abs(a), std::abs(b)});
}
}

int main() {
    try {
        std::vector<double> edges(cells + 1);
        for (int i = 0; i <= cells; ++i)
            edges[i] = 12.0 * mev * static_cast<double>(i) / cells;

        fusion_pb_lab_event_node_v1 nodes[2]{};
        const double q = 91.84 * kev;
        nodes[0].product0_direction[2] = 1.0;
        nodes[0].intermediate_q_J = q;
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
        check(fusion_c_pb_lab_source_grid(
                  FUSION_REACTANT_CLASSICAL_BUDGET, 2, nodes, cells,
                  edges.data(), birth.data(), &source) == PB11_STATUS_OK,
              "laboratory source bridge succeeds");
        check(source.source.mapped_number_m3_s > 0.0,
              "laboratory source has mapped births");
        check(source.source.below_number_m3_s >= 0.0 &&
                  source.source.above_number_m3_s >= 0.0,
              "laboratory spill remains explicit and nonnegative");

        std::vector<double> old(cells, 0.0);
        for (int i = 0; i < cells; ++i)
            old[i] = (i < 4 ? 2.0e15 / (i + 1) : 0.0);
        const double bath_kT[2] = {10.0 * kev, 20.0 * kev};
        std::vector<double> diffusion(static_cast<std::size_t>(2) * (cells - 1),
                                      1.0e-35);
        std::vector<double> escape(cells, 0.0);
        std::vector<double> fp_trial(cells, 0.0);
        double heat[2] = {0.0, 0.0};
        fusion_kinetic_ledger_v1 fp_ledger{};
        const double dt = 1.0e-3;
        check(fusion_c_energy_fp_trial(
                  cells, 2, dt, edges.data(), old.data(), bath_kT,
                  diffusion.data(), birth.data(), escape.data(), 0.0,
                  fp_trial.data(), heat, &fp_ledger) == PB11_STATUS_OK,
              "mapped laboratory source enters FP trial");
        check(fp_ledger.escaped_number_m3 == 0.0 &&
                  fp_ledger.thermalized_number_m3 == 0.0,
              "this handoff keeps spill and FP loss separate");
        check(rel(fp_ledger.born_number_m3,
                  dt * source.source.mapped_number_m3_s) < 5e-11 &&
                  rel(fp_ledger.born_energy_J_m3,
                      dt * source.source.mapped_energy_W_m3) < 5e-11,
              "FP birth ledger contains mapped laboratory source only");

        std::vector<double> initial_s(static_cast<std::size_t>(species) * cells, 0.0);
        std::vector<double> initial_t(initial_s.size(), 0.0);
        std::vector<double> trial_s(initial_s.size(), 0.0);
        std::vector<double> trial_t(initial_s.size(), 0.0);
        for (int i = 0; i < cells; ++i) {
            initial_s[static_cast<std::size_t>(alpha) * cells + i] = old[i];
            trial_s[static_cast<std::size_t>(alpha) * cells + i] = fp_trial[i];
        }
        fusion_source_state_v1 *state = nullptr;
        check(fusion_c_source_state_create(
                  cells, edges.data(), initial_s.data(), initial_t.data(),
                  2.0, UINT64_C(0xD1366), &state) == PB11_STATUS_OK && state,
              "create source state for external laboratory handoff");

        fusion_source_ledger_v1 step{};
        step.external_born_number_m3[alpha] = fp_ledger.born_number_m3;
        step.external_born_energy_J_m3[alpha] = fp_ledger.born_energy_J_m3;
        step.heat_to_bath_J_m3[alpha * baths] = heat[0];
        step.heat_to_bath_J_m3[alpha * baths + 1] = heat[1];
        std::uint64_t ticket = 0;
        check(fusion_c_source_state_begin(state, dt, &ticket) == PB11_STATUS_OK,
              "begin external laboratory handoff");
        check(fusion_c_source_state_stage(
                  state, ticket, trial_s.data(), trial_t.data(), &step) ==
                  PB11_STATUS_OK,
              "stage external laboratory handoff");
        check(fusion_c_source_state_commit(state, ticket) == PB11_STATUS_OK,
              "commit external laboratory handoff");

        std::vector<double> accepted_s(initial_s.size(), 0.0),
            accepted_t(initial_t.size(), 0.0);
        fusion_source_ledger_v1 cumulative{};
        double time = 0.0;
        std::uint64_t epoch = 0;
        check(fusion_c_source_state_snapshot(
                  state, accepted_s.data(), accepted_t.data(), &cumulative,
                  &time, &epoch) == PB11_STATUS_OK,
              "snapshot accepted external laboratory handoff");
        check(accepted_s == trial_s && accepted_t == trial_t,
              "source state accepts the FP trial exactly");
        check(cumulative.external_born_number_m3[alpha] ==
                  fp_ledger.born_number_m3 &&
                  cumulative.external_born_energy_J_m3[alpha] ==
                      fp_ledger.born_energy_J_m3,
              "source state records mapped birth as external input");
        check(cumulative.nuclear_born_number_m3[alpha] == 0.0 &&
                  cumulative.events_m3[FUSION_PB11_3ALPHA] == 0.0,
              "laboratory bridge does not invent nuclear event or Q ledger");
        check(cumulative.heat_to_bath_J_m3[alpha * baths] == heat[0] &&
                  cumulative.heat_to_bath_J_m3[alpha * baths + 1] == heat[1],
              "source state records FP bath heat once");
        check(time == 2.0 + dt && epoch == 1,
              "external laboratory handoff advances state once");
        fusion_c_source_state_destroy(state);

        std::cout << "PASS: pB laboratory source handoff to source-state external ledger\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
