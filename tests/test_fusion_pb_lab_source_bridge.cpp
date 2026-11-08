#include "fusion_pb_lab_source_bridge.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr double kev = 1.602176634e-16;
constexpr double mev = 1.602176634e-13;
void check(bool value, const char *message) {
    if (!value) throw std::runtime_error(message);
}
double rel(double a, double b) {
    return std::abs(a - b) / std::max({1.0, std::abs(a), std::abs(b)});
}
}

int main() {
    try {
        constexpr int cells = 128;
        const double q = 91.84 * kev;
        std::vector<double> edges(cells + 1), birth(cells, -1.0);
        for (int i = 0; i <= cells; ++i)
            edges[i] = 12.0 * mev * static_cast<double>(i) / cells;
        fusion_pb_lab_event_node_v1 nodes[2]{};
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

        fusion_pb_lab_source_v1 out{};
        int status = fusion_c_pb_lab_source_grid(
            FUSION_REACTANT_CLASSICAL_BUDGET, 2, nodes, cells, edges.data(),
            birth.data(), &out);
        check(status == PB11_STATUS_OK, "laboratory source bridge returns OK");
        check(out.node_count == 2 && out.convention == FUSION_REACTANT_CLASSICAL_BUDGET,
              "laboratory source metadata is explicit");
        check(rel(out.reaction_weight, 1.5e20) < 2e-14,
              "laboratory source preserves caller reaction weight");
        const double number = out.source.mapped_number_m3_s +
                              out.source.below_number_m3_s +
                              out.source.above_number_m3_s;
        const double energy = out.source.mapped_energy_W_m3 +
                              out.source.below_energy_W_m3 +
                              out.source.above_energy_W_m3;
        check(rel(number, 3.0 * out.reaction_weight) < 4e-12,
              "laboratory source particle ledger closes with spill");
        check(rel(energy, out.output_product_lab_energy_J) < 4e-12,
              "laboratory source energy ledger closes with spill");
        check(rel(out.output_product_lab_energy_J,
                  out.expected_product_lab_energy_J) < 1e-10,
              "deterministic event and mapped product energies agree");
        check(std::all_of(birth.begin(), birth.end(),
                          [](double value) { return std::isfinite(value) && value >= 0.0; }),
              "laboratory cell births are finite and nonnegative");

        fusion_pb_lab_event_node_v1 bad = nodes[0];
        bad.product0_direction[2] = 2.0;
        std::fill(birth.begin(), birth.end(), 1.0);
        out.source.input_number_m3_s = -1.0;
        status = fusion_c_pb_lab_source_grid(
            FUSION_REACTANT_CLASSICAL_BUDGET, 1, &bad, cells, edges.data(),
            birth.data(), &out);
        check(status == PB11_STATUS_OUT_OF_RANGE,
              "non-unit laboratory direction is rejected");
        check(std::all_of(birth.begin(), birth.end(),
                          [](double value) { return value == 0.0; }) &&
                  out.source.input_number_m3_s == 0.0,
              "failed laboratory source bridge clears outputs");
        std::cout << "PASS: explicit pB laboratory event source bridge and spill closure\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
