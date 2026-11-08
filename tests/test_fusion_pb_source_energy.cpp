#include "fusion_pb_source_bridge.h"
#include "fusion_rate_model.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
constexpr double kev = 1.602176634e-16;
constexpr double mev = 1.602176634e-13;

void check(bool value, const char *message) {
    if (!value) throw std::runtime_error(message);
}

double relative_error(double a, double b) {
    return std::abs(a - b) / std::max({1.0, std::abs(a), std::abs(b)});
}
}

int main() {
    try {
        const int cells = 96;
        std::vector<double> edges(cells + 1);
        for (int i = 0; i <= cells; ++i)
            edges[i] = 12.0 * mev * static_cast<double>(i) / cells;
        const double q = 0.09184 * mev;
        fusion_pb_source_energy_node_v1 nodes[2] = {
            {148.0 * kev, 8.68 * mev, 1.0e30},
            {320.0 * kev, 8.95 * mev, 0.7e30},
        };
        std::vector<double> birth(cells, -1.0);
        fusion_pb_source_energy_v1 out{};
        int status = fusion_c_pb_source_energy_grid(
            FUSION_ENDPOINT_S, FUSION_PB_LOW_TB, 2, nodes, q, 0.051, 1.0,
            0.20, 13, 0, 0.001 * mev, 0.76, 0.43, 8, 8, cells,
            edges.data(), birth.data(), &out);
        check(status == PB11_STATUS_OK, "energy bridge returns OK");
        check(out.node_count == 2 && out.reaction_weight > 0.0,
              "energy bridge reports both nodes and positive reaction weight");

        std::vector<double> expected(cells, 0.0);
        double expected_weighted_A = 0.0;
        double expected_weight = 0.0;
        for (const auto &node : nodes) {
            fusion_pb_population_v1 population{};
            check(fusion_c_pb_population(
                      FUSION_ENDPOINT_S, FUSION_PB_LOW_TB,
                      node.relative_energy_J, 0.051, 1.0, &population) ==
                      PB11_STATUS_OK,
                  "population node returns OK");
            const double weight =
                node.quadrature_weight * population.total_cross_section_m2;
            expected_weight += weight;
            expected_weighted_A += weight * node.available_energy_J;
            std::vector<double> node_birth(cells, 0.0);
            fusion_pb_birth_v1 node_source{};
            check(fusion_c_pb_cm_source_grid(
                      node.available_energy_J, q,
                      population.alpha0_peak_fraction, 0.20, 13, 0,
                      0.001 * mev, 0.76, 0.43, 8, 8, cells, edges.data(),
                      node_birth.data(), &node_source) == PB11_STATUS_OK,
                  "per-node source returns OK");
            for (int i = 0; i < cells; ++i) expected[i] += weight * node_birth[i];
        }
        check(relative_error(out.reaction_weight, expected_weight) < 2e-14,
              "reaction measure is the sum of sigma-weighted nodes");
        check(relative_error(out.available_energy_weighted_J,
                             expected_weighted_A) < 2e-14,
              "available energy retains node distribution");
        for (int i = 0; i < cells; ++i)
            check(relative_error(birth[i], expected[i]) < 4e-13,
                  "weighted cell birth matches independent node sum");

        const double number = out.source.mapped_number + out.source.below_number +
                              out.source.above_number;
        const double energy = out.source.mapped_energy_J + out.source.below_energy_J +
                              out.source.above_energy_J;
        check(relative_error(number, 3.0 * out.reaction_weight) < 4e-13,
              "weighted three-alpha number closes");
        check(relative_error(energy, out.available_energy_weighted_J) < 4e-13,
              "weighted CM energy closes");
        check(out.source.alpha0_fraction >= 0.0 &&
                  out.source.alpha0_fraction <= 1.0 &&
                  out.source.broad_alpha1_fraction >= 0.0,
              "weighted source fractions are physical");

        fusion_pb_source_energy_node_v1 bad = nodes[0];
        bad.available_energy_J = std::numeric_limits<double>::quiet_NaN();
        std::fill(birth.begin(), birth.end(), 1.0);
        out.source.mapped_number = -1.0;
        status = fusion_c_pb_source_energy_grid(
            FUSION_ENDPOINT_S, FUSION_PB_LOW_TB, 1, &bad, q, 0.051, 1.0,
            0.20, 13, 0, 0.001 * mev, 0.76, 0.43, 8, 8, cells,
            edges.data(), birth.data(), &out);
        check(status == PB11_STATUS_INVALID_ARGUMENT,
              "nonfinite node is rejected");
        check(std::all_of(birth.begin(), birth.end(), [](double x) { return x == 0.0; }) &&
                  out.source.mapped_number == 0.0,
              "failed energy bridge clears outputs");
        std::cout << "PASS: pB source energy distribution bridge preserves node-wise A and closure\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
