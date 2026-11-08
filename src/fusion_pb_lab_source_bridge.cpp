#include "fusion_pb_lab_source_bridge.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
bool finite_value(double x) { return std::isfinite(x); }
}

extern "C" int fusion_c_pb_lab_source_grid(
    int convention, int node_count, const fusion_pb_lab_event_node_v1 *nodes,
    int cells, const double *edges_J, double *birth,
    fusion_pb_lab_source_v1 *out) {
    if (out) *out = {};
    if (cells > 0 && birth) std::fill(birth, birth + cells, 0.0);
    if (!out || !birth || !edges_J || !nodes)
        return PB11_STATUS_NULL_OUTPUT;
    if ((convention != FUSION_REACTANT_CLASSICAL_BUDGET &&
         convention != FUSION_REACTANT_ON_SHELL) ||
        node_count < 1 || cells < 1 ||
        node_count > std::numeric_limits<int>::max() / 3)
        return PB11_STATUS_INVALID_ARGUMENT;

    try {
        const int packets = 3 * node_count;
        std::vector<double> packet_energy(static_cast<std::size_t>(packets), 0.0);
        std::vector<double> packet_rate(static_cast<std::size_t>(packets), 0.0);
        long double expected_energy = 0.0L;
        long double reaction_weight = 0.0L;
        for (int i = 0; i < node_count; ++i) {
            const fusion_pb_lab_event_node_v1 &node = nodes[i];
            bool finite = finite_value(node.intermediate_q_J) &&
                          finite_value(node.secondary_cosine) &&
                          finite_value(node.secondary_azimuth) &&
                          finite_value(node.reaction_weight);
            for (int j = 0; j < 3; ++j)
                finite = finite && finite_value(node.reactant_a_momentum_kg_m_s[j]) &&
                         finite_value(node.reactant_b_momentum_kg_m_s[j]) &&
                         finite_value(node.product0_direction[j]);
            if (!finite || node.reaction_weight < 0.0)
                return PB11_STATUS_INVALID_ARGUMENT;

            fusion_particle_four_vector_v1 product[3]{};
            fusion_reaction_parent_v1 parent{};
            fusion_boost_ledger_v1 ledger{};
            const int status = fusion_c_reaction_lab_event(
                FUSION_PB11_3ALPHA, convention,
                node.reactant_a_momentum_kg_m_s,
                node.reactant_b_momentum_kg_m_s,
                node.product0_direction, node.intermediate_q_J,
                node.secondary_cosine, node.secondary_azimuth, product,
                &parent, &ledger);
            if (status) return status;
            if (parent.product_count != 3 ||
                !finite_value(parent.expected_product_lab_kinetic_J) ||
                parent.expected_product_lab_kinetic_J < 0.0)
                return PB11_STATUS_NUMERICAL_FAILURE;
            const long double weight = static_cast<long double>(node.reaction_weight);
            reaction_weight += weight;
            expected_energy += weight *
                static_cast<long double>(parent.expected_product_lab_kinetic_J);
            for (int product_index = 0; product_index < 3; ++product_index) {
                const int packet = 3 * i + product_index;
                packet_energy[static_cast<std::size_t>(packet)] =
                    product[product_index].kinetic_energy_J;
                packet_rate[static_cast<std::size_t>(packet)] = node.reaction_weight;
            }
        }
        if (!(reaction_weight > 0.0L) || !std::isfinite(reaction_weight) ||
            !std::isfinite(expected_energy))
            return PB11_STATUS_OUT_OF_RANGE;

        fusion_birth_mapping_v1 mapping{};
        const int status = fusion_c_map_birth_packets(
            cells, edges_J, packets, packet_energy.data(), packet_rate.data(),
            birth, &mapping);
        if (status) return status;
        const long double output_energy =
            static_cast<long double>(mapping.input_energy_W_m3);
        const long double residual = output_energy - expected_energy;
        if (!std::isfinite(output_energy) || !std::isfinite(residual) ||
            std::abs(residual) > 1e-10L * std::max(1.0L, std::abs(expected_energy)))
            return PB11_STATUS_NUMERICAL_FAILURE;

        fusion_pb_lab_source_v1 result{};
        result.source = mapping;
        result.expected_product_lab_energy_J = static_cast<double>(expected_energy);
        result.output_product_lab_energy_J = mapping.input_energy_W_m3;
        result.energy_residual_J = static_cast<double>(residual);
        result.reaction_weight = static_cast<double>(reaction_weight);
        result.node_count = node_count;
        result.convention = convention;
        *out = result;
        return PB11_STATUS_OK;
    } catch (...) {
        return PB11_STATUS_EXCEPTION;
    }
}
