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

namespace {
bool close_ledger(long double actual, long double expected) {
    const long double scale = std::max({1.0L, std::abs(actual), std::abs(expected)});
    return std::isfinite(actual) && std::isfinite(expected) &&
           std::abs(actual - expected) <= 1.0e-12L * scale;
}
}

extern "C" int fusion_c_pb_lab_source_grid_v2(
    int convention, int node_count, const fusion_pb_lab_event_node_v1 *nodes,
    const fusion_pb_lab_event_contract_v2 *contracts, int cells,
    const double *edges_J, double *birth, fusion_pb_lab_source_v2 *out) {
    if (out) *out = {};
    if (cells > 0 && birth) std::fill(birth, birth + cells, 0.0);
    if (!out || !contracts)
        return PB11_STATUS_NULL_OUTPUT;
    if (!nodes || !edges_J || !birth)
        return PB11_STATUS_NULL_OUTPUT;
    if (node_count < 1 || cells < 1 ||
        node_count > std::numeric_limits<int>::max() / 3)
        return PB11_STATUS_INVALID_ARGUMENT;

    long double probability_sum = 0.0L;
    long double events = 0.0L;
    long double proton_debit = 0.0L;
    long double boron_debit = 0.0L;
    long double alpha_number = 0.0L;
    long double alpha_energy = 0.0L;
    long double q_energy = 0.0L;
    for (int i = 0; i < node_count; ++i) {
        const fusion_pb_lab_event_contract_v2 &c = contracts[i];
        const double values[] = {c.event_rate_m3_s, c.branch_probability,
                                 c.proton_debit_m3_s, c.boron_debit_m3_s,
                                 c.alpha_born_number_m3_s,
                                 c.alpha_born_energy_J_m3_s,
                                 c.q_energy_J_m3_s};
        for (double value : values)
            if (!finite_value(value) || value < 0.0)
                return PB11_STATUS_INVALID_ARGUMENT;
        if (c.branch_probability > 1.0)
            return PB11_STATUS_INVALID_ARGUMENT;
        const long double event = static_cast<long double>(c.event_rate_m3_s) *
                                  static_cast<long double>(c.branch_probability);
        if (!close_ledger(c.proton_debit_m3_s, event) ||
            !close_ledger(c.boron_debit_m3_s, event) ||
            !close_ledger(c.alpha_born_number_m3_s, 3.0L * event))
            return PB11_STATUS_INVALID_ARGUMENT;
        probability_sum += static_cast<long double>(c.branch_probability);
        events += event;
        proton_debit += static_cast<long double>(c.proton_debit_m3_s);
        boron_debit += static_cast<long double>(c.boron_debit_m3_s);
        alpha_number += static_cast<long double>(c.alpha_born_number_m3_s);
        alpha_energy += static_cast<long double>(c.alpha_born_energy_J_m3_s);
        q_energy += static_cast<long double>(c.q_energy_J_m3_s);
    }
    if (!close_ledger(probability_sum, 1.0L))
        return PB11_STATUS_INVALID_ARGUMENT;
    if (!(events > 0.0L) || !std::isfinite(events))
        return PB11_STATUS_OUT_OF_RANGE;

    fusion_pb_lab_source_v1 source{};
    const int status = fusion_c_pb_lab_source_grid(
        convention, node_count, nodes, cells, edges_J, birth, &source);
    if (status) return status;

    const double source_values[] = {
        source.expected_product_lab_energy_J,
        source.output_product_lab_energy_J,
        source.energy_residual_J,
        source.reaction_weight,
        source.source.input_number_m3_s,
        source.source.input_energy_W_m3,
        source.source.mapped_number_m3_s,
        source.source.mapped_energy_W_m3,
        source.source.below_number_m3_s,
        source.source.below_energy_W_m3,
        source.source.above_number_m3_s,
        source.source.above_energy_W_m3,
        source.source.number_residual_m3_s,
        source.source.energy_residual_W_m3};
    for (double value : source_values) {
        if (!finite_value(value)) {
            std::fill(birth, birth + cells, 0.0);
            *out = {};
            return PB11_STATUS_NUMERICAL_FAILURE;
        }
    }

    const double events_out = static_cast<double>(events);
    const double proton_out = static_cast<double>(proton_debit);
    const double boron_out = static_cast<double>(boron_debit);
    const double alpha_number_out = static_cast<double>(alpha_number);
    const double alpha_energy_out = static_cast<double>(alpha_energy);
    const double q_energy_out = static_cast<double>(q_energy);
    const double aggregate_values[] = {events_out, proton_out, boron_out,
                                       alpha_number_out, alpha_energy_out,
                                       q_energy_out};
    for (double value : aggregate_values) {
        if (!finite_value(value)) {
            std::fill(birth, birth + cells, 0.0);
            *out = {};
            return PB11_STATUS_NUMERICAL_FAILURE;
        }
    }

    out->source = source;
    out->events_m3_s = events_out;
    out->proton_debit_m3_s = proton_out;
    out->boron_debit_m3_s = boron_out;
    out->alpha_born_number_m3_s = alpha_number_out;
    out->alpha_born_energy_J_m3_s = alpha_energy_out;
    out->q_energy_J_m3_s = q_energy_out;
    out->contract_valid = 1;
    out->node_count = node_count;
    out->convention = convention;
    return PB11_STATUS_OK;
}
