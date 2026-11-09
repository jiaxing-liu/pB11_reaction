#include "fusion_pb_source_bridge.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
bool finite_value(double x) { return std::isfinite(x); }

int validate_unresolved_policy(int policy, double tolerance) {
    if (policy != FUSION_PB_UNRESOLVED_REPORT_ONLY &&
        policy != FUSION_PB_UNRESOLVED_REJECT)
        return PB11_STATUS_INVALID_ARGUMENT;
    if (!finite_value(tolerance) || tolerance < 0.0 || tolerance > 1.0)
        return PB11_STATUS_OUT_OF_RANGE;
    return PB11_STATUS_OK;
}

template <typename Output>
int reject_unresolved(int policy, double tolerance, int cells, double *birth,
                      Output *out, double unresolved) {
    const int policy_status = validate_unresolved_policy(policy, tolerance);
    if (policy_status != PB11_STATUS_OK) {
        if (out) *out = {};
        if (cells > 0 && birth) std::fill(birth, birth + cells, 0.0);
        return policy_status;
    }
    if (policy == FUSION_PB_UNRESOLVED_REJECT && unresolved > tolerance) {
        *out = {};
        if (cells > 0 && birth) std::fill(birth, birth + cells, 0.0);
        return PB11_STATUS_OUT_OF_RANGE;
    }
    return PB11_STATUS_OK;
}
}

extern "C" int fusion_c_pb_source_composition_grid_policy(
    int continuation, int pb_low, int node_count,
    const fusion_pb_source_node_v1 *nodes,
    double narrow_peak, double continuum_scale, double low_alpha1_fraction,
    double available_energy_J, double q_J,
    int broad_mode, int fsci_policy, double cutoff_J, double k, double phase,
    int nq, int ncos, int cells, const double *edges_J, double *birth,
    int unresolved_policy, double unresolved_tolerance,
    fusion_pb_source_bridge_v1 *out) {
    const int policy_status = validate_unresolved_policy(unresolved_policy,
                                                         unresolved_tolerance);
    if (policy_status != PB11_STATUS_OK) {
        if (out) *out = {};
        if (cells > 0 && birth) std::fill(birth, birth + cells, 0.0);
        return policy_status;
    }
    const int status = fusion_c_pb_source_composition_grid(
        continuation, pb_low, node_count, nodes, narrow_peak, continuum_scale,
        low_alpha1_fraction, available_energy_J, q_J, broad_mode, fsci_policy,
        cutoff_J, k, phase, nq, ncos, cells, edges_J, birth, out);
    if (status != PB11_STATUS_OK) return status;
    return reject_unresolved(unresolved_policy, unresolved_tolerance, cells,
                             birth, out,
                             out->narrow_remainder_fraction +
                                 out->other_remainder_fraction);
}

extern "C" int fusion_c_pb_source_energy_grid_policy(
    int continuation, int pb_low, int node_count,
    const fusion_pb_source_energy_node_v1 *nodes, double q_J,
    double narrow_peak, double continuum_scale, double low_alpha1_fraction,
    int broad_mode, int fsci_policy, double cutoff_J, double k, double phase,
    int nq, int ncos, int cells, const double *edges_J, double *birth,
    int unresolved_policy, double unresolved_tolerance,
    fusion_pb_source_energy_v1 *out) {
    const int policy_status = validate_unresolved_policy(unresolved_policy,
                                                         unresolved_tolerance);
    if (policy_status != PB11_STATUS_OK) {
        if (out) *out = {};
        if (cells > 0 && birth) std::fill(birth, birth + cells, 0.0);
        return policy_status;
    }
    const int status = fusion_c_pb_source_energy_grid(
        continuation, pb_low, node_count, nodes, q_J, narrow_peak,
        continuum_scale, low_alpha1_fraction, broad_mode, fsci_policy,
        cutoff_J, k, phase, nq, ncos, cells, edges_J, birth, out);
    if (status != PB11_STATUS_OK) return status;
    return reject_unresolved(unresolved_policy, unresolved_tolerance, cells,
                             birth, out,
                             out->narrow_remainder_fraction +
                                 out->other_remainder_fraction);
}

extern "C" int fusion_c_pb_source_composition_grid(
    int continuation, int pb_low, int node_count,
    const fusion_pb_source_node_v1 *nodes,
    double narrow_peak, double continuum_scale, double low_alpha1_fraction,
    double available_energy_J, double q_J,
    int broad_mode, int fsci_policy, double cutoff_J, double k, double phase,
    int nq, int ncos, int cells, const double *edges_J, double *birth,
    fusion_pb_source_bridge_v1 *out) {
    if (out) *out = {};
    if (cells > 0 && birth) std::fill(birth, birth + cells, 0.0);
    if (!out || !birth || !edges_J || !nodes)
        return PB11_STATUS_NULL_OUTPUT;
    if (node_count < 1 || cells < 1) return PB11_STATUS_INVALID_ARGUMENT;
    if (!finite_value(low_alpha1_fraction) || low_alpha1_fraction < 0.0 || low_alpha1_fraction > 1.0)
        return PB11_STATUS_OUT_OF_RANGE;
    if (!finite_value(available_energy_J) || !finite_value(q_J) || available_energy_J <= 0.0 ||
        q_J < 0.0 || q_J > available_energy_J)
        return PB11_STATUS_OUT_OF_RANGE;
    for (int i = 0; i < node_count; ++i) {
        if (!finite_value(nodes[i].relative_energy_J) || !finite_value(nodes[i].quadrature_weight) ||
            nodes[i].relative_energy_J < 0.0 || nodes[i].quadrature_weight < 0.0)
            return PB11_STATUS_INVALID_ARGUMENT;
    }
    double wsum = 0.0, f0 = 0.0, fn = 0.0, fo = 0.0, fx = 0.0;
    for (int i = 0; i < node_count; ++i) {
        fusion_pb_population_v1 p{};
        const int status = fusion_c_pb_population(continuation, pb_low,
            nodes[i].relative_energy_J, narrow_peak, continuum_scale, &p);
        if (status) return status;
        const double w = nodes[i].quadrature_weight * p.total_cross_section_m2;
        if (!finite_value(w) || w < 0.0) return PB11_STATUS_NUMERICAL_FAILURE;
        wsum += w;
        f0 += w * p.alpha0_peak_fraction;
        fn += w * p.narrow_remainder_fraction;
        fo += w * p.other_remainder_fraction;
        fx += w * p.continuum_extrapolated_fraction;
    }
    if (!(wsum > 0.0) || !finite_value(wsum)) return PB11_STATUS_OUT_OF_RANGE;
    f0 /= wsum; fn /= wsum; fo /= wsum; fx /= wsum;
    if (!finite_value(f0) || !finite_value(fn) || !finite_value(fo) || !finite_value(fx) ||
        f0 < 0.0 || fn < 0.0 || fo < 0.0 || std::abs(f0 + fn + fo - 1.0) > 2e-12)
        return PB11_STATUS_NUMERICAL_FAILURE;
    fusion_pb_birth_v1 source{};
    const int status = fusion_c_pb_cm_source_grid(
        available_energy_J, q_J, f0, low_alpha1_fraction, broad_mode, fsci_policy, cutoff_J, k,
        phase, nq, ncos, cells, edges_J, birth, &source);
    if (status) return status;
    out->source = source;
    out->reaction_weight = wsum;
    out->alpha0_peak_fraction = f0;
    out->narrow_remainder_fraction = fn;
    out->other_remainder_fraction = fo;
    out->continuum_extrapolated_fraction = fx;
    out->node_count = node_count;
    return PB11_STATUS_OK;
}

extern "C" int fusion_c_pb_source_energy_grid(
    int continuation, int pb_low, int node_count,
    const fusion_pb_source_energy_node_v1 *nodes, double q_J,
    double narrow_peak, double continuum_scale, double low_alpha1_fraction,
    int broad_mode, int fsci_policy, double cutoff_J, double k, double phase,
    int nq, int ncos, int cells, const double *edges_J, double *birth,
    fusion_pb_source_energy_v1 *out) {
    if (out) *out = {};
    if (cells > 0 && birth) std::fill(birth, birth + cells, 0.0);
    if (!out || !birth || !edges_J || !nodes)
        return PB11_STATUS_NULL_OUTPUT;
    if (node_count < 1 || cells < 1)
        return PB11_STATUS_INVALID_ARGUMENT;
    if (!finite_value(q_J) || q_J < 0.0)
        return PB11_STATUS_OUT_OF_RANGE;
    if (!finite_value(low_alpha1_fraction) || low_alpha1_fraction < 0.0 ||
        low_alpha1_fraction > 1.0)
        return PB11_STATUS_OUT_OF_RANGE;

    try {
        std::vector<long double> accumulated(static_cast<std::size_t>(cells), 0.0L);
        long double reaction_weight = 0.0L;
        long double weighted_A = 0.0L;
        long double weighted_f0 = 0.0L, weighted_fn = 0.0L;
        long double weighted_fo = 0.0L, weighted_fx = 0.0L;
        long double mapped_number = 0.0L, mapped_energy = 0.0L;
        long double below_number = 0.0L, below_energy = 0.0L;
        long double above_number = 0.0L, above_energy = 0.0L;
        long double weighted_primary = 0.0L, weighted_secondary_min = 0.0L;
        long double weighted_secondary_max = 0.0L;

        for (int i = 0; i < node_count; ++i) {
            const fusion_pb_source_energy_node_v1 &node = nodes[i];
            if (!finite_value(node.relative_energy_J) ||
                !finite_value(node.available_energy_J) ||
                !finite_value(node.quadrature_weight) ||
                node.relative_energy_J < 0.0 || node.available_energy_J <= 0.0 ||
                node.quadrature_weight < 0.0)
                return PB11_STATUS_INVALID_ARGUMENT;

            fusion_pb_population_v1 population{};
            int status = fusion_c_pb_population(
                continuation, pb_low, node.relative_energy_J, narrow_peak,
                continuum_scale, &population);
            if (status) return status;
            const long double w = static_cast<long double>(node.quadrature_weight) *
                                  static_cast<long double>(population.total_cross_section_m2);
            if (!(w >= 0.0L) || !std::isfinite(w))
                return PB11_STATUS_NUMERICAL_FAILURE;
            if (w == 0.0L) continue;

            std::vector<double> node_birth(static_cast<std::size_t>(cells), 0.0);
            fusion_pb_birth_v1 node_source{};
            status = fusion_c_pb_cm_source_grid(
                node.available_energy_J, q_J,
                population.alpha0_peak_fraction, low_alpha1_fraction,
                broad_mode, fsci_policy, cutoff_J, k, phase, nq, ncos, cells,
                edges_J, node_birth.data(), &node_source);
            if (status) return status;

            reaction_weight += w;
            weighted_A += w * static_cast<long double>(node.available_energy_J);
            weighted_f0 += w * static_cast<long double>(node_source.alpha0_fraction);
            weighted_fn += w * static_cast<long double>(
                population.narrow_remainder_fraction);
            weighted_fo += w * static_cast<long double>(
                population.other_remainder_fraction);
            weighted_fx += w * static_cast<long double>(
                population.continuum_extrapolated_fraction);
            weighted_primary += w * static_cast<long double>(
                node_source.primary_alpha0_energy_J);
            weighted_secondary_min += w * static_cast<long double>(
                node_source.secondary_min_J);
            weighted_secondary_max += w * static_cast<long double>(
                node_source.secondary_max_J);
            mapped_number += w * static_cast<long double>(node_source.mapped_number);
            mapped_energy += w * static_cast<long double>(node_source.mapped_energy_J);
            below_number += w * static_cast<long double>(node_source.below_number);
            below_energy += w * static_cast<long double>(node_source.below_energy_J);
            above_number += w * static_cast<long double>(node_source.above_number);
            above_energy += w * static_cast<long double>(node_source.above_energy_J);
            for (int cell = 0; cell < cells; ++cell)
                accumulated[static_cast<std::size_t>(cell)] +=
                    w * static_cast<long double>(node_birth[static_cast<std::size_t>(cell)]);
        }

        if (!(reaction_weight > 0.0L) || !std::isfinite(reaction_weight))
            return PB11_STATUS_OUT_OF_RANGE;
        for (long double value : accumulated)
            if (!std::isfinite(value) || value < 0.0L ||
                value > static_cast<long double>(std::numeric_limits<double>::max()))
                return PB11_STATUS_NUMERICAL_FAILURE;

        const long double total_number = mapped_number + below_number + above_number;
        const long double total_energy = mapped_energy + below_energy + above_energy;
        const long double number_residual = 3.0L * reaction_weight - total_number;
        const long double energy_residual = weighted_A - total_energy;
        if (!std::isfinite(total_number) || !std::isfinite(total_energy) ||
            !std::isfinite(number_residual) || !std::isfinite(energy_residual) ||
            std::abs(number_residual) > 3e-12L * std::max(1.0L, reaction_weight) ||
            std::abs(energy_residual) > 1e-12L * std::max(1.0L, std::abs(weighted_A)))
            return PB11_STATUS_NUMERICAL_FAILURE;

        fusion_pb_source_energy_v1 result{};
        result.source.mapped_number = static_cast<double>(mapped_number);
        result.source.mapped_energy_J = static_cast<double>(mapped_energy);
        result.source.below_number = static_cast<double>(below_number);
        result.source.below_energy_J = static_cast<double>(below_energy);
        result.source.above_number = static_cast<double>(above_number);
        result.source.above_energy_J = static_cast<double>(above_energy);
        result.source.number_residual = static_cast<double>(number_residual);
        result.source.energy_residual_J = static_cast<double>(energy_residual);
        result.source.alpha0_fraction = static_cast<double>(weighted_f0 / reaction_weight);
        result.source.low_alpha1_fraction = low_alpha1_fraction;
        result.source.broad_alpha1_fraction =
            1.0 - result.source.alpha0_fraction - low_alpha1_fraction;
        result.source.primary_alpha0_energy_J = static_cast<double>(
            weighted_primary / reaction_weight);
        result.source.secondary_min_J = static_cast<double>(
            weighted_secondary_min / reaction_weight);
        result.source.secondary_max_J = static_cast<double>(
            weighted_secondary_max / reaction_weight);
        result.reaction_weight = static_cast<double>(reaction_weight);
        result.available_energy_weighted_J = static_cast<double>(weighted_A);
        result.alpha0_peak_fraction = result.source.alpha0_fraction;
        result.narrow_remainder_fraction = static_cast<double>(
            weighted_fn / reaction_weight);
        result.other_remainder_fraction = static_cast<double>(
            weighted_fo / reaction_weight);
        result.continuum_extrapolated_fraction = static_cast<double>(
            weighted_fx / reaction_weight);
        result.node_count = node_count;
        for (int cell = 0; cell < cells; ++cell)
            birth[cell] = static_cast<double>(accumulated[static_cast<std::size_t>(cell)]);
        *out = result;
        return PB11_STATUS_OK;
    } catch (...) {
        return PB11_STATUS_EXCEPTION;
    }
}
