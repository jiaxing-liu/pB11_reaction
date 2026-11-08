#include "fusion_pb_source_bridge.h"
#include <cmath>
#include <vector>
#include <algorithm>

namespace {
bool finite_value(double x) { return std::isfinite(x); }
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
