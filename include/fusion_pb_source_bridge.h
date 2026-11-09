#ifndef FUSION_PB_SOURCE_BRIDGE_H
#define FUSION_PB_SOURCE_BRIDGE_H
#include "fusion_pb_birth.h"
#include "fusion_pb_population.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct fusion_pb_source_node_v1 {
    double relative_energy_J; /* p-B relative CM energy */
    double quadrature_weight; /* nonnegative entry-node measure */
} fusion_pb_source_node_v1;

typedef struct fusion_pb_source_bridge_v1 {
    fusion_pb_birth_v1 source;
    double reaction_weight;
    double alpha0_peak_fraction;
    double narrow_remainder_fraction;
    double other_remainder_fraction;
    double continuum_extrapolated_fraction;
    int node_count;
} fusion_pb_source_bridge_v1;

typedef struct fusion_pb_source_energy_node_v1 {
    double relative_energy_J; /* p-B relative CM energy */
    double available_energy_J; /* event CM kinetic energy, including Q */
    double quadrature_weight; /* caller-owned reaction-measure weight */
} fusion_pb_source_energy_node_v1;

typedef struct fusion_pb_source_energy_v1 {
    fusion_pb_birth_v1 source; /* weighted source; units follow the weights */
    double reaction_weight; /* sum(weight*sigma), no density factor */
    double available_energy_weighted_J; /* sum(weight*sigma*A) */
    double alpha0_peak_fraction; /* reaction-weighted diagnostic */
    double narrow_remainder_fraction; /* reaction-weighted diagnostic */
    double other_remainder_fraction; /* reaction-weighted diagnostic */
    double continuum_extrapolated_fraction; /* weighted coverage diagnostic */
    int node_count;
} fusion_pb_source_energy_v1;

/* Explicit policy for the two population remainders.  REPORT_ONLY preserves
 * the existing diagnostic behavior; REJECT makes an incomplete composition a
 * hard source-domain failure when unresolved_fraction exceeds the caller's
 * tolerance.  No default tolerance is hidden in the library. */
enum fusion_pb_unresolved_policy_v1 {
    FUSION_PB_UNRESOLVED_REPORT_ONLY = 0,
    FUSION_PB_UNRESOLVED_REJECT = 1
};

/* Versioned policy wrappers.  The legacy functions above remain REPORT_ONLY
 * for ABI compatibility.  Outputs clear on policy rejection. */
int fusion_c_pb_source_composition_grid_policy(
    int continuation, int pb_low, int node_count,
    const fusion_pb_source_node_v1 *nodes,
    double narrow_peak, double continuum_scale, double low_alpha1_fraction,
    double available_energy_J, double q_J,
    int broad_mode, int fsci_policy, double cutoff_J, double k, double phase,
    int nq, int ncos, int cells, const double *edges_J, double *birth,
    int unresolved_policy, double unresolved_tolerance,
    fusion_pb_source_bridge_v1 *out);

int fusion_c_pb_source_energy_grid_policy(
    int continuation, int pb_low, int node_count,
    const fusion_pb_source_energy_node_v1 *nodes, double q_J,
    double narrow_peak, double continuum_scale, double low_alpha1_fraction,
    int broad_mode, int fsci_policy, double cutoff_J, double k, double phase,
    int nq, int ncos, int cells, const double *edges_J, double *birth,
    int unresolved_policy, double unresolved_tolerance,
    fusion_pb_source_energy_v1 *out);

/* Compose a CM three-alpha source from caller-owned entry-energy nodes.
 * Each node is evaluated with fusion_c_pb_population; its total cross section
 * times quadrature_weight supplies the reaction measure used for fractions.
 * The resulting alpha0_peak fraction supplies f0. low_alpha1_fraction is a
 * mandatory caller-supplied flow fraction; population remainders are diagnostics
 * only and are never interpreted as an angular or alpha1 branch. This is
 * an explicit engineering mapping of the population labels; no angular model
 * or experimental fit is inferred. narrow_peak and continuum_scale are
 * mandatory caller inputs and are forwarded unchanged to the population API.
 * A/q, source-grid controls, edges and outputs have the same units/contracts
 * as fusion_c_pb_cm_source_grid. All outputs are cleared on failure; no state.
 */
int fusion_c_pb_source_composition_grid(
    int continuation, int pb_low, int node_count,
    const fusion_pb_source_node_v1 *nodes,
    double narrow_peak, double continuum_scale, double low_alpha1_fraction,
    double available_energy_J, double q_J,
    int broad_mode, int fsci_policy, double cutoff_J, double k, double phase,
    int nq, int ncos, int cells, const double *edges_J, double *birth,
    fusion_pb_source_bridge_v1 *out);

/* Compose a source while retaining the caller's reacting-energy distribution.
 * Each node is evaluated independently: its total cross section multiplies
 * quadrature_weight, and its own available_energy_J is passed to the CM
 * birth model.  The weights must contain whatever relative-speed and
 * quadrature measure the caller has selected; no density or hidden Maxwellian
 * factor is inserted here.  Outputs are sums over the reaction measure, so
 * source.number/energy and the closure residuals scale with reaction_weight.
 * The three population fractions are reaction-weighted diagnostics; the
 * low-alpha1 fraction remains an explicit caller input and is never inferred
 * from either population remainder.  A single node is the exact per-event
 * bridge, while multiple nodes avoid replacing the distribution by its mean
 * energy.  All arrays are caller-owned, nonoverlapping, and outputs clear on
 * failure; no accepted state is retained.
 */
int fusion_c_pb_source_energy_grid(
    int continuation, int pb_low, int node_count,
    const fusion_pb_source_energy_node_v1 *nodes, double q_J,
    double narrow_peak, double continuum_scale, double low_alpha1_fraction,
    int broad_mode, int fsci_policy, double cutoff_J, double k, double phase,
    int nq, int ncos, int cells, const double *edges_J, double *birth,
    fusion_pb_source_energy_v1 *out);

#ifdef __cplusplus
}
#endif
#endif
