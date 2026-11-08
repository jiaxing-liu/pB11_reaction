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

#ifdef __cplusplus
}
#endif
#endif
