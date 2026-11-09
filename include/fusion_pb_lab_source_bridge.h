#ifndef FUSION_PB_LAB_SOURCE_BRIDGE_H
#define FUSION_PB_LAB_SOURCE_BRIDGE_H

#include "fusion_products.h"
#include "fusion_reaction_event.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct fusion_pb_lab_event_node_v1 {
    double reactant_a_momentum_kg_m_s[3];
    double reactant_b_momentum_kg_m_s[3];
    double product0_direction[3];
    double intermediate_q_J;
    double secondary_cosine;
    double secondary_azimuth;
    double reaction_weight;
} fusion_pb_lab_event_node_v1;

typedef struct fusion_pb_lab_source_v1 {
    fusion_birth_mapping_v1 source;
    double expected_product_lab_energy_J;
    double output_product_lab_energy_J;
    double energy_residual_J;
    double reaction_weight;
    int node_count;
    int convention;
} fusion_pb_lab_source_v1;

/* Caller-owned event accounting for the v2 bridge.  These values are
 * independent of reaction_weight: the latter remains external birth
 * bookkeeping for the v1 product mapper.  Each node describes one explicit
 * p+B11 -> 3 alpha branch contribution.  event_rate_m3_s is the rate before
 * the supplied branch probability is applied.  The debit and birth fields
 * must satisfy the three-alpha stoichiometry for event_rate*probability.
 * q_energy_J_m3_s is caller-supplied nuclear Q bookkeeping; this bridge never
 * infers a Q value from masses or a probability table.
 */
typedef struct fusion_pb_lab_event_contract_v2 {
    double event_rate_m3_s;
    double branch_probability;
    double proton_debit_m3_s;
    double boron_debit_m3_s;
    double alpha_born_number_m3_s;
    double alpha_born_energy_J_m3_s;
    double q_energy_J_m3_s;
} fusion_pb_lab_event_contract_v2;

typedef struct fusion_pb_lab_source_v2 {
    fusion_pb_lab_source_v1 source;
    double events_m3_s;
    double proton_debit_m3_s;
    double boron_debit_m3_s;
    double alpha_born_number_m3_s;
    double alpha_born_energy_J_m3_s;
    double q_energy_J_m3_s;
    int contract_valid;
    int node_count;
    int convention;
} fusion_pb_lab_source_v2;

/* Compose an explicitly sampled p-B11 laboratory source from deterministic
 * event inputs. Each node supplies reactant momenta, a unit product-0 CM
 * direction, the pB sequential q/cosine/azimuth, and a caller-owned reaction
 * weight. The reaction weight must already contain the selected probability,
 * relative-speed and quadrature measure; this function inserts no population,
 * branch, angular, density or identical-pair factor. Convention is the same
 * classical-budget/on-shell choice as fusion_c_reaction_lab_event.
 *
 * The three product kinetic energies are mapped onto the supplied arithmetic
 * center grid. Below/above-center-hull number and energy remain explicit in
 * source; they are never clipped or thermalized. expected_product_lab_energy_J
 * is the sum of the deterministic event ledger, while source.input_energy is
 * the returned product-energy sum. All outputs clear on failure, inputs stay
 * unchanged, and no state or random generator is retained.
 */
int fusion_c_pb_lab_source_grid(
    int convention, int node_count, const fusion_pb_lab_event_node_v1 *nodes,
    int cells, const double *edges_J, double *birth,
    fusion_pb_lab_source_v1 *out);

/* Compose the same deterministic product source while validating an explicit
 * caller-owned event/fuel/Q ledger.  Branch probabilities must be finite,
 * nonnegative and sum to one; each node must satisfy p+B11 -> 3 alpha
 * stoichiometry after its probability is applied.  Missing or invalid event
 * data clears every output and returns an error.  No nuclear probabilities,
 * spectra, fuel debit or Q value is inferred here.
 */
int fusion_c_pb_lab_source_grid_v2(
    int convention, int node_count, const fusion_pb_lab_event_node_v1 *nodes,
    const fusion_pb_lab_event_contract_v2 *contracts, int cells,
    const double *edges_J, double *birth, fusion_pb_lab_source_v2 *out);

#ifdef __cplusplus
}
#endif
#endif
