#ifndef FUSION_COUPLED_THERMAL_H
#define FUSION_COUPLED_THERMAL_H
#include "fusion_thermal_birth.h"
#include "fusion_birth_table.h"
#include "fusion_source_state.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef struct fusion_inert_ion_v1 {
 double density_m3, mass_kg, mean_charge_squared;
} fusion_inert_ion_v1;
typedef struct fusion_coupled_thermal_options_v1 {
 fusion_thermal_birth_options_v1 birth;
 double max_source_rate_error, max_source_debit_error;
 double handoff_max_L1, handoff_max_mean_error;
 int channels[5], handoff_enabled;
} fusion_coupled_thermal_options_v1;
typedef struct fusion_coupled_thermal_v1 {
 fusion_source_ledger_v1 ledger;
 /* Extra, non-network ion baths have their own heat account, summed over
  * inert species for each fast species. Never label these as H or e heat.
  * ledger ALONE is insufficient for source_state_v1_stage if these are nonzero.
  * This complete trial needs an atomic thermal/kinetic owner before host use. */
 double inert_ion_heat_J_m3[6];
 double electron_energy_J_m3, ion_energy_J_m3;
 double particle_residual_m3[6], energy_residual_J_m3;
 double max_source_rate_discrepancy, max_source_debit_discrepancy;
 double handoff_L1[6], handoff_mean_error[6];
 int handoff_projected[6];
} fusion_coupled_thermal_v1;
/* Optional observations of one successful local source/collision trial.
 * Arrays use canonical species order, amounts per m^3 per step. Candidate N/U
 * are T AFTER FP/escape and BEFORE any fluid handoff or spatial/work operator.
 * S-to-T transfers are internal kinetic amounts, never additional fluid sources.
 * target_kT_J is the sequential mixed-pool target actually tested; zero when
 * no test was performed. tested=1 only for enabled handoff with nonempty T.
 * Consult out.handoff_L1/mean_error/projected for the measured test outcome.
 * These observations are not accepted state and clear completely on failure.
 * Existing result layouts and trial entry points are unchanged. */
typedef struct fusion_handoff_diagnostics_v1 {
 double candidate_number_m3[6], candidate_energy_J_m3[6];
 double transferred_number_m3[6], transferred_energy_J_m3[6];
 double target_kT_J[6];
 int tested[6];
} fusion_handoff_diagnostics_v1;
/* Signed FLUID increments for one step, derived from explicit source amounts.
 * This preserves weak source signals even when final-old thermal inventories
 * would round to zero. Number m^-3, energies J/m^3; no division by dt/volume.
 * This does not advance state or validate complete nuclear/kinetic conservation.
 * Use a validated coupled ledger. All ledger amounts must be finite and
 * nonnegative except the signed heat fields; inert_heat[6] is signed/required.
 * Handoff energy corrections are already in heat_to_bath and counted once.
 * External births/escape are FAST amounts, not direct fluid sources.
 * Inputs/output must not overlap. All output fields clear on failure. */
typedef struct fusion_thermal_increment_v1 {
 double thermal_number_m3[6];
 double electron_energy_J_m3, ion_energy_J_m3;
} fusion_thermal_increment_v1;
int fusion_c_coupled_thermal_increment(const fusion_source_ledger_v1 *ledger,
 const double inert_heat_J_m3[6],fusion_thermal_increment_v1 *out);
/* Explicit step numerical energy transfer TO the ion reservoir, six signed
 * J/m3 amounts. Sum directly with raw physical terms before output rounding;
 * never add to an already rounded legacy ion increment. Particle/electron
 * increments unchanged. Required finite numerical array; output clears on
 * failure. No dt/volume division or update of caller state. Pass separately
 * preserved numerical-state/floor accounts; do not also include them in heat. */
int fusion_c_coupled_numerical_increment(const fusion_source_ledger_v1 *ledger,
 const double inert_heat_J_m3[6],const double numerical_ion_J_m3[6],
 fusion_thermal_increment_v1 *out);
/* Stateless local trial: common thermal-ion temperature, separate electrons.
 * Thermal ion energy includes the six network species AND explicit inert ions.
 * Inert densities do not evolve here. Electron density is supplied/frozen for
 * the trial; host owns charge balance, ionization and boundary electron fluxes.
 * Bare nuclear rates, nuclear charges for fast ions, supplied <Z_i^2> for baths.
 * No implicit ionization energy, geometry, transport, radiation or fueling.
 *
 * Split: freeze nuclear coefficients at old Ti; simultaneous backward-Euler
 * fuel depletion; integrate birth packets; freeze Coulomb baths at depleted
 * common Ti; implicit two-component FP; feed signed collision heat back to
 * Ue/Ui; optional measured handoff into a self-consistent mixed ion pool.
 * First-order splitting, NOT a converged implicit bath iteration. Time/source/
 * grid convergence and dilute NR collision validity remain caller obligations.
 *
 * cells 1..100000; inert_count 0..32. Grid in J; populations cell-integrated
 * m^-3, arrays old/trial_s,t and external_birth,escape are [6*cells], species
 * major. external_birth m^-3 s^-1 enters S; escape s^-1 is a physical caller
 * policy carrying particle/energy explicitly. Coulomb logs are positive,
 * [6*(7+inert_count)] fast-major, baths electron, network0..5, then inert ions.
 * thermal_charge_squared[6] is <Z^2>, not <Z> squared for a charge mixture.
 * birth.pb_low selects only pB; other channels use their native low model.
 * Every array required except inert when count=0. Arrays must not overlap.
 *
 * Charged nuclear grid spill rejects the entire trial; enlarge the grid.
 * Neutrons are returned as separate full birth number/energy, including their
 * grid spills. They are not an automatic local heat source. Source rate/debit
 * discrepancies must satisfy explicit options before burn; success still does
 * not certify pB angular/source-proxy convergence or differential data.
 *
 * Handoff processes species0..5 sequentially. For each complete T candidate,
 * targetTi=2*(Ui+Ucandidate)/(3*(Nthermal+Ninert+Ncandidate)); the measured
 * shape/energy gates apply at that target. On pass, fluid energy and signed
 * correction sum to removed kinetic energy and final common Ti equals target.
 * The correction is accounted to that species' thermal-ion ledger column.
 * Species-order/splitting sensitivity must be checked. S->T is internal, not ash.
 *
 * Output amounts are per step. Caller must accept/discard thermal N/U and both
 * kinetic arrays atomically; repeated trials have no accumulated state. All
 * Residual checks include explicit double-roundoff allowance from the actual
 * stored thermal and kinetic inventories, not a unit-sized absolute floor.
 * outputs clear on failure for valid dimensions; accepted inputs unchanged.
 * For development source-integration experiments only, setting
 * BALDUR_FUSION_THERMAL_BURN_SUBSTEPS to an integer 2..64 repeats the frozen-
 * coefficient thermal-burn solve inside each coupled trial. The default is 1;
 * Coulomb, transport, floor, fast-birth, handoff and outer host operators are
 * not substepped, so this opt-in does not by itself establish full coupled
 * convergence or change the production default.
 * For a separate development source-integration experiment,
 * BALDUR_FUSION_FAST_SOURCE_SUBSTEPS=2..64 repeats only the frozen-coefficient
 * target-network depletion and carries fast/target number-energy state between
 * substeps. Birth-spectrum quadrature, Coulomb, transport, floors, handoff and
 * outer host operators remain unsplit; the default is 1.
 */
int fusion_c_coupled_thermal_trial(double dt_s,
 const fusion_coupled_thermal_options_v1 *options,int cells,const double *edges_J,
 const double thermal_number_m3[6],double electron_energy_J_m3,double ion_energy_J_m3,
 double electron_density_m3,const double thermal_charge_squared[6],
 int inert_count,const fusion_inert_ion_v1 *inert,const double *coulomb_logs,
 const double *old_s_m3,const double *old_t_m3,const double *external_birth_m3_s,
 const double *escape_s_inv,double trial_thermal_number_m3[6],
 double *trial_s_m3,double *trial_t_m3,fusion_coupled_thermal_v1 *out);
/* Additive table-backed variant. tables[5] is required; every enabled channel
 * with available thermal reactants needs a nonnull matching table. Unused
 * entries may be null. Exact model options, channel and energy edges are
 * checked; pB low policy is normalized to0 for non-pB as in the direct API.
 * Out-of-table Ti rejects the whole trial; there is no hidden direct fallback.
 * Source discrepancy outputs report maxima SAMPLED during table construction,
 * not a new direct reference at this temperature. Inspect each table's info
 * for separate sampled interpolation gates; these are not nuclear error bounds.
 * All other trial, clearing and ownership semantics are identical. Tables
 * remain immutable; the same table may serve independent zones concurrently. */
int fusion_c_coupled_thermal_table_trial(double dt_s,
 const fusion_coupled_thermal_options_v1 *options,
 const fusion_birth_table_v1 *const *tables,int cells,const double *edges_J,
 const double thermal_number_m3[6],double electron_energy_J_m3,double ion_energy_J_m3,
 double electron_density_m3,const double thermal_charge_squared[6],
 int inert_count,const fusion_inert_ion_v1 *inert,const double *coulomb_logs,
 const double *old_s_m3,const double *old_t_m3,const double *external_birth_m3_s,
 const double *escape_s_inv,double trial_thermal_number_m3[6],
 double *trial_s_m3,double *trial_t_m3,fusion_coupled_thermal_v1 *out);
/* Explicit effective-collision-strength variant. The six thermal_charge_squared
 * inputs are nonnegative effective bath factors, not necessarily physical charge
 * moments; they may exceed bare nuclear Z^2 (e.g. a legacy transport regularizer).
 * No clamping or correction is applied. Ne, canonical fast-particle charges,
 * reaction stoichiometry and all conservation/finite-output checks are unchanged.
 * The standard APIs above retain the physical Z^2 upper-bound validation.
 * Caller must document/calibrate this approximation; it is not a charge-state
 * solver. All other table-trial ownership, units and failure semantics apply. */
int fusion_c_coupled_thermal_table_trial_effective_charge(double dt_s,
 const fusion_coupled_thermal_options_v1 *options,
 const fusion_birth_table_v1 *const *tables,int cells,const double *edges_J,
 const double thermal_number_m3[6],double electron_energy_J_m3,double ion_energy_J_m3,
 double electron_density_m3,const double thermal_charge_squared[6],
 int inert_count,const fusion_inert_ion_v1 *inert,const double *coulomb_logs,
 const double *old_s_m3,const double *old_t_m3,const double *external_birth_m3_s,
 const double *escape_s_inv,double trial_thermal_number_m3[6],
 double *trial_s_m3,double *trial_t_m3,fusion_coupled_thermal_v1 *out);

/* Additive diagnosed variants: same physics/arguments as their namesakes.
 * diagnostics is required, distinct from all inputs/outputs, cleared on error. */
int fusion_c_coupled_thermal_trial_diagnosed(double dt_s,
 const fusion_coupled_thermal_options_v1 *options,int cells,const double *edges_J,
 const double thermal_number_m3[6],double electron_energy_J_m3,double ion_energy_J_m3,
 double electron_density_m3,const double thermal_charge_squared[6],
 int inert_count,const fusion_inert_ion_v1 *inert,const double *coulomb_logs,
 const double *old_s_m3,const double *old_t_m3,const double *external_birth_m3_s,
 const double *escape_s_inv,double trial_thermal_number_m3[6],
 double *trial_s_m3,double *trial_t_m3,fusion_coupled_thermal_v1 *out, fusion_handoff_diagnostics_v1 *diagnostics);
int fusion_c_coupled_thermal_table_trial_diagnosed(double dt_s,
 const fusion_coupled_thermal_options_v1 *options,
 const fusion_birth_table_v1 *const *tables,int cells,const double *edges_J,
 const double thermal_number_m3[6],double electron_energy_J_m3,double ion_energy_J_m3,
 double electron_density_m3,const double thermal_charge_squared[6],
 int inert_count,const fusion_inert_ion_v1 *inert,const double *coulomb_logs,
 const double *old_s_m3,const double *old_t_m3,const double *external_birth_m3_s,
 const double *escape_s_inv,double trial_thermal_number_m3[6],
 double *trial_s_m3,double *trial_t_m3,fusion_coupled_thermal_v1 *out, fusion_handoff_diagnostics_v1 *diagnostics);
int fusion_c_coupled_thermal_table_trial_effective_charge_diagnosed(double dt_s,
 const fusion_coupled_thermal_options_v1 *options,
 const fusion_birth_table_v1 *const *tables,int cells,const double *edges_J,
 const double thermal_number_m3[6],double electron_energy_J_m3,double ion_energy_J_m3,
 double electron_density_m3,const double thermal_charge_squared[6],
 int inert_count,const fusion_inert_ion_v1 *inert,const double *coulomb_logs,
 const double *old_s_m3,const double *old_t_m3,const double *external_birth_m3_s,
 const double *escape_s_inv,double trial_thermal_number_m3[6],
 double *trial_s_m3,double *trial_t_m3,fusion_coupled_thermal_v1 *out, fusion_handoff_diagnostics_v1 *diagnostics);
#ifdef __cplusplus
}
#endif
#endif
