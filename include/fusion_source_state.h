#ifndef FUSION_SOURCE_STATE_H
#define FUSION_SOURCE_STATE_H
#include "fusion_network.h"
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct fusion_source_state_v1 fusion_source_state_v1;
/* Step AMOUNTS: number m^-3, energy J/m^3. Species order is the six-species
 * network. Seven baths: electron, then the six thermal ion species. Heat is
 * fast-species-major [6][7], positive to bath, and is the only signed field in this base ledger. Separate numerical
 * transfers are passed through the explicit numerical-account APIs below.
 * Nuclear birth, external birth and removed fuel are separate. Products are
 * born fast; handoff is a later, separately accounted transfer to the host.
 * No implicit thermalization of grid spill or conversion of missing data.
 */
typedef struct fusion_source_ledger_v1 {
 double events_m3[5];
 double nuclear_born_number_m3[6], nuclear_born_energy_J_m3[6];
 double external_born_number_m3[6], external_born_energy_J_m3[6];
 double thermal_consumed_number_m3[6], thermal_consumed_energy_J_m3[6];
 double fast_consumed_number_m3[6], fast_consumed_energy_J_m3[6];
 double escaped_number_m3[6], escaped_energy_J_m3[6];
 double handed_off_number_m3[6], handed_off_energy_J_m3[6];
 double heat_to_bath_J_m3[42];
 double neutron_number_m3, neutron_energy_J_m3;
} fusion_source_ledger_v1;
/* Extensive spatial/work increments: particle counts and joules, NOT per m3.
 * Spatial fields are signed net inward exchange; work is signed onto particles.
 * Lower/upper fields are nonnegative numerical energy-domain outflow carrying
 * the immutable grid-edge energy. These are NOT physical escape or fluid ash.
 * For exact N*edge below DBL_MIN, N remains authoritative and U is the unique
 * binary64 round-to-nearest-even representation of N*edge (possibly +0).
 * Geometry and cumulative ledgers canonicalize U AFTER extensive conversion.
 * This is not an absolute conservation tolerance or a loss of particle count.
 */
typedef struct fusion_transport_ledger_v1 {
 double spatial_number[6],spatial_energy_J[6],work_J[6];
 double lower_number[6],lower_energy_J[6],upper_number[6],upper_energy_J[6];
} fusion_transport_ledger_v1;
/* Volume-aware contexts keep physical density populations and an immutable
 * reference volume equal to initial_volume. Source/inert cumulative ledgers
 * are per reference m3; transport ledgers are extensive. Legacy snapshots and
 * stage calls reject these contexts to prevent normalization ambiguity.
 */
int fusion_c_source_state_create_volume(int cells,const double *edges_J,
 const double *initial_s_m3,const double *initial_t_m3,double initial_volume_m3,
 double initial_time_s,uint64_t model_tag,fusion_source_state_v1 **out);
/* Source and inert STEP densities are integrated over source_volume; trial
 * populations are normalized by trial_volume. Both volumes finite positive.
 * The caller may combine suboperators only after putting their source amounts
 * at a common explicit source-volume normalization. No spatial/work inference.
 */
int fusion_c_source_state_stage_volume(fusion_source_state_v1 *state,uint64_t ticket,
 const double *trial_s_m3,const double *trial_t_m3,double trial_volume_m3,
 double source_volume_m3,const fusion_source_ledger_v1 *source_step,
 const double *inert_heat_J_m3,const fusion_transport_ledger_v1 *transport_step);
int fusion_c_source_state_snapshot_volume(const fusion_source_state_v1 *state,
 double *accepted_s_m3,double *accepted_t_m3,fusion_source_ledger_v1 *cumulative_reference,
 double *inert_heat_reference_J_m3,fusion_transport_ledger_v1 *cumulative_transport,
 double *reference_volume_m3,double *accepted_volume_m3,double *accepted_time_s,uint64_t *epoch);

/* Per-zone owner of two kinetic component populations [species][cell].
 * Both are kinetic, not fluid ash. Grid edges in J; arithmetic-center energy.
 * Host owns thermal state and must commit/restore it atomically with this
 * context. Do not access the same context concurrently; independent contexts
 * share no mutable state. Input/output buffers must not overlap. model_tag is a caller-defined configuration fingerprint checked
 * on restart, not a security token or automatically inferred model identity.
 * cells in[1,1000000], finite increasing nonnegative edges; time finite>=0.
 * Initial populations finite/nonnegative. Explicit initial inventory anchors
 * cumulative conservation checks. No file I/O, global state or physics advance.
 */
int fusion_c_source_state_create(int cells,const double *edges_J,
 const double *initial_s_m3,const double *initial_t_m3,double initial_time_s,
 uint64_t model_tag,fusion_source_state_v1 **out);
void fusion_c_source_state_destroy(fusion_source_state_v1 *state);
/* Independent same-process clone of an idle committed context, including all
 * inactive trial caches and staged accounting. This is not restart pack/unpack.
 * Caller serializes access and owns the returned context. Pending/staged inputs
 * are rejected; output is null on every failure and source is unchanged.
 * Vector payload/capacity are copied into independent storage; allocator and
 * object representation/padding are not a portable identity. No borrowed tables.
 */
int fusion_c_source_state_clone_committed(const fusion_source_state_v1 *state,
 fusion_source_state_v1 **out);
/* Immutable layout query, including after unpack. cells is zero on errors. */
int fusion_c_source_state_cells(const fusion_source_state_v1 *state,int *cells);
/* Compare caller grid to the context's immutable grid (including restored
 * contexts). Exact numeric equality, no tolerance/interpolation. Valid unequal
 * grids return OK with matches=0. Invalid input clears matches and returns an
 * error. Does not change accepted or pending state. */
int fusion_c_source_state_grid_matches(const fusion_source_state_v1 *state,
 int cells,const double *edges_J,int *matches);

/* Snapshot accepted state only; arrays each6*cells, ledger cumulative amounts.
 * Outputs required; caller knows cells from its configuration. Returns epoch.
 */
int fusion_c_source_state_snapshot(const fusion_source_state_v1 *state,
 double *accepted_s_m3,double *accepted_t_m3,fusion_source_ledger_v1 *cumulative,
 double *accepted_time_s,uint64_t *epoch);
/* A new begin supersedes any prior trial and produces a fresh ticket. No
 * accepted state changes. Invalid replacement begin also discards an older
 * trial. Tickets are context-local. Positive dt must advance representable time.
 * Stage REPLACES a trial (never accumulates nonlinear re-evaluations). It
 * validates stoichiometry, coherent new nuclear mass/Q energy, each fast
 * species' particle/energy balance, and cumulative representability.
 * Thermal fuel availability remains the caller/burn solver's responsibility.
 * Relative ledger residual tolerance1e-10, scaled to terms of each identity;
 * no unit-size absolute floor. A rejected stage invalidates the staged trial.
 * Commit requires current ticket and a valid stage, increments epoch once.
 * Repeated/stale commit rejected; discard removes only pending state.
 */
int fusion_c_source_state_begin(fusion_source_state_v1 *state,double dt_s,uint64_t *ticket);
int fusion_c_source_state_stage(fusion_source_state_v1 *state,uint64_t ticket,
 const double *trial_s_m3,const double *trial_t_m3,const fusion_source_ledger_v1 *step);
/* Extended accounting for collision heat delivered to non-network ion baths.
 * Six signed finite amounts, one total over inert baths per FAST species.
 * These must exclude the seven baths already represented by the base ledger.
 * Both stage APIs preserve cumulative inert heat; the original stage assumes
 * zero extra heat for this step. The extended stage requires a nonnull array.
 * Calling stage_inert and then committing promotes the context to extended
 * format, even if all six amounts are zero. Discard/rejected trials do not.
 * Old snapshot rejects promoted contexts rather than silently omit accounts;
 * snapshot_inert works for both formats and returns zero heat for legacy state.
 * On stationary snapshot failure, scalar/ledger/inert outputs are cleared when nonnull;
 * kinetic arrays are untouched. Output arrays must not overlap any inputs.
 */
int fusion_c_source_state_stage_inert(fusion_source_state_v1 *state,uint64_t ticket,
 const double *trial_s_m3,const double *trial_t_m3,
 const fusion_source_ledger_v1 *step,const double *inert_heat_J_m3);
int fusion_c_source_state_snapshot_inert(const fusion_source_state_v1 *state,
 double *accepted_s_m3,double *accepted_t_m3,fusion_source_ledger_v1 *cumulative,
 double *cumulative_inert_heat_J_m3,double *accepted_time_s,uint64_t *epoch);
int fusion_c_source_state_commit(fusion_source_state_v1 *state,uint64_t ticket);
/* Atomically publish a synchronous group of independently staged contexts.
 * count in[1,1000000]; arrays required; context pointers distinct and nonnull.
 * Every current ticket must be valid/staged; accepted time, trial time and
 * accepted epoch must match EXACTLY across contexts. Grids/tags may differ.
 * Validate/allocate before mutation, then publication cannot fail. Any failure
 * preserves all accepted AND pending states, so the caller can repair/retry.
 * Caller must exclusively own every context throughout the call. This is not
 * an OS transaction or a commit of caller-owned thermal/geometry state.
 */
int fusion_c_source_state_commit_many(int count,
 fusion_source_state_v1 *const *states,const uint64_t *tickets);
/* Read-only BALDUR bounded preflight for the commit_many publication path.
 * count must be in[1,300].  It checks the same ticket, staged-state,
 * distinct-pointer, time and accepted-epoch identities as the bounded commit
 * path, without mutating any context. */
int fusion_c_source_state_preflight_many(int count,
 fusion_source_state_v1 *const *states,const uint64_t *tickets);

int fusion_c_source_state_discard(fusion_source_state_v1 *state,uint64_t ticket);
/* Portable versioned little-endian IEEE754 restart, with accidental-corruption
 * checksum. Legacy contexts retain byte-compatible version 1; extended
 * contexts write version 2 with six additional heat words after the ledger.
 * Volume-aware contexts write version 3, including reference/accepted volumes
 * and extensive spatial/work/domain ledgers. Numerical-account versions4/5 additionally preserve separate signed transfers;
 * unpack reads versions1..5;
 * old readers reject unsupported versions. Legacy v1/v2 bytes stay unchanged.
 * Pack rejects pending trials; no unaccepted result enters restart.
 * Unpack creates a NEW context, checks tag, dimensions, all ledgers and total
 * balances. Host must checkpoint its thermal/geometry state at same epoch/time.
 * bytes_written/required are zero on errors. No struct padding serialized.
 * Buffer lengths use size_t; caller frees packed storage, destroy frees state.
 */
int fusion_c_source_state_pack_size(const fusion_source_state_v1 *state,size_t *required);
int fusion_c_source_state_pack(const fusion_source_state_v1 *state,
 unsigned char *buffer,size_t capacity,size_t *bytes_written);
int fusion_c_source_state_unpack(const unsigned char *buffer,size_t length,
 uint64_t expected_model_tag,fusion_source_state_v1 **out);

/* Separate signed numerical energy transferred TO the ion reservoir per fast
 * species, J/m3. Positive means energy leaves kinetics, negative enters kinetics.
 * Not nuclear Q or physical heat. New stages require explicit inert/numerical
 * arrays, and promote only on commit (including zero numerical amounts).
 * Promoted contexts reject old stage/snapshot APIs to prevent omitted accounts.
 * Numerical snapshots also read legacy contexts and return zero corrections.
 * Moving corrections scale by source_volume/reference_volume exactly as source
 * and inert accounts. Failure invalidates staged trial; accepted state is intact.
 * Restart versions4(stationary) and5(moving) append six numerical words after
 * inert heat; versions1..3 bytes unchanged for unpromoted contexts. */
int fusion_c_source_state_stage_numerical(fusion_source_state_v1*,uint64_t,
 const double*,const double*,const fusion_source_ledger_v1*,const double*,const double*);
int fusion_c_source_state_stage_volume_numerical(fusion_source_state_v1*,uint64_t,
 const double*,const double*,double,double,const fusion_source_ledger_v1*,const double*,
 const fusion_transport_ledger_v1*,const double*);
int fusion_c_source_state_snapshot_numerical(const fusion_source_state_v1*,double*,double*,
 fusion_source_ledger_v1*,double*,double*,double*,uint64_t*);
int fusion_c_source_state_snapshot_volume_numerical(const fusion_source_state_v1*,double*,double*,
 fusion_source_ledger_v1*,double*,fusion_transport_ledger_v1*,double*,double*,double*,uint64_t*,double*);

#ifdef __cplusplus
}
#endif
#endif
