#ifndef FUSION_THERMAL_BIRTH_INTERNAL_H
#define FUSION_THERMAL_BIRTH_INTERNAL_H

#include "fusion_thermal_birth.h"
#include "fusion_thermal_birth_budget.h"

/* Internal constructor hook.  The public stateless C entry remains serial and
 * keeps its ABI.  The budget-table constructor may request bounded parallel
 * product mapping; the implementation reduces per-group maps in source order
 * so the published coefficients and reports remain deterministic. */
namespace fusion_detail {
int thermal_birth_grid_parallel(
    int channel, double kT_J, const fusion_thermal_birth_options_v1 *options,
    int cells, const double *edges_J, double *birth,
    fusion_thermal_birth_v1 *out, int workers);
int pb_thermal_birth_budget_grid_parallel(
    double kT_J, const fusion_thermal_birth_options_v1 *options,
    const fusion_thermal_birth_budget_policy_v1 *policy, int cells,
    const double *edges_J, double *birth, fusion_thermal_birth_v1 *out,
    fusion_thermal_birth_budget_report_v1 *report, int workers);
}

#endif
