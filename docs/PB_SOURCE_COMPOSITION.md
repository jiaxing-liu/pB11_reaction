# Node-wise p-B¹¹ source composition

`fusion_c_pb_source_energy_grid` is the next source-composition increment after
the scalar population and conditional CM birth APIs. It retains an explicit
caller-supplied distribution of reacting relative energies instead of evaluating
one source at a mean energy.

Each `fusion_pb_source_energy_node_v1` contains:

* `relative_energy_J`, used by the effective p-B population model;
* `available_energy_J`, the event CM kinetic energy including the selected
  nuclear Q convention; and
* `quadrature_weight`, a caller-owned reaction-measure weight.

The implementation multiplies each weight by the unchanged total cross section,
evaluates that node's own pB population fractions and CM source, and sums the
resulting per-event births. The weight must already contain whatever relative
speed and quadrature measure the caller selected. No density, Maxwellian, beam,
or identical-pair factor is inserted implicitly. The output therefore follows
the units of the caller's reaction measure; `reaction_weight` and
`available_energy_weighted_J` make that scale explicit.

The low-parent alpha1 fraction remains an explicit input. Population narrow and
other remainders stay diagnostics and are never silently promoted to a branch
or angular model. The output stores reaction-weighted branch diagnostics and
the weighted three-alpha birth ledger. Its closure is

```
Nmapped + Nbelow + Nabove = 3 * reaction_weight
Umapped + Ubelow + Uabove = sum(weight * sigma * available_energy_J)
```

within the existing strict numerical bounds. Failure clears every output. The
operation is stateless and does not select laboratory angles, boost correlated
events, advance burn/collision state, or claim host acceptance.

The C++ test independently evaluates every node and compares the accumulated
histogram and both closure ledgers. The Fortran binding mirrors the nested C
layout, checks array extents before `C_LOC`, and verifies invalid-node clearing.
This is a source-weighting increment; laboratory composition and complete
thermal/fast/host coupling remain separate requirements.
