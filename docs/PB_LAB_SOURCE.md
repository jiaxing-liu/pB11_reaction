# Explicit p-B¹¹ laboratory source bridge

`fusion_c_pb_lab_source_grid` composes a caller-supplied set of deterministic
p-B¹¹ reaction events into an energy-grid source. Each node contains the two
reactant momenta, the product-0 CM direction, the sequential pB `q`, secondary
cosine and azimuth, and a reaction-measure weight. The bridge calls the
existing `fusion_c_reaction_lab_event` for each node and maps the three returned
laboratory product energies with `fusion_c_map_birth_packets`.

The event weight must already include the selected probability, relative-speed
and quadrature measure. The bridge inserts no population, branch, density,
identical-pair, or angular probability. The classical-budget/on-shell
convention is explicit. Below/above-center-hull number and energy stay in the
mapping ledger; no spill is clipped or sent to a thermal cell.

The result compares the deterministic event energy ledger with the mapped
product-energy input and closes particle number at three products per reaction
measure. It is stateless and does not turn a marginal spectrum into correlated
angles: the caller supplies every event direction and sequential parameter.
The focused test covers stationary and moving reactant events, weighted
particle/energy closure, and invalid-direction clearing. Laboratory source
probability selection, evolving burn/collision state, and BALDUR acceptance
remain separate work.
