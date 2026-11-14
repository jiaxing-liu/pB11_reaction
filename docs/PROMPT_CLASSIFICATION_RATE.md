# Finite-horizon prompt classification bounds

`fusion_c_prompt_classification_rate` converts the retained/event/unresolved
fractions produced by `fusion_c_prompt_reduce` into `fraction / horizon_s`
number and energy bounds. The result is a deterministic bound on the supplied
marker measure, with unresolved weight widening the upper bound.

The API intentionally does **not** fit an exponential hazard, residence time,
wall coefficient or physical `escape_s_inverse`. A caller must separately
justify stationarity, birth timing, collisions, field/geometry epoch pairing,
wall/SOL policy and how to map the finite-horizon measure to a host grid. The
returned rates must therefore not be inserted into BALDUR as a physical loss
profile without that additional model contract.

Zero-number or zero-energy totals retain the existing undefined semantics. The
new entry point clears its output on every valid call before validation and
rejects malformed fractions or horizons.
