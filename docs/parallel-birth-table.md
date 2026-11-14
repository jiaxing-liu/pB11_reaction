# Parallel thermal birth-table construction

`fusion_c_birth_table_create_parallel` and
`fusion_c_pb_birth_table_create_budget_parallel` accept an explicit
`max_workers` value in the range 1..32. Full tables explore the adaptive
refinement tree on one bounded worker pool. Budget tables with distinct coarse
orders keep that tree serial and use the same bounded pool inside each direct
source mapping; this avoids nested oversubscription while retaining
deterministic source-group reduction. A budget request whose coarse orders
equal the full orders uses the exact full-source fast path and the outer tree
pool. Each interval owns its direct nodes, while completed intervals are
merged in the same depth-first order as the serial constructor. This keeps
adaptive decisions, direct-evaluation counts, validation metadata, and packed
bytes identical to the serial constructors. `1` selects the serial execution
path.
Invalid worker counts or any worker failure clear the output handle and return
a nonzero status; no partial table is published.

The serial v1 constructors and their ABI remain unchanged. Parallelism only
changes construction time and does not alter source quadrature, tolerances,
knots, cache identity, or table evaluation behavior.

The internal Gauss-Legendre node cache reuses the exact binary64 nodes for a
given order across independent source evaluations. It is protected for
concurrent constructors and does not change quadrature order, weights, source
accumulation order, or serialized table contents.

Energy-cell mapping uses deterministic range accumulation for fully covered
linear segments, then performs the same long-double endpoint reconstruction at
source finalization. Partial segments and both spill ledgers retain the direct
formula. The internal full-source parallel hook reduces source groups in their
original order; serial and parallel 64/508-cell probes agree to roundoff.

When a budget policy requests the same coarse orders as the full source, the
budget API reuses the full evaluator and emits a zero-error certificate. This
is algebraically exact and avoids duplicating identical high/low mappings.
