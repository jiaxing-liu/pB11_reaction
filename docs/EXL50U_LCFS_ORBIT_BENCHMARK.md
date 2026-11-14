# EXL-50U candidate LCFS orbit benchmark

This regression uses the candidate circular LCFS `R0=0.7 m`, `a=0.4 m` and a
static `Bz=0.8 T` field. A 0.6 MeV proton is followed with the prompt-orbit
driver and caller-owned LCFS point/segment callbacks. One initial state remains
inside the LCFS for two gyroperiods; a second state has an analytic first
crossing. The returned event bracket contains that analytic crossing, and the
two classifications reduce to one retained and one event marker with exact
number/energy totals and no unresolved weight.

This is a geometry and orbit-discretization prerequisite. The LCFS is a model
boundary, the field is static and uniform, collisions are absent, and there is
no material wall, SOL continuation, orbit ensemble sampling or physical escape
coefficient. The result must not be converted directly into an EXL-50U
`escape_s_inverse` profile. A production loss model still needs accepted
field/geometry epochs, birth distributions, collision/slowing, unresolved-tail
accounting and a separately justified wall/escape policy.
