# Optional local-trial diagnostics

Enable `PB11_BUILD_DIAGNOSTICS=ON` to build `pb11::diagnostics`. This separate
target implements streaming SHA256, an explicitly owned table registry,
local-trial snapshot capture, and independent replay with C interfaces. It has no reaction, collision or burn formulas.
Its sources remain outside the numerical kernel identity's src/include roots.

The registered unpack hooks import the exact supplied packed bytes using the
original public numerical API, hash the existing loader buffer, bind the new
handle to that identity and publish it only after registration succeeds.
Never use the original destroy functions on these owned handles. Use the
matching diagnostic destroy hook or release the complete context. Evaluation
may borrow a handle only while its context/registration remains live. Context
destruction cannot race any operation or numerical use of its owned handles.

The registry requires an absolute qualified file reference; it records the
supplied bytes' identity rather than claiming to have authenticated that file.
Replay verifies file content, size and kernel identity before importing it. Registration is not interpolation or physical validation.
Unpack rejection and registration failures have separate diagnostic status
codes; the actual original unpack result is reported separately.

With BUILD_TESTING enabled, SHA tests run without table assets. To register
the real-table lifecycle test, explicitly supply
`PB11_DIAGNOSTIC_THERMAL_TEST_FILE` and optionally
`PB11_DIAGNOSTIC_BEAM_TEST_FILE`. These are qualified local test assets, not
automatically generated production caches. Linux GNU/Clang test linking wraps
the original table destroy functions to observe exactly one matching call.
This proves destruction dispatch, not complete heap leak freedom.

Installed consumers of the exported diagnostics target must resolve
`Threads::Threads` (`find_package(Threads REQUIRED)`) before loading
`pb11Targets.cmake`, in addition to the ordinary core target requirements.

## Trial capture and replay

`fusion_capture_trial.h` defines a borrowed C view of one local covered or
packet trial. A caller supplies its original numerical status and exact input
buffers before they change. Required pointers and dimensions must satisfy the
view contract. The optional thermal pointer is significant: nullptr selects
direct evaluation; an all-null nonnull handle array requests table mode and can
produce an original invalid-argument status for active thermal channels.
All optional pointer-presence distinctions are retained. Capture rejects
unsupported overlapping input spans; it does not reproduce arbitrary invalid
output-pointer/alias layouts. Outputs are reconstructed using valid, distinct
buffers, with the floor-output pointer paired to the recorded floor limits.

The binary file uses versioned, ordered fields, explicit little-endian integer
and IEEE binary64 representations, and a SHA256 checksum. Addresses and C ABI
padding are never written. All controls, reservoir populations and energies,
fast S/T arrays, grid edges, collision logs, inert baths, external birth/escape,
floor limits and table-domain policy are included. Thermal/beam tables are
references to registered packed bytes, not embedded or repacked payloads.
Capture accepts budgets of 1 through 128 MiB including checksum; a bounded
stream writes a same-directory temporary file. On POSIX systems publication
is atomic and exclusive, with mode 0600. Existing files are never overwritten.
The writer reports unsupported on Windows; the wire format is portable.
Registered inputs must remain live and unchanged throughout capture.

`fusion_trial_replay snapshot.pbtrial` verifies record shape/checksum/current
kernel, then imports only exact referenced files (regular nonsymlink, expected
size, digest, kernel), deduplicating repeated table references. There is no
cache construction, fallback policy change, threshold relaxation or host-state
mutation. Missing files report diagnostic IO (106), changed identities report
107, and original numerical status is separate. The JSON output always says
`physics_accepted:false`. Exit 0 means the original/replayed numerical statuses
match, including matched numerical failures; it is not physical acceptance.
The output digest explicitly encodes all output members, not ABI padding.

Snapshot tests compare exact inputs and complete outputs against independent
calls to the original covered and packet APIs. Status 0/3/4 fixture tests are
local arithmetic parity, not the actual failed DD host trial. Real-table
identity tests exercise registry references and file changes with reactions
disabled; they do not claim cache use, interpolation validation or physical
acceptance. Test outputs use exclusive fresh directories; repeated CTest runs
preserve previous evidence. Table assets are optional and explicitly supplied.

This independent diagnostic library does not itself implement the host capture
hook or establish the cause of a specific rejected DD trial. The coordinated
BALDUR host has an optional capture hook; consult its integration receipts for
the supported paths and evidence.

## Budget capture schema2

`fusion_capture_write_trial_v2(context,path,input,policy,max_bytes)` uses the
unchanged borrowed v1 input layout with entry3 (covered budget) or4 (packets
budget). A distinct nonnull policy is mandatory. It preserves every policy
field exactly, including invalid version/reserved values and binary64 NaN
payloads, so numerical failures can be replayed by the original budget API.
Capture validates memory spans, dimensions and diagnostic resource limits; it
does not validate the numerical policy. The Fortran binding takes the policy
as an opaque borrowed `type(c_ptr), value` (for example `c_loc(policy)`).

Schema2 retains ordered fields1..16 and adds required field17: four signed
32-bit policy integers followed by two binary64 tolerances, 32bytes total.
Schema1 permits only entries1/2; schema2 permits only entries3/4. The reader
rejects all other version/entry combinations and malformed/missing fields.
The existing v1 replay report remains unchanged and can report either schema.
Budget replay owns a separate source accuracy observation; the output digest
explicitly encodes all its direct and table fields without ABI padding.
Legacy entry1/2 digest encoding and schema1 writer bytes remain unchanged.

These are diagnostic reproduction checks only, not physics qualification.

## Explicit adoption after numerical table creation

The additive thermal/beam `fusion_capture_*_adopt_v1` APIs register a valid
sole-owned raw handle only after its caller-saved packed bytes match its
immutable content digest and length. Success transfers ownership to the context
without replacing the handle; use registry destruction thereafter. Failure
retains caller ownership and all existing entries. Caller pointer validity and
absence of ownership in another context are preconditions. Duplicate adoption
is rejected; there is no arbitrary pointer validation or global registry.

`pack_status` reports the core serialization/digest operation separately from
the diagnostic return; it is not a reaction trial status. No file is opened by
adoption: the caller must have saved exactly that buffer at the absolute path,
and replay verifies it independently. Wire1/2, existing APIs, numerical source
code and cache kernel identity are unchanged. The host may register after save
without substituting diagnostic failure for its physical result.

On GNU/Clang Linux, optional `diagnostic_created_table_adoption` uses qualified
thermal/beam files to check ownership, identity, failure atomicity, destructor
calls and simulated serializer rejection. Link wrappers belong only to the test
executable. These are engineering tests, never nuclear/trajectory acceptance.

## Enclosed Fourier volume diagnostic

`fusion_c_flux_core_enclosed_volume_diagnostic_v1` is a stateless C ABI in the
optional diagnostics component. It reuses the supplied symmetric Fourier
snapshot and evaluates every non-axis boundary with the native Hermite geometry
interpolator before computing signed toroidal volume from `pi integral R²
Z_theta`. A uniform power-of-two angular grid greater than three times the
harmonic count integrates that finite Fourier polynomial exactly in exact
arithmetic; floating-point evaluation and very small/thin-volume conditioning
remain the caller's responsibility. The historical `match_node` argument is
retained for ABI compatibility and input guarding, but the optional D213
regular-core surrogate is deliberately not applied to this geometry-only
diagnostic. Constant-radius terms that integrate to zero are removed before
summation to reduce cancellation. Axis volume is zero.

The API checks sampled boundary orientation and reports the minimum sampled
absolute Jacobian. It does not prove global nesting, interior regularity, physical
equilibrium, field epoch, source-volume consistency or any orbit/loss fraction.
Shells require differences and monotonicity/conditioning checks by the caller.
There is no volume/density rescaling, state mutation, host-specific convention
or change to core reaction kernels or cache identities. All inputs/layouts are
explicit, errors clear outputs, and no C++ exception crosses the C boundary.

This permits cheap repeated geometry checks by a host without exporting every
full birth packet. It does not itself add a host runtime monitor or qualify a
physical trajectory. The external host must compare independently identified
geometry and transport/source epochs over its actual accepted time window.

The optional `pb11::capture_fortran` component also supplies
`fusion_flux_volume_fortran`, a direct ISO_C_BINDING type/interface with the same
explicit arrays and units. C++ and Fortran analytic volume/error-path tests are
registered with CTest when their languages are available.

`fusion_c_flux_core_geometry_diagnostic_v1` extends this read-only diagnostic
with the signed and absolute radial derivative `dV/dxi`. It differentiates the
same piecewise-cubic Hermite snapshot analytically, including the radial
derivative of `Z_theta`; it does not finite-difference volumes or change host
state. The returned absolute derivative uses the sampled boundary orientation,
and the axis path returns exact zero after common snapshot validation. This API
is still a geometry monitor only: callers must compare it with their own host
epochs and must not replace host `AVI`, compression, face-rate, source, or
energy ledgers until a complete transaction has been qualified.
