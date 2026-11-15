# D2147 fast-source substeps conservation and rollback fix

This library change fixes the opt-in `BALDUR_FUSION_FAST_SOURCE_SUBSTEPS=2..64`
path in two places:

- S/T fast populations are reconstructed from the exact combined fast inventory
  returned by the target-network substep solve, so the accepted component sum
  closes the fast number ledger when the target solve is repeated.
- Invalid fast-source substep values are checked only after all valid output
  buffers are cleared, preserving the fail-closed output contract.

The focused `fusion_coupled_fast_tests` target passes after a clean rebuild. Its
new regression covers default behavior, `substeps=2`, caller-input immutability,
nonzero DT fast debit and rejection/clearing for `substeps=65`. The full Boost
1.85 CTest suite passes **99/99** in 52.02 s; the complete log is pinned in
`FULL_CTEST.log`. No production default or threshold changed.

This is library/API and conservation evidence. BALDUR scientific M5/M6 gates,
physical alpha loss and M0/M7 gates remain separate.
