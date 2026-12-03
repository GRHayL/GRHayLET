# EOS and Entropy Variants

> GRHayLHD EOS and entropy dispatch, optional state, and test selection · Status: confirmed
> Up: [Evolution](index.md)

## Summary

GRHayLHD selects one of four operation families from the EOS type and entropy
flag. Entropy and Tabulated EOS independently add state and work. The authored
test inputs leave entropy selection open.

## Detail

### Exact concrete symbols

The CCL uses the shared `EOS_type` selector.
Claim EV-MODE-01, INT-GHL-07 · declared · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=EOS_type`

The CCL uses `evolve_entropy` without a local default.
Claim EV-MODE-02, INT-GHL-08, INT-PAR-02 · declared · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=evolve_entropy`

Each prefix below follows `GRHayLHD_` and precedes one of `prims_to_conservs`,
`conservs_to_prims`, `evaluate_sources_rhs`, `evaluate_fluxes_rhs`,
`outer_boundaries`, `perturb_primitives`, or `perturb_conservatives`.

| Mode | Dispatch and symbol prefix | Independent state additions |
| --- | --- | --- |
| Hybrid/Simple | Hybrid or Simple, entropy off, `hybrid_` (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_prims_to_conservs`) | Core primitives, conservatives, RHS, and flux. |
| Hybrid/Simple+Entropy | Hybrid or Simple, entropy on, `hybrid_entropy_` (Claim EV-MODE-03 · declared · schedule-intent · Hybrid/Simple+Entropy) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_entropy_prims_to_conservs`) | Adds entropy primitive, conservative, RHS, and flux. |
| Tabulated | Tabulated, entropy off, `tabulated_` (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_prims_to_conservs`) | Adds `Y_e`, temperature, electron-fraction conservative, RHS, and flux. |
| Tabulated+Entropy | Tabulated, entropy on, `tabulated_entropy_` (Claim EV-MODE-04 · declared · schedule-intent · Tabulated+Entropy) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_entropy_prims_to_conservs`) | Adds both optional field sets. |

### Storage and registration

CCL stores optional entropy and electron fraction independently. Registration reads the
corresponding library-object fields before requesting evolved/RHS and constrained
groups. The
[MoL call classes](../integration/adm-mol-tmunu-contracts.md#mol-registration-classes)
specify the group pairs.
Claim EV-MODE-05 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`, `ccl:GRHayLHD/schedule.ccl#storage=ent_star`, `ccl:GRHayLHD/schedule.ccl#storage=Ye_star`

The agreement between CCL selectors and the initialized external objects remains open.

### Reconstruction and advection extras

See the [face reconstruction and mode-specific divergence](rhs-fluxes-and-sources.md#directional-divergence-by-mode)
for how the optional fields enter fluxes, and the [recovery modes](conservative-recovery.md#mode-specific-recovery)
for the Hybrid-only fallback and Tabulated recovery paths.

### Test-selection boundary

The [authored-input table](../validation/test-inventory-and-oracles.md#inputs-companions-and-observations)
records the choices and omissions. The [coverage inventory](../validation/coverage-gaps.md#visible-gap-inventory)
identifies the missing mode selections and observations.

The shared entropy selection remains unresolved for both tests. Recheck the authored
inputs and shared selector together before attributing a run to an entropy mode.
Claim EV-MODE-10, VAL-INV-10 · unresolved · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=evolve_entropy`

## Sources

- [param.ccl](../../../GRHayLHD/param.ccl)
- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [MoL_registration.c](../../../GRHayLHD/src/MoL_registration.c)

## See Also

- See also: [Primitive-Conservative Conversion](primitive-conservative-conversion.md)
- See also: [Architecture Variables and Storage](../architecture/variables-and-storage.md)
- See also: [Declared Schedule Lifecycle](../architecture/schedule-lifecycle.md)
