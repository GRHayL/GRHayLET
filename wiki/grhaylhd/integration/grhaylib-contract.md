# GRHayLib Contract

> GRHayLHD GRHayLib calls, shared handles, and precision guard · Status: confirmed
> Up: [Integration](index.md)

## Summary

Local GRHayLHD callers use GRHayLib for metric and primitive operations,
EOS work, recovery, fluxes, source terms, and stress energy. The header
requires eight-byte Cactus reals. Local code establishes its API boundary.

## Detail

### Shared handles and selection boundary

The header includes `GRHayLib.h`.
Claim INT-GHL-09 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `macro:GRHayLHD/src/GRHayLHD.h#include=GRHayLib.h`

The `#ifndef CCTK_REAL_PRECISION_8` guard raises a compile-time error. The comment ties
the requirement to GRHayL's double-precision API. This guard alone leaves linkage and
ABI compatibility open.
Claim INT-GHL-10 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `macro:GRHayLHD/src/GRHayLHD.h#ifndef=CCTK_REAL_PRECISION_8`

The registration C body tests `ghl_params->evolve_entropy` and `ghl_eos->eos_type`.
See the
[independent CCL dispatch axes](../evolution/eos-entropy-variants.md#exact-concrete-symbols)
for the declared selectors. Agreement with runtime-object initialization remains
external.
Claim INT-GHL-01 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`

### Visible API-call families

The Hybrid recovery caller crosses the multi-method API and conditionally calls Font1D.
See the
[recovery ladder](../evolution/conservative-recovery.md#bounded-neighborhood-retries)
for eligibility, conservative limits, weighted retries, and atmosphere policy.
Claim INT-GHL-02 · visible-implementation · visible-call-order · Hybrid/Simple
Evidence (descriptive behavior): `c:GRHayLHD/src/Hybrid/conservs_to_prims.c#symbol=GRHayLHD_hybrid_conservs_to_prims`

TabulatedEntropy fluxes cross reconstruction, characteristic-speed, and HLLE APIs, and
EOS bounds and inversion APIs through `GRHayLHD_tabulated_face_eps_T`. See the
[face inputs and call sequence](../evolution/rhs-fluxes-and-sources.md#face-metric-and-primitive-reconstruction)
for the local stencil and inversion retry.
Claim INT-GHL-03 · visible-implementation · visible-call-order · Tabulated+Entropy
Evidence (descriptive behavior): `c:GRHayLHD/src/TabulatedEntropy/evaluate_fluxes_rhs.c#symbol=GRHayLHD_tabulated_entropy_evaluate_fluxes_rhs`, `c:GRHayLHD/src/Tabulated/evaluate_fluxes_rhs.c#symbol=GRHayLHD_tabulated_face_eps_T`

Stress-energy computation initializes metric and auxiliaries before the GRHayLib tensor
call. See the [additive assignments](adm-mol-tmunu-contracts.md#tmunu-dataflow) for the
owning dataflow and its initialization boundary.
Claim INT-GHL-04 · visible-implementation · visible-call-order · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/compute_Tmunu.c#symbol=GRHayLHD_compute_Tmunu`

Atmosphere setup, primitive limiting, diagnostics, and inversion arithmetic remain
delegated at the recovery call sites. The source and Tmunu call sites likewise leave
the internal source and tensor algorithms external.
Claim INT-GHL-06 · out-of-scope · external-behavior · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/Hybrid/conservs_to_prims.c#symbol=GRHayLHD_hybrid_conservs_to_prims`, `c:GRHayLHD/src/compute_Tmunu.c#symbol=GRHayLHD_compute_Tmunu`, `c:GRHayLHD/src/Hybrid/evaluate_sources_rhs.c#symbol=GRHayLHD_hybrid_evaluate_sources_rhs`

### Documentation boundary

The README claims support for most library features and all Con2Prim routines. This is
attributed intent. Actual external solver enumeration, ABI compatibility, convergence,
and error semantics require separate evidence.
Claim INT-GHL-05 · declared · stated-purpose · Common
Evidence (descriptive behavior): `doc:GRHayLHD/README#section=1. Purpose`

## Sources

- [README](../../../GRHayLHD/README)
- [GRHayLHD.h](../../../GRHayLHD/src/GRHayLHD.h)
- [conservs_to_prims.c](../../../GRHayLHD/src/Hybrid/conservs_to_prims.c)
- [evaluate_sources_rhs.c](../../../GRHayLHD/src/Hybrid/evaluate_sources_rhs.c)
- [MoL_registration.c](../../../GRHayLHD/src/MoL_registration.c)
- [src/Tabulated/evaluate_fluxes_rhs.c](../../../GRHayLHD/src/Tabulated/evaluate_fluxes_rhs.c)
- [evaluate_fluxes_rhs.c](../../../GRHayLHD/src/TabulatedEntropy/evaluate_fluxes_rhs.c)
- [compute_Tmunu.c](../../../GRHayLHD/src/compute_Tmunu.c)

## See Also

- See also: [EOS and Entropy Variants](../evolution/eos-entropy-variants.md)
- See also: [Conservative Recovery](../evolution/conservative-recovery.md)
- See also: [RHS Fluxes and Sources](../evolution/rhs-fluxes-and-sources.md)
