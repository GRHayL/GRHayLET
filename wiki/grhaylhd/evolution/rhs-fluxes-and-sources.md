# RHS Fluxes and Sources

> GRHayLHD source construction, reconstruction, and face-flux divergence · Status: confirmed
> Up: [Evolution](index.md)

## Summary

Schedule CCL declares source RHS before flux RHS. Source routines initialize
advected-source fields, build metric, extrinsic curvature, zero-field
primitives and metric derivatives, then call a GRHayLib source helper. Flux
routines reconstruct six-point primitive stencils at faces, call directional
characteristic-speed and HLLE helpers, store fluxes, and add directional flux
differences to RHS.

## Detail

### Declared ordering

GRHayLHD schedules `GRHayLHD_RHS` in `MoL_CalcRHS`. Within `GRHayLHD_RHS`, the
source group has no local `after` clause, and the flux group explicitly follows
the source group.
Claim EV-RHS-01 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_RHS`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_evaluate_sources_rhs`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_evaluate_fluxes_rhs`

### Ghost-zone precondition

`GRHayLHD_InitSymBound` visibly calls `CCTK_VERROR` if any `cctk_nghostzones` component
is below three. The message attributes this limit to local PPM.
Claim EV-RHS-10 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/InitSymBound.c#symbol=GRHayLHD_InitSymBound`

### Source construction

The Hybrid/Simple source function loops over interior bounds defined by
ghost-zone counts and sets density RHS to zero. It builds ADM metric and
extrinsic curvature from local gridfunctions, loads mode primitives with
`BU[0..2] = 0`, limits velocity and computes `u0`, then obtains metric
derivatives in all three directions through
`GRHayLHD_compute_metric_derivs`. Finally it calls
`ghl_calculate_source_terms` and assigns returned tau and momentum sources.
Claim EV-RHS-04 · visible-implementation · visible-call-order · Hybrid/Simple
Evidence (descriptive behavior): `c:GRHayLHD/src/Hybrid/evaluate_sources_rhs.c#symbol=GRHayLHD_hybrid_evaluate_sources_rhs`
Impact (grhaylhd-variant-c): Recheck source initialization, metric-derivative inputs, and optional zero-source fields in each EOS/entropy body.

The [mode table](#independent-inspection-notes) gives the optional zero sources
added by the other three bodies.

The separate flux bodies add the [signed conservative divergence](#directional-divergence-by-mode).

`GRHayLHD_compute_metric_derivs` samples offsets minus two, minus one, plus one,
plus two and applies `COMPUTE_DERIV` times inverse spacing to lapse, shift, and
six spatial-metric components. The header labels the derivative formula fourth-order. It zero-initializes derivative storage and assigns raw lapse,
shift, and symmetric metric derivatives without calling the physical-metric
constructor or computing an inverse. The label describes the formula. Measured order requires numerical evidence.
Claim EV-RHS-08 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/compute_metric_derivs.c#symbol=GRHayLHD_compute_metric_derivs`, `macro:GRHayLHD/src/GRHayLHD.h#name=COMPUTE_DERIV`

The header labels `COMPUTE_DERIV` as fourth order.
Claim EV-RHS-02 · visible-implementation · visible-formula · Common
Evidence (descriptive behavior): `macro:GRHayLHD/src/GRHayLHD.h#name=COMPUTE_DERIV`

### Face metric and primitive reconstruction

`GRHayLHD_interpolate_metric_to_face` applies `COMPUTE_FCVAL` independently to
lapse, shift, and six spatial-metric components at offsets minus two, minus one,
zero, plus one.
Claim EV-RHS-09 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/interpolate_metric_to_face.c#symbol=GRHayLHD_interpolate_metric_to_face`, `macro:GRHayLHD/src/GRHayLHD.h#name=COMPUTE_FCVAL`

`COMPUTE_FCVAL` combines its four arguments with coefficients `-0.0625`,
`0.5625`, `0.5625`, `-0.0625`. This page calls it four-point interpolation and
makes no unsupported order claim.
Claim EV-RHS-03 · visible-implementation · visible-formula · Common
Evidence (descriptive behavior): `macro:GRHayLHD/src/GRHayLHD.h#name=COMPUTE_FCVAL`

For each of three flux directions, variant code collects six values at offsets
minus three through plus two for density, pressure, velocities, and active
extras. It calls `ghl_compute_ftilde`, density PPM reconstruction with
steepening, ordinary PPM reconstruction for pressure/velocity/extras, and
zeros left/right `BU`. Hybrid families obtain effective Gamma from a local
helper; tabulated families pass `1.0` to density steepening and visibly invoke
tabulated bound and pressure-to-energy/temperature helpers. Stencil buffers,
callback signatures, and wave-speed outputs use `CCTK_REAL`, which the thorn
header requires to be Cactus's eight-byte real (`double`).
Every primitive/conservative API object is initialized, and speed-limit flags
start at false before their first accumulation call.

`GRHayLHD_tabulated_face_eps_T` bounds the reconstructed density, `Y_e`, and
pressure and inverts them for epsilon and temperature. If that inversion returns
an error, it repeats both steps with the density, `Y_e`, pressure, and
temperature of a donor cell. It returns whether it used the donor cell and gives
the last status to its caller.
Claim EV-RHS-11 · visible-implementation · visible-dataflow · Tabulated, Tabulated+Entropy
Evidence (descriptive behavior): `c:GRHayLHD/src/Tabulated/evaluate_fluxes_rhs.c#symbol=GRHayLHD_tabulated_face_eps_T`

Both tabulated flux bodies call it before characteristic speeds or HLLE fluxes.
The right state's donor is the current cell; the left state's donor is the cell
one point lower in the flux direction. When the donor cell is used, the
Tabulated+Entropy body also takes its entropy; otherwise it keeps the
reconstructed entropy. If the last status is an error, both bodies stop the run
through `GRHayLHD_report_and_abort`.
Claim EV-RHS-12 · visible-implementation · visible-call-order · Tabulated, Tabulated+Entropy
Evidence (descriptive behavior): `c:GRHayLHD/src/Tabulated/evaluate_fluxes_rhs.c#symbol=GRHayLHD_tabulated_evaluate_fluxes_rhs`, `c:GRHayLHD/src/TabulatedEntropy/evaluate_fluxes_rhs.c#symbol=GRHayLHD_tabulated_entropy_evaluate_fluxes_rhs`

Directional function pointers select characteristic-speed and mode-specific
HLLE helpers for axes 0, 1, 2. Returned core and optional conservative fluxes
are stored. Interior RHS then accumulates, for each direction,
`inverse_spacing * (flux[index] - flux[index+direction])` for every active
field.

### Independent inspection notes

| Mode | Mode-specific source body |
| --- | --- |
| Hybrid/Simple | Initializes the density source and sets tau/momentum sources. (Ev: `c:GRHayLHD/src/Hybrid/evaluate_sources_rhs.c#symbol=GRHayLHD_hybrid_evaluate_sources_rhs`) |
| Hybrid/Simple+Entropy | Also initializes the entropy source to zero. (Ev: `c:GRHayLHD/src/HybridEntropy/evaluate_sources_rhs.c#symbol=GRHayLHD_hybrid_entropy_evaluate_sources_rhs`) |
| Tabulated | Also initializes the electron-fraction source to zero. Calls `ghl_calculate_source_terms_checked`. (Ev: `c:GRHayLHD/src/Tabulated/evaluate_sources_rhs.c#symbol=GRHayLHD_tabulated_evaluate_sources_rhs`) |
| Tabulated+Entropy | Initializes both optional sources to zero. Calls `ghl_calculate_source_terms_checked`. (Ev: `c:GRHayLHD/src/TabulatedEntropy/evaluate_sources_rhs.c#symbol=GRHayLHD_tabulated_entropy_evaluate_sources_rhs`) |

### Directional divergence by mode

| Mode | Accumulated flux differences |
| --- | --- |
| Hybrid/Simple | Adds the core divergence in the separate Hybrid flux body. (Ev: `c:GRHayLHD/src/Hybrid/evaluate_fluxes_rhs.c#symbol=GRHayLHD_hybrid_evaluate_fluxes_rhs`) |
| Hybrid/Simple+Entropy | Reconstructs and advects entropy. (Claim EV-RHS-05 · visible-implementation · visible-dataflow · Hybrid/Simple+Entropy) (Ev: `c:GRHayLHD/src/HybridEntropy/evaluate_fluxes_rhs.c#symbol=GRHayLHD_hybrid_entropy_evaluate_fluxes_rhs`) |
| Tabulated | Reconstructs and advects electron fraction. (Claim EV-RHS-06 · visible-implementation · visible-dataflow · Tabulated) (Ev: `c:GRHayLHD/src/Tabulated/evaluate_fluxes_rhs.c#symbol=GRHayLHD_tabulated_evaluate_fluxes_rhs`) |
| Tabulated+Entropy | Reconstructs and advects both optional fields. (Claim EV-RHS-07 · visible-implementation · visible-dataflow · Tabulated+Entropy) (Ev: `c:GRHayLHD/src/TabulatedEntropy/evaluate_fluxes_rhs.c#symbol=GRHayLHD_tabulated_entropy_evaluate_fluxes_rhs`) |

The before/after-face signs and loop bounds come from the flux bodies. External
PPM, EOS, wave-speed, and HLLE semantics require separate evidence.
Impact (grhaylhd-variant-c): Recheck the six-point offsets, directional flux differential, tabulated inversion retry with its donor cells, and optional RHS fields in each flux body.

## Sources

- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [GRHayLHD.h](../../../GRHayLHD/src/GRHayLHD.h)
- [src/Hybrid/evaluate_fluxes_rhs.c](../../../GRHayLHD/src/Hybrid/evaluate_fluxes_rhs.c)
- [src/Hybrid/evaluate_sources_rhs.c](../../../GRHayLHD/src/Hybrid/evaluate_sources_rhs.c)
- [src/HybridEntropy/evaluate_fluxes_rhs.c](../../../GRHayLHD/src/HybridEntropy/evaluate_fluxes_rhs.c)
- [src/HybridEntropy/evaluate_sources_rhs.c](../../../GRHayLHD/src/HybridEntropy/evaluate_sources_rhs.c)
- [InitSymBound.c](../../../GRHayLHD/src/InitSymBound.c)
- [src/Tabulated/evaluate_fluxes_rhs.c](../../../GRHayLHD/src/Tabulated/evaluate_fluxes_rhs.c)
- [src/Tabulated/evaluate_sources_rhs.c](../../../GRHayLHD/src/Tabulated/evaluate_sources_rhs.c)
- [src/TabulatedEntropy/evaluate_fluxes_rhs.c](../../../GRHayLHD/src/TabulatedEntropy/evaluate_fluxes_rhs.c)
- [src/TabulatedEntropy/evaluate_sources_rhs.c](../../../GRHayLHD/src/TabulatedEntropy/evaluate_sources_rhs.c)
- [compute_metric_derivs.c](../../../GRHayLHD/src/compute_metric_derivs.c)
- [interpolate_metric_to_face.c](../../../GRHayLHD/src/interpolate_metric_to_face.c)

## See Also

- See also: [EOS and Entropy Variants](eos-entropy-variants.md)
- See also: [Declared Schedule Lifecycle](../architecture/schedule-lifecycle.md)
- See also: [Primitive-Conservative Conversion](primitive-conservative-conversion.md)
