# Reconstruction, Fluxes, and Sources

> IllinoisGRMHD hydrodynamic RHS · Status: confirmed
> Up: [Evolution](index.md)

## Summary

Declared RHS scheduling initializes sources before adding directional flux
divergences. Each family builds metric/curvature source data, then performs
x/y/z PPM reconstruction, face-metric interpolation, characteristic-speed and
HLLE calls, and conservative flux differences. Reconstructed data and speeds
also feed magnetic induction, whose algorithm belongs to Magnetics.

## Detail

### Declared stage order

`IllinoisGRMHD_RHS` is scheduled in `MoL_CalcRHS`.
`IllinoisGRMHD_evaluate_sources_rhs` has no internal predecessor, and
`IllinoisGRMHD_evaluate_fluxes_rhs` is declared after it. Thus
source-before-flux is a schedule declaration, not an observed runtime trace.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_RHS`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_evaluate_sources_rhs`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_evaluate_fluxes_rhs`

### Metric and source stage

Over interior points, each `*_evaluate_sources_rhs` function zeroes
`rho_star_rhs`, any enabled advected-extra RHS fields, `phitilde_rhs`, and all
three A RHS arrays (`Ax_rhs`, `Ay_rhs`, `Az_rhs`). It then initializes ADM
metric and extrinsic-curvature records, assembles family primitives, limits
velocity/computes `u0`, calls `ghl_calculate_source_terms`
(`ghl_calculate_source_terms_checked` in the tabulated families) with three
metric-derivative records, and assigns returned tau and momentum source values
(`tau_rhs`, `Stilde{x,y,z}_rhs`).

`IllinoisGRMHD_compute_metric_derivs` uses the header's four-point centered
`COMPUTE_DERIV` stencil on lapse, shift, and six spatial-metric components in
each coordinate direction. The local code supplies reciprocal grid spacing.
These implementation facts do not establish a measured convergence order.

| Family | Metric and source initialization |
| --- | --- |
| Hybrid | Zeroes core hydro/EM RHS arrays; assigns tau/momentum sources (Ev: `c:IllinoisGRMHD/src/Hybrid/evaluate_sources_rhs.c#symbol=IllinoisGRMHD_hybrid_evaluate_sources_rhs`) |
| HybridEntropy | Also zeroes `ent_star_rhs`; assigns tau/momentum sources (Ev: `c:IllinoisGRMHD/src/HybridEntropy/evaluate_sources_rhs.c#symbol=IllinoisGRMHD_hybrid_entropy_evaluate_sources_rhs`) |
| Tabulated | Also zeroes `Ye_star_rhs`; assigns tau/momentum sources (Ev: `c:IllinoisGRMHD/src/Tabulated/evaluate_sources_rhs.c#symbol=IllinoisGRMHD_tabulated_evaluate_sources_rhs`) |
| TabulatedEntropy | Also zeroes `ent_star_rhs` and `Ye_star_rhs`; assigns tau/momentum sources (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/evaluate_sources_rhs.c#symbol=IllinoisGRMHD_tabulated_entropy_evaluate_sources_rhs`) |

### Directional flux stage

Each family `*_evaluate_fluxes_rhs` invokes its directional calculator for x,
y, and z. For a direction, `*_calculate_flux_dir_rhs`:

1. chooses the directional velocity, normal staggered-B component, component
   permutation, characteristic-speed function, and family/direction HLLE
   function;
2. reconstructs all velocity components with six-point PPM stencils, using
   pressure and normal velocity to compute flattening inputs; interpolates the
   face metric and attempts velocity limiting before caching for induction,
   computing `u0` on success; failed attempts retain the unlimited values
   without aborting in this wider loop;
3. interpolates lapse, shift, and metric to the face through
   `IllinoisGRMHD_interpolate_metric_to_face`, whose `COMPUTE_FCVAL` uses
   coefficients `-0.0625, 0.5625, 0.5625, -0.0625`;
4. reconstructs rho with the steepening form, plus pressure, two transverse
   centered-B components, and family extras; the normal B comes from the
   densitized staggered value divided by face `sqrt_detgamma`;
5. limits left/right velocity again to compute `u0` (with possible roundoff
   adjustments), checks the returned status, calls the selected characteristic-speed and
   HLLE routines, and writes face fluxes; and
6. adds `(flux[index] - flux[indp1]) / delta` to rho, tau, momentum, and
   enabled entropy/electron-fraction RHS arrays.

Hybrid families calculate an effective Gamma locally for density steepening.
Tabulated families pass `1.0`; reconstruct `Y_e`, and optionally entropy; seed
face temperature from the current point; enforce rho/`Y_e`/pressure bounds;
then locally compute epsilon and temperature from pressure. Both retry a failed
inverse with donor rho/`Y_e`/pressure/temperature before applying the abort
policy. TabulatedEntropy keeps the reconstructed entropy unless it retries;
it then takes the donor entropy too. Entropy families carry entropy flux, and
tabulated families carry electron-fraction flux.

| Family | Directional dispatch | Face flux and RHS accumulation |
| --- | --- | --- |
| Hybrid | Directional driver (Ev: `c:IllinoisGRMHD/src/Hybrid/evaluate_fluxes_rhs.c#symbol=IllinoisGRMHD_hybrid_evaluate_fluxes_rhs`) | Face flux and RHS update (Ev: `c:IllinoisGRMHD/src/Hybrid/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_hybrid_calculate_flux_dir_rhs`) |
| HybridEntropy | Directional driver (Ev: `c:IllinoisGRMHD/src/HybridEntropy/evaluate_fluxes_rhs.c#symbol=IllinoisGRMHD_hybrid_entropy_evaluate_fluxes_rhs`) | Face flux and RHS update (Ev: `c:IllinoisGRMHD/src/HybridEntropy/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_hybrid_entropy_calculate_flux_dir_rhs`) |
| Tabulated | Directional driver (Ev: `c:IllinoisGRMHD/src/Tabulated/evaluate_fluxes_rhs.c#symbol=IllinoisGRMHD_tabulated_evaluate_fluxes_rhs`) | Face flux and RHS update (Ev: `c:IllinoisGRMHD/src/Tabulated/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_tabulated_calculate_flux_dir_rhs`) |
| TabulatedEntropy | Directional driver (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/evaluate_fluxes_rhs.c#symbol=IllinoisGRMHD_tabulated_entropy_evaluate_fluxes_rhs`) | Face flux and RHS update (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_tabulated_entropy_calculate_flux_dir_rhs`) |

### Shared reconstruction and induction handoff

`IllinoisGRMHD_reconstruction_loop` is EOS-independent by local design: it is
used only for staggered B and already reconstructed velocities. The family
flux callers reuse it for the second, transverse reconstruction required by
the A RHS, retain `cmin/cmax`, and invoke `IllinoisGRMHD_A_flux_rhs` between
directional hydro stages. Successful first-loop limiter calls cache limited
face velocities; failed calls retain original values. The second, transverse
reconstruction has no subsequent velocity limiter. Details belong to
[the HLL induction contribution](../magnetics/induction-and-lorenz-gauge-rhs.md#hll-induction-contribution).

`IllinoisGRMHD_interpolate_metric_to_face` applies `COMPUTE_FCVAL` to lapse,
shift, and the six spatial-metric components. The shared reconstruction loop
has no EOS branch.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/interpolate_metric_to_face.c#symbol=IllinoisGRMHD_interpolate_metric_to_face`, `c:IllinoisGRMHD/src/reconstruction_loop.c#symbol=IllinoisGRMHD_reconstruction_loop`

This page makes no untested claim about convergence, thread safety, numerical
stability, or external GRHayL algorithms.

The [induction stage](../magnetics/induction-and-lorenz-gauge-rhs.md#hll-induction-contribution)
consumes reconstructed data from the flux loop. Recheck that handoff when
the A flux interface, staggered data, or reconstruction phases change.

### Defined derivative carriers and checked face thermodynamics

`IllinoisGRMHD_compute_metric_derivs` initializes a raw derivative carrier with
lapse, shift, and symmetric covariant spatial-metric derivatives. It never
passes that tensor to physical-metric inversion.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/compute_metric_derivs.c#symbol=IllinoisGRMHD_compute_metric_derivs`, `macro:IllinoisGRMHD/src/IllinoisGRMHD.h#name=COMPUTE_DERIV`

`IllinoisGRMHD_tabulated_face_eps_T` checks each pressure-to-thermal inverse
return status; a failed reconstructed-state inversion retries with the donor
cell's density, `Y_e`, pressure, and temperature. The last status goes to the
caller.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/Tabulated/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_tabulated_face_eps_T`

The Tabulated and TabulatedEntropy face kernels call it before the
characteristic speed/flux calls. The right donor is the current cell; the left
donor is the cell one point lower in the flux direction. After a retry,
TabulatedEntropy takes the donor entropy too. If the last status is an error,
both kernels stop the run through `IllinoisGRMHD_report_and_abort`.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/Tabulated/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_tabulated_calculate_flux_dir_rhs`, `c:IllinoisGRMHD/src/TabulatedEntropy/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_tabulated_entropy_calculate_flux_dir_rhs`

Hybrid entropy reconstruction reads the thorn proxy; tabulated entropy
reconstruction reads `HydroBase::entropy`.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/HybridEntropy/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_hybrid_entropy_calculate_flux_dir_rhs`, `c:IllinoisGRMHD/src/TabulatedEntropy/calculate_fluxes_rhs.c#symbol=IllinoisGRMHD_tabulated_entropy_calculate_flux_dir_rhs`

## Sources

- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [src/Hybrid/calculate_fluxes_rhs.c](../../IllinoisGRMHD/src/Hybrid/calculate_fluxes_rhs.c)
- [src/Hybrid/evaluate_fluxes_rhs.c](../../IllinoisGRMHD/src/Hybrid/evaluate_fluxes_rhs.c)
- [src/Hybrid/evaluate_sources_rhs.c](../../IllinoisGRMHD/src/Hybrid/evaluate_sources_rhs.c)
- [src/HybridEntropy/calculate_fluxes_rhs.c](../../IllinoisGRMHD/src/HybridEntropy/calculate_fluxes_rhs.c)
- [src/HybridEntropy/evaluate_fluxes_rhs.c](../../IllinoisGRMHD/src/HybridEntropy/evaluate_fluxes_rhs.c)
- [src/HybridEntropy/evaluate_sources_rhs.c](../../IllinoisGRMHD/src/HybridEntropy/evaluate_sources_rhs.c)
- [IllinoisGRMHD.h](../../IllinoisGRMHD/src/IllinoisGRMHD.h)
- [src/Tabulated/calculate_fluxes_rhs.c](../../IllinoisGRMHD/src/Tabulated/calculate_fluxes_rhs.c)
- [src/Tabulated/evaluate_fluxes_rhs.c](../../IllinoisGRMHD/src/Tabulated/evaluate_fluxes_rhs.c)
- [src/Tabulated/evaluate_sources_rhs.c](../../IllinoisGRMHD/src/Tabulated/evaluate_sources_rhs.c)
- [src/TabulatedEntropy/calculate_fluxes_rhs.c](../../IllinoisGRMHD/src/TabulatedEntropy/calculate_fluxes_rhs.c)
- [src/TabulatedEntropy/evaluate_fluxes_rhs.c](../../IllinoisGRMHD/src/TabulatedEntropy/evaluate_fluxes_rhs.c)
- [src/TabulatedEntropy/evaluate_sources_rhs.c](../../IllinoisGRMHD/src/TabulatedEntropy/evaluate_sources_rhs.c)
- [compute_metric_derivs.c](../../IllinoisGRMHD/src/compute_metric_derivs.c)
- [interpolate_metric_to_face.c](../../IllinoisGRMHD/src/interpolate_metric_to_face.c)
- [reconstruction_loop.c](../../IllinoisGRMHD/src/reconstruction_loop.c)

## See Also

- See also: [State and EOS Modes](state-and-eos-modes.md)
- See also: [Schedule Lifecycle](../architecture/schedule-lifecycle.md)
- See also: [Induction and Lorenz-Gauge RHS](../magnetics/induction-and-lorenz-gauge-rhs.md)
