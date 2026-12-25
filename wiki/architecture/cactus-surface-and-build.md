# Cactus Surface and Build

> IllinoisGRMHD CCL, source manifests, and C header · Status: confirmed
> Up: [Architecture](index.md)

## Summary

IllinoisGRMHD declares one implemented thorn interface, four inherited thorns,
two used includes, HDF5/GRHayL requirements, CCL grid-function and function-alias
surfaces, and a build split between common sources and four parallel variant
subdirectories. These declarations show local inputs and exposed surfaces, not
a successful or transitively complete build.

## Detail

### Thorn and Alias Surface

The HDF5 and GRHayL requirement is a single declaration.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/configuration.ccl#requirement=HDF5 GRHayL`

`interface.ccl` declares `implements: IllinoisGRMHD` and inherits `ADMBase`,
`Tmunubase`, `HydroBase`, and `GRHayLib`.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#implementation=IllinoisGRMHD`, `ccl:IllinoisGRMHD/interface.ccl#inherits=ADMBase, Tmunubase, HydroBase, GRHayLib`

It uses the driver aliases `Driver_SelectVarForBC`, `Driver_SelectGroupForBC`, and
`GetRefinementLevel`.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#uses-function=Driver_SelectVarForBC`, `ccl:IllinoisGRMHD/interface.ccl#uses-function=Driver_SelectGroupForBC`, `ccl:IllinoisGRMHD/interface.ccl#uses-function=GetRefinementLevel`

It also uses the MoL group aliases `MoLRegisterEvolvedGroup`,
`MoLRegisterConstrainedGroup`, and `MoLRegisterSaveAndRestoreGroup`.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#uses-function=MoLRegisterEvolvedGroup`, `ccl:IllinoisGRMHD/interface.ccl#uses-function=MoLRegisterConstrainedGroup`, `ccl:IllinoisGRMHD/interface.ccl#uses-function=MoLRegisterSaveAndRestoreGroup`

The interface names two included headers.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#uses-include=Symmetry.h`, `ccl:IllinoisGRMHD/interface.ccl#uses-include=GRHayLib.h`

The scalar `MoLRegisterEvolved` alias has separate prototype and use declarations.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#function-prototype=MoLRegisterEvolved`, `ccl:IllinoisGRMHD/interface.ccl#uses-function=MoLRegisterEvolved`

### Declared Groups

All groups are CCTK real grid functions. Declaration names and metadata are:

- `grmhd_velocities` (`vx`, `vy`, `vz`) and scalar `u0`:
  `InterpNumTimelevels=1`, no prolongation; `u0` also disables checkpointing.
- `grmhd_conservatives` (`rho_star`, `tau`, three `Stilde` components),
  `ent_star`, and `Ye_star`: three timelevels, ENO prolongation.
- scalar `hybrid_entropy`: `InterpNumTimelevels=1`, no prolongation or
  checkpoint; storage is conditional on entropy evolution with non-tabulated EOS.
- scalar `Ax`, `Ay`, `Az`, `phitilde`: three timelevels with `STAGGER011`,
  `STAGGER101`, `STAGGER110`, and `STAGGER111` prolongation tags respectively.
- `grmhd_B_stagger` (`Bx_stagger`, `By_stagger`, `Bz_stagger`) and
  `grmhd_B_center` (`Bx_center`, `By_center`, `Bz_center`):
  `InterpNumTimelevels=1`, no prolongation.
- `grmhd_conservatives_rhs` (`rho_star_rhs`, `tau_rhs`, `Stildex_rhs`,
  `Stildey_rhs`, `Stildez_rhs`), scalar `ent_star_rhs`, scalar `Ye_star_rhs`,
  and `EM_rhs` (`Ax_rhs`, `Ay_rhs`, `Az_rhs`, `phitilde_rhs`): no prolongation
  and no checkpoint.
- `grmhd_cmin_cmax_temps` (`cmin_x`, `cmax_x`, `cmin_y`, `cmax_y`, `cmin_z`,
  `cmax_z`); `grmhd_flux_temps` (`rho_star_flux`, `tau_flux`,
  `Stildex_flux`, `Stildey_flux`, `Stildez_flux`); scalar `ent_star_flux` and
  `Ye_star_flux`; and `grmhd_primitives_reconstructed_temps` (`vxr`, `vyr`,
  `vzr`, `vxl`, `vyl`, `vzl`, right/left staggered B components, and the 12
  double-reconstructed velocity components): no prolongation and no checkpoint.
- diagnostic `failure_checker`: no prolongation/checkpoint and one interpolated
  timelevel; its description warns of overwrite at every RK substep.
- deprecated `em_psi6phi` (`psi6phi`) has three timelevels and `STAGGER111`;
  deprecated `grmhd_primitives_allbutBi` (`rho_b`, `P`) and
  `grmhd_primitives_Bi` (`Bx`, `By`, `Bz`) have
  `InterpNumTimelevels=1` and no prolongation.

This page owns names and tags only. Scientific state roles and conditional
extras belong to [State and EOS Modes](../evolution/state-and-eos-modes.md);
magnetic placement belongs to [Staggered State and Magnetic Reconstruction](../magnetics/staggered-state-and-magnetic-reconstruction.md).

The declared noncheckpointed entropy proxy has non-Tabulated conditional storage.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#group=hybrid_entropy`, `ccl:IllinoisGRMHD/schedule.ccl#storage=hybrid_entropy`

### Build Inputs

Common `src/make.code.defn` selects `Hybrid`, `HybridEntropy`, `Tabulated`, and
`TabulatedEntropy` as `SUBDIRS`. Its 21 `SRCS` entries are
`report_and_abort.c`, `check_eos_support.c`,
`enforce_outflow.c`, `A_flux_rhs.c`,
`A_i_outer_boundaries.c`, `compute_B_and_Bstagger_from_A.c`,
`compute_metric_derivs.c`, `compute_Tmunu.c`, both `convert_*HydroBase*.c`
files, `evaluate_phitilde_and_A_gauge_rhs.c`, `InitSymBound.c`,
`interpolate_metric_to_face.c`, `MoL_registration.c`, `reconstruction_loop.c`,
`set_gz_symmetries.c`, `symmetry_gzs_staggered.c`, both
`backward_compatible_*.c` files, `specify_driver_BCs.c`, and `sync.c`.
Evidence (descriptive behavior): `build:IllinoisGRMHD/src/make.code.defn#field=SUBDIRS`, `build:IllinoisGRMHD/src/make.code.defn#field=SRCS`

Each
variant's `make.code.defn` lists `calculate_fluxes_rhs.c`,
`conservs_to_prims.c`, `evaluate_fluxes_rhs.c`, `evaluate_sources_rhs.c`,
`hydro_outer_boundaries.c`, `perturb_conservatives.c`,
`perturb_primitives.c`, and `prims_to_conservs.c`.

| Variant | Compile-unit list |
| --- | --- |
| Hybrid | Same names under Hybrid (Ev: `build:IllinoisGRMHD/src/Hybrid/make.code.defn#field=SRCS`) |
| HybridEntropy | Same names under HybridEntropy (Ev: `build:IllinoisGRMHD/src/HybridEntropy/make.code.defn#field=SRCS`) |
| Tabulated | Same names under Tabulated (Ev: `build:IllinoisGRMHD/src/Tabulated/make.code.defn#field=SRCS`) |
| TabulatedEntropy | Same names under TabulatedEntropy (Ev: `build:IllinoisGRMHD/src/TabulatedEntropy/make.code.defn#field=SRCS`) |

### Local Header Surface

`IllinoisGRMHD.h` includes Cactus argument/parameter headers and `GRHayLib.h`.
Evidence (scientific/interface requirement): `macro:IllinoisGRMHD/src/IllinoisGRMHD.h#include=cctk_Arguments.h`, `macro:IllinoisGRMHD/src/IllinoisGRMHD.h#include=cctk_Parameters.h`, `macro:IllinoisGRMHD/src/IllinoisGRMHD.h#include=GRHayLib.h`

The header defines reconstruction indices and metric face-interpolation and
reconstruction-loop signatures for the local face kernels.
Evidence (scientific/interface requirement): `c:IllinoisGRMHD/src/IllinoisGRMHD.h#enum=recon_indices`, `c:IllinoisGRMHD/src/IllinoisGRMHD.h#prototype=IllinoisGRMHD_interpolate_metric_to_face`, `c:IllinoisGRMHD/src/IllinoisGRMHD.h#prototype=IllinoisGRMHD_reconstruction_loop`

`IllinoisGRMHD_enforce_outflow` takes GRHayL parameters and metric, three
coordinate-face signs, and an in/out primitive carrier; its boolean result
reports whether a velocity satisfying all active face constraints and the
Lorentz limit was found.
Evidence (scientific/interface requirement): `c:IllinoisGRMHD/src/IllinoisGRMHD.h#prototype=IllinoisGRMHD_enforce_outflow`, `c:IllinoisGRMHD/src/enforce_outflow.c#symbol=IllinoisGRMHD_enforce_outflow`

The header stops compilation unless Cactus defines
`CCTK_REAL_PRECISION_8`; its comment cites GRHayL's double-precision API and
arrays of `double *` that hold grid-function pointers. These declarations establish
local helper interfaces, not CCTK-generated symbol availability or external
implementation semantics.
Evidence (scientific/interface requirement): `macro:IllinoisGRMHD/src/IllinoisGRMHD.h#ifndef=CCTK_REAL_PRECISION_8`

## Sources

- [configuration.ccl](../../IllinoisGRMHD/configuration.ccl)
- [interface.ccl](../../IllinoisGRMHD/interface.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [src/Hybrid/make.code.defn](../../IllinoisGRMHD/src/Hybrid/make.code.defn)
- [src/HybridEntropy/make.code.defn](../../IllinoisGRMHD/src/HybridEntropy/make.code.defn)
- [IllinoisGRMHD.h](../../IllinoisGRMHD/src/IllinoisGRMHD.h)
- [src/Tabulated/make.code.defn](../../IllinoisGRMHD/src/Tabulated/make.code.defn)
- [src/TabulatedEntropy/make.code.defn](../../IllinoisGRMHD/src/TabulatedEntropy/make.code.defn)
- [enforce_outflow.c](../../IllinoisGRMHD/src/enforce_outflow.c)
- [src/make.code.defn](../../IllinoisGRMHD/src/make.code.defn)

## See Also

- See also: [Schedule Lifecycle](schedule-lifecycle.md)
- See also: [State and EOS Modes](../evolution/state-and-eos-modes.md)
- See also: [Parameters and Runtime Controls](../integration/parameters-and-runtime-controls.md)
