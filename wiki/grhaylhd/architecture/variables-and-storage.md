# Variables and Storage

> GRHayLHD owned fields, declared storage, and group consumers · Status: confirmed
> Up: [Architecture](index.md)

## Summary

GRHayLHD owns native coordinate velocities, `u0`, five core conservatives,
their RHS and flux temporary groups, optional entropy and electron-fraction
state, and `failure_checker`. HydroBase owns thermodynamic primitives used by
GRHayLHD; TmunuBase owns stress-energy outputs. `ent_star` storage follows
`evolve_entropy`; `Ye_star` storage follows tabulated `EOS_type`.

## Detail

### Owned state and tags

| State | Declaration | Storage metadata | Owner / visible consumers |
| --- | --- | --- | --- |
| `vx`, `vy`, `vz` | `grmhd_velocities` | GF, `InterpNumTimelevels=1`, no prolongation (Claim ARCH-VAR-01 · declared · cactus-interface · Common) (Ev: `ccl:GRHayLHD/interface.ccl#group=grmhd_velocities`) | GRHayLHD; conversion, conversion/recovery, RHS, BC, perturbation, Tmunu |
| `u0` | scalar GF | `InterpNumTimelevels=1`, no prolongation, no checkpoint (Ev: `ccl:GRHayLHD/interface.ccl#group=u0`) | GRHayLHD; conversion/recovery/BC write, Tmunu read |
| `rho_star`, `tau`, `Stildex`, `Stildey`, `Stildez` | `grmhd_conservatives` | three timelevels, ENO prolongation (Claim ARCH-VAR-02 · declared · cactus-interface · Common) (Ev: `ccl:GRHayLHD/interface.ccl#group=grmhd_conservatives`) | GRHayLHD; MoL-evolved against core RHS |
| `ent_star` | scalar GF | three timelevels, ENO prolongation (Claim ARCH-VAR-03 · declared · cactus-interface · Hybrid/Simple+Entropy, Tabulated+Entropy) (Ev: `ccl:GRHayLHD/interface.ccl#group=ent_star`) | GRHayLHD; conditional MoL evolution |
| `Ye_star` | scalar GF | three timelevels, ENO prolongation (Claim ARCH-VAR-04 · declared · cactus-interface · Tabulated, Tabulated+Entropy) (Ev: `ccl:GRHayLHD/interface.ccl#group=Ye_star`) | GRHayLHD; conditional MoL evolution |
| Core RHS | `grmhd_conservatives_rhs` | no prolongation, no checkpoint (Ev: `ccl:GRHayLHD/interface.ccl#group=grmhd_conservatives_rhs`) | Source/flux writers; MoL RHS |
| Optional RHS | `ent_star_rhs`, `Ye_star_rhs` | no prolongation, no checkpoint (Ev: `ccl:GRHayLHD/interface.ccl#group=ent_star_rhs`, `ccl:GRHayLHD/interface.ccl#group=Ye_star_rhs`) | Conditional source/flux writers; MoL RHS |
| Core flux temporary | `grmhd_flux_temps` | no prolongation, no checkpoint (Ev: `ccl:GRHayLHD/interface.ccl#group=grmhd_flux_temps`) | Variant flux routines |
| Optional flux | `ent_star_flux`, `Ye_star_flux` | no prolongation, no checkpoint (Ev: `ccl:GRHayLHD/interface.ccl#group=ent_star_flux`, `ccl:GRHayLHD/interface.ccl#group=Ye_star_flux`) | Conditional variant flux routines |
| `failure_checker` | scalar diagnostic GF | no prolongation/checkpoint; one interpolation timelevel (Claim ARCH-VAR-05 · declared · cactus-interface · Common) (Ev: `ccl:GRHayLHD/interface.ccl#group=failure_checker`) | Recovery writers |

The registration body consumes owned conservative groups and HydroBase primitives. The
[MoL registration classes](../integration/adm-mol-tmunu-contracts.md#mol-registration-classes)
define the evolved, constrained, and save-and-restore calls.
Claim ARCH-VAR-07 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`

### Conditional storage

The schedule gives core conservatives, native velocities, `u0`, core RHS/flux
temporaries, and the diagnostic group unconditional storage.

Tabulated EOS adds `Ye_star[3]`, its RHS, and flux storage.
Claim ARCH-VAR-06 · declared · schedule-intent · Tabulated, Tabulated+Entropy
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#storage=Ye_star`

`evolve_entropy` independently adds `ent_star[3]`, its RHS, and flux storage.
Claim ARCH-VAR-08 · declared · schedule-intent · Hybrid/Simple+Entropy, Tabulated+Entropy
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#storage=ent_star`

Local declarations and visible calls establish the storage and registration
boundaries. Framework allocation and matching of the CCL conditions to
GRHayLib runtime objects require separate evidence.

### Interface name agreement

The [dormant symmetry branch](../evolution/matter-boundaries-and-symmetry.md#selectable-symmetry-and-dormant-code)
uses `Stildez`. The [recovery group lookup](../evolution/conservative-recovery.md#dormant-symmetry-group-name)
uses `grmhd_conservatives`. These names match the interface entries above.

## Sources

- [interface.ccl](../../../GRHayLHD/interface.ccl)
- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [MoL_registration.c](../../../GRHayLHD/src/MoL_registration.c)

## See Also

- See also: [Purpose and Build Surface](purpose-build-surface.md)
