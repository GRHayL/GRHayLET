# Declared Schedule Lifecycle

> GRHayLID declared initialization, ordering, and shared-field access · Status: confirmed
> Up: [Architecture](index.md)

## Summary

GRHayLID declares parameter checks before initialization, scoped hydro and
magnetic producers, then optional beta equilibrium and entropy before
HydroBase conservative initialization.

## Detail

### Scheduled operations

| Routine | Reads | Writes | Guard and ordering |
| --- | --- | --- | --- |
| ParamCheck | Selected parameter values in body | None | `CCTK_PARAMCHECK` (Claim SCHEDULE-LIFECYCLE-01 · declared · schedule-intent · Common) (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_ParamCheck`) |
| 1D hydro | Grid coordinates and ADM metric | rho, press, eps, vel | HydroTest1D in `HydroBase_Initial` (Claim SCHEDULE-LIFECYCLE-02 · declared · schedule-intent · HydroTest1D) (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_1D_tests_hydro_data`) |
| 1D magnetic | Grid coordinates and ADM metric | Avec, Bvec | After 1D hydro, with magnetics enabled and both local selectors (Claim SCHEDULE-LIFECYCLE-03 · declared · schedule-intent · HydroTest1D+Magnetic) (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_1D_tests_magnetic_data`) |
| Isotropic gas | Grid coordinates and ADM metric | rho, press, eps, vel, Ye, T | IsotropicGas in `HydroBase_Initial` (Claim SCHEDULE-LIFECYCLE-04 · declared · schedule-intent · IsotropicGas) (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_IsotropicGas`) |
| Constant density sphere | Grid coordinates and ADM metric | rho, press, eps, vel, Ye, T | ConstantDensitySphere in `HydroBase_Initial` (Claim SCHEDULE-LIFECYCLE-05 · declared · schedule-intent · ConstantDensitySphere) (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_ConstantDensitySphere`) |
| Beta equilibrium | rho | rho, press, eps, Ye, T | Enabled at `CCTK_INITIAL`, after `HydroBase_Initial` (Claim SCHEDULE-LIFECYCLE-06 · declared · schedule-intent · BetaEquilibrium) (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_BetaEquilibrium`) |
| Native entropy | rho, press | entropy | GRHayLID entropy with Simple or Hybrid EOS (Claim SCHEDULE-LIFECYCLE-07 · declared · schedule-intent · Entropy/Hybrid) (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_compute_entropy_hybrid`) |
| Tabulated entropy | rho, Ye, T | rho, press, eps, entropy, Ye, T | GRHayLID entropy with Tabulated EOS (Claim SCHEDULE-LIFECYCLE-08 · declared · schedule-intent · Entropy/Tabulated) (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_compute_entropy_tabulated`) |

### Initialization dependencies

Both entropy arms are at `CCTK_INITIAL`, after `HydroBase_Initial` and the beta alias.
They and beta precede `HydroBase_Prim2ConInitial`. See the
[beta storage request](../initial-data/beta-equilibrium.md#preconditions-and-ordering)
for the separate guarded shared-field declaration.
Evidence (scientific/interface requirement): `ccl:GRHayLID/schedule.ccl#schedule-alias=impose_beta_equilibrium`, `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_compute_entropy_hybrid`, `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_compute_entropy_tabulated`

For `HydroTest1D`, `GRHayLID_1D_tests_magnetic_data` is an optional C routine
scheduled in `HydroBase_Initial` after `GRHayLID_1D_tests_hydro_data` only when
`initialize_magnetic_quantities` and both local magnetic selectors are enabled; the
hydro declaration remains active without it.
Evidence (scientific/interface requirement): `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_1D_tests_hydro_data`, `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_1D_tests_magnetic_data`, `ccl:GRHayLID/param.ccl#parameter=initialize_magnetic_quantities`

ParamCheck checks local producer compatibility and diagnoses unsupported entropy EOS
selections. See the
[selector matrix](../integration/hydrobase-keyword-extensions.md#producer-matrix) for
the full guard conditions.
Evidence (descriptive behavior): `c:GRHayLID/src/ParamCheck.c#symbol=GRHayLID_ParamCheck`

These declarations leave framework storage, alias resolution, and execution to
configured evidence.

## Sources

- [param.ccl](../../../GRHayLID/param.ccl)
- [schedule.ccl](../../../GRHayLID/schedule.ccl)
- [ParamCheck.c](../../../GRHayLID/src/ParamCheck.c)

## See Also

- See also: [Purpose and Build Surface](purpose-and-build-surface.md)
- See also: [Keyword Extensions](../integration/hydrobase-keyword-extensions.md)
