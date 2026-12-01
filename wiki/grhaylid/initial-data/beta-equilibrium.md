# Beta Equilibrium

> GRHayLID Tabulated beta equilibrium, storage, residual, and writeback · Status: confirmed
> Up: [Initial Data](index.md)

## Summary

Standalone beta equilibrium searches electron fraction at fixed input
density and requested temperature. Atmosphere points reset to a complete
atmosphere state. The caller rechecks the residual above the atmosphere
threshold before publication.

## Detail

### Preconditions and ordering

ParamCheck requires Tabulated EOS and a non-none hydro producer. The local
`impose_beta_equilibrium` boolean selects this operation independently of local hydro
setup.
Evidence (scientific/interface requirement): `c:GRHayLID/src/ParamCheck.c#symbol=GRHayLID_ParamCheck`, `ccl:GRHayLID/param.ccl#parameter=impose_beta_equilibrium`

The guarded shared storage block requests one timelevel each of `HydroBase::Y_e` and
`HydroBase::temperature`, independently of their selectors. The separate
`CCTK_INITIAL` routine after `HydroBase_Initial` and before `HydroBase_Prim2ConInitial`
reads rho and declares writes to rho, press, eps, Ye, and temperature.
Claim BETA-EQUILIBRIUM-01 · declared · schedule-intent · BetaEquilibrium
Evidence (scientific/interface requirement): `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_BetaEquilibrium`, `ccl:GRHayLID/schedule.ccl#storage=HydroBase::Y_e`, `ccl:GRHayLID/schedule.ccl#storage=HydroBase::temperature`

The caller checks active shared storage and rejects the unset
`beq_temperature=-1` sentinel through `CHECK_PARAMETER`. It requires finite,
positive temperature within `T_min <= beq_temperature <= T_max` and a finite,
positive residual tolerance. It validates the atmosphere tuple against the
effective table bounds.
Claim BETA-EQUILIBRIUM-02 · visible-implementation · visible-call-order · BetaEquilibrium
Evidence (descriptive behavior): `c:GRHayLID/src/BetaEquilibrium.c#symbol=GRHayLID_BetaEquilibrium`, `macro:GRHayLID/src/GRHayLID.h#name=CHECK_PARAMETER`, `ccl:GRHayLID/param.ccl#parameter=beq_temperature`

The [declared controls](../integration/parameters-and-configurations.md#beta-and-entropy-controls)
provide the sentinel and MeV tolerance default. Actual allocation and
execution require configured evidence.

### Pointwise state construction

The caller diagnoses nonfinite input density. At `rho <= 1.01*rho_atm` it resets
density, electron fraction, and temperature to the atmosphere tuple and computes
pressure and energy there. Above that threshold it retains input density, fixes
temperature to `beq_temperature`, and varies Ye.
Evidence (descriptive behavior): `c:GRHayLID/src/BetaEquilibrium.c#symbol=GRHayLID_BetaEquilibrium`

The README exempts atmosphere from beta equilibrium. See
[Tabulated entropy](entropy-computation.md#tabulated-entropy-publication) for which
state it preserves when beta is active.
Evidence (descriptive behavior): `doc:GRHayLID/README#section=1. Purpose`

The residual is `mu_e - mu_n + mu_p` from base chemical potentials. Lookup status and
residual finiteness are checked locally.
Claim BETA-EQUILIBRIUM-03, GRHAYLIB-CONTRACT-04 · visible-implementation · visible-dataflow · BetaEquilibrium
Evidence (descriptive behavior): `c:GRHayLID/src/BetaEquilibrium.c#symbol=GRHayLID_beta_residual`

The local root helper scans from `Y_e_min` through admissible table nodes
to `Y_e_max`. It accepts a qualifying endpoint before testing that interval
for a sign change. For a sign change it bisects up to 80 times. The helper
returns the first result that meets tolerance in this scan order and reports
an error if the search fails.
Claim BETA-EQUILIBRIUM-04 · visible-implementation · visible-dataflow · BetaEquilibrium
Evidence (descriptive behavior): `c:GRHayLID/src/BetaEquilibrium.c#symbol=GRHayLID_beta_root`

The caller requires positive selected density in `[rho_min, rho_max]`
before root search. It validates the selected density, Ye, and temperature
for finiteness and effective bounds, including positive temperature. The
pressure and energy lookup must succeed and return finite values before
writeback.
Evidence (descriptive behavior): `c:GRHayLID/src/BetaEquilibrium.c#symbol=GRHayLID_BetaEquilibrium`, `c:GRHayLID/src/GRHayLID.h#symbol=GRHayLID_check_table_state`

Above `1.01*rho_atm`, the caller recomputes the residual and rejects excess
residual before writing rho, press, eps, Ye, and temperature. Entropy and
velocity are outside these writes. The local path leaves the cached
density-root builder and its fallback unused.
Evidence (descriptive behavior): `c:GRHayLID/src/BetaEquilibrium.c#symbol=GRHayLID_BetaEquilibrium`

The call in the residual helper delegates interpolation and potential conventions to
the library. The
[coverage proposals](../validation/coverage-gaps.md#ranked-evidence-proposals) identify
the needed independent numerical evidence.
Claim BETA-EQUILIBRIUM-05 · out-of-scope · external-behavior · BetaEquilibrium
Evidence (descriptive behavior): `c:GRHayLID/src/BetaEquilibrium.c#call=ghl_tabulated_compute_P_eps_muhat_mue_mup_mun_from_T?function=GRHayLID_beta_residual`

## Sources

- [README](../../../GRHayLID/README)
- [param.ccl](../../../GRHayLID/param.ccl)
- [schedule.ccl](../../../GRHayLID/schedule.ccl)
- [BetaEquilibrium.c](../../../GRHayLID/src/BetaEquilibrium.c)
- [GRHayLID.h](../../../GRHayLID/src/GRHayLID.h)
- [ParamCheck.c](../../../GRHayLID/src/ParamCheck.c)

## See Also

- See also: [Entropy Computation](entropy-computation.md)
- See also: [Schedule Lifecycle](../architecture/schedule-lifecycle.md)
- See also: [Parameters](../integration/parameters-and-configurations.md)
