# ADM, MoL, and Tmunu Contracts

> GRHayLHD ADMBase, MoL, and Tmunu integration · Status: confirmed
> Up: [Integration](index.md)

## Summary

GRHayLHD visibly calls MoL APIs with core and conditional evolved/RHS group
indices, HydroBase and optional TmunuBase group indices, and four ADMBase group
indices. Tmunu computation reads ADM fields, base thermodynamics, native
velocity, and `u0`; zeros `BU`; delegates tensor computation; then adds ten
components into TmunuBase fields. Setup-conditional registration versus an
always-steerable parameter remains an open lifecycle issue. All three Tmunu
registration return values are accumulated into the local error check.

## Detail

### ADMBase boundary

Within registration, ADMBase lapse, shift, metric, and curvature group indices are
passed to `MoLRegisterSaveAndRestoreGroup`. Actual preservation is delegated to MoL.
Claim INT-AMT-02 · visible-implementation · visible-call-order · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`

### MoL registration classes

The C body requests the following registration classes. External registration results
require configured Cactus evidence.
Claim INT-AMT-01 · visible-implementation · visible-call-order · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`

- Evolved with RHS: core `grmhd_conservatives`; conditional `ent_star` when
  `ghl_params->evolve_entropy`; conditional `Ye_star` when
  `ghl_eos->eos_type == ghl_eos_tabulated`.
- Constrained: HydroBase `rho`, `press`, and `eps`; conditional entropy;
  conditional `Y_e` and temperature; three TmunuBase stress-energy groups when
  `update_Tmunu` is true.
- Save-and-restore: ADMBase lapse, shift, metric, and curvature.

`u0` has declared storage and supplies Tmunu. The registration body has no `u0`
registration call. The interface distinguishes named prototypes and uses. In
particular, C calls group registration forms and has no visible `MoLRegisterEvolved`
call in this routine.
Claim INT-AMT-05 · declared · cactus-interface · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/interface.ccl#group=u0`, `ccl:GRHayLHD/interface.ccl#function-prototype=MoLRegisterEvolved`, `ccl:GRHayLHD/interface.ccl#uses-function=MoLRegisterEvolved`, `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`

The registration body gets the core conservative group index. For the other
consumer see the [dormant recovery symmetry lookup](../evolution/conservative-recovery.md#dormant-symmetry-group-name).

### Tmunu dataflow

When `update_Tmunu` is set, the `AddToTmunu` declaration reads ADM metric, lapse and
shift, HydroBase `rho`, `press`, `eps`, native velocity, `u0`, and the three
stress-energy groups it updates.
Claim INT-AMT-03 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_compute_Tmunu`

The body loads metric/auxiliary objects and primitives, zeros all three `BU`
components, and calls `ghl_compute_TDNmunu`. It adds results with `+=` to `eTtt`,
`eTtx`, `eTty`, `eTtz`, `eTxx`, `eTxy`, `eTxz`, `eTyy`, `eTyz`, and `eTzz`.
Initialization, tensor semantics, and contribution order require coupled evidence.
Claim INT-AMT-04 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/compute_Tmunu.c#symbol=GRHayLHD_compute_Tmunu`

### Lifecycle and status handling

`param.ccl` declares `update_Tmunu` as `STEERABLE=ALWAYS`. The contribution schedule
and all three constrained-group calls depend on that setting at setup. Supported
steering transitions and their effects on registration and scheduling remain
unresolved.
Claim INT-AMT-06 · unresolved · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=update_Tmunu`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_compute_Tmunu`, `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`

Recheck always-steerable Tmunu against both setup-time boundaries.
Claim status: unresolved; finding: GRH-0007.
[GRH-0007](../contradictions.md#grh-0007)

The function checks `ierr` in two batches: first after accumulating the evolved and
constrained registrations (including all three Tmunu calls when `update_Tmunu` is
enabled), issuing `Problems registering with MoL` on error; and second after
accumulating the four ADMBase save-and-restore registrations (lapse, shift, metric,
and curvature), issuing `Problems registering with MoLRegisterSaveAndRestoreGroup`
on error.
Evidence (descriptive behavior): `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`

## Sources

- [interface.ccl](../../../GRHayLHD/interface.ccl)
- [param.ccl](../../../GRHayLHD/param.ccl)
- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [MoL_registration.c](../../../GRHayLHD/src/MoL_registration.c)
- [compute_Tmunu.c](../../../GRHayLHD/src/compute_Tmunu.c)

## See Also

- See also: [Variables and Storage](../architecture/variables-and-storage.md)
- See also: [Declared Schedule Lifecycle](../architecture/schedule-lifecycle.md)
- See also: [GRHayLib Contract](grhaylib-contract.md)
