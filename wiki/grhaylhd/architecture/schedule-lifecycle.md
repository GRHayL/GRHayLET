# Declared Schedule Lifecycle

> GRHayLHD declared schedule phases and ordering · Status: confirmed
> Up: [Architecture](index.md)

## Summary

GRHayLHD declares setup at `MoL_Register` and `BASEGRID`, initial conversion in
`HydroBase_Prim2ConInitial`, recovery and primitive boundaries in
`HydroBase_Con2Prim`, optional stress-energy contribution in `AddToTmunu`,
source then flux RHS groups in `MoL_CalcRHS`, and optional HydroBase output at
`CCTK_ANALYSIS`. Four EOS/entropy branches populate seven operation families.

## Detail

### Phase graph

GRHayLHD schedules `GRHayLHD_RegisterVars` in `MoL_Register` with `META`.
Claim ARCH-LIFE-01 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_RegisterVars`

GRHayLHD schedules `GRHayLHD_InitSymBound` at `BASEGRID`.
Claim ARCH-LIFE-02 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_InitSymBound`

GRHayLHD schedules `GRHayLHD_Prim2Con2Prim` in `HydroBase_Prim2ConInitial`. In that group, the
[forward converter](../integration/hydrobase-velocity-conversion.md#declared-schedule-contexts)
precedes optional primitive perturbation and Prim2Con. Initial recovery follows
Prim2Con.
Claim ARCH-LIFE-03 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_Prim2Con2Prim`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_perturb_primitives?context=GRHayLHD_Prim2Con2Prim`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_conservs_to_prims?context=GRHayLHD_Prim2Con2Prim`

GRHayLHD schedules `GRHayLHD_Con2Prim` in `HydroBase_Con2Prim`. In that group, recovery follows
the conservative sync and primitive outer boundaries follow recovery.
Claim ARCH-LIFE-04 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_Con2Prim`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_conservs_to_prims?context=GRHayLHD_Con2Prim`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_outer_boundaries`

The group first syncs the active conservatives. Any conservative perturbation
is declared between that sync and recovery.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_sync_conservatives`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_perturb_conservatives`

GRHayLHD schedules the optional Tmunu contribution in `AddToTmunu`. The
[Tmunu lifecycle](../integration/adm-mol-tmunu-contracts.md#lifecycle-and-status-handling)
defines the registration and steering limit.
Claim ARCH-LIFE-05 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_compute_Tmunu`

GRHayLHD schedules `GRHayLHD_RHS` in `MoL_CalcRHS`, with fluxes after sources. After flux, see the
[leakage refresh](../integration/hydrobase-velocity-conversion.md#declared-schedule-contexts).
See the same leaf for reverse conversion after initial recovery and in analysis.
Claim ARCH-LIFE-06 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_RHS`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_evaluate_sources_rhs`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_evaluate_fluxes_rhs`

### Declared data movement

The core, electron-fraction, and entropy synchronization aliases correspond to the
active groups. Electron fraction is conditional on Tabulated EOS and entropy on
`evolve_entropy`.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule-alias=GRHayLHD_sync_core`, `ccl:GRHayLHD/schedule.ccl#schedule-alias=GRHayLHD_sync_Ye`, `ccl:GRHayLHD/schedule.ccl#schedule-alias=GRHayLHD_sync_entropy`

The [storage table](variables-and-storage.md#owned-state-and-tags) defines state
ownership. Operation leaves distinguish declared movement from visible accesses.
See the [Prim2Con epsilon discrepancy](../evolution/primitive-conservative-conversion.md#declared-and-visible-epsilon-access)
and the [converter field set and cadence](../integration/hydrobase-velocity-conversion.md#declared-schedule-contexts).

### Four-way dispatch

The [EOS and entropy matrix](../evolution/eos-entropy-variants.md#exact-concrete-symbols)
identifies the seven concrete operations for each combination. Framework
execution, inter-bin ordering, and external MoL behavior require separate evidence.

## Sources

- [schedule.ccl](../../../GRHayLHD/schedule.ccl)

## See Also

- See also: [Purpose and Build Surface](purpose-build-surface.md)
- See also: [Variables and Storage](variables-and-storage.md)
