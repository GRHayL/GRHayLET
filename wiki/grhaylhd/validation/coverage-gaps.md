# Coverage Gaps

> GRHayLHD missing coverage and evidence proposals · Status: confirmed
> Up: [Validation](index.md)

## Summary

Balsara0 and TOV provide declared comparisons and stored observations.
The checked-in evidence leaves mode coverage, coupling and lifecycle behavior,
and numerical convergence open.

## Detail

### Visible gap inventory

| Area | What checked-in evidence owns | Not visibly covered |
| --- | --- | --- |
| Mode dispatch | Simple Balsara0 and Hybrid TOV assignments; entropy omitted | Explicit HybridEntropy, Tabulated, and TabulatedEntropy selection; `ent_star`, `Ye_star`, `Y_e`, temperature ownership (Claim VAL-GAP-01 · coverage-gap · shipped-configuration · Common) (Ev: `par:GRHayLHD/test/Balsara0.par#parameter=GRHayLib::EOS_type`, `par:GRHayLHD/test/TOV.par#parameter=GRHayLib::EOS_type`) |
| Internal hydrodynamic state | HydroBase density/pressure and native velocity oracle files | Core conservatives, optional conservatives, every RHS group, flux temporaries, and `failure_checker` (Claim VAL-GAP-02 · coverage-gap · numeric-observation · Common) (Ev: `oracle:GRHayLHD/test/Balsara0/rho.x.asc#file`, `oracle:GRHayLHD/test/TOV/hydrobase-rho.x.asc#file`) |
| Matter boundaries and symmetry | Copy explicitly selected in Balsara; only `none` locally selectable for symmetry | Explicit frozen/outflow distinction, inflow clipping, six-face behavior, AMR/coarsest-level gates, dormant equatorial branches (Claim VAL-GAP-03 · coverage-gap · shipped-configuration · Common) (Ev: `par:GRHayLHD/test/Balsara0.par#parameter=GRHayLHD::Matter_BC`, `ccl:GRHayLHD/param.ccl#parameter=Matter_BC`, `par:GRHayLHD/test/TOV.par#file`) |
| Perturbations and RNG | Disabled local defaults and visible perturbation source | Initial/per-recovery perturbation outputs, seed repeatability, serial/parallel RNG behavior, field-by-field magnitude evidence (Claim VAL-GAP-05 · coverage-gap · visible-formula · Common) (Ev: `macro:GRHayLHD/src/GRHayLHD.h#name=one_plus_pert`) |
| HydroBase conversion and leakage | Conversion formulas and schedule declarations | Configured diagnostic cadence, unconditional leakage RHS refresh and leakage-active analysis freshness at zero/positive diagnostic intervals, `w_lorentz` warning path, leakage integration (Claim VAL-GAP-04 · coverage-gap · schedule-intent · Common) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=convert_GRHayLHD_to_HydroBase?context=GRHayLHD_RHS`) |
| Tmunu | TOV configuration supplies TmunuBase settings; local function visibly adds components | Direct stress-energy observation, contribution ordering, steering transition, registration-error handling (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_compute_Tmunu`) |
| Recovery | TOV config names external Font1D backup; recovery code has diagnostic paths (Ev: `par:GRHayLHD/test/TOV.par#parameter=GRHayLib::con2prim_backup_routines[0]`) | Forced primary failure/fallback, averaging retries, atmosphere terminal path, NaN screen, `failure_checker` legend/writeback distinction |
| Flux/source helpers | Visible interpolation/derivative formulas and directional calls | Face-helper focused observation, x/y/z directional consistency, source-before-flux runtime ordering |
| Lifecycle/storage | Interface tags and declared schedules; TOV contains multiple refinement levels | Restart/checkpoint behavior, three-timelevel evolution, synchronization, AMR boundary gating, prolongation behavior |
| Build/dependency | Local configuration requires HDF5 (Ev: `ccl:GRHayLHD/configuration.ccl#requirement=HDF5`) | Requirement/link behavior under build configurations |
| Scientific assurance | Two short declared cases and checked-in numeric content | Resolution series, convergence order, conservation budgets, long-term stability, and broader EOS/state ranges (Claim VAL-GAP-06 · coverage-gap · test-declaration · Common) (Ev: `test:GRHayLHD/test/test.ccl#case=Balsara0`, `test:GRHayLHD/test/test.ccl#case=TOV`) |

TOV's multiple configured refinement levels do not by themselves own AMR gate
behavior: checked-in files do not isolate boundary function entry/skip paths or
attribute output to those gates.

### Ranked proposals

Every row is a proposal. “Expected evidence” names an artifact needed to close
a gap; it does not predict a successful result.

| Rank / operational risk | Proposed smallest configuration | Expected evidence | Dependencies |
| --- | --- | --- | --- |
| P0 / state-layout divergence | Add one minimal input for each missing mode: Hybrid+entropy, Tabulated, Tabulated+entropy; request active optional primitives/conservatives and a core baseline | Authored assignments plus mode-specific ASCII fields showing field presence and iteration blocks | EOS tables for tabulated modes; external GRHayLib initialization; output support for internal fields |
| P0 / leakage refresh execution | Minimal existing case with NRPyLeakageET active at diagnostic intervals zero, one, and greater than one, including MoL substages | Scheduler/runtime record and HydroBase velocity/Lorentz outputs sufficient to distinguish unconditional RHS refresh, leakage-active initial/analysis refresh, and optional diagnostic copying, and establish consumer timing | Configured Cactus/NRPyLeakageET environment; substage and diagnostic capture |
| P0 / recovery fallback and diagnostics | Small grid with controlled conservative states that trigger primary failure, weighted retry, explicit Hybrid fallback, and atmosphere path separately | `failure_checker`, corrected conservatives/primitives, and bounded diagnostic log for each targeted path | Reproducible fault injection or crafted state; external recovery semantics |
| P0 / Tmunu lifecycle | Minimal matter configuration with `update_Tmunu=no/yes`, plus a supported steering-transition probe | TmunuBase component output, registration status, and contribution timing evidence | MoL/TmunuBase lifecycle semantics; a defined supported steering contract |
| P1 / boundary distinctions | Small uniform-state grids selecting copy, outflow, and frozen separately; inject normal inflow on one face at a time | Six-face primitive/conservative observations with signed normal-velocity cases | Boundary output including ghost zones; one coarse level first, then AMR gate case |
| P1 / RNG and perturbations | Tiny serial and multi-thread grids with fixed seed, nonzero magnitude, and one perturbation guard at a time | Field-by-field outputs and repeat-run comparison for serial/parallel call patterns | Platform C/OpenMP RNG contract or instrumentation; controlled thread count |
| P1 / directional helpers | Symmetric smooth-data inputs rotated across x/y/z and focused face/helper output | Direction-paired flux/RHS fields and face values | Instrumentation or output registration for temporaries; external PPM/HLLE semantics remain separate |
| P1 / restart and AMR lifecycle | Short checkpoint/restart pair with multiple levels and boundary gating, compared at same logical iteration | Restarted evolved/primitive state, timelevel ownership, and gate-specific diagnostics | Checkpoint-capable driver; exact restart protocol; internal-field output |
| P2 / dependency surface | Minimal configuration/build matrix varying HDF5 availability within supported build process | Build-system evidence identifying declared requirement and link boundary | Authorized build environment; external HDF5/Cactus configuration |
| P2 / scientific assurance | Resolution series for shock and star cases, then longer-duration variants | Convergence measures, conservation budgets, and time-series stability artifacts | Agreed norms/reference quantities, compute budget, external numerical-method expectations |

### Provenance and RNG classification

Current-input identity, companion-to-oracle production, chronology, and a shared
provenance chain require records beyond the visible headers.
Claim VAL-GAP-07 · unresolved · shipped-configuration · Common
Evidence (descriptive behavior): `par:GRHayLHD/test/Balsara0/Balsara0.par#file`, `par:GRHayLHD/test/TOV/TOV.par#file`, `oracle:GRHayLHD/test/Balsara0/rho.x.asc#file`, `oracle:GRHayLHD/test/TOV/hydrobase-rho.x.asc#file`

Use the
[test inventory's header distinction](test-inventory-and-oracles.md#provenance-boundary)
before proposing a provenance comparison.
Claim status: unresolved; finding: GRH-0009.
[GRH-0009](../contradictions.md#grh-0009)
Claim status: unresolved; finding: GRH-0010.
[GRH-0010](../contradictions.md#grh-0010)

The [perturbation RNG boundary](../evolution/perturbations-and-diagnostics.md#rng-and-openmp-review-boundary)
identifies the visible parallel call pattern. The proposed comparison would
measure reproducibility in its recorded runtime environment.

## Sources

- [configuration.ccl](../../../GRHayLHD/configuration.ccl)
- [param.ccl](../../../GRHayLHD/param.ccl)
- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [GRHayLHD.h](../../../GRHayLHD/src/GRHayLHD.h)
- [test/Balsara0.par](../../../GRHayLHD/test/Balsara0.par)
- [test/Balsara0/Balsara0.par](../../../GRHayLHD/test/Balsara0/Balsara0.par)
- [rho.x.asc](../../../GRHayLHD/test/Balsara0/rho.x.asc)
- [test/TOV.par](../../../GRHayLHD/test/TOV.par)
- [test/TOV/TOV.par](../../../GRHayLHD/test/TOV/TOV.par)
- [hydrobase-rho.x.asc](../../../GRHayLHD/test/TOV/hydrobase-rho.x.asc)
- [test.ccl](../../../GRHayLHD/test/test.ccl)

## See Also

- See also: [Test Inventory and Oracles](test-inventory-and-oracles.md)
- See also: [EOS and Entropy Variants](../evolution/eos-entropy-variants.md)
- See also: [Perturbations and Diagnostics](../evolution/perturbations-and-diagnostics.md)
- See also: [HydroBase Velocity Conversion](../integration/hydrobase-velocity-conversion.md)
- See also: [ADM, MoL, and Tmunu Contracts](../integration/adm-mol-tmunu-contracts.md)
