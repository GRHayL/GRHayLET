# Parameters and Configurations

> GRHayLHD local defaults, external selectors, and input roles · Status: confirmed
> Up: [Integration](index.md)

## Summary

GRHayLHD declares local defaults for output, stress energy, boundaries,
logging, and perturbations. The shared EOS/entropy selectors have no local
defaults. Authored settings and generated header assertions have distinct uses.

## Detail

### Local runtime controls

The local controls and their declared defaults are below. Absence of a local
steerability attribute leaves framework semantics open.
Claim INT-PAR-01 · declared · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=Convert_to_HydroBase_every`

| Parameter | Local declaration and default | Consumer or limit |
| --- | --- | --- |
| `Convert_to_HydroBase_every` | Integer `0:*`, default `0` (Ev: `ccl:GRHayLHD/param.ccl#parameter=Convert_to_HydroBase_every`) | [Diagnostic cadence and leakage bypass](hydrobase-velocity-conversion.md#declared-schedule-contexts) |
| `update_Tmunu` | Boolean default yes, steerable `ALWAYS` (Ev: `ccl:GRHayLHD/param.ccl#parameter=update_Tmunu`) | [Setup and steering](adm-mol-tmunu-contracts.md#lifecycle-and-status-handling) |
| `Symmetry` | Keyword default `none` (Ev: `ccl:GRHayLHD/param.ccl#parameter=Symmetry`) | [Selectable symmetry and dormant code](../evolution/matter-boundaries-and-symmetry.md#selectable-symmetry-and-dormant-code) |
| `Matter_BC` | Keyword default `outflow` (Ev: `ccl:GRHayLHD/param.ccl#parameter=Matter_BC`) | [Copy, outflow, and frozen](../evolution/matter-boundaries-and-symmetry.md#common-gates) |
| `verbose` | Keyword `no` or `yes`, default `yes`, steerable `ALWAYS` (Ev: `ccl:GRHayLHD/param.ccl#parameter=verbose`) | [Recovery counters](../evolution/conservative-recovery.md#post-recovery-writes-and-recomputation) |
| `random_seed` | Integer `0:99999999`, default `0` (Ev: `ccl:GRHayLHD/param.ccl#parameter=random_seed`) | Read by primitive and conservative perturbations before their loops. |
| `random_pert` | Real `*:*`, default `0` (Ev: `ccl:GRHayLHD/param.ccl#parameter=random_pert`) | [Visible multiplier and RNG limits](../evolution/perturbations-and-diagnostics.md#rng-and-openmp-review-boundary) |
| `perturb_initial_data` | Boolean default no (Ev: `ccl:GRHayLHD/param.ccl#parameter=perturb_initial_data`) | [Initial perturbation schedule](../evolution/perturbations-and-diagnostics.md#parameters-and-positions) |
| `perturb_every_con2prim` | Boolean default no (Ev: `ccl:GRHayLHD/param.ccl#parameter=perturb_every_con2prim`) | [Recovery perturbation schedule](../evolution/perturbations-and-diagnostics.md#parameters-and-positions) |

The symmetry range and the Tmunu steering declaration each need their owning
implementation or lifecycle context.
Claim status: unresolved; finding: GRH-0001.
[GRH-0001](../contradictions.md#grh-0001)
Claim status: unresolved; finding: GRH-0007.
[GRH-0007](../contradictions.md#grh-0007)

The shared [EOS and entropy declarations](../evolution/eos-entropy-variants.md#exact-concrete-symbols)
control independent dispatch axes. Their [test-selection boundary](../evolution/eos-entropy-variants.md#test-selection-boundary)
leaves the run's entropy value unresolved.

### Five configuration roles

The time-terminated Balsara0 example chooses Simple EOS and copy boundaries, and
requests generated parfile output. Its role is a shipped example.
Claim INT-PAR-03 · checked-in-observation · shipped-configuration · Common
Evidence (descriptive behavior): `par:GRHayLHD/par/Balsara0.par#parameter=Cactus::terminate`, `par:GRHayLHD/par/Balsara0.par#parameter=GRHayLib::EOS_type`, `par:GRHayLHD/par/Balsara0.par#parameter=GRHayLHD::Matter_BC`, `par:GRHayLHD/par/Balsara0.par#parameter=IOUtil::parfile_write`

Its `ActiveThorns` lines activate GRHayLib, GRHayLHD, and GRHayLID.
Evidence (descriptive behavior): `par:GRHayLHD/par/Balsara0.par#file`

The authored TOV input omits explicit assignments to the local controls above. Its
shared EOS and backup assignments, the authored Balsara0 input, and both companions are
covered by the
[test inventory](../validation/test-inventory-and-oracles.md#inputs-companions-and-observations).
Claim INT-PAR-07 · checked-in-observation · shipped-configuration · Common
Evidence (descriptive behavior): `par:GRHayLHD/test/TOV.par#file`

The local defaults describe declarations. The active thorn names and parameter
assignments describe configuration selections. Actual execution belongs to
a configured environment.

### Provenance boundary

Recheck the
[companion headers and stored observations](../validation/test-inventory-and-oracles.md#provenance-boundary)
before using any companion as evidence for current authored-input identity, oracle
production, or chronology.
Claim status: unresolved; finding: GRH-0009.
[GRH-0009](../contradictions.md#grh-0009)
Claim status: unresolved; finding: GRH-0010.
[GRH-0010](../contradictions.md#grh-0010)

## Sources

- [Balsara0.par](../../../GRHayLHD/par/Balsara0.par)
- [param.ccl](../../../GRHayLHD/param.ccl)
- [TOV.par](../../../GRHayLHD/test/TOV.par)

## See Also

- See also: [EOS and Entropy Variants](../evolution/eos-entropy-variants.md)
- See also: [Perturbations and Diagnostics](../evolution/perturbations-and-diagnostics.md)
- See also: [Matter Boundaries and Symmetry](../evolution/matter-boundaries-and-symmetry.md)
- See also: [HydroBase Velocity Conversion](hydrobase-velocity-conversion.md)
- See also: [ADM, MoL, and Tmunu Contracts](adm-mol-tmunu-contracts.md)
