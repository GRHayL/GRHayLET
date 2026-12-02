# Perturbations and Diagnostics

> GRHayLHD declared perturbation placement, visible fields, and RNG limits · Status: contested
> Up: [Evolution](index.md)

## Summary

Initial perturbation acts on selected primitives before Prim2Con and
per-recovery perturbation acts on selected conservatives after sync. The
primitive schedules declare epsilon access that their C bodies omit.

## Detail

### Parameters and positions

Initial perturbation defaults to no.
Claim EV-PERT-01 · declared · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=perturb_initial_data`

Per-recovery perturbation defaults to no.
Claim EV-PERT-02 · declared · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=perturb_every_con2prim`

The initial perturbation group follows forward HydroBase conversion and precedes
Prim2Con.
Claim EV-PERT-12 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_perturb_primitives`

The conservative perturbation group follows conservative sync and precedes recovery.
Claim EV-PERT-13 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_perturb_conservatives`

The ThornGuide attributes both controls to debugging or testing. The
[parameter defaults](../integration/parameters-and-configurations.md#local-runtime-controls)
define seed and magnitude.
Claim EV-PERT-15 · declared · stated-purpose · Common
Evidence (descriptive behavior): `doc:GRHayLHD/doc/documentation.tex#section=Parameters`

### Exact four-family field matrix

Primitive bodies multiply density, pressure, and native velocity. Conservative
bodies multiply the five core conservatives and any active optional evolved
fields. RHS, flux, and diagnostic fields are outside this write set.

| Mode | Primitive fields beyond core | Conservative fields beyond core |
| --- | --- | --- |
| Hybrid/Simple | None (Claim EV-PERT-03 · visible-implementation · visible-dataflow · Hybrid/Simple) (Ev: `c:GRHayLHD/src/Hybrid/perturb_primitives.c#symbol=GRHayLHD_hybrid_perturb_primitives`) | None (Claim EV-PERT-04 · visible-implementation · visible-dataflow · Hybrid/Simple) (Ev: `c:GRHayLHD/src/Hybrid/perturb_conservatives.c#symbol=GRHayLHD_hybrid_perturb_conservatives`) |
| Hybrid/Simple+Entropy | Entropy (Claim EV-PERT-05 · visible-implementation · visible-dataflow · Hybrid/Simple+Entropy) (Ev: `c:GRHayLHD/src/HybridEntropy/perturb_primitives.c#symbol=GRHayLHD_hybrid_entropy_perturb_primitives`) | `ent_star` (Claim EV-PERT-06 · visible-implementation · visible-dataflow · Hybrid/Simple+Entropy) (Ev: `c:GRHayLHD/src/HybridEntropy/perturb_conservatives.c#symbol=GRHayLHD_hybrid_entropy_perturb_conservatives`) |
| Tabulated | Electron fraction and temperature (Claim EV-PERT-07 · visible-implementation · visible-dataflow · Tabulated) (Ev: `c:GRHayLHD/src/Tabulated/perturb_primitives.c#symbol=GRHayLHD_tabulated_perturb_primitives`) | `Ye_star` (Claim EV-PERT-08 · visible-implementation · visible-dataflow · Tabulated) (Ev: `c:GRHayLHD/src/Tabulated/perturb_conservatives.c#symbol=GRHayLHD_tabulated_perturb_conservatives`) |
| Tabulated+Entropy | Entropy, electron fraction, and temperature (Claim EV-PERT-09 · visible-implementation · visible-dataflow · Tabulated+Entropy) (Ev: `c:GRHayLHD/src/TabulatedEntropy/perturb_primitives.c#symbol=GRHayLHD_tabulated_entropy_perturb_primitives`) | `ent_star` and `Ye_star` (Claim EV-PERT-10 · visible-implementation · visible-dataflow · Tabulated+Entropy) (Ev: `c:GRHayLHD/src/TabulatedEntropy/perturb_conservatives.c#symbol=GRHayLHD_tabulated_entropy_perturb_conservatives`) |

The four primitive schedule blocks declare epsilon reads and writes. None of the
corresponding primitive bodies references epsilon. The CCL and C rows bound the
mismatch while its runtime effect remains open.
Claim status: contested; contradiction: GRH-0012.
[GRH-0012](../contradictions.md#grh-0012)

| Mode | Declared epsilon access | Visible epsilon access |
| --- | --- | --- |
| Hybrid/Simple | `READS` and `WRITES` (Claim EV-PERT-14 · declared · schedule-intent · Hybrid/Simple) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_perturb_primitives`) | No reference in the body (Claim EV-PERT-19 · visible-implementation · visible-dataflow · Hybrid/Simple) (Ev: `c:GRHayLHD/src/Hybrid/perturb_primitives.c#symbol=GRHayLHD_hybrid_perturb_primitives`) |
| Hybrid/Simple+Entropy | `READS` and `WRITES` (Claim EV-PERT-16 · declared · schedule-intent · Hybrid/Simple+Entropy) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_entropy_perturb_primitives`) | No reference in the body (Claim EV-PERT-20 · visible-implementation · visible-dataflow · Hybrid/Simple+Entropy) (Ev: `c:GRHayLHD/src/HybridEntropy/perturb_primitives.c#symbol=GRHayLHD_hybrid_entropy_perturb_primitives`) |
| Tabulated | `READS` and `WRITES` (Claim EV-PERT-17 · declared · schedule-intent · Tabulated) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_perturb_primitives`) | No reference in the body (Claim EV-PERT-21 · visible-implementation · visible-dataflow · Tabulated) (Ev: `c:GRHayLHD/src/Tabulated/perturb_primitives.c#symbol=GRHayLHD_tabulated_perturb_primitives`) |
| Tabulated+Entropy | `READS` and `WRITES` (Claim EV-PERT-18 · declared · schedule-intent · Tabulated+Entropy) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_entropy_perturb_primitives`) | No reference in the body (Claim EV-PERT-22 · visible-implementation · visible-dataflow · Tabulated+Entropy) (Ev: `c:GRHayLHD/src/TabulatedEntropy/perturb_primitives.c#symbol=GRHayLHD_tabulated_entropy_perturb_primitives`) |

### RNG and OpenMP review boundary

Each routine in the [field matrix](#exact-four-family-field-matrix) calls
`srand(random_seed)` before its OpenMP loop.

Each selected field multiplier expands `one_plus_pert` to
`1 + perturb * rand() / RAND_MAX`. Parallel RNG safety, distribution and
reproducibility remain open, including when re-seeded on each call.
Claim EV-PERT-11 · coverage-gap · visible-formula · Common
Evidence (descriptive behavior): `macro:GRHayLHD/src/GRHayLHD.h#name=one_plus_pert`

### Recovery diagnostics relationship

Conservative perturbations precede recovery and can feed its inputs. See
[diagnostic publication](conservative-recovery.md#failure_checker-legend-versus-write-order)
for the per-point encoding and terminal reset. The perturbation bodies do not
write the diagnostic group.

## Sources

- [documentation.tex](../../../GRHayLHD/doc/documentation.tex)
- [param.ccl](../../../GRHayLHD/param.ccl)
- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [GRHayLHD.h](../../../GRHayLHD/src/GRHayLHD.h)
- [src/Hybrid/perturb_conservatives.c](../../../GRHayLHD/src/Hybrid/perturb_conservatives.c)
- [src/Hybrid/perturb_primitives.c](../../../GRHayLHD/src/Hybrid/perturb_primitives.c)
- [src/HybridEntropy/perturb_conservatives.c](../../../GRHayLHD/src/HybridEntropy/perturb_conservatives.c)
- [src/HybridEntropy/perturb_primitives.c](../../../GRHayLHD/src/HybridEntropy/perturb_primitives.c)
- [src/Tabulated/perturb_conservatives.c](../../../GRHayLHD/src/Tabulated/perturb_conservatives.c)
- [src/Tabulated/perturb_primitives.c](../../../GRHayLHD/src/Tabulated/perturb_primitives.c)
- [src/TabulatedEntropy/perturb_conservatives.c](../../../GRHayLHD/src/TabulatedEntropy/perturb_conservatives.c)
- [src/TabulatedEntropy/perturb_primitives.c](../../../GRHayLHD/src/TabulatedEntropy/perturb_primitives.c)

## See Also

- See also: [EOS and Entropy Variants](eos-entropy-variants.md)
- See also: [Conservative Recovery](conservative-recovery.md)
- See also: [Declared Schedule Lifecycle](../architecture/schedule-lifecycle.md)
