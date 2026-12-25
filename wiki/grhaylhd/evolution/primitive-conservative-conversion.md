# Primitive-Conservative Conversion

> GRHayLHD Prim2Con construction, writeback, and epsilon access · Status: contested
> Up: [Evolution](index.md)

## Summary

Every family constructs hydro primitives, zeros magnetic components, limits
primitives, and writes conservative state. The declared `eps` input differs
from the visible load set in all four families.

## Detail

### Initial ordering

The initial group places Prim2Con after forward velocity conversion and any enabled
primitive perturbation. The
[velocity formulas](../integration/hydrobase-velocity-conversion.md#ownership-boundary-and-formulas)
define the coordinate transformation.
Claim EV-P2C-05 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=convert_HydroBase_to_GRHayLHD`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_prims_to_conservs`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_perturb_primitives`

### Common visible algorithm

Each routine constructs `ghl_metric_quantities` from lapse, shift, and six
spatial-metric components, then calls `ghl_compute_ADM_auxiliaries`. It loads a
`ghl_primitive_quantities` object and explicitly assigns
`prims.BU[0] = prims.BU[1] = prims.BU[2] = 0.0`. It calls
`ghl_enforce_primitive_limits_and_compute_u0`, passes any returned error to
`GRHayLHD_report_and_abort`, then calls `ghl_compute_conservs`.

Writeback stores possibly changed `rho`, `press`, `eps`, native velocities,
and `u0`. Core conservative writeback maps `cons.rho`, `cons.tau`, and
`cons.SD[0..2]` to five evolved fields. Variant extras follow canonical mode
matrix. CCL declares sync of core conservatives plus each active optional
conservative group.

### Independent variant differences

| Mode | Primitive and conservative writeback |
| --- | --- |
| Hybrid/Simple | Base primitives and core conservatives only. CCL syncs the core conservative group. (Claim EV-P2C-01 · visible-implementation · visible-dataflow · Hybrid/Simple) (Ev: `c:GRHayLHD/src/Hybrid/prims_to_conservs.c#symbol=GRHayLHD_hybrid_prims_to_conservs`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_prims_to_conservs`) |
| Hybrid/Simple+Entropy | Writes entropy and maps `cons.entropy` to `ent_star`. CCL adds entropy sync. (Claim EV-P2C-02 · visible-implementation · visible-dataflow · Hybrid/Simple+Entropy) (Ev: `c:GRHayLHD/src/HybridEntropy/prims_to_conservs.c#symbol=GRHayLHD_hybrid_entropy_prims_to_conservs`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_entropy_prims_to_conservs`) |
| Tabulated | Writes `Y_e` and temperature and maps `cons.Y_e` to `Ye_star`. CCL adds electron-fraction sync. (Claim EV-P2C-03 · visible-implementation · visible-dataflow · Tabulated) (Ev: `c:GRHayLHD/src/Tabulated/prims_to_conservs.c#symbol=GRHayLHD_tabulated_prims_to_conservs`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_prims_to_conservs`) |
| Tabulated+Entropy | Writes both optional state families. CCL syncs both optional conservative groups. (Claim EV-P2C-04 · visible-implementation · visible-dataflow · Tabulated+Entropy) (Ev: `c:GRHayLHD/src/TabulatedEntropy/prims_to_conservs.c#symbol=GRHayLHD_tabulated_entropy_prims_to_conservs`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_entropy_prims_to_conservs`) |

The local computations and sync declarations leave library limit semantics,
conservation, and completed exchanges to separate evidence.

### Declared and visible epsilon access

Every Prim2Con schedule declares an epsilon read. The bodies write the helper's
resulting epsilon without visibly loading indexed epsilon into the carrier. The runtime
effect remains open.
Claim status: contested; contradiction: GRH-0013.
[GRH-0013](../contradictions.md#grh-0013)

| Mode | Declared epsilon input | Visible epsilon access |
| --- | --- | --- |
| Hybrid/Simple | `READS: HydroBase::eps` (Claim EV-P2C-06 · declared · schedule-intent · Hybrid/Simple) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_prims_to_conservs`) | Writes `prims.eps` after the limit helper (Claim EV-P2C-10 · visible-implementation · visible-dataflow · Hybrid/Simple) (Ev: `c:GRHayLHD/src/Hybrid/prims_to_conservs.c#symbol=GRHayLHD_hybrid_prims_to_conservs`) |
| Hybrid/Simple+Entropy | `READS: HydroBase::eps` (Claim EV-P2C-07 · declared · schedule-intent · Hybrid/Simple+Entropy) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_entropy_prims_to_conservs`) | Writes `prims.eps` after the limit helper (Claim EV-P2C-11 · visible-implementation · visible-dataflow · Hybrid/Simple+Entropy) (Ev: `c:GRHayLHD/src/HybridEntropy/prims_to_conservs.c#symbol=GRHayLHD_hybrid_entropy_prims_to_conservs`) |
| Tabulated | `READS: HydroBase::eps` (Claim EV-P2C-08 · declared · schedule-intent · Tabulated) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_prims_to_conservs`) | Writes `prims.eps` after the limit helper (Claim EV-P2C-12 · visible-implementation · visible-dataflow · Tabulated) (Ev: `c:GRHayLHD/src/Tabulated/prims_to_conservs.c#symbol=GRHayLHD_tabulated_prims_to_conservs`) |
| Tabulated+Entropy | `READS: HydroBase::eps` (Claim EV-P2C-09 · declared · schedule-intent · Tabulated+Entropy) (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_entropy_prims_to_conservs`) | Writes `prims.eps` after the limit helper (Claim EV-P2C-13 · visible-implementation · visible-dataflow · Tabulated+Entropy) (Ev: `c:GRHayLHD/src/TabulatedEntropy/prims_to_conservs.c#symbol=GRHayLHD_tabulated_entropy_prims_to_conservs`) |

## Sources

- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [src/Hybrid/prims_to_conservs.c](../../../GRHayLHD/src/Hybrid/prims_to_conservs.c)
- [src/HybridEntropy/prims_to_conservs.c](../../../GRHayLHD/src/HybridEntropy/prims_to_conservs.c)
- [src/Tabulated/prims_to_conservs.c](../../../GRHayLHD/src/Tabulated/prims_to_conservs.c)
- [src/TabulatedEntropy/prims_to_conservs.c](../../../GRHayLHD/src/TabulatedEntropy/prims_to_conservs.c)

## See Also

- See also: [EOS and Entropy Variants](eos-entropy-variants.md)
- See also: [Declared Schedule Lifecycle](../architecture/schedule-lifecycle.md)
- See also: [Architecture Variables and Storage](../architecture/variables-and-storage.md)
