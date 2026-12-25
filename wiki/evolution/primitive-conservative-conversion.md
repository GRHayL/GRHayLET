# Primitive-Conservative Conversion

> IllinoisGRMHD conservative and primitive dataflow · Status: confirmed
> Up: [Evolution](index.md)

## Summary

Each family has a full-grid Prim2Con kernel: initialize metric data, assemble
family primitives, enforce primitive limits while computing `u0`, compute
conservatives, then write any corrected primitives and family conservatives.
After Con2Prim, every family performs a separate full-grid conservative
recomputation; failure recovery and boundary-fill repair have different
owners.

## Detail

### Prim2Con kernel

The four stable entry points are
`IllinoisGRMHD_hybrid_prims_to_conservs`,
`IllinoisGRMHD_hybrid_entropy_prims_to_conservs`,
`IllinoisGRMHD_tabulated_prims_to_conservs`, and
`IllinoisGRMHD_tabulated_entropy_prims_to_conservs`. Each loops over all local
grid points and:

1. initializes `ghl_metric_quantities` from lapse, shift, and spatial metric,
   then computes local ADM auxiliaries;
2. assembles a `ghl_primitive_quantities` record from HydroBase primitives,
   IllinoisGRMHD velocity, and centered B, adding entropy and/or `Y_e` plus
   temperature according to the selected family;
3. calls `ghl_enforce_primitive_limits_and_compute_u0`, aborting through the
   local error boundary if it reports an error;
4. calls `ghl_compute_conservs`;
5. writes possibly modified rho, pressure, internal energy, velocity, and
   `u0`, plus applicable entropy, `Y_e`, and temperature; and
6. writes `rho_star`, `tau`, `Stildex/y/z`, plus `ent_star` and/or `Ye_star`.

The initial declared schedule places this group after A-to-B reconstruction,
then immediately schedules Con2Prim. This page does not own HydroBase ingress
or magnetic rescaling.

| Family | Prim2Con body |
| --- | --- |
| Hybrid | Primitive input and conservative publication (Ev: `c:IllinoisGRMHD/src/Hybrid/prims_to_conservs.c#symbol=IllinoisGRMHD_hybrid_prims_to_conservs`) |
| HybridEntropy | Primitive input and conservative publication (Ev: `c:IllinoisGRMHD/src/HybridEntropy/prims_to_conservs.c#symbol=IllinoisGRMHD_hybrid_entropy_prims_to_conservs`) |
| Tabulated | Primitive input and conservative publication (Ev: `c:IllinoisGRMHD/src/Tabulated/prims_to_conservs.c#symbol=IllinoisGRMHD_tabulated_prims_to_conservs`) |
| TabulatedEntropy | Primitive input and conservative publication (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/prims_to_conservs.c#symbol=IllinoisGRMHD_tabulated_entropy_prims_to_conservs`) |

### Ordinary successful Con2Prim handoff

On the ordinary positive-density path, family Con2Prim code undensitizes the
conservatives and invokes its configured multi-method GRHayL call. After a
successful result it applies the same primitive-limit/`u0` call used by
Prim2Con and writes recovered primitives. Solver ordering and fallback policy
belong to [Con2Prim Recovery and Diagnostics](con2prim-recovery-and-diagnostics.md);
external solver behavior is not inferred.

### Common post-recovery recomputation

All four Con2Prim entry points then start a second OpenMP loop. They rebuild
metric and primitive records from the just-written grid functions, call
`ghl_compute_conservs`, and overwrite the hydrodynamic conservatives plus
family extras. They retain original values only long enough to accumulate
absolute-change numerators and normalization sums for verbose diagnostics.

The source comment states why this is a separate loop: neighbor averaging in
the recovery loop must remain deterministic and free of a race with
conservative rewrites. This is a source-stated implementation purpose, not a
general thread-safety guarantee.

| Family | Con2Prim body |
| --- | --- |
| Hybrid | Recomputed conservative state (Ev: `c:IllinoisGRMHD/src/Hybrid/conservs_to_prims.c#symbol=IllinoisGRMHD_hybrid_conservs_to_prims`) |
| HybridEntropy | Recomputed conservative state (Ev: `c:IllinoisGRMHD/src/HybridEntropy/conservs_to_prims.c#symbol=IllinoisGRMHD_hybrid_entropy_conservs_to_prims`) |
| Tabulated | Recomputed conservative state (Ev: `c:IllinoisGRMHD/src/Tabulated/conservs_to_prims.c#symbol=IllinoisGRMHD_tabulated_conservs_to_prims`) |
| TabulatedEntropy | Recomputed conservative state (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/conservs_to_prims.c#symbol=IllinoisGRMHD_tabulated_entropy_conservs_to_prims`) |

### Ownership boundaries

- Recovery retries, atmosphere reset, repair encoding, and counters belong to
  [Con2Prim Recovery and Diagnostics](con2prim-recovery-and-diagnostics.md).
- Primitive limiting and conservative recomputation inside the four
  `hydro_outer_boundaries.c` functions belong to
  [Matter Boundaries and Perturbations](matter-boundaries-and-perturbations.md).
- `ghl_*` calls above describe only inputs, outputs, and error handling visible
  at IllinoisGRMHD call sites.

Schedule groups keep initial Prim2Con distinct from the subsequent recovery phase.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_prims_to_conservs`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_conservs_to_prims?context=IllinoisGRMHD_Con2Prim`

### Defined carriers and entropy publication

All local primitive/conservative structs start with zero inactive placeholders.
HybridEntropy Prim2Con derives its recovery proxy from rho/pressure, stores it
in thorn-owned `hybrid_entropy`, and writes NaN to HydroBase entropy because
physical entropy normalization/units are unavailable. Subsequent recovery and
boundary publication follow the same separation. TabulatedEntropy stores the
table's entropy per baryon in HydroBase entropy; see
[State and EOS Modes](state-and-eos-modes.md#supported-entropy-boundary-and-simple-thermodynamics).
Impact (illinoisgrmhd-common-runtime): Recheck the precision and EOS support guards against the carriers and the published entropy representation.

## Sources

- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [src/Hybrid/conservs_to_prims.c](../../IllinoisGRMHD/src/Hybrid/conservs_to_prims.c)
- [src/Hybrid/prims_to_conservs.c](../../IllinoisGRMHD/src/Hybrid/prims_to_conservs.c)
- [src/HybridEntropy/conservs_to_prims.c](../../IllinoisGRMHD/src/HybridEntropy/conservs_to_prims.c)
- [src/HybridEntropy/prims_to_conservs.c](../../IllinoisGRMHD/src/HybridEntropy/prims_to_conservs.c)
- [src/Tabulated/conservs_to_prims.c](../../IllinoisGRMHD/src/Tabulated/conservs_to_prims.c)
- [src/Tabulated/prims_to_conservs.c](../../IllinoisGRMHD/src/Tabulated/prims_to_conservs.c)
- [src/TabulatedEntropy/conservs_to_prims.c](../../IllinoisGRMHD/src/TabulatedEntropy/conservs_to_prims.c)
- [src/TabulatedEntropy/prims_to_conservs.c](../../IllinoisGRMHD/src/TabulatedEntropy/prims_to_conservs.c)

## See Also

- See also: [State and EOS Modes](state-and-eos-modes.md)
- See also: [Con2Prim Recovery and Diagnostics](con2prim-recovery-and-diagnostics.md)
- See also: [HydroBase, GRHayLib, and Tmunu](../integration/hydrobase-grhaylib-and-tmunu.md)
