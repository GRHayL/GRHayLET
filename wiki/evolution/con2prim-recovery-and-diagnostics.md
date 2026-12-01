# Con2Prim Recovery and Diagnostics

> IllinoisGRMHD local recovery and diagnostic writeback · Status: confirmed
> Up: [Evolution](index.md)

## Summary

Recovery uses configured primary/backup inversion, convex blends with a fixed
neighbor mean, then a supported terminal fallback. Hybrid EOS permits Font1D;
Simple and tabulated EOS reset to atmosphere after exhausted supported retries.
Terminal resets add 100 to the local diagnostic before its final publication.

## Detail

### Recovery ladder shared by all families

Every primitive/conservative carrier starts with deterministic zero placeholders.
When `calc_primitive_guess` is disabled in GRHayL's parameter object, callers load
current rho, pressure, epsilon, velocities, and active family fields, enforce
primitive limits, and reconstruct `u0`. They do not rely on the noncheckpointed
`u0` grid value after restart. B is always read from the centered grid fields;
tabulated temperature is also seeded from the grid. Each neighboring retry
restores the seed before entering the external multi-method solver.

1. Positive `rho_star` is undensitized and passed to the configured multi-method
   solver; Hybrid/Simple first apply conservative limits.
2. A NaN product over active outputs marks the returned state singular.
3. Nonpositive density selects constant atmosphere and adds the ones marker.
4. On error, the bounded 3-by-3-by-3 neighborhood excludes the central point.
   For fixed neighbor count N, sum S, center C, and attempt w=1..4, each
   conservative blend is `(w/4)*(S/N) + (1-w/4)*C`. For w=4 the neighbor
   mean `S/N` is assigned directly, so a nonfinite center does not enter the
   candidate. Finite results still require finite neighbor components; signed
   zero can differ from the old arithmetic blend. Empty neighborhoods skip
   averaging and proceed to the final policy. Active entropy/Ye participate.
5. Only `ghl_eos_hybrid` permits the local Font1D fallback. Simple and tabulated
   EOS have no local emergency Font attempt. Remaining failure resets atmosphere.
6. Final primitive enforcement and a separate conservative recomputation publish
   the repaired state. The latter loop preserves deterministic neighbor reads.

The compiled TabulatedEntropy body remains present, but the startup guard rejects
its runtime selection. Hybrid entropy supports only one cold segment with equal
cold/thermal Gamma; the proxy is `hybrid_entropy`, and physical HydroBase entropy
is marked unavailable. See [State and EOS Modes](state-and-eos-modes.md).

| Family | Recovery body |
| --- | --- |
| Hybrid | Local recovery (Ev: `c:IllinoisGRMHD/src/Hybrid/conservs_to_prims.c#symbol=IllinoisGRMHD_hybrid_conservs_to_prims`) |
| HybridEntropy | Local recovery (Ev: `c:IllinoisGRMHD/src/HybridEntropy/conservs_to_prims.c#symbol=IllinoisGRMHD_hybrid_entropy_conservs_to_prims`) |
| Tabulated | Local recovery (Ev: `c:IllinoisGRMHD/src/Tabulated/conservs_to_prims.c#symbol=IllinoisGRMHD_tabulated_conservs_to_prims`) |
| TabulatedEntropy | Local recovery (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/conservs_to_prims.c#symbol=IllinoisGRMHD_tabulated_entropy_conservs_to_prims`) |

### Counters and repair encoding

Each call counts every point satisfying `sqrt_detgamma > psi6threshold` in the
selected population, independently of recovery success. Only terminal failures
increment its failure numerator. The label states this threshold criterion;
it does not claim independent apparent-horizon detection.

| Place | Meaning | Final contribution |
| --- | --- | --- |
| ones | nonpositive-density atmosphere reset | local +1 |
| tens | final primitive velocity limiting | local +10 |
| hundreds | exhausted supported recovery, atmosphere reset | local +100 |
| thousands | first backup flag | `1000 * diagnostics.backup[0]` |
| ten-thousands | tau reset | `10000 * diagnostics.tau_fix` |
| hundred-thousands | momentum reset | `100000 * diagnostics.Stilde_fix` |

When any family changes, check the terminal `local_failure_checker += 100`,
the final assignment to `failure_checker`, and the decoder's `100` entry
together in all four [recovery bodies](#recovery-ladder-shared-by-all-families).
That entry identifies exhaustion of the supported methods and an atmosphere
reset.

`failure_checker` is overwritten at every RK substep. Verbose reductions also
report all three backup flags, averaging/Font attempts, inversion iterations,
and differences between original and recomputed conservatives. These local
counters do not establish behavior inside the external solvers.

The diagnostic group warns that each Runge–Kutta substep can overwrite the recorded
value. The schedule declares recovery and `verbose` controls diagnostic reporting.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#group=failure_checker`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_conservs_to_prims?context=IllinoisGRMHD_Con2Prim`, `ccl:IllinoisGRMHD/param.ccl#parameter=verbose`

### Shared recovery inputs

The [Simple EOS callback guard](state-and-eos-modes.md#supported-entropy-boundary-and-simple-thermodynamics)
bounds recovery method selection before the family kernel. Check declarations
and family callers together when the common helper or supported methods change.
Impact (illinoisgrmhd-common-runtime): Recheck the Simple-EOS method guard and callback installation against every affected recovery path.

## Sources

- [interface.ccl](../../IllinoisGRMHD/interface.ccl)
- [param.ccl](../../IllinoisGRMHD/param.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [src/Hybrid/conservs_to_prims.c](../../IllinoisGRMHD/src/Hybrid/conservs_to_prims.c)
- [src/HybridEntropy/conservs_to_prims.c](../../IllinoisGRMHD/src/HybridEntropy/conservs_to_prims.c)
- [src/Tabulated/conservs_to_prims.c](../../IllinoisGRMHD/src/Tabulated/conservs_to_prims.c)
- [src/TabulatedEntropy/conservs_to_prims.c](../../IllinoisGRMHD/src/TabulatedEntropy/conservs_to_prims.c)

## See Also

- See also: [Primitive-Conservative Conversion](primitive-conservative-conversion.md)
- See also: [Matter Boundaries and Perturbations](matter-boundaries-and-perturbations.md)
