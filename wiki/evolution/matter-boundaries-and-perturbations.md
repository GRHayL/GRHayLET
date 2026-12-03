# Matter Boundaries and Perturbations

> IllinoisGRMHD matter edges and deterministic perturbations · Status: confirmed
> Up: [Evolution](index.md)

## Summary

`Matter_BC` selects copy, outflow, or frozen primitive boundaries. Approximate
fills run only after iteration zero on refinement level zero, require equal
ghost widths, and rebuild limited primitives plus conservatives per face.
Separate gates perturb initial primitives or conservatives before every
recovery.

## Detail

### Shared setup constraints

At `BASEGRID`, `IllinoisGRMHD_InitSymBound` enforces two preconditions:
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_InitSymBound`, `c:IllinoisGRMHD/src/InitSymBound.c#symbol=IllinoisGRMHD_InitSymBound`, `ccl:IllinoisGRMHD/param.ccl#parameter=Matter_BC`

- `Matter_BC=frozen` and `EM_BC=frozen` must be selected together; selecting
  only one is a fatal error.
- Every dimension must provide at least three ghost zones for this thorn's PPM
  implementation.

EM behavior routes to
[Electromagnetic Boundaries and Symmetry](../magnetics/electromagnetic-boundaries-and-symmetry.md).
Parameter declarations and defaults route to
[Parameters and Runtime Controls](../integration/parameters-and-runtime-controls.md).

### Matter boundary control and ordering

Con2Prim declares the matter boundary stage after conservative recovery.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hydro_outer_boundaries`

`IllinoisGRMHD_hydro_outer_boundaries` is declared after Con2Prim. Each of the
four family functions follows the same guards and face order:

1. `Matter_BC=frozen` returns immediately.
2. Iteration zero or any nonzero refinement level returns before approximate
   filling. Therefore filling continues only after iteration zero on the
   coarsest level.
3. Unequal x/y/z ghost widths cause a fatal error.
4. For each ghost layer, code processes x-max, x-min, y-max, y-min, z-max,
   then z-min. Only faces marked by `cctk_bbox` are filled. z-min is skipped
   unless `Symmetry=none`.

`copy` copies rho, pressure, all velocity components, and family extras from
the adjacent inward point. `outflow` begins with the same copy but zeros only
the face-normal velocity when it points inward: negative at a maximum face,
positive at a minimum face. After general primitive limiting, a joint
constraint step enforces all active physical-face signs and the Lorentz bound,
including corners. It recomputes `u0` before conservative packing and errors
when no finite state satisfies both constraints.

At every filled point, centered B is taken from the destination point. The
family helper initializes/enforces the local metric, applies primitive limits
and computes `u0`, computes conservatives, then writes corrected primitives
and `rho_star`, `tau`, and `Stilde`. HybridEntropy also copies/writes thorn-owned
`hybrid_entropy`, writes `ent_star`, and sets HydroBase entropy to NaN;
Tabulated copies/writes `Y_e`, temperature, and `Ye_star`; TabulatedEntropy
copies/writes HydroBase entropy and `ent_star` plus those Tabulated fields.
Boundary-fill limiting and recomputation are owned here, not by ordinary
conversion.

| Family | Copy/outflow body |
| --- | --- |
| Hybrid | Face fills (Ev: `c:IllinoisGRMHD/src/Hybrid/hydro_outer_boundaries.c#symbol=IllinoisGRMHD_hybrid_hydro_outer_boundaries`) |
| HybridEntropy | Face fills (Ev: `c:IllinoisGRMHD/src/HybridEntropy/hydro_outer_boundaries.c#symbol=IllinoisGRMHD_hybrid_entropy_hydro_outer_boundaries`) |
| Tabulated | Face fills (Ev: `c:IllinoisGRMHD/src/Tabulated/hydro_outer_boundaries.c#symbol=IllinoisGRMHD_tabulated_hydro_outer_boundaries`) |
| TabulatedEntropy | Face fills (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/hydro_outer_boundaries.c#symbol=IllinoisGRMHD_tabulated_entropy_hydro_outer_boundaries`) |

### Driver registration

`IllinoisGRMHD_specify_driver_BCs` registers `none` for HydroBase rho,
pressure, internal energy, entropy, `Y_e`, and temperature, plus IllinoisGRMHD
velocity, conservative, `ent_star`, and `Ye_star` fields. Its source comment
says IllinoisGRMHD handles these manually. These registrations are
unconditional even when a field is unused by the active family. The thorn-owned
`hybrid_entropy` is registered only when `evolve_entropy` is true and
`EOS_type` is not `Tabulated`.
Evidence (scientific/interface requirement): `c:IllinoisGRMHD/src/specify_driver_BCs.c#symbol=IllinoisGRMHD_specify_driver_BCs`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_specify_driver_BCs`

### Perturbation gates and fields

The initial and recovery perturbation groups are guarded by separate controls.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_perturb_primitives`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_perturb_conservatives`

Both controls are declared separately, and the shared helper builds the deterministic factor.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/param.ccl#parameter=perturb_initial_data`, `ccl:IllinoisGRMHD/param.ccl#parameter=perturb_every_con2prim`, `c:IllinoisGRMHD/src/IllinoisGRMHD.h#symbol=IllinoisGRMHD_one_plus_pert`

If `perturb_initial_data` is true, the selected family primitive perturbation
is declared after HydroBase ingress and before A-to-B reconstruction,
which then precedes Prim2Con. Every primitive perturbation occurrence
synchronizes Ax, Ay, Az, and phitilde before the curl. Each full-grid loop multiplies each selected value by
`IllinoisGRMHD_one_plus_pert(random_pert, random_seed, gi, gj, gk, slot)`,
defined in `IllinoisGRMHD.h` as `1 + random_pert * u`, where `u` in [0,1)
is a counter-based hash of `random_seed`, the global grid index
`cctk_lbnd[d] + local_index[d]`, and the variable slot. For the same tuple on
a fixed global grid, the factor does not depend on OpenMP scheduling or the
process-local offset. Refinement-level/map identity is not encoded; this is
not a full-evolution reproducibility guarantee.

All primitive variants perturb rho, pressure, three velocities, `phitilde`,
and `Ax/Ay/Az`; HybridEntropy derives its proxy later from the perturbed
rho/pressure, Tabulated adds `Y_e` and
temperature, and TabulatedEntropy adds all three. The code does not directly
perturb internal energy.

If `perturb_every_con2prim` is true, the selected conservative perturbation is
declared after B reconstruction and before Con2Prim. All variants perturb
`rho_star`, `tau`, and all `Stilde` components; entropy variants add
`ent_star`, tabulated variants add `Ye_star`, and the combined variant adds
both. These routines expose no local perturbation counter or result log.
File presence and schedule declarations do not prove fixture execution.

| Family | Primitive factor and fields | Conservative factor and fields |
| --- | --- | --- |
| Hybrid | Primitive body (Ev: `c:IllinoisGRMHD/src/Hybrid/perturb_primitives.c#symbol=IllinoisGRMHD_hybrid_perturb_primitives`) | Conservative body (Ev: `c:IllinoisGRMHD/src/Hybrid/perturb_conservatives.c#symbol=IllinoisGRMHD_hybrid_perturb_conservatives`) |
| HybridEntropy | Primitive body (Ev: `c:IllinoisGRMHD/src/HybridEntropy/perturb_primitives.c#symbol=IllinoisGRMHD_hybrid_entropy_perturb_primitives`) | Conservative body (Ev: `c:IllinoisGRMHD/src/HybridEntropy/perturb_conservatives.c#symbol=IllinoisGRMHD_hybrid_entropy_perturb_conservatives`) |
| Tabulated | Primitive body (Ev: `c:IllinoisGRMHD/src/Tabulated/perturb_primitives.c#symbol=IllinoisGRMHD_tabulated_perturb_primitives`) | Conservative body (Ev: `c:IllinoisGRMHD/src/Tabulated/perturb_conservatives.c#symbol=IllinoisGRMHD_tabulated_perturb_conservatives`) |
| TabulatedEntropy | Primitive body (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/perturb_primitives.c#symbol=IllinoisGRMHD_tabulated_entropy_perturb_primitives`) | Conservative body (Ev: `c:IllinoisGRMHD/src/TabulatedEntropy/perturb_conservatives.c#symbol=IllinoisGRMHD_tabulated_entropy_perturb_conservatives`) |

### Joint outflow constraint

`IllinoisGRMHD_enforce_outflow` enumerates active coordinate-face sets to find
the minimum spatial-metric norm of `v+beta` subject to the outflow signs. If
the requested state exceeds the Lorentz bound, it shortens the segment from
that feasible state to the sign-clamped target. It returns false when it finds
no finite state that meets both constraints. For `Matter_BC=outflow`, the
[family boundary bodies](#matter-boundary-control-and-ordering) call it after
primitive limiting and stop with an error on a false result.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/enforce_outflow.c#symbol=IllinoisGRMHD_enforce_outflow`

## Sources

- [param.ccl](../../IllinoisGRMHD/param.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [src/Hybrid/hydro_outer_boundaries.c](../../IllinoisGRMHD/src/Hybrid/hydro_outer_boundaries.c)
- [src/Hybrid/perturb_conservatives.c](../../IllinoisGRMHD/src/Hybrid/perturb_conservatives.c)
- [src/Hybrid/perturb_primitives.c](../../IllinoisGRMHD/src/Hybrid/perturb_primitives.c)
- [src/HybridEntropy/hydro_outer_boundaries.c](../../IllinoisGRMHD/src/HybridEntropy/hydro_outer_boundaries.c)
- [src/HybridEntropy/perturb_conservatives.c](../../IllinoisGRMHD/src/HybridEntropy/perturb_conservatives.c)
- [src/HybridEntropy/perturb_primitives.c](../../IllinoisGRMHD/src/HybridEntropy/perturb_primitives.c)
- [IllinoisGRMHD.h](../../IllinoisGRMHD/src/IllinoisGRMHD.h)
- [InitSymBound.c](../../IllinoisGRMHD/src/InitSymBound.c)
- [src/Tabulated/hydro_outer_boundaries.c](../../IllinoisGRMHD/src/Tabulated/hydro_outer_boundaries.c)
- [src/Tabulated/perturb_conservatives.c](../../IllinoisGRMHD/src/Tabulated/perturb_conservatives.c)
- [src/Tabulated/perturb_primitives.c](../../IllinoisGRMHD/src/Tabulated/perturb_primitives.c)
- [src/TabulatedEntropy/hydro_outer_boundaries.c](../../IllinoisGRMHD/src/TabulatedEntropy/hydro_outer_boundaries.c)
- [src/TabulatedEntropy/perturb_conservatives.c](../../IllinoisGRMHD/src/TabulatedEntropy/perturb_conservatives.c)
- [src/TabulatedEntropy/perturb_primitives.c](../../IllinoisGRMHD/src/TabulatedEntropy/perturb_primitives.c)
- [enforce_outflow.c](../../IllinoisGRMHD/src/enforce_outflow.c)
- [specify_driver_BCs.c](../../IllinoisGRMHD/src/specify_driver_BCs.c)

## See Also

- See also: [Con2Prim Recovery and Diagnostics](con2prim-recovery-and-diagnostics.md)
- See also: [Electromagnetic Boundaries and Symmetry](../magnetics/electromagnetic-boundaries-and-symmetry.md)
- See also: [Parameters and Runtime Controls](../integration/parameters-and-runtime-controls.md)
