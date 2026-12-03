# Staggered State and Magnetic Reconstruction

> IllinoisGRMHD A/B placement and reconstruction · Status: confirmed
> Up: [Magnetics](index.md)

## Summary

IllinoisGRMHD evolves semi-staggered `Ax/Ay/Az` and fully staggered
`phitilde`, derives densitized face-centered B from a discrete curl, then
averages and undensitizes it into vertex-centered B. This reconstruction is
declared during initial conversion and before each recurring Con2Prim.

## Detail

### Declared placement and storage

| Field | Logical placement declared by `interface.ccl` | Timelevels / tags |
| --- | --- | --- |
| `Ax` | `(i, j+1/2, k+1/2)` | 3; `Prolongation="STAGGER011"` |
| `Ay` | `(i+1/2, j, k+1/2)` | 3; `Prolongation="STAGGER101"` |
| `Az` | `(i+1/2, j+1/2, k)` | 3; `Prolongation="STAGGER110"` |
| `phitilde = sqrt(gamma) Phi` | `(i+1/2, j+1/2, k+1/2)` | 3; `Prolongation="STAGGER111"` |
| `Bx/By/Bz_stagger` | `(i+1/2,j,k)`, `(i,j+1/2,k)`, `(i,j,k+1/2)` | one interpolated timelevel; prolongation `none` |
| `Bx/By/Bz_center` | vertices | one interpolated timelevel; prolongation `none` |

The interface warns that A requires semi-staggered prolongation/restriction
and `phitilde` requires fully staggered prolongation/restriction. It gives B
staggered fields as densitized and B centered fields as ordinary vertex
components. These declarations do not prove a particular Driver's support.

The [README's vector-potential rationale](../architecture/overview.md#vector-potential-intent)
establishes the attributed design goal. The following curl expressions
establish the local implementation.

The interface declares distinct A, scalar potential, staggered B, and centered B
groups.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#group=Ax`, `ccl:IllinoisGRMHD/interface.ccl#group=phitilde`, `ccl:IllinoisGRMHD/interface.ccl#group=grmhd_B_stagger`, `ccl:IllinoisGRMHD/interface.ccl#group=grmhd_B_center`

### `IllinoisGRMHD_compute_B_and_Bstagger_from_A`

The routine first calls the manual staggered symmetry helper for each A
component and `phitilde`, with component-specific parity arrays and staggering
arguments. Under the publicly selectable `Symmetry=none`, the helper returns
without filling.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/compute_B_and_Bstagger_from_A.c#symbol=IllinoisGRMHD_compute_B_and_Bstagger_from_A`, `c:IllinoisGRMHD/src/symmetry_gzs_staggered.c#symbol=IllinoisGRMHD_set_symmetry_gzs_staggered`

Its first full-grid loop computes a discrete curl:

- `Bx_stagger = d_y Az - d_z Ay`;
- `By_stagger = d_z Ax - d_x Az`;
- `Bz_stagger = d_x Ay - d_y Ax`.

On a differenced axis, index zero uses the pair `0,1`, copying the first
interior stencil on that axis. Higher indices, including the last in the
loop, use the current and previous indices. The source comment also gives an
upper-boundary copy example. The displayed assignments evaluate the curl at
each visited point and keep staggered B densitized.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/compute_B_and_Bstagger_from_A.c#symbol=IllinoisGRMHD_compute_B_and_Bstagger_from_A`

The second full-grid loop evaluates `sqrt(abs(det(gamma_ij)))` directly from
the six metric components. Each centered component is the average of the two
neighboring staggered values along its own axis, divided by that local square
root determinant. Thus centering and undensitization occur together. The
routine finishes by invoking the symmetry helper for centered and staggered B
with B-component parity arrays and component staggering.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/compute_B_and_Bstagger_from_A.c#symbol=IllinoisGRMHD_compute_B_and_Bstagger_from_A`

The header declares the symmetry helper's parity array and staggering arguments.
Evidence (scientific/interface requirement): `c:IllinoisGRMHD/src/IllinoisGRMHD.h#prototype=IllinoisGRMHD_set_symmetry_gzs_staggered`

See the [local header surface](../architecture/cactus-surface-and-build.md#local-header-surface)
for the adjacent reconstruction indices.

The [HydroBase ingress](../integration/hydrobase-grhaylib-and-tmunu.md#hydrobase-ingress)
defines normalization of imported A before this curl. Recheck that handoff
when normalization or reconstruction placement changes.

### Declared invocation points

`schedule.ccl` places this routine:

- in `IllinoisGRMHD_Prim2Con2Prim`, after HydroBase ingress and before
  Prim2Con; and
- in recurring `IllinoisGRMHD_Con2Prim`, after A outer-boundary handling and
  before conservative perturbation/recovery.

Both schedule blocks declare writes to A, `phitilde`, centered B, and
staggered B, then `SYNC` both B groups. This is a declared schedule/call
contract, not proof of runtime execution.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_compute_B_and_Bstagger_from_A?context=IllinoisGRMHD_Prim2Con2Prim`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_compute_B_and_Bstagger_from_A?context=IllinoisGRMHD_Con2Prim`

## Sources

- [IllinoisGRMHD.h](../../IllinoisGRMHD/src/IllinoisGRMHD.h)
- [interface.ccl](../../IllinoisGRMHD/interface.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [compute_B_and_Bstagger_from_A.c](../../IllinoisGRMHD/src/compute_B_and_Bstagger_from_A.c)
- [symmetry_gzs_staggered.c](../../IllinoisGRMHD/src/symmetry_gzs_staggered.c)

## See Also

- See also: [Cactus Surface and Build](../architecture/cactus-surface-and-build.md)
- See also: [Induction and Lorenz-Gauge RHS](induction-and-lorenz-gauge-rhs.md)
- See also: [Electromagnetic Boundaries and Symmetry](electromagnetic-boundaries-and-symmetry.md)
