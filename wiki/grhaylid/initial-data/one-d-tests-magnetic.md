# One-Dimensional Magnetic Tests

> GRHayLID magnetic benchmark states, normalization, and component placement · Status: confirmed
> Up: [Initial Data](index.md)

## Summary

The magnetic generator writes direct B and vector potential A after the
one-dimensional hydro setup. Each A component can use distinct transverse
half-cell offsets.

## Detail

The body requires both GRHayLID magnetic selectors, active storage for Avec, Bvec, and
the metric, and the identity spatial metric. The
[producer matrix](../integration/hydrobase-keyword-extensions.md#producer-matrix)
covers both selectors, and the
[declared schedule](../architecture/schedule-lifecycle.md#scheduled-operations)
gives the gate.
Claim ONE-D-TESTS-MAGNETIC-01 · visible-implementation · visible-dataflow · HydroTest1D+Magnetic
Evidence (descriptive behavior): `c:GRHayLID/src/1D_tests_magnetic_data.c#symbol=GRHayLID_1D_tests_magnetic_data`, `ccl:GRHayLID/param.ccl#parameter=initial_Avec`, `ccl:GRHayLID/param.ccl#parameter=initial_Bvec`

### Benchmark states

| Arm | Left `(Bx, By, Bz)` | Right `(Bx, By, Bz)` |
| --- | --- | --- |
| `Balsara1` | `(0.5, 1.0, 0.0)` | `(0.5, -1.0, 0.0)` |
| `Balsara2` | `(5.0, 6.0, 6.0)` | `(5.0, 0.7, 0.7)` |
| `Balsara3` | `(10.0, 7.0, 7.0)` | `(10.0, 0.7, 0.7)` |
| `Balsara4` | `(10.0, 7.0, 7.0)` | `(10.0, -7.0, -7.0)` |
| `Balsara5` | `(2.0, 0.3, 0.3)` | `(2.0, -0.7, 0.5)` |
| `equilibrium`, `sound wave`, `shock tube` | `(0.0, 0.0, 0.0)` | `(0.0, 0.0, 0.0)` |

Direction rotation maps (Bx,By,Bz) to (Bz,Bx,By) for y and (By,Bz,Bx)
for z. Direct Bvec uses the base coordinate to select the side.

### Component placement

| Component | Coordinates when staggered |
| --- | --- |
| Ax | (x,y+dy/2,z+dz/2) |
| Ay | (x+dx/2,y,z+dz/2) |
| Az | (x+dx/2,y+dy/2,z) |

With staggering disabled, A and B use base coordinates. With it enabled, each A
component selects its side by the shock-direction coordinate of its placement above:
shifted by half a grid spacing for the two components perpendicular to the shock
direction and unshifted for the component along it. The potentials for
x, y, and z are respectively `(By*z-Bz*y,0,Bx*y)`, `(By*z,Bz*x-Bx*z,0)`, and
`(0,Bz*x,Bx*y-By*x)`, evaluated at each component's coordinates.
Claim ONE-D-TESTS-MAGNETIC-02 · visible-implementation · visible-dataflow · HydroTest1D+Magnetic
Evidence (descriptive behavior): `c:GRHayLID/src/1D_tests_magnetic_data.c#symbol=GRHayLID_1D_tests_magnetic_data`, `ccl:GRHayLID/param.ccl#parameter=stagger_A_fields`

The README requires Cartesian coordinates with the ADMBase identity spatial metric. It
documents the normalized Balsara coefficients and requires `rescale_magnetics=no` at
import. The
[placement proposals](../validation/coverage-gaps.md#ranked-evidence-proposals) cover
runtime curl, boundaries, gauge, and normalization.
Claim ONE-D-TESTS-MAGNETIC-04 · declared · stated-purpose · HydroTest1D+Magnetic
Evidence (descriptive behavior): `doc:GRHayLID/README#section=1. Purpose`

## Sources

- [README](../../../GRHayLID/README)
- [param.ccl](../../../GRHayLID/param.ccl)
- [1D_tests_magnetic_data.c](../../../GRHayLID/src/1D_tests_magnetic_data.c)

## See Also

- See also: [Hydro Tests](one-d-tests-hydro.md)
- See also: [Parameters](../integration/parameters-and-configurations.md)
