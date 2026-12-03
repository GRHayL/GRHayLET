# One-Dimensional Hydrodynamic Tests

> GRHayLID 1D initial states, velocity rotation, and energy branches · Status: confirmed
> Up: [Initial Data](index.md)

## Summary

HydroTest1D initializes seven step states and a longitudinal velocity
perturbation. Simple and Hybrid have distinct energy paths. Both read an
ADMBase identity metric and write the hydro primitives.

## Detail

### Step-state inventory

| Arm | Left `(rho, press; vx, vy, vz)` | Right `(rho, press; vx, vy, vz)` |
| --- | --- | --- |
| `Balsara1` | `(1.0, 1.0; 0, 0, 0)` | `(0.125, 0.1; 0, 0, 0)` |
| `Balsara2` | `(1.0, 30.0; 0, 0, 0)` | `(1.0, 1.0; 0, 0, 0)` |
| `Balsara3` | `(1.0, 1000.0; 0, 0, 0)` | `(1.0, 0.1; 0, 0, 0)` |
| `Balsara4` | `(1.0, 0.1; 0.999, 0, 0)` | `(1.0, 0.1; -0.999, 0, 0)` |
| `Balsara5` | `(1.08, 0.95; 0.4, 0.3, 0.2)` | `(1.0, 1.0; -0.45, -0.2, 0.2)` |
| `equilibrium` | `(1.0, 1.0; 0, 0, 0)` | `(1.0, 1.0; 0, 0, 0)` |
| `shock tube` | `(2.0, 2.0; 0, 0, 0)` | `(1.0, 1.0; 0, 0, 0)` |

The initialized selector states rotate as `(vz,vx,vy)` for y and `(vy,vz,vx)` for z.
The left state includes equality at `discontinuity_position`. All eight local dispatch
arms initialize their pre-loop data.
Claim ONE-D-TESTS-HYDRO-01 · visible-implementation · visible-dataflow · HydroTest1D
Evidence (descriptive behavior): `c:GRHayLID/src/1D_tests_hydro_data.c#symbol=GRHayLID_1D_tests_hydro_data`, `ccl:GRHayLID/param.ccl#parameter=shock_direction`, `ccl:GRHayLID/param.ccl#parameter=discontinuity_position`

### Sound wave and EOS

The sound-wave body requires finite amplitude in `[0,1)`. It sets rho and pressure to
one and puts `wave_amplitude*sin(pi*step)` in the selected velocity component. The
README describes a longitudinal velocity perturbation. See
[amplitude and selector defaults](../integration/parameters-and-configurations.md#one-dimensional-controls).
Claim ONE-D-TESTS-HYDRO-03 · visible-implementation · visible-dataflow · HydroTest1D
Evidence (descriptive behavior): `c:GRHayLID/src/1D_tests_hydro_data.c#symbol=GRHayLID_1D_tests_hydro_data`, `doc:GRHayLID/README#section=1. Purpose`

Simple computes `P/[rho*(Gamma_ppoly[0]-1)]`. Hybrid first obtains cold pressure and
energy, rejects pressure below cold pressure, and calls the cold-plus-thermal epsilon
helper. Both diagnose nonfinite epsilon.
Evidence (descriptive behavior): `c:GRHayLID/src/1D_tests_hydro_data.c#symbol=GRHayLID_1D_tests_hydro_data`

Helper internals and initialized EOS metadata remain external.
Claim ONE-D-TESTS-HYDRO-04 · out-of-scope · external-behavior · HydroTest1D
Evidence (descriptive behavior): `c:GRHayLID/src/1D_tests_hydro_data.c#call=ghl_hybrid_compute_epsilon?function=GRHayLID_1D_tests_hydro_data`

The local pressure is thermodynamic. It does not include kinetic energy.
The body requires the Cartesian identity spatial metric under the local
header check. See [candidate numerical comparisons](../validation/coverage-gaps.md#ranked-evidence-proposals).

## Sources

- [README](../../../GRHayLID/README)
- [param.ccl](../../../GRHayLID/param.ccl)
- [1D_tests_hydro_data.c](../../../GRHayLID/src/1D_tests_hydro_data.c)

## See Also

- See also: [Magnetic Tests](one-d-tests-magnetic.md)
- See also: [GRHayLib Contract](../integration/grhaylib-contract.md)
