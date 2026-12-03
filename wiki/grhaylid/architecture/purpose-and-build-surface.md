# Purpose and Build Surface

> GRHayLID initial-data purpose, shared interface, and build inputs · Status: confirmed
> Up: [Architecture](index.md)

## Summary

GRHayLID supplies hydrodynamic and magnetic initial-data generators and
standalone beta-equilibrium and entropy operations. Its local interface uses
shared fields and has no private gridfunction groups or MoL registration.

## Detail

### Purpose and interface

The README identifies the Balsara, equilibrium, shock tube, and longitudinal sound-wave
families, gas and sphere setups, and standalone beta and entropy. The guide describes
both magnetic outputs.
Claim PURPOSE-AND-BUILD-SURFACE-01 · declared · stated-purpose · Common
Evidence (descriptive behavior): `doc:GRHayLID/README#section=1. Purpose`, `doc:GRHayLID/doc/documentation.tex#section=Introduction`

The interface implements GRHayLID and inherits GRHayLib, Grid, HydroBase, and ADMBase.
It declares no local gridfunction groups.
Claim PURPOSE-AND-BUILD-SURFACE-02 · declared · cactus-interface · Common
Evidence (scientific/interface requirement): `ccl:GRHayLID/interface.ccl#implementation=GRHayLID`, `ccl:GRHayLID/interface.ccl#inherits=GRHayLib, Grid, HydroBase, ADMBase`

For the `w_lorentz` consumer requirement, see the
[producer matrix](../integration/hydrobase-keyword-extensions.md#producer-matrix).

The beta CCL block declares writes to shared primitives. See
[its separate shared storage request](../initial-data/beta-equilibrium.md#preconditions-and-ordering).
Claim PURPOSE-AND-BUILD-SURFACE-06 · declared · schedule-intent · BetaEquilibrium
Evidence (scientific/interface requirement): `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_BetaEquilibrium`

### Compilation and header surface

The configuration declares HDF5.
Claim PURPOSE-AND-BUILD-SURFACE-03, GRHAYLIB-CONTRACT-03 · declared · cactus-interface · Common
Evidence (scientific/interface requirement): `ccl:GRHayLID/configuration.ccl#requirement=HDF5`

`SRCS` lists `1D_tests_hydro_data.c`, `1D_tests_magnetic_data.c`, `BetaEquilibrium.c`,
`ComputeEntropy.c`, `ConstantDensitySphere.c`, `IsotropicGas.c`, and
`ParamCheck.c`. It does not list the common header.
Claim PURPOSE-AND-BUILD-SURFACE-04 · declared · build-surface · Common
Evidence (descriptive behavior): `build:GRHayLID/src/make.code.defn#field=SRCS`

The common header's `#ifndef CCTK_REAL_PRECISION_8` branch raises a compile-time error.
It includes `GRHayLib.h`. The declaration and guard leave configured compilation and
external ABI compatibility open.
Claim PURPOSE-AND-BUILD-SURFACE-05, GRHAYLIB-CONTRACT-02 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `macro:GRHayLID/src/GRHayLID.h#ifndef=CCTK_REAL_PRECISION_8`, `macro:GRHayLID/src/GRHayLID.h#include=GRHayLib.h`

The header provides active-storage guards, finite Cartesian identity-metric checks, and
effective density, electron-fraction, and temperature table bounds checks. Follow the
calling routine for subsequent domain checks.
Evidence (scientific/interface requirement): `c:GRHayLID/src/GRHayLID.h#symbol=GRHayLID_require_storage`, `c:GRHayLID/src/GRHayLID.h#symbol=GRHayLID_check_flat_metric`, `c:GRHayLID/src/GRHayLID.h#symbol=GRHayLID_check_table_state`

Its `CHECK_PARAMETER` macro reports the local `-1` sentinel.
Evidence (scientific/interface requirement): `macro:GRHayLID/src/GRHayLID.h#name=CHECK_PARAMETER`

## Sources

- [README](../../../GRHayLID/README)
- [configuration.ccl](../../../GRHayLID/configuration.ccl)
- [documentation.tex](../../../GRHayLID/doc/documentation.tex)
- [interface.ccl](../../../GRHayLID/interface.ccl)
- [schedule.ccl](../../../GRHayLID/schedule.ccl)
- [GRHayLID.h](../../../GRHayLID/src/GRHayLID.h)
- [make.code.defn](../../../GRHayLID/src/make.code.defn)

## See Also

- See also: [Schedule Lifecycle](schedule-lifecycle.md)
- See also: [Initial Data](../initial-data/index.md)
