# HydroBase Keyword Extensions

> GRHayLID HydroBase keyword extensions and local producer compatibility · Status: confirmed
> Up: [Integration](index.md)

## Summary

GRHayLID extends HydroBase's hydro, thermodynamic, and magnetic selectors.
ParamCheck validates the local producer combinations before initialization.

## Detail

### HydroBase keyword declarations

| Keyword | Added choice |
| --- | --- |
| `initial_hydro` | `HydroTest1D` (uses `initial_data_1D`), `IsotropicGas`, `ConstantDensitySphere` (Claim HYDROBASE-KEYWORD-EXTENSIONS-01 · declared · parameter · Common) (Ev: `ccl:GRHayLID/param.ccl#parameter=initial_hydro`) |
| `initial_Y_e` | `GRHayLID` (Claim HYDROBASE-KEYWORD-EXTENSIONS-02 · declared · parameter · IsotropicGas, ConstantDensitySphere, BetaEquilibrium) (Ev: `ccl:GRHayLID/param.ccl#parameter=initial_Y_e`) |
| `initial_temperature` | `GRHayLID` (Claim HYDROBASE-KEYWORD-EXTENSIONS-03 · declared · parameter · IsotropicGas, ConstantDensitySphere, BetaEquilibrium) (Ev: `ccl:GRHayLID/param.ccl#parameter=initial_temperature`) |
| `initial_entropy` | `GRHayLID` (Claim HYDROBASE-KEYWORD-EXTENSIONS-04, ENTROPY-COMPUTATION-01 · declared · parameter · Entropy/Hybrid, Entropy/Tabulated) (Ev: `ccl:GRHayLID/param.ccl#parameter=initial_entropy`) |
| `initial_Avec` | `GRHayLID` (Claim HYDROBASE-KEYWORD-EXTENSIONS-05, ONE-D-TESTS-MAGNETIC-03 · declared · parameter · HydroTest1D+Magnetic) (Ev: `ccl:GRHayLID/param.ccl#parameter=initial_Avec`) |
| `initial_Bvec` | `GRHayLID` (Claim HYDROBASE-KEYWORD-EXTENSIONS-06 · declared · parameter · HydroTest1D+Magnetic) (Ev: `ccl:GRHayLID/param.ccl#parameter=initial_Bvec`) |

### Producer matrix

ParamCheck checks EOS, producer ownership, destination combinations, and the native
entropy representation. The table lists the active local combinations.
Claim HYDROBASE-KEYWORD-EXTENSIONS-07 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLID/src/ParamCheck.c#symbol=GRHayLID_ParamCheck`

| Selection | Required producer or combination |
| --- | --- |
| HydroTest1D | Simple or Hybrid EOS with the [hydro generator](../initial-data/one-d-tests-hydro.md). Magnetics default to enabled and require both local magnetic selectors. For hydro-only use, set `initialize_magnetic_quantities=no` and leave both local magnetic selectors unselected. (Ev: `ccl:GRHayLID/param.ccl#parameter=initialize_magnetic_quantities`, `c:GRHayLID/src/ParamCheck.c#symbol=GRHayLID_ParamCheck`) |
| IsotropicGas / ConstantDensitySphere | Tabulated EOS with both Ye/T selectors set to GRHayLID. The gas body independently checks those selectors. (Ev: `c:GRHayLID/src/IsotropicGas.c#symbol=GRHayLID_IsotropicGas`) |
| GRHayLID Avec/Bvec | HydroTest1D, enabled magnetics, and both selectors set to GRHayLID. |
| GRHayLID Ye/T | Gas, sphere, or standalone beta. |
| GRHayLID entropy | A non-none hydro producer and a supported EOS. Tabulated without beta requires Ye/T producers. Simple/Hybrid requires native-proxy opt-in. |

The ThornGuide places external hydro and needed Ye/T initialization in
`HydroBase_Initial`. The
[beta declaration](../initial-data/beta-equilibrium.md#preconditions-and-ordering)
requests Ye/T even with their selectors set to none.
Evidence (descriptive behavior): `doc:GRHayLID/doc/documentation.tex#section=Parameters`

The interface inherits HydroBase. The
[scheduled write surface](../architecture/schedule-lifecycle.md#scheduled-operations)
lists the shared groups. A consumer of `w_lorentz` needs an independently ordered
producer.
Evidence (scientific/interface requirement): `ccl:GRHayLID/interface.ccl#inherits=GRHayLib, Grid, HydroBase, ADMBase`, `doc:GRHayLID/doc/documentation.tex#section=Standalone beta equilibrium and entropy`

## Sources

- [documentation.tex](../../../GRHayLID/doc/documentation.tex)
- [interface.ccl](../../../GRHayLID/interface.ccl)
- [param.ccl](../../../GRHayLID/param.ccl)
- [IsotropicGas.c](../../../GRHayLID/src/IsotropicGas.c)
- [ParamCheck.c](../../../GRHayLID/src/ParamCheck.c)

## See Also

- See also: [GRHayLib Contract](grhaylib-contract.md)
- See also: [Parameters](parameters-and-configurations.md)
- See also: [Entropy](../initial-data/entropy-computation.md)
