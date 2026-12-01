# Isotropic Gas Initial Data

> GRHayLID Tabulated setup, input guards, and initialized state · Status: confirmed
> Up: [Initial Data](index.md)

## Summary

IsotropicGas publishes a uniform Tabulated EOS state and zero velocity.
The local routine checks the input triple and EOS result before grid writes.

## Detail

### Preconditions and schedule

The ThornGuide describes the three-dimensional IsotropicGas setup with
`EOS_type=Tabulated` and local Ye/T selectors.
Claim ISOTROPIC-GAS-02 · declared · stated-purpose · IsotropicGas
Evidence (descriptive behavior): `doc:GRHayLID/doc/documentation.tex#section=IsotropicGas`

The CCL places the selected setup in `HydroBase_Initial`, reads coordinates and
metric, and declares writes to density, pressure, epsilon, velocity, electron fraction,
and temperature.
Claim ISOTROPIC-GAS-03 · declared · schedule-intent · IsotropicGas
Evidence (scientific/interface requirement): `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_IsotropicGas`

### State construction

The body checks Tabulated, both selectors, and storage. It validates positive finite
density and temperature and the effective rho/Ye/T bounds for the uniform input triple.
It checks EOS status and finite `CCTK_REAL` outputs before any point publishes them.
Each point receives a metric check.
Claim ISOTROPIC-GAS-01 · visible-implementation · visible-dataflow · IsotropicGas
Evidence (descriptive behavior): `c:GRHayLID/src/IsotropicGas.c#symbol=GRHayLID_IsotropicGas`

The loop publishes the checked input triple, returned pressure and epsilon, and zero
velocity at every point.

See the [parameter and sentinel declarations](../integration/parameters-and-configurations.md#isotropic-gas-controls)
for every setup value. Recheck their matching body inputs when the declaration
changes. EOS interpolation, coordinate meaning, and numerical validation need
separate external or configured evidence.

## Sources

- [documentation.tex](../../../GRHayLID/doc/documentation.tex)
- [schedule.ccl](../../../GRHayLID/schedule.ccl)
- [IsotropicGas.c](../../../GRHayLID/src/IsotropicGas.c)

## See Also

- See also: [Other Tabulated Family](constant-density-sphere.md)
- See also: [GRHayLib Contract](../integration/grhaylib-contract.md)
