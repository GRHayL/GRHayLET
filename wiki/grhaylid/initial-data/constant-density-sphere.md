# Constant-Density Sphere Initial Data

> GRHayLID Tabulated setup, input guards, and initialized state · Status: confirmed
> Up: [Initial Data](index.md)

## Summary

ConstantDensitySphere publishes independent Tabulated EOS states inside and
outside a coordinate radius, with a configurable interior velocity.

## Detail

### Preconditions and schedule

The ThornGuide describes the three-dimensional ConstantDensitySphere setup with
`EOS_type=Tabulated` and local Ye/T selectors.
Claim CONSTANT-DENSITY-SPHERE-02 · declared · stated-purpose · ConstantDensitySphere
Evidence (descriptive behavior): `doc:GRHayLID/doc/documentation.tex#section=ConstantDensitySphere`

The CCL places the selected setup in `HydroBase_Initial`, reads coordinates and
metric, and declares writes to density, pressure, epsilon, velocity, electron fraction,
and temperature.
Claim CONSTANT-DENSITY-SPHERE-03 · declared · schedule-intent · ConstantDensitySphere
Evidence (scientific/interface requirement): `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_ConstantDensitySphere`

### State construction

The body checks Tabulated, both selectors, and storage. It validates positive finite
density and temperature and the effective rho/Ye/T bounds for interior and exterior
triples. It checks EOS status and finite `CCTK_REAL` outputs before any point publishes
them. Each point receives a metric check.
Claim CONSTANT-DENSITY-SPHERE-01 · visible-implementation · visible-dataflow · ConstantDensitySphere
Evidence (descriptive behavior): `c:GRHayLID/src/ConstantDensitySphere.c#symbol=GRHayLID_ConstantDensitySphere`

The loop uses exterior state for `r > radius` and interior state at or below radius.
Exterior velocity is zero. It checks finite nonnegative radius, finite interior
velocity and strictly subluminal combined speed.

See the [parameter and sentinel declarations](../integration/parameters-and-configurations.md#sphere-controls)
for every setup value. Recheck their matching body inputs when the declaration
changes. EOS interpolation, coordinate meaning, and numerical validation need
separate external or configured evidence.

## Sources

- [documentation.tex](../../../GRHayLID/doc/documentation.tex)
- [schedule.ccl](../../../GRHayLID/schedule.ccl)
- [ConstantDensitySphere.c](../../../GRHayLID/src/ConstantDensitySphere.c)

## See Also

- See also: [Other Tabulated Family](isotropic-gas.md)
- See also: [GRHayLib Contract](../integration/grhaylib-contract.md)
