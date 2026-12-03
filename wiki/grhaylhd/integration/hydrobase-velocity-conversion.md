# HydroBase Velocity Conversion

> GRHayLHD native/Valencia conversion, Lorentz factor, and cadence · Status: confirmed
> Up: [Integration](index.md)

## Summary

The forward converter changes HydroBase Valencia velocity to native coordinate
velocity. The reverse converter restores Valencia velocity and writes the Lorentz
factor. The diagnostic wrapper and the leakage RHS refresh have distinct cadence rules.

## Detail

### Ownership boundary and formulas

The interface inherits HydroBase and declares `vx`, `vy`, and `vz` as native
`u^i/u^0` fields.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/interface.ccl#group=grmhd_velocities`, `ccl:GRHayLHD/interface.ccl#inherits=ADMBase, Tmunubase, HydroBase, GRHayLib`

For lapse `alpha` and shift `beta^i`, the forward converter sets
`v^i = alpha U^i - beta^i` for each component.
Claim INT-VEL-01 · visible-implementation · visible-formula · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/convert_HydroBase_to_GRHayLHD.c#symbol=convert_HydroBase_to_GRHayLHD`

With `q^i = v^i + beta^i` the reverse converter sets `U^i = q^i / alpha` and
`w_lorentz = 1 / sqrt(1 - gamma_ij q^i q^j / alpha^2)`. It reports a contraction above
1 and still evaluates the square root, then reports a NaN `W/alpha`.
Claim INT-VEL-02 · visible-implementation · visible-formula · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/convert_GRHayLHD_to_HydroBase.c#symbol=convert_GRHayLHD_to_HydroBase`

### Declared schedule contexts

The initial group in `HydroBase_Prim2ConInitial` declares forward conversion before
Prim2Con.
Claim INT-VEL-03 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_Prim2Con2Prim`, `ccl:GRHayLHD/schedule.ccl#schedule=convert_HydroBase_to_GRHayLHD`, `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_prims_to_conservs`

After initial Con2Prim the schedule declares the diagnostic reverse call for positive
cadence or active leakage.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=convert_GRHayLHD_to_HydroBase_for_diagnostics?context=GRHayLHD_Prim2Con2Prim`

`CCTK_ANALYSIS` uses the same gate and places the diagnostic call after
`ML_BSSN_evolCalcGroup` and before leakage luminosity and the named analysis routines,
with `GLOBAL-EARLY,LOOP-LOCAL`.
Claim INT-VEL-04 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=convert_GRHayLHD_to_HydroBase_for_diagnostics?context=CCTK_ANALYSIS`

The NRPyLeakageET-active `GRHayLHD_RHS` group declares the unconditional reverse
converter after fluxes, regardless of diagnostic cadence.
Claim INT-VEL-05, ARCH-LIFE-07 · declared · schedule-intent · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=convert_GRHayLHD_to_HydroBase?context=GRHayLHD_RHS`

The converter reads lapse, shift, six metric components, and native velocity, and
writes HydroBase velocity and `w_lorentz` as declared for the leakage RHS call.
Claim INT-VEL-06 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/convert_GRHayLHD_to_HydroBase.c#symbol=convert_GRHayLHD_to_HydroBase`, `ccl:GRHayLHD/schedule.ccl#schedule=convert_GRHayLHD_to_HydroBase?context=GRHayLHD_RHS`

With leakage inactive, the optional wrapper returns for nonpositive cadence before
testing iteration modulo cadence. Active leakage bypasses both tests. The declaration
and body leave coupled substage execution and external consumer timing open.
Evidence (descriptive behavior): `c:GRHayLHD/src/convert_GRHayLHD_to_HydroBase.c#symbol=convert_GRHayLHD_to_HydroBase_for_diagnostics`

## Sources

- [interface.ccl](../../../GRHayLHD/interface.ccl)
- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [convert_GRHayLHD_to_HydroBase.c](../../../GRHayLHD/src/convert_GRHayLHD_to_HydroBase.c)
- [convert_HydroBase_to_GRHayLHD.c](../../../GRHayLHD/src/convert_HydroBase_to_GRHayLHD.c)

## See Also

- See also: [Declared Schedule Lifecycle](../architecture/schedule-lifecycle.md)
- See also: [Primitive-Conservative Conversion](../evolution/primitive-conservative-conversion.md)
- See also: [GRHayLib Contract](grhaylib-contract.md)
