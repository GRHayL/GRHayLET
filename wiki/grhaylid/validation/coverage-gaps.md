# Coverage Gaps

> GRHayLID checked-in test absence, scientific gaps, and proposed comparisons · Status: confirmed
> Up: [Validation](index.md)

## Summary

GRHayLID's checked-in tree has no Cactus regression declarations, authored
parfiles, or numerical oracles. The 1D tests are initial-data generators.
The following comparisons address currently unsupported validation claims.

## Detail

### Checked-in evidence boundary

The tracked inventory contains no test declarations, parfiles, or numerical oracles.
The build manifest names implementation units. Recheck the inventory and registry on an
authorized addition.
Claim COVERAGE-GAPS-01 · coverage-gap · build-surface · Common
Evidence (descriptive behavior): `build:GRHayLID/src/make.code.defn#field=SRCS`

The local `initial_data_1D` parameter selects generators. Inspect all dispatch arms,
including the sound wave, before assigning test coverage.
Claim COVERAGE-GAPS-02 · coverage-gap · parameter · HydroTest1D
Evidence (scientific/interface requirement): `ccl:GRHayLID/param.ccl#parameter=initial_data_1D`, `c:GRHayLID/src/1D_tests_hydro_data.c#symbol=GRHayLID_1D_tests_hydro_data`

The README states the configured Cactus/runtime and production-table validation
boundary.
Claim COVERAGE-GAPS-03 · declared · stated-purpose · Common
Evidence (descriptive behavior): `doc:GRHayLID/README#section=1. Purpose`

The [declared schedule](../architecture/schedule-lifecycle.md#scheduled-operations)
provides storage and order. The proposed observations cover metric and
Lorentz-factor producers, magnetic normalization, and thermodynamic validity.

### Ranked evidence proposals

Each comparison requires a configured isolated Cactus environment and an
authorized record of its inputs, commands, platform, and observations.

| Priority | Proposed evidence | Decisive checks |
| --- | --- | --- |
| P0 | Double-precision Cactus build and complete selector/storage schedule matrix | Generated argument declarations, EOS API linkage, allocated destinations, rejected incompatible selections, initialized external input ownership, beta/entropy order. |
| P0 | Production-table beta and atmosphere cases | Independent base-potential residual at final off-node rho/T, node/no-root handling, effective limits, atmosphere EOS closure and the declared exception; trustworthy potential conventions. (Ev: `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_BetaEquilibrium`) |
| P1 | Eight one-dimensional selectors for Simple/Hybrid with x/y/z coverage | Expected states, longitudinal velocity, unequal thermal/cold exponents and integration constants, admissible cold pressure. (Ev: `c:GRHayLID/src/1D_tests_hydro_data.c#symbol=GRHayLID_1D_tests_hydro_data`) |
| P1 | Paired staggered/base magnetic cases and import checks | Component placement, metric/basis restriction, direct versus reconstructed fields, boundary curls, gauge behavior and normalization agreement. (Ev: `ccl:GRHayLID/param.ccl#parameter=stagger_A_fields`) |
| P1 | Gas/sphere valid and invalid inputs | Both EOS regions, consistent outputs or diagnostic rejection, radius boundary and finite subluminal interior velocity. |
| P1 | Standalone and combined entropy cases | Native-proxy consumer agreement, vacuum/nonfinite rejection, physical Tabulated entropy, deliberate primitive replacement and preserved post-beta state. (Ev: `ccl:GRHayLID/param.ccl#parameter=initial_entropy`) |
| P2 | Consumer-specific Lorentz-factor and legacy integration cases | Ordered metric-consistent W producer for an actual reader, replacement initialization and supported legacy settings. |

## Sources

- [README](../../../GRHayLID/README)
- [param.ccl](../../../GRHayLID/param.ccl)
- [schedule.ccl](../../../GRHayLID/schedule.ccl)
- [1D_tests_hydro_data.c](../../../GRHayLID/src/1D_tests_hydro_data.c)
- [make.code.defn](../../../GRHayLID/src/make.code.defn)

## See Also

- See also: [Hydro Tests](../initial-data/one-d-tests-hydro.md)
- See also: [Magnetic Tests](../initial-data/one-d-tests-magnetic.md)
- See also: [Beta](../initial-data/beta-equilibrium.md)
