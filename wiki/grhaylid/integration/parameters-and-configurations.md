# Parameters and Configurations

> GRHayLID declared setup controls, defaults, and input guards · Status: confirmed
> Up: [Integration](index.md)

## Summary

GRHayLID declares selectors, initial-data settings, and standalone beta
and entropy controls. The parameter ranges and defaults identify the local
configuration interface. The bodies apply additional finite and domain checks.

## Detail

### One-dimensional controls

| Parameter | Declared type | Default |
| --- | --- | --- |
| `initial_data_1D` | `KEYWORD` | "Balsara1", among eight choices (Claim PARAMETERS-AND-CONFIGURATIONS-03, ONE-D-TESTS-HYDRO-02 · declared · parameter · HydroTest1D) (Ev: `ccl:GRHayLID/param.ccl#parameter=initial_data_1D`) |
| `shock_direction` | `KEYWORD` | "x" (Claim PARAMETERS-AND-CONFIGURATIONS-04 · declared · parameter · HydroTest1D) (Ev: `ccl:GRHayLID/param.ccl#parameter=shock_direction`) |
| `discontinuity_position` | `CCTK_REAL` | 0.0 (Claim PARAMETERS-AND-CONFIGURATIONS-05 · declared · parameter · HydroTest1D) (Ev: `ccl:GRHayLID/param.ccl#parameter=discontinuity_position`) |
| `wave_amplitude` | `CCTK_REAL` | 1.0e-3 (Claim PARAMETERS-AND-CONFIGURATIONS-06, ONE-D-TESTS-HYDRO-05 · declared · parameter · HydroTest1D) (Ev: `ccl:GRHayLID/param.ccl#parameter=wave_amplitude`) |

See the [visible consumer](../initial-data/one-d-tests-hydro.md#step-state-inventory) for the operation and its guards.

### Magnetic controls

| Parameter | Declared type | Default |
| --- | --- | --- |
| `initialize_magnetic_quantities` | `CCTK_BOOLEAN` | "yes" (Claim PARAMETERS-AND-CONFIGURATIONS-01 · declared · parameter · HydroTest1D+Magnetic) (Ev: `ccl:GRHayLID/param.ccl#parameter=initialize_magnetic_quantities`) |
| `stagger_A_fields` | `CCTK_BOOLEAN` | "yes" (Claim PARAMETERS-AND-CONFIGURATIONS-02, ONE-D-TESTS-MAGNETIC-05 · declared · parameter · HydroTest1D+Magnetic) (Ev: `ccl:GRHayLID/param.ccl#parameter=stagger_A_fields`) |

See the [visible consumer](../initial-data/one-d-tests-magnetic.md#component-placement) for the operation and its guards.

### Isotropic gas controls

| Parameter | Declared type | Default |
| --- | --- | --- |
| `IsotropicGas_rho` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-07 · declared · parameter · IsotropicGas) (Ev: `ccl:GRHayLID/param.ccl#parameter=IsotropicGas_rho`) |
| `IsotropicGas_Y_e` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-08 · declared · parameter · IsotropicGas) (Ev: `ccl:GRHayLID/param.ccl#parameter=IsotropicGas_Y_e`) |
| `IsotropicGas_temperature` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-09 · declared · parameter · IsotropicGas) (Ev: `ccl:GRHayLID/param.ccl#parameter=IsotropicGas_temperature`) |

See the [visible consumer](../initial-data/isotropic-gas.md#state-construction) for the operation and its guards.

### Sphere controls

| Parameter | Declared type | Default |
| --- | --- | --- |
| `ConstantDensitySphere_sphere_radius` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-10 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_sphere_radius`) |
| `ConstantDensitySphere_rho_interior` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-11 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_rho_interior`) |
| `ConstantDensitySphere_Y_e_interior` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-12 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_Y_e_interior`) |
| `ConstantDensitySphere_T_interior` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-13 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_T_interior`) |
| `ConstantDensitySphere_vx_interior` | `CCTK_REAL` | 0 (Claim PARAMETERS-AND-CONFIGURATIONS-14 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_vx_interior`) |
| `ConstantDensitySphere_vy_interior` | `CCTK_REAL` | 0 (Claim PARAMETERS-AND-CONFIGURATIONS-15 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_vy_interior`) |
| `ConstantDensitySphere_vz_interior` | `CCTK_REAL` | 0 (Claim PARAMETERS-AND-CONFIGURATIONS-16 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_vz_interior`) |
| `ConstantDensitySphere_rho_exterior` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-17 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_rho_exterior`) |
| `ConstantDensitySphere_Y_e_exterior` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-18 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_Y_e_exterior`) |
| `ConstantDensitySphere_T_exterior` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-19 · declared · parameter · ConstantDensitySphere) (Ev: `ccl:GRHayLID/param.ccl#parameter=ConstantDensitySphere_T_exterior`) |

See the [visible consumer](../initial-data/constant-density-sphere.md#state-construction) for the operation and its guards.

### Beta and entropy controls

| Parameter | Declared type | Default |
| --- | --- | --- |
| `impose_beta_equilibrium` | `CCTK_BOOLEAN` | "no" (Claim PARAMETERS-AND-CONFIGURATIONS-20 · declared · parameter · BetaEquilibrium) (Ev: `ccl:GRHayLID/param.ccl#parameter=impose_beta_equilibrium`) |
| `beq_temperature` | `CCTK_REAL` | -1 (Claim PARAMETERS-AND-CONFIGURATIONS-21 · declared · parameter · BetaEquilibrium) (Ev: `ccl:GRHayLID/param.ccl#parameter=beq_temperature`) |
| `allow_native_entropy_proxy` | `CCTK_BOOLEAN` | "no" (Claim PARAMETERS-AND-CONFIGURATIONS-22, ENTROPY-COMPUTATION-06 · declared · parameter · Entropy/Hybrid) (Ev: `ccl:GRHayLID/param.ccl#parameter=allow_native_entropy_proxy`) |
| `beq_residual_tolerance` | `CCTK_REAL` | 1.0e-8 MeV (Claim PARAMETERS-AND-CONFIGURATIONS-23, BETA-EQUILIBRIUM-06 · declared · parameter · BetaEquilibrium) (Ev: `ccl:GRHayLID/param.ccl#parameter=beq_residual_tolerance`) |

See the [visible consumer](../initial-data/beta-equilibrium.md#preconditions-and-ordering) for the operation and its guards.

### Body checks and configuration limits

Required setup values with a `-1` sentinel reach `CHECK_PARAMETER`. ParamCheck
validates producer selections separately. See the
[keyword matrix](hydrobase-keyword-extensions.md#producer-matrix) for configuration
compatibility.
Evidence (scientific/interface requirement): `macro:GRHayLID/src/GRHayLID.h#name=CHECK_PARAMETER`, `c:GRHayLID/src/ParamCheck.c#symbol=GRHayLID_ParamCheck`

The [wave-amplitude check](../initial-data/one-d-tests-hydro.md#sound-wave-and-eos)
excludes the upper endpoint accepted by the CCL range. The gas and sphere
domain checks require strictly positive density and temperature for each tuple.
The sphere body also checks nonnegative radius and strictly subluminal Cartesian interior velocity.

The [native entropy body](../initial-data/entropy-computation.md#native-proxy-representation)
defines the compatible-consumer guard. See the [validation inventory](../validation/coverage-gaps.md)
for the absence of checked-in cases, configurations, and observations.

## Sources

- [param.ccl](../../../GRHayLID/param.ccl)
- [GRHayLID.h](../../../GRHayLID/src/GRHayLID.h)
- [ParamCheck.c](../../../GRHayLID/src/ParamCheck.c)

## See Also

- See also: [Keyword Extensions](hydrobase-keyword-extensions.md)
- See also: [GRHayLib Contract](grhaylib-contract.md)
- Example: [Coverage Gaps](../validation/coverage-gaps.md)
