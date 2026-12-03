# Balsara and TOV Cases

> IllinoisGRMHD shipped Balsara and magnetized TOV configurations · Status: confirmed
> Up: [Validation](index.md)

## Summary

The shipped examples and authored test inputs cover five Balsara cases
and one magnetized TOV case. The grids, integration settings, and requested
outputs describe those configuration files. Follow the
[test declarations](test-harness-and-oracles.md#testccl-contract) for harness
coverage and the [visible gaps](test-harness-and-oracles.md#visible-gaps) for
its limits.

## Detail

### Shared Balsara shape

All five example and test-wrapper Balsara files activate IllinoisGRMHD,
GRHayLib, and GRHayLID; request `HydroTest1D`, GRHayLID A/B initial data,
Cartesian Minkowski ADM data, three ghost/boundary points on every face, and
staggered Carpet operators. Each selects `GRHayLID::initial_data_1D` matching
case name, x shock direction, and discontinuity position `0.000001`.
Underlying initial states live outside this tree and are not inferred.

All explicitly set:

- `GRHayLib::EOS_type = Simple`;
- `IllinoisGRMHD::rescale_magnetics = no`;
- `IllinoisGRMHD::Matter_BC = copy`;
- `IllinoisGRMHD::update_Tmunu = no`.

Balsara1 sets `GRHayLib::Gamma=2`; Balsara2–5 set `5/3`. No Balsara file
explicitly sets `EM_BC`, `Convert_to_HydroBase_every`, or `evolve_entropy`.

### Balsara example/test matrix

| Case | Shipped grid and run | Authored test input | Configured output |
| --- | --- | --- | --- |
| Balsara1 | bounds `[-0.5,0.5]^3`; spacing `(1/1600,1/8,1/8)`; RK4; final time `0.4`; output every 1280 (Ev: `par:IllinoisGRMHD/par/Balsara1.par#file`) | x `[-0.5,0.5]`, y/z `[-0.0025,0.0025]`; cells `20x8x8`; RK2; 10 iterations; output every 10 (Ev: `par:IllinoisGRMHD/test/Balsara1.par#file`) | `rho`, `press`, `vx/vy/vz`, centered `Bx/By/Bz` along x |
| Balsara2 | same as Balsara1 (Ev: `par:IllinoisGRMHD/par/Balsara2.par#file`) | same as Balsara1 (Ev: `par:IllinoisGRMHD/test/Balsara2.par#file`) | same eight profiles |
| Balsara3 | same as Balsara1 (Ev: `par:IllinoisGRMHD/par/Balsara3.par#file`) | same thin grid; RK2; 2 iterations; output every 2 (Ev: `par:IllinoisGRMHD/test/Balsara3.par#file`) | same eight profiles |
| Balsara4 | same as Balsara1; additionally sets `GRHayLib::max_Lorentz_factor=25` (Ev: `par:IllinoisGRMHD/par/Balsara4.par#file`) | x `[-0.5,0.5]`, y/z `[-0.005,0.005]`; cells `20x16x16`; RK2; 2 iterations; output every 2; same Lorentz setting (Ev: `par:IllinoisGRMHD/test/Balsara4.par#file`) | configured same eight profiles |
| Balsara5 | x `[-0.5,0.8]`, y/z `[-0.5,0.5]`; same spacing; RK4; final time `0.55`; output every 1760 (Ev: `par:IllinoisGRMHD/par/Balsara5.par#file`) | same thin grid as Balsara1; RK2; 10 iterations; output every 10 (Ev: `par:IllinoisGRMHD/test/Balsara5.par#file`) | same eight profiles |

See the [test declarations](test-harness-and-oracles.md#testccl-contract)
for active and commented harness settings, including Balsara4's, and the
[file-role inventory](test-harness-and-oracles.md#file-role-inventory) for
stored profile coverage.

### Magnetized TOV shape

Both TOV files activate IllinoisGRMHD, GRHayLib, Seed_Magnetic_Fields,
TOVSolver, ML_BSSN, and related infrastructure. They configure a
`[-12,12]^3` domain with spacing one, three ghost/boundary points, four Carpet
refinement levels, RK4 with four intermediate steps, TOV density/EOS data,
and `GRHayLib::EOS_type=Hybrid`. They enable IllinoisGRMHD staggered A fields
with `A_b=0.64428596382321`. Example additionally writes
`Afield_type="Pressure_prescription"`; test wrapper does not explicitly set
that external parameter.
Evidence (descriptive behavior): `par:IllinoisGRMHD/par/magnetizedTOV.par#file`, `par:IllinoisGRMHD/test/magnetizedTOV.par#file`

| Aspect | `par/magnetizedTOV.par` | `test/magnetizedTOV.par` and fixture |
| --- | --- | --- |
| Iterations | `cctk_itlast=4` | `cctk_itlast=2` |
| TmunuBase | storage and RHS enabled, one timelevel | same |
| Illinois-owned overrides | none explicit | none explicit |
| Scalar output | current HydroBase `rho`; `maximum` reduction every 2 | HydroBase `rho` and centered B; `maximum minimum` every 2 |
| Oracle files | none under `par/` | min/max for `rho`, `Bx_center`, `By_center`, `Bz_center` |

The [test inventory](test-harness-and-oracles.md#visible-gaps) describes the
declaration coverage for magnetized TOV. The [companion headers and stored profiles](test-harness-and-oracles.md#file-role-inventory) are case evidence
for Balsara and TOV distinct from the settings in the matrices here.

### Selector and coverage limits

Visible case files explicitly select only `Simple` (Balsara) and `Hybrid`
(TOV). None selects `Tabulated`. None explicitly sets `evolve_entropy`.
The shared parameter's default belongs to the external GRHayLib declaration, so
the effective family remains unknown for these fixtures. See the
[declared EOS and entropy handoff](../evolution/state-and-eos-modes.md#primary-handoff-for-locally-handled-selectors)
and [control defaults](../integration/parameters-and-runtime-controls.md#current-illinoisgrmhd-controls)
before attributing a mode to a configuration. No Tabulated, entropy-family,
convergence, AMR-correctness, restart, divergence-control, or external-library
execution is established.

### Modern TOV output storage

The modern example requests HydroBase rho/press/eps and current IllinoisGRMHD
velocities. It does not need deprecated primitive storage supplied only by
`ID_converter_ILGRMHD`.
Evidence (descriptive behavior): `par:IllinoisGRMHD/par/magnetizedTOV.par#file`

The [declared storage and export guards](../integration/migration-and-backward-compatibility.md#compatibility-retained-in-current-tree)
provide the corresponding CCL context. Recheck the requested names against
the affected storage declarations when either changes.

## Sources

- [par/Balsara1.par](../../IllinoisGRMHD/par/Balsara1.par)
- [par/Balsara2.par](../../IllinoisGRMHD/par/Balsara2.par)
- [par/Balsara3.par](../../IllinoisGRMHD/par/Balsara3.par)
- [par/Balsara4.par](../../IllinoisGRMHD/par/Balsara4.par)
- [par/Balsara5.par](../../IllinoisGRMHD/par/Balsara5.par)
- [par/magnetizedTOV.par](../../IllinoisGRMHD/par/magnetizedTOV.par)
- [test/Balsara1.par](../../IllinoisGRMHD/test/Balsara1.par)
- [test/Balsara2.par](../../IllinoisGRMHD/test/Balsara2.par)
- [test/Balsara3.par](../../IllinoisGRMHD/test/Balsara3.par)
- [test/Balsara4.par](../../IllinoisGRMHD/test/Balsara4.par)
- [test/Balsara5.par](../../IllinoisGRMHD/test/Balsara5.par)
- [test/magnetizedTOV.par](../../IllinoisGRMHD/test/magnetizedTOV.par)

## See Also

- See also: [Test Harness and Oracles](test-harness-and-oracles.md)
- See also: [State and EOS Modes](../evolution/state-and-eos-modes.md)
- See also: [Staggered State and Magnetic Reconstruction](../magnetics/staggered-state-and-magnetic-reconstruction.md)
