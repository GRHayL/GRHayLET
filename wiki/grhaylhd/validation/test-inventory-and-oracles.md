# Test Inventory and Oracles

> GRHayLHD declared cases, authored inputs, companion headers, and stored profiles · Status: confirmed
> Up: [Validation](index.md)

## Summary

The test declaration names Balsara0 and TOV. The authored inputs,
companion headers, and stored profiles answer distinct questions about
each case's selections, stored values, and provenance.

## Detail

### Declared cases

| Case | Declared tolerance |
| --- | --- |
| Balsara0 | `RELTOL 1e-12` (Claim VAL-INV-01 · declared · test-declaration · Common) (Ev: `test:GRHayLHD/test/test.ccl#case=Balsara0`) |
| TOV | `RELTOL 1e-12` (Claim VAL-INV-02 · declared · test-declaration · Common) (Ev: `test:GRHayLHD/test/test.ccl#case=TOV`) |

The external harness determines tolerance application. These declarations
and adjacent artifacts leave current execution and results unverified.

### Inputs, companions, and observations

The
[shipped Balsara example](../integration/parameters-and-configurations.md#five-configuration-roles)
has time termination and shares the case name. It has no independent test declaration.
Evidence (descriptive behavior): `par:GRHayLHD/par/Balsara0.par#parameter=Cactus::terminate`, `test:GRHayLHD/test/test.ccl#file`

| Authored input | Configured settings | Output request | `GRHayLib::evolve_entropy` |
| --- | --- | --- | --- |
| Balsara0 | Iteration 10, Simple EOS, `update_Tmunu=no`, and copy boundary (Claim VAL-INV-03, INT-PAR-04, EV-MODE-06 · checked-in-observation · shipped-configuration · Common) (Ev: `par:GRHayLHD/test/Balsara0.par#parameter=Cactus::cctk_itlast`, `par:GRHayLHD/test/Balsara0.par#parameter=GRHayLib::EOS_type`, `par:GRHayLHD/test/Balsara0.par#parameter=GRHayLHD::update_Tmunu`, `par:GRHayLHD/test/Balsara0.par#parameter=GRHayLHD::Matter_BC`) | x-axis `rho`, `press`, `vx`, `vy`, `vz` every 10 iterations (Ev: `par:GRHayLHD/test/Balsara0.par#parameter=CarpetIOASCII::out1D_x`, `par:GRHayLHD/test/Balsara0.par#parameter=CarpetIOASCII::out1D_vars`, `par:GRHayLHD/test/Balsara0.par#parameter=CarpetIOASCII::out1D_every`) | Omitted (Claim VAL-INV-05, EV-MODE-08 · checked-in-observation · shipped-configuration · Common) (Ev: `par:GRHayLHD/test/Balsara0.par#file`) |
| TOV | Iteration 2, Hybrid EOS, first external backup `Font1D` (Claim VAL-INV-04, INT-PAR-05, EV-MODE-07 · checked-in-observation · shipped-configuration · Common) (Ev: `par:GRHayLHD/test/TOV.par#parameter=Cactus::cctk_itlast`, `par:GRHayLHD/test/TOV.par#parameter=GRHayLib::con2prim_backup_routines[0]`, `par:GRHayLHD/test/TOV.par#parameter=GRHayLib::EOS_type`) | HydroBase density and pressure every 2 iterations (Ev: `par:GRHayLHD/test/TOV.par#parameter=CarpetIOASCII::out1D_vars`, `par:GRHayLHD/test/TOV.par#parameter=CarpetIOASCII::out1D_every`) | Omitted (Claim VAL-INV-09, EV-MODE-09 · checked-in-observation · shipped-configuration · Common) (Ev: `par:GRHayLHD/test/TOV.par#file`) |

Both authored inputs request `IOUtil::parfile_write = "generate"`. Local absence of
a `GRHayLib::evolve_entropy` assignment at the
[shared entropy selection boundary](../evolution/eos-entropy-variants.md#test-selection-boundary)
leaves the run's value open.
Evidence (descriptive behavior): `par:GRHayLHD/test/Balsara0.par#parameter=IOUtil::parfile_write`, `par:GRHayLHD/test/TOV.par#parameter=IOUtil::parfile_write`

The Balsara0 companion asserts generation by Cactus 4.15.0 and names an original
Balsara0 input. Its active-thorn list and printed values are part of that snapshot.
Claim VAL-INV-08, INT-PAR-06 · checked-in-observation · shipped-configuration · Common
Evidence (generated evidence): `par:GRHayLHD/test/Balsara0/Balsara0.par#file`

The Balsara0 companion lists a copy matter boundary, `update_Tmunu=no`, and
Simple EOS among its parameter assignments.
Evidence (descriptive behavior): `par:GRHayLHD/test/Balsara0/Balsara0.par#parameter=GRHayLHD::Matter_BC`, `par:GRHayLHD/test/Balsara0/Balsara0.par#parameter=GRHayLHD::update_Tmunu`, `par:GRHayLHD/test/Balsara0/Balsara0.par#parameter=GRHayLib::EOS_type`

The TOV companion asserts generation by Cactus 4.15.0 and names an original TOV input.
Its active-thorn list and printed values are part of that snapshot.
Claim VAL-INV-11, INT-PAR-08 · checked-in-observation · shipped-configuration · Common
Evidence (generated evidence): `par:GRHayLHD/test/TOV/TOV.par#file`

The TOV companion separately lists `GRHayLib::EOS_type = "Hybrid"`.
Evidence (descriptive behavior): `par:GRHayLHD/test/TOV/TOV.par#parameter=GRHayLib::EOS_type`

### Checked-in density, pressure, and velocity profiles

Each Balsara0 x profile has 399 rows at iteration 0 (time `0`) and 399 rows at
iteration 10 (time `0.0125`). The nine labeled columns give iteration, grid
indices, time, coordinates, and data.
Claim VAL-INV-06 · checked-in-observation · numeric-observation · Common
Evidence (generated evidence): `oracle:GRHayLHD/test/Balsara0/press.x.asc#file`, `oracle:GRHayLHD/test/Balsara0/rho.x.asc#file`, `oracle:GRHayLHD/test/Balsara0/vx.x.asc#file`, `oracle:GRHayLHD/test/Balsara0/vy.x.asc#file`, `oracle:GRHayLHD/test/Balsara0/vz.x.asc#file`

Each TOV density profile has 168 nine-field rows with first-field value `0`
and 98 with value `2`. The fifth field is `0` in the first block and `0.125` in
the second. The generic CarpetIOASCII header gives no column labels or variable
name, so the filename identifies the field and axis.
Claim VAL-INV-07 · checked-in-observation · numeric-observation · Common
Evidence (generated evidence): `oracle:GRHayLHD/test/TOV/hydrobase-rho.x.asc#file`, `oracle:GRHayLHD/test/TOV/hydrobase-rho.y.asc#file`, `oracle:GRHayLHD/test/TOV/hydrobase-rho.z.asc#file`

Each TOV pressure profile has the same row counts, first- and fifth-field values,
and header.
Evidence (generated evidence): `oracle:GRHayLHD/test/TOV/hydrobase-press.x.asc#file`, `oracle:GRHayLHD/test/TOV/hydrobase-press.y.asc#file`, `oracle:GRHayLHD/test/TOV/hydrobase-press.z.asc#file`

| Profiles | Stored fields and selector |
| --- | --- |
| Balsara0 press | `press`, x (Ev: `oracle:GRHayLHD/test/Balsara0/press.x.asc#file`) |
| Balsara0 rho | `rho`, x (Ev: `oracle:GRHayLHD/test/Balsara0/rho.x.asc#file`) |
| Balsara0 vx | `vx`, x (Ev: `oracle:GRHayLHD/test/Balsara0/vx.x.asc#file`) |
| Balsara0 vy | `vy`, x (Ev: `oracle:GRHayLHD/test/Balsara0/vy.x.asc#file`) |
| Balsara0 vz | `vz`, x (Ev: `oracle:GRHayLHD/test/Balsara0/vz.x.asc#file`) |
| TOV press x | HydroBase `press`, x (Ev: `oracle:GRHayLHD/test/TOV/hydrobase-press.x.asc#file`) |
| TOV press y | HydroBase `press`, y (Ev: `oracle:GRHayLHD/test/TOV/hydrobase-press.y.asc#file`) |
| TOV press z | HydroBase `press`, z (Ev: `oracle:GRHayLHD/test/TOV/hydrobase-press.z.asc#file`) |
| TOV rho x | HydroBase `rho`, x (Ev: `oracle:GRHayLHD/test/TOV/hydrobase-rho.x.asc#file`) |
| TOV rho y | HydroBase `rho`, y (Ev: `oracle:GRHayLHD/test/TOV/hydrobase-rho.y.asc#file`) |
| TOV rho z | HydroBase `rho`, z (Ev: `oracle:GRHayLHD/test/TOV/hydrobase-rho.z.asc#file`) |

Current comparisons, numerical correctness, and coverage of other modes
require separate evidence.

### Provenance boundary

The Balsara0 companion and density oracle name different input paths. Recheck the
recorded header values and numeric blocks on profile changes.
Evidence (generated evidence): `par:GRHayLHD/test/Balsara0/Balsara0.par#file`, `oracle:GRHayLHD/test/Balsara0/rho.x.asc#file`

The TOV companion names its original input. The density oracle only identifies
CarpetIOASCII and gives no input path. Recheck the minimal header and row structure on
profile changes.
Evidence (generated evidence): `par:GRHayLHD/test/TOV/TOV.par#file`, `oracle:GRHayLHD/test/TOV/hydrobase-rho.x.asc#file`

The headers leave current input identity, companion-to-oracle generation, and artifact
chronology unresolved.
Claim status: unresolved; finding: GRH-0009.
[GRH-0009](../contradictions.md#grh-0009)
Claim status: unresolved; finding: GRH-0010.
[GRH-0010](../contradictions.md#grh-0010)

## Sources

- [par/Balsara0.par](../../../GRHayLHD/par/Balsara0.par)
- [test/Balsara0.par](../../../GRHayLHD/test/Balsara0.par)
- [test/Balsara0/Balsara0.par](../../../GRHayLHD/test/Balsara0/Balsara0.par)
- [press.x.asc](../../../GRHayLHD/test/Balsara0/press.x.asc)
- [rho.x.asc](../../../GRHayLHD/test/Balsara0/rho.x.asc)
- [vx.x.asc](../../../GRHayLHD/test/Balsara0/vx.x.asc)
- [vy.x.asc](../../../GRHayLHD/test/Balsara0/vy.x.asc)
- [vz.x.asc](../../../GRHayLHD/test/Balsara0/vz.x.asc)
- [test/TOV.par](../../../GRHayLHD/test/TOV.par)
- [test/TOV/TOV.par](../../../GRHayLHD/test/TOV/TOV.par)
- [hydrobase-press.x.asc](../../../GRHayLHD/test/TOV/hydrobase-press.x.asc)
- [hydrobase-press.y.asc](../../../GRHayLHD/test/TOV/hydrobase-press.y.asc)
- [hydrobase-press.z.asc](../../../GRHayLHD/test/TOV/hydrobase-press.z.asc)
- [hydrobase-rho.x.asc](../../../GRHayLHD/test/TOV/hydrobase-rho.x.asc)
- [hydrobase-rho.y.asc](../../../GRHayLHD/test/TOV/hydrobase-rho.y.asc)
- [hydrobase-rho.z.asc](../../../GRHayLHD/test/TOV/hydrobase-rho.z.asc)
- [test.ccl](../../../GRHayLHD/test/test.ccl)

## See Also

- See also: [Parameters and Configurations](../integration/parameters-and-configurations.md)
- See also: [EOS and Entropy Variants](../evolution/eos-entropy-variants.md)
- See also: [Perturbations and Diagnostics](../evolution/perturbations-and-diagnostics.md)
