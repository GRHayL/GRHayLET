# HydroBase, GRHayLib, and Tmunu Boundary

> IllinoisGRMHD local interface dataflow · Status: confirmed
> Up: [Integration](index.md)

## Summary

IllinoisGRMHD inherits ADMBase, HydroBase, TmunuBase, and GRHayLib. Local code
converts velocity and magnetic representations at HydroBase boundaries, calls
GRHayL through declared headers, and optionally adds locally assembled
stress-energy components to TmunuBase. This page describes only that visible
boundary; it does not infer GRHayL, HydroBase, TmunuBase, or NRPyLeakageET
internals.

## Detail

### Declared dependency boundary

`configuration.ccl` requires HDF5 and GRHayL. `interface.ccl` inherits
`ADMBase`, `Tmunubase`, `HydroBase`, and `GRHayLib`, and consumes `GRHayLib.h`.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/configuration.ccl#requirement=HDF5 GRHayL`, `ccl:IllinoisGRMHD/interface.ccl#inherits=ADMBase, Tmunubase, HydroBase, GRHayLib`, `ccl:IllinoisGRMHD/interface.ccl#uses-include=GRHayLib.h`

Calls named `ghl_*` below are opaque external calls at this scope. Local
argument preparation and result writes are visible; library algorithms and
guarantees are not.

### HydroBase ingress

`convert_HydroBase_to_IllinoisGRMHD` is scheduled in
`IllinoisGRMHD_Prim2Con2Prim`, inside `HydroBase_Prim2ConInitial`. It reads
HydroBase `vel`, `Avec`, and `Aphi`, plus ADM lapse and shift, then writes the
IllinoisGRMHD velocity and vector/scalar potentials.

IllinoisGRMHD stores `v^i = u^i/u^0`; its interface explicitly says this is
not HydroBase's Valencia velocity. For each component, ingress computes

```text
v_Illinois^i = lapse * vel_HydroBase^i - shift^i
```

With `rescale_magnetics=yes`, ingress multiplies each HydroBase `Avec`
component by `(4*pi)^(-1/2)`; with `no`, factor is one. It copies
`HydroBase::Aphi` directly to `phitilde`. No determinant is computed in this
conversion routine: `interface.ccl` supplies semantic declaration
`phitilde = sqrt(gamma) Phi`, while ingress assumes `Aphi` already represents
quantity to copy. Centered and staggered B are built later from A by
`IllinoisGRMHD_compute_B_and_Bstagger_from_A`.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/convert_HydroBase_to_IllinoisGRMHD.c#symbol=convert_HydroBase_to_IllinoisGRMHD`, `ccl:IllinoisGRMHD/param.ccl#parameter=rescale_magnetics`

This ingress routine does not duplicate HydroBase density, pressure, internal
energy, entropy, electron fraction, or temperature.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/convert_HydroBase_to_IllinoisGRMHD.c#symbol=convert_HydroBase_to_IllinoisGRMHD`

Applicable evolution routines and [Tmunu handoff](#tmunu-handoff) operate on
those HydroBase fields directly: the
[Prim2Con kernels](../evolution/primitive-conservative-conversion.md#prim2con-kernel)
read density, pressure, and tabulated `Y_e` and temperature while writing
updated primitives including `eps`; `eps` is read by Tmunu and non-guess
recovery paths; HybridEntropy keeps its proxy out of HydroBase entropy as
detailed under [Hybrid entropy boundary](#hybrid-entropy-boundary); and
TabulatedEntropy reads and updates HydroBase entropy.

### HydroBase egress and cadence

`convert_IllinoisGRMHD_to_HydroBase` computes

```text
vel_HydroBase^i = (v_Illinois^i + shift^i) / lapse
```

It computes `w_lorentz` from ADM metric and converted velocity and copies
canonical normalized centered B to `HydroBase::Bvec`. The import compatibility
switch does not multiply exported B by `sqrt(4*pi)`.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/convert_IllinoisGRMHD_to_HydroBase.c#symbol=convert_IllinoisGRMHD_to_HydroBase`

### Declared egress placements

The schedule declares direct initial conversion after
`IllinoisGRMHD_conservs_to_prims`. The modern placement requires a positive
local `Convert_to_HydroBase_every` or active `NRPyLeakageET`, and it excludes
active `ID_converter_ILGRMHD`. The separate compatibility placement is inside
the `ID_converter_ILGRMHD` gate and requires no cadence condition.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=convert_IllinoisGRMHD_to_HydroBase?occurrence=1`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=convert_IllinoisGRMHD_to_HydroBase?occurrence=3`

Active `NRPyLeakageET` also schedules direct conversion in
`IllinoisGRMHD_RHS` after flux evaluation. Direct conversions write whenever
called. See the [analysis placements and cadence](#diagnostic-consumers-and-legacy-cadence)
for the wrapper.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=convert_IllinoisGRMHD_to_HydroBase?context=IllinoisGRMHD_RHS`

Every converter occurrence declares metric, lapse, shift, velocity, and B reads
and velocity, Lorentz-factor, and Bvec writes. Tmunu's additive destination arrays
are also declared as reads at its own occurrence. These declarations do not
prove communication/validity behavior in any driver. Coupled stage freshness
and leakage internals remain unverified here.

### Diagnostic consumers and legacy cadence

IllinoisGRMHD declares two `CCTK_WRAGH` routines.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_check_eos_support`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_backward_compatible_initialize`

Neither routine body checks for smallbPoynET.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/check_eos_support.c#symbol=IllinoisGRMHD_check_eos_support`, `c:IllinoisGRMHD/src/backward_compatible_initialize.c#symbol=IllinoisGRMHD_backward_compatible_initialize`

The ThornGuide states that IllinoisGRMHD cannot detect the installed
smallbPoynET revision and rejects none. A consumer reads the exported `Bvec` as
the canonical normalized field and must not divide it by `sqrt(4*pi)` again.
The ThornGuide documents that the updated smallbPoynET diagnostic follows this
convention, that earlier smallbPoynET revisions do not, and that a diagnostic
reads the exported fields only at its own cadence, so the governing
`Convert_to_HydroBase_every` should be a positive divisor of that cadence.
Evidence (normative rule): `doc:IllinoisGRMHD/doc/documentation.tex#section=Updating Old Parfiles`

The modern `CCTK_ANALYSIS` placement requires positive
`IllinoisGRMHD::Convert_to_HydroBase_every` or active `NRPyLeakageET`, and it
excludes active `ID_converter_ILGRMHD`. The compatibility gate declares the
same wrapper without a local cadence condition. Both declarations order it
before leakage luminosities and the other named diagnostic consumers.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_convert_HydroBase_diagnostics?occurrence=1`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_convert_HydroBase_diagnostics?occurrence=2`

With leakage active, every wrapper call refreshes the exported fields,
including `Bvec`, regardless of either cadence. Otherwise the wrapper uses
the local cadence, default `0`, or reads the old thorn's
`Convert_to_HydroBase::Convert_to_HydroBase_every` if it is active and reports
an error if that lookup fails. The selected cadence must be positive and
divide `cctk_iteration` for the wrapper to export. Configured execution and
consumer behavior require separate evidence.
Evidence (descriptive behavior): `ccl:IllinoisGRMHD/param.ccl#parameter=Convert_to_HydroBase_every`, `c:IllinoisGRMHD/src/convert_IllinoisGRMHD_to_HydroBase.c#symbol=IllinoisGRMHD_convert_HydroBase_diagnostics`

### Tmunu handoff

When `update_Tmunu=yes`, schedule places `IllinoisGRMHD_compute_Tmunu` in
`AddToTmunu`. `IllinoisGRMHD_RegisterVars` also registers TmunuBase scalar,
vector, and tensor groups as constrained MoL groups under same condition.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_compute_Tmunu`, `c:IllinoisGRMHD/src/MoL_registration.c#symbol=IllinoisGRMHD_RegisterVars`

For every local grid point, routine:

1. builds GRHayL metric and auxiliary objects from ADM lapse, shift, and
   spatial metric;
2. builds primitive object from HydroBase `rho`, `press`, and `eps`, plus
   IllinoisGRMHD `vx/vy/vz`, `u0`, and centered B;
3. calls `ghl_compute_TDNmunu`;
4. adds, using `+=`, ten returned components to `eTtt`, `eTtx`, `eTty`,
   `eTtz`, `eTxx`, `eTxy`, `eTxz`, `eTyy`, `eTyz`, and `eTzz`.

This establishes additive local writes, not stress-energy initialization,
external tensor conventions, or runtime execution.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/compute_Tmunu.c#symbol=IllinoisGRMHD_compute_Tmunu`

### Hybrid entropy boundary

HybridEntropy Prim2Con stores the Hybrid/Simple proxy in
`IllinoisGRMHD::hybrid_entropy` and sets HydroBase entropy to NaN.
Evidence (scientific/interface requirement): `c:IllinoisGRMHD/src/HybridEntropy/prims_to_conservs.c#symbol=IllinoisGRMHD_hybrid_entropy_prims_to_conservs`

Recovery and boundary publication keep the
[same separation](../evolution/primitive-conservative-conversion.md#defined-carriers-and-entropy-publication),
and TabulatedEntropy uses HydroBase entropy itself, as described in
[State and EOS Modes](../evolution/state-and-eos-modes.md#supported-entropy-boundary-and-simple-thermodynamics).

### Configuration boundary

The [Balsara configuration matrix](../validation/balsara-and-tov-cases.md#shared-balsara-shape)
records explicit magnetic rescaling and stress-energy settings. Their
assignments describe selected inputs. Recheck the local ingress and Tmunu
guards when examples change those settings.
Impact (illinoisgrmhd-example-parfiles): Reconcile Balsara import normalization and TOV stress-energy settings with their converter and contribution guards.

## Sources

- [configuration.ccl](../../IllinoisGRMHD/configuration.ccl)
- [documentation.tex](../../IllinoisGRMHD/doc/documentation.tex)
- [interface.ccl](../../IllinoisGRMHD/interface.ccl)
- [param.ccl](../../IllinoisGRMHD/param.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [prims_to_conservs.c](../../IllinoisGRMHD/src/HybridEntropy/prims_to_conservs.c)
- [MoL_registration.c](../../IllinoisGRMHD/src/MoL_registration.c)
- [backward_compatible_initialize.c](../../IllinoisGRMHD/src/backward_compatible_initialize.c)
- [check_eos_support.c](../../IllinoisGRMHD/src/check_eos_support.c)
- [compute_Tmunu.c](../../IllinoisGRMHD/src/compute_Tmunu.c)
- [convert_HydroBase_to_IllinoisGRMHD.c](../../IllinoisGRMHD/src/convert_HydroBase_to_IllinoisGRMHD.c)
- [convert_IllinoisGRMHD_to_HydroBase.c](../../IllinoisGRMHD/src/convert_IllinoisGRMHD_to_HydroBase.c)

## See Also

- See also: [Parameters and Runtime Controls](parameters-and-runtime-controls.md)
- See also: [Schedule Lifecycle](../architecture/schedule-lifecycle.md)
- See also: [Staggered State and Magnetic Reconstruction](../magnetics/staggered-state-and-magnetic-reconstruction.md)
