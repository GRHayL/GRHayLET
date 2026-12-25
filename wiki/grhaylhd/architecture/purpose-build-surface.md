# Purpose and Build Surface

> GRHayLHD purpose, CCL dependencies, and build listings · Status: confirmed
> Up: [Architecture](index.md)

## Summary

GRHayLHD is a general-relativistic hydrodynamics thorn that uses GRHayLib. Its
common build list and four EOS/entropy build lists describe an evolution surface
without magnetic fields.

## Detail

### Thorn and dependency declarations

The README describes GRHD evolution through GRHayLib.
Claim ARCH-PURPOSE-01 · declared · stated-purpose · Common
Evidence (descriptive behavior): `doc:GRHayLHD/README#section=1. Purpose`

The ThornGuide describes this as the nonmagnetic hydrodynamics implementation.
Claim ARCH-PURPOSE-02 · declared · stated-purpose · Common
Evidence (descriptive behavior): `doc:GRHayLHD/doc/documentation.tex#section=Introduction`

The CCL declares implementation `GRHayLHD` and inherits ADMBase, Tmunubase, HydroBase,
and GRHayLib.
Claim ARCH-SURFACE-01 · declared · cactus-interface · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/interface.ccl#implementation=GRHayLHD`, `ccl:GRHayLHD/interface.ccl#inherits=ADMBase, Tmunubase, HydroBase, GRHayLib`

The interface declares both includes. It also declares and uses the Carpet
`GetRefinementLevel` alias. The
[MoL registration leaf](../integration/adm-mol-tmunu-contracts.md#mol-registration-classes)
contrasts the declared scalar `MoLRegisterEvolved` alias with the group registration calls.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/interface.ccl#uses-include=Symmetry.h`, `ccl:GRHayLHD/interface.ccl#uses-include=GRHayLib.h`, `ccl:GRHayLHD/interface.ccl#function-prototype=GetRefinementLevel`, `ccl:GRHayLHD/interface.ccl#uses-function=GetRefinementLevel`

The interface also uses the MoL group aliases `MoLRegisterEvolvedGroup`,
`MoLRegisterConstrainedGroup`, and `MoLRegisterSaveAndRestoreGroup`.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/interface.ccl#uses-function=MoLRegisterEvolvedGroup`, `ccl:GRHayLHD/interface.ccl#uses-function=MoLRegisterConstrainedGroup`, `ccl:GRHayLHD/interface.ccl#uses-function=MoLRegisterSaveAndRestoreGroup`

The configuration requires HDF5. Header resolution and library linkage require a
configured build.
Claim ARCH-SURFACE-02 · declared · cactus-interface · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/configuration.ccl#requirement=HDF5`

### Checked-in compilation surface

Root `SUBDIRS` names Hybrid, HybridEntropy, Tabulated, and TabulatedEntropy. Root
`SRCS` lists the metric derivative and face interpolation helpers, stress-energy
computation, both HydroBase velocity converters, symmetry setup, MoL registration, and
the report printed before an abort.
Claim ARCH-BUILD-01 · declared · build-surface · Common
Evidence (descriptive behavior): `build:GRHayLHD/src/make.code.defn#field=SRCS`, `build:GRHayLHD/src/make.code.defn#field=SUBDIRS`

Each variant lists the same seven filenames for Con2Prim, flux RHS, source RHS,
outer boundaries, conservative perturbations, primitive perturbations, and Prim2Con.
Inspect the mode-specific C bodies independently.

| Mode | Source list |
| --- | --- |
| Hybrid/Simple | Hybrid (Claim ARCH-BUILD-02 · declared · build-surface · Hybrid/Simple) (Ev: `build:GRHayLHD/src/Hybrid/make.code.defn#field=SRCS`) |
| Hybrid/Simple+Entropy | HybridEntropy (Claim ARCH-BUILD-03 · declared · build-surface · Hybrid/Simple+Entropy) (Ev: `build:GRHayLHD/src/HybridEntropy/make.code.defn#field=SRCS`) |
| Tabulated | Tabulated (Claim ARCH-BUILD-04 · declared · build-surface · Tabulated) (Ev: `build:GRHayLHD/src/Tabulated/make.code.defn#field=SRCS`) |
| Tabulated+Entropy | TabulatedEntropy (Claim ARCH-BUILD-05 · declared · build-surface · Tabulated+Entropy) (Ev: `build:GRHayLHD/src/TabulatedEntropy/make.code.defn#field=SRCS`) |

### Non-magnetic contract

Prim2Con carriers and the stress-energy routine visibly set all three magnetic
components to zero. The local interface, schedule, and build lists expose hydrodynamic
evolution.
Evidence (descriptive behavior): `c:GRHayLHD/src/Hybrid/prims_to_conservs.c#symbol=GRHayLHD_hybrid_prims_to_conservs`, `c:GRHayLHD/src/compute_Tmunu.c#symbol=GRHayLHD_compute_Tmunu`

## Sources

- [README](../../../GRHayLHD/README)
- [configuration.ccl](../../../GRHayLHD/configuration.ccl)
- [documentation.tex](../../../GRHayLHD/doc/documentation.tex)
- [interface.ccl](../../../GRHayLHD/interface.ccl)
- [src/Hybrid/make.code.defn](../../../GRHayLHD/src/Hybrid/make.code.defn)
- [prims_to_conservs.c](../../../GRHayLHD/src/Hybrid/prims_to_conservs.c)
- [src/HybridEntropy/make.code.defn](../../../GRHayLHD/src/HybridEntropy/make.code.defn)
- [src/Tabulated/make.code.defn](../../../GRHayLHD/src/Tabulated/make.code.defn)
- [src/TabulatedEntropy/make.code.defn](../../../GRHayLHD/src/TabulatedEntropy/make.code.defn)
- [compute_Tmunu.c](../../../GRHayLHD/src/compute_Tmunu.c)
- [src/make.code.defn](../../../GRHayLHD/src/make.code.defn)

## See Also

- See also: [Variables and Storage](variables-and-storage.md)
