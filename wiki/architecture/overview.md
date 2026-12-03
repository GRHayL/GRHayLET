# IllinoisGRMHD Overview

> IllinoisGRMHD purpose and source boundaries · Status: confirmed
> Up: [Architecture](index.md)

## Summary

IllinoisGRMHD is documented as a Cactus thorn that evolves general-relativistic
magnetohydrodynamics using GRHayL through the inherited GRHayLib thorn. This
repository supplies CCL surfaces, common runtime code, four EOS/entropy source
families, examples, tests, and checked-in oracle outputs; external library
internals remain outside this KB.

## Detail

### Purpose and Provenance

README `Purpose` and ThornGuide `Introduction` describe a GRMHD evolution thorn
built on GRHayL through GRHayLib; README `Purpose` names its high-resolution
shock-capturing scheme. Both say GRHayL derives or adapts core code from the
original IllinoisGRMHD thorn. README `Purpose` calls that thorn a rewrite of the
Illinois Numerical Relativity group's GRMHD code.
Evidence (descriptive behavior): `doc:IllinoisGRMHD/README#section=1. Purpose`, `doc:IllinoisGRMHD/doc/documentation.tex#section=Introduction`

The README header lists Samuel Cupp, Leonardo Rosa Werneck, Terrence Pierre
Jacques, and Zachariah B. Etienne as authors, lists maintainers, and identifies
BSD-2. The ThornGuide author line names the same four people.

The README `REQUIRED CITATIONS:` section lists required citations, followed by
optional ones.
Evidence (descriptive behavior): `doc:IllinoisGRMHD/README#section=REQUIRED CITATIONS:`

### Repository Shape

- Root `configuration.ccl`, `interface.ccl`, `param.ccl`, and `schedule.ccl`
  declare dependencies, variables/functions, controls, and schedule.
- `doc/` and `README` own local documentation and attribution.
- `src/` contains common integration, magnetic, registration, reconstruction,
  compatibility, and coupling code.
- `src/Hybrid`, `HybridEntropy`, `Tabulated`, and `TabulatedEntropy` contain
  parallel conversion, recovery, boundary, perturbation, source, and flux
  implementations.
- `par/` contains shipped examples. The [test declaration](../validation/test-harness-and-oracles.md#testccl-contract)
  and [file roles](../validation/test-harness-and-oracles.md#file-role-inventory)
  distinguish the inputs, checked-in companions, and reference outputs and give
  the limits of that evidence.

The build declares the common inputs and recursive families. The configuration requires
HDF5 and GRHayL.
Evidence (descriptive behavior): `build:IllinoisGRMHD/src/make.code.defn#field=SRCS`, `build:IllinoisGRMHD/src/make.code.defn#field=SUBDIRS`, `ccl:IllinoisGRMHD/configuration.ccl#requirement=HDF5 GRHayL`

### Responsibility Boundary

Local CCL includes `GRHayLib.h` and inherits `GRHayLib`; local C functions call
`ghl_*` interfaces. This tree decides how IllinoisGRMHD declares, schedules,
assembles, and calls those interfaces. It does not expose or decide GRHayL/
GRHayLib algorithm internals, full supported-method semantics, or transitive
dependency behavior.

### Vector-Potential Intent

README `Purpose` says IllinoisGRMHD evolves staggered vector potential rather
than magnetic fields directly to keep magnetic fields divergence-free across
AMR boundaries, and says uniform-grid results are equivalent to staggered
flux-constrained transport. Treat these as repository-attributed design intent,
not a newly executed divergence/AMR theorem. Exact local placement and curl
construction belong to [Staggered State and Magnetic Reconstruction](../magnetics/staggered-state-and-magnetic-reconstruction.md).
Evidence (descriptive behavior): `doc:IllinoisGRMHD/README#section=1. Purpose`; corroboration: `ccl:IllinoisGRMHD/interface.ccl#group=Ax`, `ccl:IllinoisGRMHD/interface.ccl#group=Ay`, `ccl:IllinoisGRMHD/interface.ccl#group=Az`, `ccl:IllinoisGRMHD/interface.ccl#group=phitilde`

## Sources

- [README](../../IllinoisGRMHD/README)
- [configuration.ccl](../../IllinoisGRMHD/configuration.ccl)
- [documentation.tex](../../IllinoisGRMHD/doc/documentation.tex)
- [interface.ccl](../../IllinoisGRMHD/interface.ccl)
- [make.code.defn](../../IllinoisGRMHD/src/make.code.defn)

## See Also

- See also: [Cactus Surface and Build](cactus-surface-and-build.md)
- See also: [HydroBase, GRHayLib, and Tmunu](../integration/hydrobase-grhaylib-and-tmunu.md)
- See also: [Staggered State and Magnetic Reconstruction](../magnetics/staggered-state-and-magnetic-reconstruction.md)
