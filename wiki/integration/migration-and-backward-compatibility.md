# Migration and Backward Compatibility

> IllinoisGRMHD migration guidance and current compatibility · Status: confirmed
> Up: [Integration](index.md)

## Summary

The ThornGuide documents migration from old IllinoisGRMHD parfiles to
GRHayLib-based controls. The current build manifest lists both compatibility
C files in `SRCS`. The tree also retains deprecated variables and parameters
and declares compatibility schedules gated by `ID_converter_ILGRMHD`.
Release support remains unresolved.

## Detail

### Old-to-new parfile map

Mappings below are ThornGuide migration guidance, not independently inferred
equivalence:
Evidence (normative rule): `doc:IllinoisGRMHD/doc/documentation.tex#section=Updating Old Parfiles`

| Old setting | Documented replacement |
| --- | --- |
| `ID_converter_ILGRMHD::Gamma_Initial` | `GRHayLib::Gamma_ppoly_in[0]` |
| `ID_converter_ILGRMHD::random_seed` | `IllinoisGRMHD::random_seed` |
| `ID_converter_ILGRMHD::random_pert` | `IllinoisGRMHD::random_pert` |
| `ID_converter_ILGRMHD::K_Initial` | `GRHayLib::k_ppoly0` |
| `Convert_to_HydroBase::Convert_to_HydroBase_every` | `IllinoisGRMHD::Convert_to_HydroBase_every` |
| `IllinoisGRMHD::GAMMA_SPEED_LIMIT` | `GRHayLib::max_Lorentz_factor` |
| `IllinoisGRMHD::K_poly` | `GRHayLib::k_ppoly0` |
| `IllinoisGRMHD::rho_b_atm` | `GRHayLib::rho_b_atm` |
| `IllinoisGRMHD::rho_b_max` | `GRHayLib::rho_b_max` |
| `IllinoisGRMHD::Psi6threshold` | `GRHayLib::Psi6threshold` |
| `IllinoisGRMHD::neos` | `GRHayLib::neos` |
| `IllinoisGRMHD::gamma_th` | `GRHayLib::Gamma_th` |
| `IllinoisGRMHD::damp_lorenz` | `GRHayLib::Lorenz_damping_factor` |

Guide says remove thorns `ID_converter_ILGRMHD` and `Convert_to_HydroBase` and
their parameters from updated parfiles. It says
`ID_converter_ILGRMHD::pure_hydro_run` has no direct replacement because
GRHayLHD provides that role. For migrated random perturbation, it additionally
requires `IllinoisGRMHD::perturb_initial_data` to trigger operation.

Guide marks `IllinoisGRMHD::tau_atm` and
`IllinoisGRMHD::conserv_to_prims_debug` for removal: first is described as
automatically computed by GRHayLib; second feature as unavailable. It also
marks `verbose` options `essential` and `essential+iteration output` deprecated.
Current `param.ccl` still accepts all of these.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/param.ccl#parameter=tau_atm`, `ccl:IllinoisGRMHD/param.ccl#parameter=conserv_to_prims_debug`, `ccl:IllinoisGRMHD/param.ccl#parameter=verbose`

### Magnetic-definition migration

ThornGuide describes normalization by `(4*pi)^(-1/2)` and asks consumers to use
exported `Bvec` directly. It identifies a revision difference in external smallbPoynET.
Evidence (normative rule): `doc:IllinoisGRMHD/doc/documentation.tex#section=Updating Old Parfiles`

See the [ingress](hydrobase-grhaylib-and-tmunu.md#hydrobase-ingress) and [egress](hydrobase-grhaylib-and-tmunu.md#hydrobase-egress-and-cadence) definitions for the local factor and parameter controls.

### Compatibility retained in current tree

`src/make.code.defn` includes both `backward_compatible_initialize.c` and
`backward_compatible_data.c` in current source list.
Evidence (scientific/interface requirement): `build:IllinoisGRMHD/src/make.code.defn#field=SRCS`

`interface.ccl` retains deprecated `psi6phi`, `rho_b`, `P`, and `Bx/By/Bz`
grid functions.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#group=em_psi6phi`, `ccl:IllinoisGRMHD/interface.ccl#group=grmhd_primitives_allbutBi`, `ccl:IllinoisGRMHD/interface.ccl#group=grmhd_primitives_Bi`

`param.ccl` retains the ten deprecated controls listed in the
[deprecated parameter inventory](parameters-and-runtime-controls.md#deprecated-illinoisgrmhd-controls).

All compatibility scheduling is under
`CCTK_IsThornActive("ID_converter_ILGRMHD")`:

- storage for deprecated groups is enabled;
- `IllinoisGRMHD_backward_compatible_initialize` is declared at `CCTK_WRAGH`
  with `GLOBAL` option;
- `IllinoisGRMHD_backward_compatible_data` is declared at `CCTK_PostInitial`
  and in `MoL_PostRHS`;
- HydroBase egress is declared at initial conversion and `CCTK_ANALYSIS`;
- non-entropy Hybrid evolution functions are declared in variant groups.

Initializer checks allocation of zero-initialized GRHayL parameter/EOS
structures, rejects `neos>1`, checks EOS initialization status, and
sets a fixed compatibility configuration including Noble2D primary and Font1D
first backup, no entropy or temperature evolution, and hybrid EOS setup from
deprecated parameters. These are visible call inputs, not claims about GRHayL
algorithms.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/backward_compatible_initialize.c#symbol=IllinoisGRMHD_backward_compatible_initialize`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_backward_compatible_initialize`

Data copier assigns HydroBase `rho/press`, centered B, and `phitilde` into
deprecated `rho_b/P`, `Bx/By/Bz`, and `psi6phi`. Conversion routine separately
uses the old-thorn cadence lookup only in its diagnostic wrapper;
mandatory compatibility initialization is cadence-independent. The wrapper
bypasses diagnostic cadence when NRPyLeakageET is active. With leakage inactive,
it checks whether old `Convert_to_HydroBase` thorn is active and, if so, reads its
cadence dynamically, checking availability and nonpositive cadence before modulo.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/backward_compatible_data.c#symbol=IllinoisGRMHD_backward_compatible_data`, `c:IllinoisGRMHD/src/convert_IllinoisGRMHD_to_HydroBase.c#symbol=IllinoisGRMHD_convert_HydroBase_diagnostics`

Neither `configuration.ccl` nor current source list establishes availability
of old thorns. Schedule gate only describes behavior if active.

The legacy data-copy routine has separate post-initial and post-RHS declarations inside
the active-thorn gate.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_backward_compatible_data?context=CCTK_PostInitial`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_backward_compatible_data?context=MoL_PostRHS`

### Sunset statement versus release support

ThornGuide says backward compatibility “ends in the `ET_2024_11` release.”
Current code/build/CCL decide what this checkout contains and can declare for
scheduling; they do not prove what any released toolkit includes, supports,
or will remove. `CONTR-0001` remains stale documentation conflict until a
maintainer/release decision and source/documentation reconciliation resolves
it.
Evidence (descriptive behavior): `doc:IllinoisGRMHD/doc/documentation.tex#section=Updating Old Parfiles`, `build:IllinoisGRMHD/src/make.code.defn#field=SRCS`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_backward_compatible_initialize`

Claim status: stale; contradiction: CONTR-0001.
[Sunset disagreement](../contradictions.md#contr-0001)

## Sources

- [documentation.tex](../../IllinoisGRMHD/doc/documentation.tex)
- [interface.ccl](../../IllinoisGRMHD/interface.ccl)
- [param.ccl](../../IllinoisGRMHD/param.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [backward_compatible_data.c](../../IllinoisGRMHD/src/backward_compatible_data.c)
- [backward_compatible_initialize.c](../../IllinoisGRMHD/src/backward_compatible_initialize.c)
- [convert_IllinoisGRMHD_to_HydroBase.c](../../IllinoisGRMHD/src/convert_IllinoisGRMHD_to_HydroBase.c)
- [make.code.defn](../../IllinoisGRMHD/src/make.code.defn)

## See Also

- See also: [Parameters and Runtime Controls](parameters-and-runtime-controls.md)
- See also: [Cactus Surface and Build](../architecture/cactus-surface-and-build.md)
- See also: [HydroBase, GRHayLib, and Tmunu](hydrobase-grhaylib-and-tmunu.md)
