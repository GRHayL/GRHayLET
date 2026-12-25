# State and EOS Modes

> IllinoisGRMHD state, EOS and entropy dispatch · Status: confirmed
> Up: [Evolution](index.md)

## Summary

IllinoisGRMHD declares one five-component hydrodynamic conservative group.
For locally handled `EOS_type` values `Hybrid`, `Simple`, and `Tabulated`, the
primary `EOS_type`/`evolve_entropy` selector tree chooses one of four source
families. `Simple` follows the Hybrid branch, so `Simple` with entropy
evolution selects `HybridEntropy`. No local catch-all establishes a family for
another shared-selector value. An active `ID_converter_ILGRMHD` branch may
independently add non-entropy Hybrid scheduling; details belong to
[Schedule Lifecycle](../architecture/schedule-lifecycle.md) and
[Migration and Backward Compatibility](../integration/migration-and-backward-compatibility.md).

## Detail

### State roles

- `grmhd_conservatives` evolves `rho_star`, `tau`, and the three `Stilde`
  components with three timelevels. `grmhd_conservatives_rhs` and
  `grmhd_flux_temps` hold their RHS and face-flux data.
- `grmhd_velocities` holds IllinoisGRMHD's primitive `v^i=u^i/u^0`; `u0`
  supports later consumers. Density, pressure, internal energy, entropy,
  electron fraction, and temperature are inherited HydroBase fields used as
  applicable to each family. Hybrid/Simple entropy uses a separate
  `hybrid_entropy` proxy; HydroBase entropy is marked unavailable with NaN.
- `ent_star` and `ent_star_rhs` receive scheduled storage only when
  `evolve_entropy` is true; `ent_star_flux` is stored unconditionally and is
  repeated in that conditional storage block. `Ye_star` and `Ye_star_rhs`
  receive scheduled storage only when `EOS_type` is `Tabulated`;
  `Ye_star_flux` is stored unconditionally and is repeated in that
  conditional storage block.
- Reconstructed-state temporaries hold left/right velocities and staggered B
  data shared by hydro and induction work. Exact A/B placement belongs to
  [Staggered State and Magnetic Reconstruction](../magnetics/staggered-state-and-magnetic-reconstruction.md).

The interface declares the common conservatives and separate electron-fraction and
entropy fields.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#group=grmhd_conservatives`, `ccl:IllinoisGRMHD/interface.ccl#group=Ye_star`, `ccl:IllinoisGRMHD/interface.ccl#group=ent_star`

### Primary handoff for locally handled selectors

| `EOS_type` selector | `evolve_entropy` | Scheduled/build family | Carried extras |
| --- | --- | --- | --- |
| `Hybrid` or `Simple` | false | `src/Hybrid/`; `IllinoisGRMHD_hybrid_*` | no entropy or electron-fraction conservative |
| `Hybrid` or `Simple` | true | `src/HybridEntropy/`; `IllinoisGRMHD_hybrid_entropy_*` | thorn-owned `hybrid_entropy`; `ent_star`, entropy RHS, and entropy flux |
| `Tabulated` | false | `src/Tabulated/`; `IllinoisGRMHD_tabulated_*` | primitive `Y_e` and `temperature`; `Ye_star`, electron-fraction RHS, and flux |
| `Tabulated` | true | `src/TabulatedEntropy/`; `IllinoisGRMHD_tabulated_entropy_*` | the Tabulated extras; `HydroBase::entropy`; `ent_star`, entropy RHS, and entropy flux |

Each branch schedules its own Prim2Con, Con2Prim, matter-boundary, source,
flux, initial-perturbation, and conservative-perturbation function. All four
directories are also independently listed in the common build. These are
declared handoffs, not evidence that any branch was executed by a fixture.
The primary tree has no catch-all after its `Hybrid`/`Simple` and `Tabulated`
conditions. Separately, an active `ID_converter_ILGRMHD` condition schedules
the non-entropy Hybrid family without an `EOS_type` or `evolve_entropy` guard.
The shared selector defaults and behavior of any other selector value live
outside this thorn and are not inferred.

The selector and entropy flags route the declared schedule to the applicable family.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/param.ccl#parameter=EOS_type`, `ccl:IllinoisGRMHD/param.ccl#parameter=evolve_entropy`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_entropy_prims_to_conservs`

### Per-family dataflow differences

- Every Prim2Con function assembles rho, pressure, velocity, and centered B.
  Entropy families additionally assemble/write entropy; tabulated families
  additionally assemble/write `Y_e` and temperature. Their computed
  conservatives add `ent_star`, `Ye_star`, or both.
- Source initialization sets `rho_star_rhs` to zero. It also zeros each
  enabled advected-extra RHS (`ent_star_rhs`, `Ye_star_rhs`) before flux
  contributions. Primitive source input carries the same family extras.
- PPM reconstructs rho, pressure, transverse B, and velocities in every
  family. HybridEntropy also reconstructs entropy; Tabulated reconstructs
  `Y_e`; TabulatedEntropy reconstructs both. Tabulated code seeds face
  temperature from the current cell and locally calls the tabulated
  pressure-to-thermodynamics routine after bounds enforcement. Hybrid code
  supplies a locally calculated effective Gamma to density steepening;
  tabulated code supplies `1.0` per its source comment.
- Family-specific GRHayL characteristic-speed, HLLE-flux, limiting, EOS, and
  inversion calls are treated only as call boundaries here. Their external
  implementations are not inferred.

The [build manifest matrix](../architecture/cactus-surface-and-build.md#build-inputs)
owns the common and per-family source lists. Reconcile build, dispatch, and
the following operation owners when one family changes.

- [Primitive conversion and conservative publication](primitive-conservative-conversion.md#prim2con-kernel)
- [RHS source and flux families](reconstruction-fluxes-and-sources.md#metric-and-source-stage)
- [Recovery and recomputation](con2prim-recovery-and-diagnostics.md#recovery-ladder-shared-by-all-families)
- [Family coverage](../validation/balsara-and-tov-cases.md#selector-and-coverage-limits)

Impact (illinoisgrmhd-hybrid): Recheck core carriers, source initialization, and flux inputs against Hybrid/Simple dispatch.
Impact (illinoisgrmhd-hybrid-entropy): Recheck native proxy state and entropy coverage if the HybridEntropy body changes.
Impact (illinoisgrmhd-tabulated): Recheck electron-fraction carriers and face thermodynamics against Tabulated dispatch and coverage.
Impact (illinoisgrmhd-tabulated-entropy): Recheck the entropy and electron-fraction gridfunctions and the reconstructed face entropy.

For source-list changes, recheck these dispatch choices against the
[common and per-family build inputs](../architecture/cactus-surface-and-build.md#build-inputs).

### Supported entropy boundary and Simple thermodynamics

At `CCTK_WRAGH`, `IllinoisGRMHD_check_eos_support` follows modern or legacy
GRHayL initialization. Hybrid entropy requires `neos=1` and
`Gamma_th=Gamma_ppoly[0]`. Simple entropy uses the same internal proxy
machinery. The routine also rejects `Palenzuela1D` and `Palenzuela1D_entropy`
as the main or any backup recovery routine when `EOS_type` is `Simple`.
No claim is made that an accepted mode evolved successfully.

Tabulated entropy evolution has no startup restriction:
`IllinoisGRMHD_check_eos_support` tests neither the GRHayL version nor
`HydroBase::initial_entropy` nor `evolve_temperature`.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/check_eos_support.c#symbol=IllinoisGRMHD_check_eos_support`

The ThornGuide states that, with a tabulated EOS and `evolve_entropy=yes`,
`HydroBase::entropy` holds the table's entropy per baryon, that this mode needs
a GRHayL version that includes its pull request 136 and a
`HydroBase::initial_entropy` other than `"none"`, and that
`Palenzuela1D_entropy` uses the entropy only with `evolve_temperature=yes`.
Evidence (normative rule): `doc:IllinoisGRMHD/doc/documentation.tex#section=Supported entropy and recovery contracts`

For Simple EOS, the installed callback computes epsilon, h, and sound speed
directly from pressure/density and Gamma. Other EOS calls delegate to the
original callback. This avoids auxiliary cold-curve subtraction in the enthalpy and
sound-speed evaluation only; it does not modify GRHayL recovery internals.
Evidence (scientific/interface requirement): `c:IllinoisGRMHD/src/check_eos_support.c#symbol=IllinoisGRMHD_check_eos_support`, `c:IllinoisGRMHD/src/check_eos_support.c#symbol=IllinoisGRMHD_compute_h_and_cs2`

## Sources

- [documentation.tex](../../IllinoisGRMHD/doc/documentation.tex)
- [interface.ccl](../../IllinoisGRMHD/interface.ccl)
- [param.ccl](../../IllinoisGRMHD/param.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [check_eos_support.c](../../IllinoisGRMHD/src/check_eos_support.c)

## See Also

- See also: [Cactus Surface and Build](../architecture/cactus-surface-and-build.md)
- See also: [Primitive-Conservative Conversion](primitive-conservative-conversion.md)
- See also: [Reconstruction, Fluxes, and Sources](reconstruction-fluxes-and-sources.md)
