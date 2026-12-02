# Parameters and Runtime Controls

> IllinoisGRMHD local parameters and shared selectors · Status: confirmed
> Up: [Integration](index.md)

## Summary

`param.ccl` declares IllinoisGRMHD-owned parameters and consumes two shared
GRHayLib selectors. Tables below preserve declared type, legal range or
keywords, default, and explicit steerability. “Not declared” means this file
has no `STEERABLE` clause; no external default is invented.

## Detail

### Current IllinoisGRMHD controls

For `CCTK_BOOLEAN` rows, `param.ccl` has an empty explicit range block; table
uses “boolean” for standard CCL boolean values rather than inventing entries.

| Parameter | Type | Legal values/range | Default | Steerability | Local role |
| --- | --- | --- | --- | --- | --- |
| `Convert_to_HydroBase_every` | `INT` | `0:*` | `0` | `RECOVER` | Local cadence control. See the [analysis guards and cadence](hydrobase-grhaylib-and-tmunu.md#diagnostic-consumers-and-legacy-cadence). |
| `update_Tmunu` | `CCTK_BOOLEAN` | boolean | `yes` | `RECOVER` | Gates `AddToTmunu` routine and MoL constrained-group registration. |
| `rescale_magnetics` | `CCTK_BOOLEAN` | boolean | `yes` | not declared | Selects legacy Avec division by `sqrt(4*pi)` on ingress; Bvec egress is always canonical. |
| `Symmetry` | `KEYWORD` | `none` | `none` | not declared | Only public keyword is `none`; description says equatorial support is in progress. |
| `Sym_Bz` | `REAL` | `-1.0:1.0` | `1.0` | not declared | Supplies z parity factors in magnetic/symmetry code. Description asks for `+1` or `-1`, while syntactic range spans interval. |
| `Matter_BC` | `KEYWORD` | `copy`, `outflow`, `frozen` | `outflow` | not declared | Selects matter boundary behavior. |
| `EM_BC` | `KEYWORD` | `copy`, `frozen` | `copy` | not declared | Selects electromagnetic boundary behavior. |
| `verbose` | `KEYWORD` | `no`, `yes`, `essential`, `essential+iteration output` | `yes` | `ALWAYS` | Current recovery files test only `yes`; latter two keywords are declared deprecated. |
| `random_seed` | `INT` | `0:99999999` | `0` | `ALWAYS` | Seeds the counter-based perturbation generator. |
| `random_pert` | `REAL` | `*:*` | `0` | `ALWAYS` | Multiplicative perturbation magnitude. |
| `perturb_initial_data` | `CCTK_BOOLEAN` | boolean | `no` | not declared | Gates synchronized primitive/potential perturbation after ingress and before the magnetic curl. |
| `perturb_every_con2prim` | `CCTK_BOOLEAN` | boolean | `no` | `ALWAYS` | Gates conservative perturbation before each recurring `IllinoisGRMHD_Con2Prim` recovery. |

Frozen matter and EM modes must be selected together; `IllinoisGRMHD_InitSymBound`
errors if exactly one is `frozen`. Detailed algorithms belong to
[Matter Boundaries and Perturbations](../evolution/matter-boundaries-and-perturbations.md)
and [Electromagnetic Boundaries and Symmetry](../magnetics/electromagnetic-boundaries-and-symmetry.md).

The [ingress normalization](hydrobase-grhaylib-and-tmunu.md#hydrobase-ingress)
and [egress cadence](hydrobase-grhaylib-and-tmunu.md#diagnostic-consumers-and-legacy-cadence)
define the converter behavior behind the declarations. Reconcile those
operations and their schedule guards together when these controls change.

The legacy rescaling and diagnostic cadence defaults are separate declarations.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/param.ccl#parameter=rescale_magnetics`, `ccl:IllinoisGRMHD/param.ccl#parameter=Convert_to_HydroBase_every`

### Deprecated IllinoisGRMHD controls

These remain declared. Most are consumed only by retained
`ID_converter_ILGRMHD` compatibility initializer; `tau_atm` and
`conserv_to_prims_debug` have no non-declaration use in current tree.

| Parameter | Type | Legal values/range | Default | Steerability | Current local use |
| --- | --- | --- | --- | --- | --- |
| `GAMMA_SPEED_LIMIT` | `REAL` | `1:*` (description says positive `>1`) | `10.0` | not declared | Compatibility initializer argument. |
| `tau_atm` | `REAL` | `0:*` | `1e100` | `ALWAYS` | No current C use; ThornGuide says replacement is automatic in GRHayLib. |
| `rho_b_atm` | `REAL` | `*:*` | `1e200` | `ALWAYS` | Compatibility hybrid-EOS initialization. |
| `rho_b_max` | `REAL` | `0:*` | `1e300` | `ALWAYS` | Compatibility hybrid-EOS initialization. |
| `conserv_to_prims_debug` | `INT` | `0:1` | `0` | `ALWAYS` | No current C use; ThornGuide says feature is unavailable. |
| `Psi6threshold` | `REAL` | `*:*` | `1e100` | `ALWAYS` | Compatibility parameter initialization. |
| `neos` | `INT` | `1:10` | `1` | not declared | Compatibility initializer errors for values above one, then supplies hybrid-EOS initialization. |
| `gamma_th` | `REAL` | `0:*`; discrete `-1` sentinel described as forbidden | `-1` | not declared | Compatibility polytropic and thermal gamma input; sentinel default is intended to force explicit old-parfile setting. |
| `K_poly` | `REAL` | `0:*` | `1.0` | not declared | Compatibility hybrid-EOS initialization. |
| `damp_lorenz` | `REAL` | `*:*` | `0.0` | `ALWAYS` | Compatibility parameter initialization. |

Migration replacements and retained compatibility activation belong to
[Migration and Backward Compatibility](migration-and-backward-compatibility.md).

The compatibility initializer consumes deprecated EOS controls from the declared
parameter surface.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/param.ccl#parameter=neos`, `c:IllinoisGRMHD/src/backward_compatible_initialize.c#symbol=IllinoisGRMHD_backward_compatible_initialize`, `doc:IllinoisGRMHD/doc/documentation.tex#section=Updating Old Parfiles`

### Shared selectors consumed here

| Shared parameter | Local declaration | Local behavior | Unknown at this boundary |
| --- | --- | --- | --- |
| `GRHayLib::EOS_type` | `USES KEYWORD EOS_type` | `Simple` or `Hybrid` selects hybrid family; `Tabulated` selects tabulated family and enables `Ye_star` storage. | Owner's legal keyword set, default, and steerability are not declared here. |
| `GRHayLib::evolve_entropy` | `USES CCTK_BOOLEAN evolve_entropy` | True enables entropy storage and entropy variant within selected EOS family. | Owner's default and steerability are not declared here. |

IllinoisGRMHD `schedule.ccl` contains no final catch-all family for an
`EOS_type` outside its tested strings. This describes local schedule selection,
and leaves the owner's public parameter contract external. The
[case selector coverage](../validation/balsara-and-tov-cases.md#selector-and-coverage-limits)
distinguishes the explicit assignments from that shared default.
Impact (illinoisgrmhd-hybrid): Recheck Simple/Hybrid recovery control reads and the usage limits on local verbose keywords.
Impact (illinoisgrmhd-example-parfiles): Recheck explicit selector and rescaling assignments against their declared defaults.
Impact (illinoisgrmhd-test-parfiles): Recheck test-wrapper selector and matter-boundary assignments against the local control defaults.

The parameter file consumes EOS and entropy selectors. Their external defaults require
the owning interface.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/param.ccl#parameter=EOS_type`, `ccl:IllinoisGRMHD/param.ccl#parameter=evolve_entropy`

### Interaction ownership

- `update_Tmunu`, rescaling, velocity conversion, and cadence:
  [ingress normalization](hydrobase-grhaylib-and-tmunu.md#hydrobase-ingress),
  [egress](hydrobase-grhaylib-and-tmunu.md#hydrobase-egress-and-cadence),
  [cadence](hydrobase-grhaylib-and-tmunu.md#diagnostic-consumers-and-legacy-cadence),
  and [Tmunu handoff](hydrobase-grhaylib-and-tmunu.md#tmunu-handoff).
  Recheck the guards and consuming schedules when the declarations change.
- EOS/entropy family schedule selection:
  [State and EOS Modes](../evolution/state-and-eos-modes.md).
- Matter boundary and perturbation behavior:
  [Matter Boundaries and Perturbations](../evolution/matter-boundaries-and-perturbations.md).
- EM boundary and symmetry behavior:
  [Electromagnetic Boundaries and Symmetry](../magnetics/electromagnetic-boundaries-and-symmetry.md).

See [the diagnostic consumer and cadence definition](hydrobase-grhaylib-and-tmunu.md#diagnostic-consumers-and-legacy-cadence) for the zero guard, leakage bypass, and legacy lookup.

## Sources

- [documentation.tex](../../IllinoisGRMHD/doc/documentation.tex)
- [param.ccl](../../IllinoisGRMHD/param.ccl)
- [backward_compatible_initialize.c](../../IllinoisGRMHD/src/backward_compatible_initialize.c)

## See Also

- See also: [Migration and Backward Compatibility](migration-and-backward-compatibility.md)
- Example: [Balsara and TOV Cases](../validation/balsara-and-tov-cases.md)
- See also: [Schedule Lifecycle](../architecture/schedule-lifecycle.md)
