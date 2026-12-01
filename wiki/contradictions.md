# IllinoisGRMHD Issues

## Register

| ID | Claim status | Affected pages | Summary |
| --- | --- | --- | --- |
| `CONTR-0001` | stale | [Affected leaves](#contr-0001) | ThornGuide gives an ET_2024_11 sunset while the tree retains compatibility. |

### CONTR-0001

Kind: contradiction
Disposition: open

Affected pages: [Migration and backward compatibility](integration/migration-and-backward-compatibility.md)

The ThornGuide's migration section gives an `ET_2024_11` sunset.
Evidence (descriptive behavior): `doc:IllinoisGRMHD/doc/documentation.tex#section=Updating Old Parfiles`

The common build still lists both compatibility units. The initializer and data copier
still have local definitions.
Evidence (descriptive behavior): `build:IllinoisGRMHD/src/make.code.defn#field=SRCS`, `c:IllinoisGRMHD/src/backward_compatible_initialize.c#symbol=IllinoisGRMHD_backward_compatible_initialize`, `c:IllinoisGRMHD/src/backward_compatible_data.c#symbol=IllinoisGRMHD_backward_compatible_data`

Both post-initial and post-RHS data copies remain under the active
`ID_converter_ILGRMHD` guard.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_backward_compatible_data?context=CCTK_PostInitial`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_backward_compatible_data?context=MoL_PostRHS`

Legacy state and controls still have local declarations.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/interface.ccl#group=em_psi6phi`, `ccl:IllinoisGRMHD/param.ccl#parameter=conserv_to_prims_debug`

Safe wording: This tree retains the compatibility declarations and implementation. External release support remains unresolved.

Impact: The current-tree migration answer remains confirmed. The sunset is a bounded stale claim.

Authority decision: The build, CCL and C bodies decide current-tree presence. Release policy needs its own evidence.

Trigger: ThornGuide migration wording, legacy controls, compatibility body, schedule, or common build changes.

Resolution check: Obtain the maintainer or release decision and reconcile ThornGuide, CCL, both C functions, the build list, and affected leaf.

## Open Findings

| ID | Kind | Disposition | Affected pages | Summary |
| --- | --- | --- | --- | --- |

## ID History

Retired IDs: `CONTR-0002`

Reserved IDs: None.

Follow the [issue contract](SCHEMA.md#contradiction-contract) when reconciling a claim.

## Sources

- [documentation.tex](../IllinoisGRMHD/doc/documentation.tex)
- [interface.ccl](../IllinoisGRMHD/interface.ccl)
- [param.ccl](../IllinoisGRMHD/param.ccl)
- [schedule.ccl](../IllinoisGRMHD/schedule.ccl)
- [backward_compatible_data.c](../IllinoisGRMHD/src/backward_compatible_data.c)
- [backward_compatible_initialize.c](../IllinoisGRMHD/src/backward_compatible_initialize.c)
- [make.code.defn](../IllinoisGRMHD/src/make.code.defn)
