# GRHayLHD Issues

> Page status: reviewed

## Register

| ID | Claim status | Affected pages | Summary |
| --- | --- | --- | --- |
| `GRH-0012` | contested | [Affected leaves](#grh-0012) | Primitive perturbation declares eps access absent in all four bodies. |
| `GRH-0013` | contested | [Affected leaves](#grh-0013) | Prim2Con declares an eps read and all four bodies omit the load. |

### GRH-0012

Kind: mismatch
Disposition: open

Affected pages: [Perturbations and diagnostics](evolution/perturbations-and-diagnostics.md)

Primitive perturbation schedules declare `HydroBase::eps` reads and writes, while four
visible primitive perturbation bodies neither read nor assign `eps`.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_perturb_primitives`, `c:GRHayLHD/src/Hybrid/perturb_primitives.c#symbol=GRHayLHD_hybrid_perturb_primitives`

HybridEntropy also declares `eps` reads and writes, while its primitive perturbation
body omits both.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_entropy_perturb_primitives`, `c:GRHayLHD/src/HybridEntropy/perturb_primitives.c#symbol=GRHayLHD_hybrid_entropy_perturb_primitives`

Tabulated also declares `eps` reads and writes, while its primitive perturbation body
omits both.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_perturb_primitives`, `c:GRHayLHD/src/Tabulated/perturb_primitives.c#symbol=GRHayLHD_tabulated_perturb_primitives`

TabulatedEntropy also declares `eps` reads and writes, while its primitive perturbation
body omits both.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_entropy_perturb_primitives`, `c:GRHayLHD/src/TabulatedEntropy/perturb_primitives.c#symbol=GRHayLHD_tabulated_entropy_perturb_primitives`

Safe wording: Declared and visible read/write sets differ; no runtime scheduler effect is asserted.

Impact: May overstate dependencies and writes to framework tooling.

Authority decision: The CCL decides declared dependencies. The owning C body decides access visible in the implementation.

Trigger: Schedule declaration or perturbation body changes.

Resolution check: Reconcile all four primitive `READS`/`WRITES` sets with their bodies, then inspect every family.

### GRH-0013

Kind: mismatch
Disposition: open

Affected pages: [Primitive conservative conversion](evolution/primitive-conservative-conversion.md)

All four Prim2Con schedules declare `HydroBase::eps` reads, while none of four visible
bodies loads `eps[index]` into `prims`; every body later writes `prims.eps`.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_prims_to_conservs`, `c:GRHayLHD/src/Hybrid/prims_to_conservs.c#symbol=GRHayLHD_hybrid_prims_to_conservs`

HybridEntropy declares an `eps` read. Its body omits the indexed load into `prims` and
writes back `prims.eps`.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_entropy_prims_to_conservs`, `c:GRHayLHD/src/HybridEntropy/prims_to_conservs.c#symbol=GRHayLHD_hybrid_entropy_prims_to_conservs`

Tabulated declares an `eps` read. Its body omits the indexed load into `prims` and
writes back `prims.eps`.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_prims_to_conservs`, `c:GRHayLHD/src/Tabulated/prims_to_conservs.c#symbol=GRHayLHD_tabulated_prims_to_conservs`

TabulatedEntropy declares an `eps` read. Its body omits the indexed load into `prims`
and writes back `prims.eps`.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_entropy_prims_to_conservs`, `c:GRHayLHD/src/TabulatedEntropy/prims_to_conservs.c#symbol=GRHayLHD_tabulated_entropy_prims_to_conservs`

Safe wording: Declared and visible read sets differ; no runtime scheduler or numerical effect is asserted.

Impact: May overstate a framework dependency while leaving limited-output provenance ambiguous.

Authority decision: The CCL decides declared dependencies. The owning C body decides access visible in the implementation.

Trigger: Prim2Con declaration or body changes.

Resolution check: Reconcile `eps` input handling and inspect all four schedules and bodies.

## Open Findings

| ID | Kind | Disposition | Affected pages | Summary |
| --- | --- | --- | --- | --- |
| `GRH-0001` | unresolved-limit | open | [Affected leaves](#grh-0001) | Only none is selectable. Local equatorial paths remain dormant. |
| `GRH-0007` | lifecycle-ambiguity | open | [Affected leaves](#grh-0007) | Always-steerable update_Tmunu crosses setup-conditional registration. |
| `GRH-0009` | provenance-ambiguity | open | [Affected leaves](#grh-0009) | Balsara0 companion and oracle headers name different input paths. |
| `GRH-0010` | provenance-ambiguity | open | [Affected leaves](#grh-0010) | The TOV companion names an input. The oracle header identifies the writer. |

### GRH-0001

Kind: unresolved-limit
Disposition: open

Affected pages: [Matter boundaries and symmetry](evolution/matter-boundaries-and-symmetry.md), [Parameters and configurations](integration/parameters-and-configurations.md)

The public parameter admits only `none`. An equatorial setup case remains visible in
the C body.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=Symmetry`, `c:GRHayLHD/src/InitSymBound.c#symbol=GRHayLHD_InitSymBound`

Safe wording: Only `none` is locally selectable; equatorial code is dormant.

Impact: Prevents unsupported symmetry claims.

Trigger: Parameter or implementation changes.

Resolution check: Add matching local selectable declaration and statically reconcile every branch.

### GRH-0007

Kind: lifecycle-ambiguity
Disposition: open

Affected pages: [ADM, MoL, and Tmunu Contracts](integration/adm-mol-tmunu-contracts.md), [Parameters and configurations](integration/parameters-and-configurations.md)

`param.ccl` declares `update_Tmunu` as `STEERABLE=ALWAYS`.
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=update_Tmunu`

The schedule declares the contribution and the C body requests constrained registration
conditionally on `update_Tmunu`.
Evidence (descriptive behavior): `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_compute_Tmunu`, `c:GRHayLHD/src/MoL_registration.c#symbol=GRHayLHD_RegisterVars`

Safe wording: Runtime steering effect is externally unresolved.

Impact: Registration and scheduled contribution may not share lifecycle.

Trigger: Parameter or schedule/registration changes.

Resolution check: Provide local lifecycle semantics or a test showing supported steering transitions.

### GRH-0009

Kind: provenance-ambiguity
Disposition: open

Affected pages: [Parameters and configurations](integration/parameters-and-configurations.md), [Test inventory and oracles](validation/test-inventory-and-oracles.md), [Coverage gaps](validation/coverage-gaps.md)

Balsara0 companion and oracle headers name different input paths.
Evidence (generated evidence): `oracle:GRHayLHD/test/Balsara0/rho.x.asc#file`, `par:GRHayLHD/test/Balsara0/Balsara0.par#file`

Safe wording: Assertions do not prove identity with current authored input, companion-to-oracle production, chronology, or a shared chain.

Impact: Limits reproducibility claims.

Trigger: New provenance evidence.

Resolution check: Supply an admissible local generation record tying exact current input, companion, oracle, and artifact chronology.

### GRH-0010

Kind: provenance-ambiguity
Disposition: open

Affected pages: [Parameters and configurations](integration/parameters-and-configurations.md), [Test inventory and oracles](validation/test-inventory-and-oracles.md), [Coverage gaps](validation/coverage-gaps.md)

The TOV companion names an input. The oracle header identifies the writer.
Evidence (generated evidence): `oracle:GRHayLHD/test/TOV/hydrobase-rho.x.asc#file`, `par:GRHayLHD/test/TOV/TOV.par#file`

Safe wording: Checked-in files do not prove identity with current authored input, companion-to-oracle production, chronology, or a shared chain.

Impact: Limits reproducibility claims.

Trigger: New provenance evidence.

Resolution check: Supply an admissible local generation record tying exact current input, companion, oracle, and artifact chronology.

## ID History

Retired IDs: `GRH-0002`, `GRH-0003`, `GRH-0004`, `GRH-0005`, `GRH-0006`, `GRH-0008`, `GRH-0011`, `GRH-0014`

Reserved IDs: None.

Follow the [issue contract](../SCHEMA.md#contradiction-contract) when reconciling a claim.

## Sources

- [param.ccl](../../GRHayLHD/param.ccl)
- [schedule.ccl](../../GRHayLHD/schedule.ccl)
- [src/Hybrid/perturb_primitives.c](../../GRHayLHD/src/Hybrid/perturb_primitives.c)
- [src/Hybrid/prims_to_conservs.c](../../GRHayLHD/src/Hybrid/prims_to_conservs.c)
- [src/HybridEntropy/perturb_primitives.c](../../GRHayLHD/src/HybridEntropy/perturb_primitives.c)
- [src/HybridEntropy/prims_to_conservs.c](../../GRHayLHD/src/HybridEntropy/prims_to_conservs.c)
- [InitSymBound.c](../../GRHayLHD/src/InitSymBound.c)
- [MoL_registration.c](../../GRHayLHD/src/MoL_registration.c)
- [src/Tabulated/perturb_primitives.c](../../GRHayLHD/src/Tabulated/perturb_primitives.c)
- [src/Tabulated/prims_to_conservs.c](../../GRHayLHD/src/Tabulated/prims_to_conservs.c)
- [src/TabulatedEntropy/perturb_primitives.c](../../GRHayLHD/src/TabulatedEntropy/perturb_primitives.c)
- [src/TabulatedEntropy/prims_to_conservs.c](../../GRHayLHD/src/TabulatedEntropy/prims_to_conservs.c)
- [Balsara0.par](../../GRHayLHD/test/Balsara0/Balsara0.par)
- [rho.x.asc](../../GRHayLHD/test/Balsara0/rho.x.asc)
- [TOV.par](../../GRHayLHD/test/TOV/TOV.par)
- [hydrobase-rho.x.asc](../../GRHayLHD/test/TOV/hydrobase-rho.x.asc)
