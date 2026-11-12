# GRHayLET Knowledge Base

This root selects among evidence-isolated knowledge-base branches. Each branch
admits only its matching source tree as domain evidence; no branch is authority
for another.

## Borda Panel

Skip cross-model review unless explicitly requested; never ask whether to run it.
A requested Borda panel (N independent agents that rank each other's reports),
including "use borda" or "run borda", uses `.agents/skills/borda/SKILL.md`.
Read that skill before starting. It requires a task, N of at least 2, and an
output filename. Ask for a missing task or N; infer an unused output path when
omitted, subject to repository rules. Borda itself imposes no naming restrictions.
Merely mentioning, auditing, or editing the skill does not activate a panel.
Borda produces one document; code changes appear only as proposed patches in
that document. Its procedure is separate from `.agents/review-protocol.md`.

## Branch Selector

| Branch | Exclusive evidence scope | Start here |
| --- | --- | --- |
| IllinoisGRMHD | `IllinoisGRMHD/**` | [IllinoisGRMHD routes](#illinoisgrmhd-knowledge-base) |
| GRHayLHD | `GRHayLHD/**` | [GRHayLHD routes](wiki/grhaylhd/index.md) |
| GRHayLID | `GRHayLID/**` | [GRHayLID routes](wiki/grhaylid/index.md) |

## GRHayLHD Router

| Go to | Use it for |
| --- | --- |
| [Architecture](wiki/grhaylhd/architecture/index.md) | Purpose, build surface, variables, storage, and declared schedule lifecycle. |
| [Evolution](wiki/grhaylhd/evolution/index.md) | EOS/entropy modes, conversion, recovery, RHS, matter boundaries, symmetry, perturbations, and diagnostics. |
| [Integration](wiki/grhaylhd/integration/index.md) | HydroBase, GRHayLib, ADM, MoL, Tmunu, parameters, and configurations. |
| [Validation](wiki/grhaylhd/validation/index.md) | Test declarations, parfiles, checked-in observations, provenance limits, and coverage gaps. |
| [Catalog](wiki/grhaylhd/catalog.md) | Exact namespaced page inventory and query aliases. |
| [Glossary](wiki/grhaylhd/glossary.md) | Canonical recurring terms and their owner pages. |
| [Workflows](wiki/grhaylhd/workflows.md) | Source registration, reconciliation, verification, and publication. |
| [Schema](wiki/grhaylhd/SCHEMA.md) | Page, claim, issue, locator, registry, and publication contracts. |
| [Sources](raw/grhaylhd/SOURCES.md) | Source identity, ownership, provenance class, lifecycle, and ingest state. |
| [Source Map](wiki/grhaylhd/source-map.md) | Canonical source-to-page evidence edges and next actions. |
| [Issues](wiki/grhaylhd/contradictions.md) | Open mismatches, hazards, and ambiguities. |
| [Lint Checks](wiki/grhaylhd/lint/CHECKS.md) | Deterministic checks and the manual proof boundary. |

## GRHayLHD Task Shortcuts

| Task | Read first |
| --- | --- |
| Understand purpose, build shape, variables, or declared scheduling | [Architecture](wiki/grhaylhd/architecture/index.md) |
| Change EOS/entropy modes, conversion, recovery, RHS, matter BCs, or perturbations | [Evolution](wiki/grhaylhd/evolution/index.md) |
| Use HydroBase/GRHayLib/ADM/MoL/Tmunu or inspect parameters | [Integration](wiki/grhaylhd/integration/index.md) |
| Inspect tests, tolerances, parfiles, or checked-in observations | [Validation](wiki/grhaylhd/validation/index.md) |
| Maintain the GRHayLHD branch | [Workflows](wiki/grhaylhd/workflows.md) |

## GRHayLID Router

| Go to | Use it for |
| --- | --- |
| [Architecture](wiki/grhaylid/architecture/index.md) | Purpose, build surface, owned-state boundary, and declared schedule lifecycle. |
| [Initial Data](wiki/grhaylid/initial-data/index.md) | One- and three-dimensional setups, magnetic initialization, and standalone beta-equilibrium and entropy features. |
| [Integration](wiki/grhaylid/integration/index.md) | HydroBase keyword extensions, GRHayLib boundary, parameters, and configurations. |
| [Validation](wiki/grhaylid/validation/index.md) | Checked-in test absence, coverage gaps, and ranked evidence proposals. |
| [Catalog](wiki/grhaylid/catalog.md) | Exact namespaced page inventory and query aliases. |
| [Glossary](wiki/grhaylid/glossary.md) | Canonical recurring terms and their owner pages. |
| [Workflows](wiki/grhaylid/workflows.md) | Source registration, reconciliation, verification, and publication. |
| [Schema](wiki/grhaylid/SCHEMA.md) | Page, claim, issue, locator, registry, and publication contracts. |
| [Sources](raw/grhaylid/SOURCES.md) | Source identity, ownership, provenance class, lifecycle, and ingest state. |
| [Source Map](wiki/grhaylid/source-map.md) | Canonical source-to-page evidence edges and next actions. |
| [Issues](wiki/grhaylid/contradictions.md) | Open mismatches, hazards, and lifecycle ambiguities. |
| [Lint Checks](wiki/grhaylid/lint/CHECKS.md) | Deterministic checks and the manual proof boundary. |

## GRHayLID Task Shortcuts

| Task | Read first |
| --- | --- |
| Understand purpose, build shape, owned-state boundary, or declared scheduling | [Architecture](wiki/grhaylid/architecture/index.md) |
| Pick or modify an initial-data family, initialize magnetic data, impose beta equilibrium, or compute entropy for any initial-data thorn | [Initial Data](wiki/grhaylid/initial-data/index.md) |
| Use HydroBase keywords, inspect the GRHayLib boundary, or change parameters | [Integration](wiki/grhaylid/integration/index.md) |
| Inspect checked-in test absence or coverage gaps | [Validation](wiki/grhaylid/validation/index.md) |
| Maintain the GRHayLID branch | [Workflows](wiki/grhaylid/workflows.md) |

---

## IllinoisGRMHD Knowledge Base

This plain-Markdown KB covers only `IllinoisGRMHD/**`. Local IllinoisGRMHD
code, CCL, build inputs, documentation, configurations, tests, and checked-in
oracles are evidence; sibling workspace trees are outside scope.

## Router

| Go to | Use it for |
| --- | --- |
| [Architecture](wiki/architecture/index.md) | Purpose, repository/build surface, and declared schedule lifecycle. |
| [Evolution](wiki/evolution/index.md) | EOS/entropy state, conversion, recovery, hydrodynamic RHS, boundaries, and perturbations. |
| [Magnetics](wiki/magnetics/index.md) | A/B staggering and reconstruction, induction/gauge RHS, EM boundaries, and symmetry. |
| [Integration](wiki/integration/index.md) | HydroBase/GRHayLib/Tmunu boundaries, parameters, and migration. |
| [Validation](wiki/validation/index.md) | Test declarations, oracles, shipped cases, and visible coverage gaps. |
| [Catalog](wiki/catalog.md) | Exact page inventory, aliases, and cross-branch query routing. |
| [Glossary](wiki/glossary.md) | Canonical recurring terms and their owner pages. |
| [Workflows](wiki/workflows.md) | Source registration, query, reconciliation, and safe verification. |
| [Schema](wiki/SCHEMA.md) | Page, authority, citation, status, and scope contracts. |
| [Sources](raw/SOURCES.md) | Source identity, provenance, lifecycle, and ingest state. |
| [Source Map](wiki/source-map.md) | Authority, reverse dependencies, coverage gaps, and next actions. |
| [Contradictions](wiki/contradictions.md) | Active source disagreements and resolution tests. |
| [Lint Checks](wiki/lint/CHECKS.md) | Deterministic checker contract and manual review boundary. |

## Task Shortcuts

| Task | Read first |
| --- | --- |
| Understand purpose, source/build shape, variables, or declared schedule | [Architecture](wiki/architecture/index.md) |
| Change EOS/entropy selection, Prim2Con, recovery, RHS, matter BCs, or perturbations | [Evolution](wiki/evolution/index.md) |
| Work on A/B staggering, magnetic reconstruction, induction/gauge RHS, EM BCs, or symmetry | [Magnetics](wiki/magnetics/index.md) |
| Use HydroBase/GRHayLib/Tmunu, inspect parameters, or migrate old parfiles | [Integration](wiki/integration/index.md) |
| Inspect tests, tolerances, oracles, shipped cases, or coverage | [Validation](wiki/validation/index.md) |
| Resolve an ambiguous or cross-branch term | [Catalog](wiki/catalog.md), then its branch router |
| Maintain this KB | [Workflows](wiki/workflows.md) |

## Source Tracking and Dates

- Retained KB dates use `MM-DD-YYYY`; routers use `n/a`.
- Never compute or store source fingerprints, digest values, or modification
  times. Reconcile drift through paths, stable locators, and reverse
  dependencies in the source map.
- Static inspection proves declarations and visible dataflow only. It does not
  prove a successful build, scheduled execution, current test pass, numerical
  validity, or external-library behavior.

## Checker and Coordination Scope

Run `python tools/kb_lint.py`. `--all` is an identical compatibility alias,
not stronger coverage. Checker is deterministic and never mutates
`IllinoisGRMHD/`.

Checked-in KB-linter tests, regression harnesses, and fixture suites are
forbidden regardless of filename or location. Reproduce checker regressions
only with disposable manual fixtures outside the repository. The canonical
checker is the sole checked-in KB validation infrastructure.

Exact coordination exemptions are `plan1.md`, `plan2.md`, `plan3.md`,
`plan_synth.md`, `tasks1.md`, `tasks2.md`, `tasks3.md`, and `tasks4.md`. They
stay outside KB routes, catalog, source map, and source registration. No other
plan/task filename is implicitly exempt.
