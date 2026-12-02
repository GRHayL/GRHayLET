# GRHayLET Knowledge Base

Each branch answers from its own thorn tree. Follow its routes to the defining
leaf and reopen the cited declaration, body, configuration, or observation.

## Standing Preferences

Skip cross-model review unless explicitly requested. Never ask whether to run it.

Never credit AI agents. Never mention LLM use in a commit message, and never
include an LLM as a coauthor, including in a `Co-authored-by:` trailer. Use
the configured human identity for Git author and committer metadata.

## Branch Selector

| Branch | Exclusive evidence scope | Start here |
| --- | --- | --- |
| IllinoisGRMHD | `IllinoisGRMHD/**` | [IllinoisGRMHD routes](#illinoisgrmhd-knowledge-base) |
| GRHayLHD | `GRHayLHD/**` | [GRHayLHD index](wiki/grhaylhd/index.md) |
| GRHayLID | `GRHayLID/**` | [GRHayLID index](wiki/grhaylid/index.md) |

## IllinoisGRMHD Knowledge Base

| Page | Use it for |
| --- | --- |
| [Architecture](wiki/architecture/index.md) | Purpose, build surface, storage, and declared schedules. |
| [Evolution](wiki/evolution/index.md) | EOS/entropy modes, conversion, recovery, hydrodynamic RHS, and matter boundaries. |
| [Magnetics](wiki/magnetics/index.md) | A/B staggering, curl, induction/gauge RHS, EM boundaries, and symmetry. |
| [Integration](wiki/integration/index.md) | HydroBase, GRHayLib, Tmunu, parameters, and migration. |
| [Validation](wiki/validation/index.md) | Case declarations, parfiles, stored observations, and gaps. |

Search the [catalog](wiki/catalog.md) by symbol or alias and use the
[glossary](wiki/glossary.md) to find a term's defining leaf. For source changes,
start with the [registry](raw/SOURCES.md), [aggregate map](wiki/source-map.md),
and [issues](wiki/contradictions.md).

## KB Maintenance

Follow the [schema](wiki/SCHEMA.md), [workflows](wiki/workflows.md), and
[computational-physics language guide](wiki/computational-physics-language.md).
For local evidence scope, source-change lookup, and runtime boundaries, use the
[GRHayLET evidence rules](.agents/grhaylet-evidence.md).

## Borda Panel

An explicit Borda request, including “use borda” or “run borda”, activates the
[Borda skill](.agents/skills/borda/SKILL.md). Read it before starting. A panel
needs an independent task, at least two agents, and an output filename. Ask
for a missing task or count. Infer an unused path if the filename is omitted,
subject to repository rules. Borda adds no filename restriction. Mentioning,
auditing, or editing the skill does not activate it. Produce one document.
Any code changes appear there as proposed patches. Borda has its own procedure.

## Dialectic and Trialectic

Use the [dialectic](.agents/skills/dialectic/SKILL.md) or
[trialectic](.agents/skills/trialectic/SKILL.md) skill on explicit request or
when repository policy requires it. The
[shared review protocol](.agents/review-protocol.md) governs those reviews.
Root verifies every authorized destination after acceptance. Plans remain
documents unless implementation is requested.

## Source Tracking and Dates

Reconcile changes by exact path, stable locator, and scoped source ownership.
Keep maintenance dates and execution receipts in the authorized change record.
Never compute or store source fingerprints, digest values, or modification
times. Static inspection establishes declarations and visible dataflow.
Build, runtime, numerical, and external-library conclusions require their
own evidence.

## Checker and Coordination Scope

Run `python tools/kb_lint.py`. `--all` provides identical coverage.
The [check contract](wiki/lint/CHECKS.md) describes the automated checks and
manual proof boundary. The checker leaves thorn trees untouched.

The canonical checker is the sole checked-in KB validation infrastructure.
Keep checker tests, regression harnesses, and fixture suites outside the
repository. Reproduce regressions with disposable manual fixtures.

The exact coordination exemptions are `plan1.md`, `plan2.md`, `plan3.md`,
`plan_synth.md`, `tasks1.md`, `tasks2.md`, `tasks3.md`, and `tasks4.md`.
Keep them outside KB routes, catalogs, source maps, and registration.
