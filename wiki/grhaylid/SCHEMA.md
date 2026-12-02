# GRHayLID KB Schema

> Page status: reviewed

## Scope

Only `GRHayLID/**` supplies domain evidence. Follow the
[shared schema](../SCHEMA.md) for page layout, evidence roles, and issue format.

GRHayLID owns no private grid-function groups. Its beta request declares
shared `HydroBase::Y_e[1]` and `HydroBase::temperature[1]` storage.
The Validation router has one child; that Coverage Gaps leaf keeps the ranked-proposals anchor.

## State Vocabularies

Claim statuses are `coverage-gap`, `declared`, `out-of-scope`, `unresolved`, `visible-implementation`.

Claim kinds are `build-surface`, `cactus-interface`, `external-behavior`, `parameter`,
`schedule-intent`, `stated-purpose`, `visible-call-order`, `visible-dataflow`,
`visible-formula`.

Applicability is `BetaEquilibrium`, `Common`, `ConstantDensitySphere`, `Entropy/Hybrid`,
`Entropy/Tabulated`, `HydroTest1D`, `HydroTest1D+Magnetic`, `IsotropicGas`.

## Page Contract

Use the shared [leaf](../SCHEMA.md#leaf-contract) and
[router](../SCHEMA.md#router-contract) preambles.
Support pages carry the dateless `> Page status: reviewed` marker after review.
Preserve branch publication separately at the index.

Place `Claim ID · status · kind · applicability` directly between the assertion
and its evidence line. Put the metadata in parentheses before an inline evidence
tag in a table cell. Use comma-separated aliases for former claim IDs and
comma-separated modes for compound applicability. Name each ID or former ID only
once in the branch, at its defining occurrence. Start each ID or alias with
an uppercase letter, use only uppercase letters, digits, and hyphens, and end it
with a hyphen and digits.

## Claim Authority

Use the shared authority order. Attribute intent to prose and schedule choices
to CCL. Explain visible dataflow from the owning C bodies. Use the tracked
inventory for the absence of checked-in tests, parfiles, and oracles.

## Typed Locators

Use the [shared grammar](../SCHEMA.md#typed-locators) with full paths in this
thorn. Admit `EXTENDS KEYWORD` parameter declarations and the two shared
HydroBase storage selectors. This branch excludes test, parfile, and oracle
locators. Its own tracked inventory supplies the evidence for those gaps.

## Registry and Edge Contract

Use the [registry](../../raw/grhaylid/SOURCES.md) for ownership and
the [source map](source-map.md) for aggregate scope.
A typed occurrence with its exact Sources link counts for the owning record.
Every record needs one consumer once the independent page inventory is complete.
Use the [impact workflow](../workflows.md#living-source-reconciliation) for
source changes and the [issue register](contradictions.md) for active conflicts
and open findings.

## Proof Boundary

Static inspection supports only locally visible declarations, implementation,
and stored evidence. See [publication and checks](workflows.md#publication).
