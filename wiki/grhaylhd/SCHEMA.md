# GRHayLHD KB Schema

> Page status: reviewed

## Scope

Only `GRHayLHD/**` supplies domain evidence. Follow the
[shared schema](../SCHEMA.md) for page layout, evidence roles, and issue format.

Separate Hybrid/Simple, Hybrid/Simple with entropy, Tabulated, and
Tabulated with entropy when their fields or selectors differ. The branch has
no Magnetics route.

## State Vocabularies

Claim statuses are `checked-in-observation`, `coverage-gap`, `declared`, `out-of-scope`, `unresolved`,
`visible-implementation`.

Claim kinds are `build-surface`, `cactus-interface`, `external-behavior`, `numeric-observation`,
`parameter`, `schedule-intent`, `shipped-configuration`, `stated-purpose`,
`test-declaration`, `visible-call-order`, `visible-dataflow`, `visible-formula`.

Applicability is `Common`, `Hybrid/Simple`, `Hybrid/Simple+Entropy`, `Tabulated`, `Tabulated+Entropy`.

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
to CCL. Explain visible dataflow from the owning tests, inputs, and C bodies.

## Typed Locators

Use the [shared grammar](../SCHEMA.md#typed-locators) with full paths in this
thorn. Keep shipped configurations, authored tests, generated companion headers,
and checked-in numeric observations distinct. A referenced case name and
a generated header leave current provenance and execution open.

## Registry and Edge Contract

Use the [registry](../../raw/grhaylhd/SOURCES.md) for ownership and
the [source map](source-map.md) for aggregate scope.
A typed occurrence with its exact Sources link counts for the owning record.
Every record needs one consumer once the independent page inventory is complete.
Use the [impact workflow](../workflows.md#living-source-reconciliation) for
source changes and the [issue register](contradictions.md) for active conflicts
and open findings.

## Proof Boundary

Static inspection supports only locally visible declarations, implementation,
and stored evidence. See [publication and checks](workflows.md#publication).
