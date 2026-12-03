# GRHayLET Knowledge Base Schema

## Summary

This is the shared Markdown contract. The [GRHayLHD schema](grhaylhd/SCHEMA.md)
and [GRHayLID schema](grhaylid/SCHEMA.md) give their claim and publication rules.
IllinoisGRMHD uses the common contract and the default routes under `wiki/`.

## Scope and Ownership

Assign each supported technical fact to one defining leaf in the evidence scope
selected by [the root](../AGENTS.md#branch-selector). Link nearby topics to the
defining subsection in one sentence. Navigation can offer a choice of branches
for a shared term. Keep domain citations within the owning thorn. Shared
governance pages describe how to read and verify the evidence.

## Authority

For sources that address the same assertion, use `primary-code`,
`primary-test`, `generated-evidence`, `primary-doc`, `external-spec`, then
`background`. State any precedence exception at the defining occurrence or
issue. Use CCL for declared interfaces and ordering, C for visible dataflow,
authored inputs and test declarations for their configured values, and stored
observations for their contents. Attribute design intent to local documentation.
The file's role in an assertion can differ from its registry tier. For example,
cite assignments in a checked-in companion as configuration and cite its
generation header as generated evidence.

## Source Tracking and Dates

Use the registry to assign each tracked file exactly one owning source ID.
A pattern expands beneath its thorn to tracked regular files. Use an exact path
for a singleton. Assign each row `Source ID | Path or glob | Provenance class |
Authority tier | Status | Ingest`. Lifecycle is `living`, `frozen`, or
`frozen-historical`. Ingest is `registered`, `partial`, or `ingested`.
Add a `Historical provenance:` label where a confirmed page relies on a
`frozen-historical` source. IllinoisGRMHD's mixed code/build aggregates
classify `make.code.defn` as build input and C/header members as implementation.
Both classes use `primary-code`.

Keep dates, source inventory counts, execution receipts, build and environment
matrices, and review or audit logs in the authorized change record. Keep
declared tolerances, stable release/version names, and values required to
interpret a named observation in the leaf. Never record source fingerprints,
digest values, or modification times.

## Leaf Contract

Start with one H1 and a blank line. On line 3 write `> <scope> · Status: <state>`
using a state from the [leaf status matrix](#page-status-decision-matrix).
On line 4 write `> Up: [Parent](index.md)` to link to the topic router.
Link to the parent only here. Leave one blank line before
the first of these four H2 sections, in order.

| Section | Contents |
| --- | --- |
| Summary | Principal answer and answer-changing conditions. |
| Detail | Defining facts, applicability, observations, and specific limits by topic. |
| Sources | One clickable link per exact cited file. Start a separate external reference bullet with `External ·` or `Background ·`. |
| See Also | One to six distinct nonparent links. Prefer up to three. |

Prefix each neighbor bullet with `Depends on:`, `Implements:`, `Validated by:`,
`Example:`, `Contrasts with:`, or `See also:` followed by one link. Use
`Validated by:` when an authorized change record identifies an executed
comparison supporting the linked claim, including command, environment,
revision, result, and scope. Use `Example:` or `See also:` for declarations,
shipped configurations, and verification proposals.

Bound each UTF-8 leaf at 20,000 bytes and each wiki line at 1,000 bytes.
Partition Detail above 4,000 bytes with headings named for its operations.
Keep each chunk within 6,000 bytes excluding HTML comments. Use one blank line
between blocks and avoid restating a table cell in adjacent prose.

## Router Contract

Keep the root at or below 4,800 UTF-8 bytes with the exact three-column branch
selector. Each published namespaced branch links one index from the root.
IllinoisGRMHD links its five topic indexes from the IllinoisGRMHD root section.

Start each index with one H1 and a blank line. On line 3 write
`> <scope> · Status: router`. On line 4 write `> Up: [Parent](path)` with
a link to the parent. For IllinoisGRMHD topic indexes and
namespaced branch roots, the parent is `../../AGENTS.md`. For namespaced
topic indexes it is `../index.md`. Link to the parent only here.
A namespaced branch root adds `> Publication: ready` or
`> Publication: unpublished` directly below Up.

Leave one blank line, then include only the `Page | Use it for` table with
one row per immediate child. It has 2–14 children except for GRHayLID
Validation, which has one child and keeps its existing ranked-proposals route.

## Page Status Decision Matrix

| Leaf status | Use when |
| --- | --- |
| confirmed | The principal answer is supported. One bounded noncentral contradiction may be marked in Detail. |
| provisional | Evidence for the principal answer is incomplete. A namespaced branch can use this state only while unpublished. |
| contested | Source disagreement affects the Summary, interface, or multiple central claims. |
| stale | Unreconciled drift affects the principal claims. |

Read issue disposition, claim status, page status, source ingest, and branch
publication independently. Multiple open findings can accompany a supported
principal answer when their combined effect is explained.

## Claim-Evidence Contract

After each new or materially changed high-risk assertion add
`Evidence (<role>):` and comma-separated backticked typed locators. In a
table cell use `(Ev: ...)` directly after the supported text. A role is
`descriptive behavior`, `normative rule`, `scientific/interface requirement`,
`CI behavior`, or `generated evidence`. Cite one decisive occurrence or the
several needed to support the stated scope. Add `; corroboration:` for
independent corroborating occurrences. Bound each evidence line or tag at
300 UTF-8 bytes. Split an assertion when its deciding references exceed that
limit.

Match each typed locator's full branch-relative path to an exact clickable link
under Sources, and each local source link to a typed occurrence on the page.
Use the namespaced [GRHayLHD](grhaylhd/SCHEMA.md#state-vocabularies) or
[GRHayLID](grhaylid/SCHEMA.md#state-vocabularies) vocabulary where applicable.

### Typed locators

A locator is `TYPE:Thorn/path#QUALIFIER` with an optional query. Keep spaces,
commas, and `::` inside the backticked token.

| Type | Qualifiers |
| --- | --- |
| doc | `section=` with exact Markdown, README, or TeX heading. |
| ccl | Interface `group=`, `implementation=`, `inherits=`, `uses-include=`, `function-prototype=`, `uses-function=`. |
| ccl | Schedule `schedule=`, explicit `schedule-alias=`, and `storage=`. |
| ccl | Parameter `parameter=`, configuration `requirement=`. |
| build | `field=SRCS` or `field=SUBDIRS` on the appropriate manifest. |
| c | `symbol=` for definitions, `prototype=` and `enum=` on headers, `call=...` with `?function=...`. |
| macro | `name=` for defines, `include=` for include operands, `ifndef=` for guards. |
| par | `parameter=Thorn::name` for an active assignment or `file` for an exact registered parfile. |
| test | `case=` for a case and its block settings, `commented-case=`, `setting=ABSTOL` or `setting=RELTOL` for a unique tolerance outside `TEST` blocks, or `file` on the owning `test/test.ccl`. |
| oracle | `dataset=` for a named dataset where declared or `file` for a registered numeric observation. |

Give complete values for requirement and inheritance lists. Distinguish prototype,
use declaration, and schedule alias. Use `?context=` for an exact schedule
container or `?occurrence=N` for a one-based repeated declaration. A repeated
unqualified occurrence is ambiguous. C definitions and calls resolve in
comment- and literal-masked source. A whole-file claim must still admit the
file's role. Inspect the full file for relevant absence, printed header text,
and numerical meaning.

## Contradiction Contract

Each branch has its own issue register and ID namespace. Use these tables.

- `## Register` uses `ID | Claim status | Affected pages | Summary` with
  `stale` or `contested`. Its kinds are `contradiction` and `mismatch`.
- `## Open Findings` uses `ID | Kind | Disposition | Affected pages | Summary`.
  Kinds are `hazard`, `lifecycle-ambiguity`, `provenance-ambiguity`, and
  `unresolved-limit`.

Keep rows within 220 bytes. An affected-pages cell may point to the issue's ID
subsection for the complete set. That subsection uses the fields `Kind:`,
`Disposition:` (`open` or `accepted`), `Affected pages:`, `Safe wording:`,
`Impact:`, `Trigger:`, and `Resolution check:`, plus typed evidence. A Register
subsection adds `Authority decision:` for current authority.

Each affected leaf carries the exact marker and one link to the issued ID.
Use `Claim status: stale; contradiction: CONTR-0001.` or the equivalent
contested status and branch ID. For a finding use
`Claim status: unresolved; finding: GRH-0009.`.

After verifying the resolution, remove the active row, heading, markers and
backlinks together. Record the exact resolution locator and disposition in the
authorized change record. List the ID under `Retired IDs:` and keep
unclassified gaps under `Reserved IDs:`. Neither list releases IDs for reuse.
An unresolved general coverage gap belongs on the relevant validation leaf.

## Catalog, Glossary, and Source Map

The catalog contains one row per leaf using `Page | Scope | Query terms`
within 240 bytes. Update it when leaf membership, paths, or aliases change.
The glossary maps `Term | Meaning` to a defining leaf or an explicit external
or background label. Limit Meaning to 180 bytes. Include typed neighbors.
The glossary has no Sources section.

The source map contains multi-file registry aggregates using
`Source or aggregate | Glob pattern | Authority tier | Status | Ingest |
Uncovered scope`. Preserve named families and leave individual file ownership
in the registry. The registry can have IllinoisGRMHD `Former ID | Canonical ID |
Original path | Recheck` rows for old exact keys and their defining sections.
Use 450 bytes per support table row where no smaller bound applies.
Use the [source-change workflow](workflows.md#living-source-reconciliation)
to follow citations and impact notes.

## Query Filing and Page Changes

Update an existing defining leaf or add a narrow leaf with one clear owner.
Preserve inbound anchors or supply links to the new defining subsection.
Update routes, catalog terms, glossary, and affected issue references together.

## Scope and Safety Guard

Syntax, inventory, locator existence and links are deterministic checks.
A reviewer verifies that the location supports the precise claim and the cited
record supports any execution conclusion. See [safe verification](workflows.md#safe-verification).
