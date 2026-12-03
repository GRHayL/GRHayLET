# GRHayLID Source Map

> Page status: reviewed

## Scope

This map records multi-file source groups. See the [source registry](../../raw/grhaylid/SOURCES.md)
for exact files, provenance classes, and pattern ownership.

## Aggregates

| Source or aggregate | Glob pattern | Authority tier | Status | Ingest | Uncovered scope |
| --- | --- | --- | --- | --- | --- |
| `grhaylid-ccl` | `GRHayLID/*.ccl` | primary-code | living | ingested | Declarations expose guards, ordering, and shared storage. Execution and framework side effects remain open. |
| `grhaylid-c` | `GRHayLID/src/*.c` | primary-code | living | ingested | Visible implementation leaves GRHayLib call semantics and numerical validation open. |

For a changed source, follow the [impact procedure](../../.agents/grhaylet-evidence.md#kb-impact)
from its exact path or registry ID to the defining occurrence and its dependent claims.
