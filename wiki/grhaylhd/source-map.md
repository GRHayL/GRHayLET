# GRHayLHD Source Map

> Page status: reviewed

## Scope

This map records multi-file source groups. See the [source registry](../../raw/grhaylhd/SOURCES.md)
for exact files, provenance classes, and pattern ownership.

## Aggregates

| Source or aggregate | Glob pattern | Authority tier | Status | Ingest | Uncovered scope |
| --- | --- | --- | --- | --- | --- |
| `grhaylhd-ccl` | `GRHayLHD/*.ccl` | primary-code | living | registered | Declared lifecycle, selectors, and storage leave external scheduler behavior open. |
| `grhaylhd-build-variants` | `GRHayLHD/src/*/make.code.defn` | primary-code | living | registered | Each EOS/entropy family has its own SRCS list. Configured compiler and linker behavior is unverified. |
| `grhaylhd-common-c` | `GRHayLHD/src/*.c` | primary-code | living | registered | External Cactus and GRHayLib call results require separate evidence. |
| `grhaylhd-variant-c` | `GRHayLHD/src/*/*.c` | primary-code | living | registered | Inspect each EOS/entropy family. Local bodies do not establish coupled stability or convergence. |
| `grhaylhd-test-inputs` | `GRHayLHD/test/*.par` | primary-test | living | registered | Authored Simple and Hybrid inputs omit an explicit entropy selector. |
| `grhaylhd-test-companions` | `GRHayLHD/test/*/*.par` | primary-test | frozen | registered | Headers leave the current-input chain unproved. See [provenance findings](contradictions.md#open-findings). |
| `grhaylhd-oracles` | `GRHayLHD/test/*/*.asc` | generated-evidence | frozen | registered | Stored profiles do not demonstrate a current regression pass or oracle provenance. |

For a changed source, follow the [impact procedure](../../.agents/grhaylet-evidence.md#kb-impact)
from its exact path or registry ID to the defining occurrence and its dependent claims.
