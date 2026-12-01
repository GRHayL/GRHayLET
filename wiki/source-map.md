# IllinoisGRMHD Source Map

> Aggregate scope for IllinoisGRMHD.

## Scope

This map records multi-file source groups. See the [source registry](../raw/SOURCES.md)
for exact files, provenance classes, and pattern ownership.

## Aggregates

| Source or aggregate | Glob pattern | Authority tier | Status | Ingest | Uncovered scope |
| --- | --- | --- | --- | --- | --- |
| `illinoisgrmhd-root-ccl` | `IllinoisGRMHD/*.ccl` | primary-code | living | ingested | External shared defaults and runtime schedule execution remain unknown. |
| `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/*` | primary-code | living | ingested | Dormant equatorial paths are not supported public operation. |
| `illinoisgrmhd-hybrid` | `IllinoisGRMHD/src/Hybrid/**/*` | primary-code | living | ingested | No configured Cactus evolution validation. |
| `illinoisgrmhd-hybrid-entropy` | `IllinoisGRMHD/src/HybridEntropy/**/*` | primary-code | living | ingested | No visible case establishes entropy-family execution; tabulated entropy runtime selection is rejected. |
| `illinoisgrmhd-tabulated` | `IllinoisGRMHD/src/Tabulated/**/*` | primary-code | living | ingested | No visible case selects Tabulated; full Cactus runtime remains unavailable. |
| `illinoisgrmhd-tabulated-entropy` | `IllinoisGRMHD/src/TabulatedEntropy/**/*` | primary-code | living | ingested | No visible case selects Tabulated or establishes entropy execution; tabulated entropy runtime selection is rejected. |
| `illinoisgrmhd-example-parfiles` | `IllinoisGRMHD/par/**/*` | primary-test | living | ingested | Simple/Hybrid only; no explicit Tabulated or `evolve_entropy`. |
| `illinoisgrmhd-test-companions` | `IllinoisGRMHD/test/*/*.par` | primary-test | living | ingested | Generated headers describe these snapshots. Their compatibility with current test inputs requires separate evidence. |
| `illinoisgrmhd-test-parfiles` | `IllinoisGRMHD/test/*.par` | primary-test | living | ingested | No explicit Tabulated selector or `evolve_entropy`; effective entropy family unknown. |
| `illinoisgrmhd-test-oracles` | `IllinoisGRMHD/test/**/*.asc` | generated-evidence | living | partial | Numeric payload validity/current comparison not inspected; no Balsara4 oracle directory. |

For a changed source, follow the [impact procedure](../.agents/grhaylet-evidence.md#kb-impact)
from its exact path or registry ID to the defining occurrence and its dependent claims.
