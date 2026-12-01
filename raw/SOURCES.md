# IllinoisGRMHD Source Registry

Each row assigns one owner to a tracked file or file pattern within `IllinoisGRMHD/**`.
For the common runtime and four variant aggregates, `make.code.defn` members are
build inputs and C/header members are implementation. All use `primary-code`.
See the [aggregate map](../wiki/source-map.md) for family scope.

## Registered Sources

| Source ID | Path or glob | Provenance class | Authority tier | Status | Ingest |
| --- | --- | --- | --- | --- | --- |
| `illinoisgrmhd-readme` | `IllinoisGRMHD/README` | narrative | primary-doc | living | ingested |
| `illinoisgrmhd-root-ccl` | `IllinoisGRMHD/*.ccl` | declaration | primary-code | living | ingested |
| `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/*` | code and build inputs | primary-code | living | ingested |
| `illinoisgrmhd-hybrid` | `IllinoisGRMHD/src/Hybrid/**/*` | code and build inputs | primary-code | living | ingested |
| `illinoisgrmhd-hybrid-entropy` | `IllinoisGRMHD/src/HybridEntropy/**/*` | code and build inputs | primary-code | living | ingested |
| `illinoisgrmhd-tabulated` | `IllinoisGRMHD/src/Tabulated/**/*` | code and build inputs | primary-code | living | ingested |
| `illinoisgrmhd-tabulated-entropy` | `IllinoisGRMHD/src/TabulatedEntropy/**/*` | code and build inputs | primary-code | living | ingested |
| `illinoisgrmhd-example-parfiles` | `IllinoisGRMHD/par/**/*` | shipped configuration | primary-test | living | ingested |
| `illinoisgrmhd-test-ccl` | `IllinoisGRMHD/test/test.ccl` | test declaration | primary-test | living | ingested |
| `illinoisgrmhd-test-companions` | `IllinoisGRMHD/test/*/*.par` | checked-in companion configuration | primary-test | living | ingested |
| `illinoisgrmhd-test-parfiles` | `IllinoisGRMHD/test/*.par` | authored test input | primary-test | living | ingested |
| `illinoisgrmhd-test-oracles` | `IllinoisGRMHD/test/**/*.asc` | checked-in numeric observation | generated-evidence | living | partial |
| `illinoisgrmhd-thornguide` | `IllinoisGRMHD/doc/documentation.tex` | narrative | primary-doc | living | ingested |

For the former combined test-parfile lookup, inspect both
`illinoisgrmhd-test-parfiles` for authored inputs and
`illinoisgrmhd-test-companions` for checked-in per-case configurations.
Recheck their distinct [file roles](../wiki/validation/test-harness-and-oracles.md#file-role-inventory).

## Former IDs

Use these lookup keys for their original exact file and linked recheck.

| Former ID | Canonical ID | Original path | Recheck |
| --- | --- | --- | --- |
| `illinoisgrmhd-docs` | `illinoisgrmhd-thornguide` | `IllinoisGRMHD/doc/documentation.tex` | [Recheck](../wiki/integration/migration-and-backward-compatibility.md#sunset-statement-versus-release-support) |
| `illinoisgrmhd-configuration-ccl` | `illinoisgrmhd-root-ccl` | `IllinoisGRMHD/configuration.ccl` | [Recheck](../wiki/architecture/cactus-surface-and-build.md#thorn-and-alias-surface) |
| `illinoisgrmhd-interface-ccl` | `illinoisgrmhd-root-ccl` | `IllinoisGRMHD/interface.ccl` | [Recheck](../wiki/architecture/cactus-surface-and-build.md#declared-groups) |
| `illinoisgrmhd-param-ccl` | `illinoisgrmhd-root-ccl` | `IllinoisGRMHD/param.ccl` | [Recheck](../wiki/integration/parameters-and-runtime-controls.md#current-illinoisgrmhd-controls) |
| `illinoisgrmhd-schedule-ccl` | `illinoisgrmhd-root-ccl` | `IllinoisGRMHD/schedule.ccl` | [Recheck](../wiki/architecture/schedule-lifecycle.md#declared-phase-graph) |
| `illinoisgrmhd-common-build` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/make.code.defn` | [Recheck](../wiki/architecture/cactus-surface-and-build.md#build-inputs) |
| `illinoisgrmhd-hybrid-build` | `illinoisgrmhd-hybrid` | `IllinoisGRMHD/src/Hybrid/make.code.defn` | [Recheck](../wiki/architecture/cactus-surface-and-build.md#build-inputs) |
| `illinoisgrmhd-hybrid-entropy-build` | `illinoisgrmhd-hybrid-entropy` | `IllinoisGRMHD/src/HybridEntropy/make.code.defn` | [Recheck](../wiki/architecture/cactus-surface-and-build.md#build-inputs) |
| `illinoisgrmhd-tabulated-build` | `illinoisgrmhd-tabulated` | `IllinoisGRMHD/src/Tabulated/make.code.defn` | [Recheck](../wiki/architecture/cactus-surface-and-build.md#build-inputs) |
| `illinoisgrmhd-tabulated-entropy-build` | `illinoisgrmhd-tabulated-entropy` | `IllinoisGRMHD/src/TabulatedEntropy/make.code.defn` | [Recheck](../wiki/architecture/cactus-surface-and-build.md#build-inputs) |
| `illinoisgrmhd-header` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/IllinoisGRMHD.h` | [Recheck](../wiki/architecture/cactus-surface-and-build.md#local-header-surface) |
| `illinoisgrmhd-hybrid-con2prim` | `illinoisgrmhd-hybrid` | `IllinoisGRMHD/src/Hybrid/conservs_to_prims.c` | [Recheck](../wiki/evolution/con2prim-recovery-and-diagnostics.md#counters-and-repair-encoding) |
| `illinoisgrmhd-hybrid-entropy-con2prim` | `illinoisgrmhd-hybrid-entropy` | `IllinoisGRMHD/src/HybridEntropy/conservs_to_prims.c` | [Recheck](../wiki/evolution/con2prim-recovery-and-diagnostics.md#counters-and-repair-encoding) |
| `illinoisgrmhd-tabulated-con2prim` | `illinoisgrmhd-tabulated` | `IllinoisGRMHD/src/Tabulated/conservs_to_prims.c` | [Recheck](../wiki/evolution/con2prim-recovery-and-diagnostics.md#counters-and-repair-encoding) |
| `illinoisgrmhd-tabulated-entropy-con2prim` | `illinoisgrmhd-tabulated-entropy` | `IllinoisGRMHD/src/TabulatedEntropy/conservs_to_prims.c` | [Recheck](../wiki/evolution/con2prim-recovery-and-diagnostics.md#counters-and-repair-encoding) |
| `illinoisgrmhd-a-flux-rhs` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/A_flux_rhs.c` | [Recheck](../wiki/magnetics/induction-and-lorenz-gauge-rhs.md#hll-induction-contribution) |
| `illinoisgrmhd-magnetic-curl` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/compute_B_and_Bstagger_from_A.c` | [Recheck](../wiki/magnetics/staggered-state-and-magnetic-reconstruction.md#illinoisgrmhd_compute_b_and_bstagger_from_a) |
| `illinoisgrmhd-gauge-rhs` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/evaluate_phitilde_and_A_gauge_rhs.c` | [Recheck](../wiki/magnetics/induction-and-lorenz-gauge-rhs.md#gauge-and-phitilde-stage) |
| `illinoisgrmhd-hydrobase-ingress` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/convert_HydroBase_to_IllinoisGRMHD.c` | [Recheck](../wiki/integration/hydrobase-grhaylib-and-tmunu.md#hydrobase-ingress) |
| `illinoisgrmhd-hydrobase-egress` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/convert_IllinoisGRMHD_to_HydroBase.c` | [Recheck](../wiki/integration/hydrobase-grhaylib-and-tmunu.md#hydrobase-egress-and-cadence) |
| `illinoisgrmhd-tmunu` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/compute_Tmunu.c` | [Recheck](../wiki/integration/hydrobase-grhaylib-and-tmunu.md#tmunu-handoff) |
| `illinoisgrmhd-compat-data` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/backward_compatible_data.c` | [Recheck](../wiki/integration/migration-and-backward-compatibility.md#compatibility-retained-in-current-tree) |
| `illinoisgrmhd-compat-initialize` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/backward_compatible_initialize.c` | [Recheck](../wiki/integration/migration-and-backward-compatibility.md#compatibility-retained-in-current-tree) |
| `illinoisgrmhd-example-balsara1` | `illinoisgrmhd-example-parfiles` | `IllinoisGRMHD/par/Balsara1.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-example-balsara2` | `illinoisgrmhd-example-parfiles` | `IllinoisGRMHD/par/Balsara2.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-example-balsara3` | `illinoisgrmhd-example-parfiles` | `IllinoisGRMHD/par/Balsara3.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-example-balsara4` | `illinoisgrmhd-example-parfiles` | `IllinoisGRMHD/par/Balsara4.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-example-balsara5` | `illinoisgrmhd-example-parfiles` | `IllinoisGRMHD/par/Balsara5.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-example-magnetized-tov` | `illinoisgrmhd-example-parfiles` | `IllinoisGRMHD/par/magnetizedTOV.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#magnetized-tov-shape) |
| `illinoisgrmhd-test-balsara1` | `illinoisgrmhd-test-parfiles` | `IllinoisGRMHD/test/Balsara1.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-test-balsara2` | `illinoisgrmhd-test-parfiles` | `IllinoisGRMHD/test/Balsara2.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-test-balsara3` | `illinoisgrmhd-test-parfiles` | `IllinoisGRMHD/test/Balsara3.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-test-balsara4` | `illinoisgrmhd-test-parfiles` | `IllinoisGRMHD/test/Balsara4.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-test-balsara5` | `illinoisgrmhd-test-parfiles` | `IllinoisGRMHD/test/Balsara5.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#balsara-exampletest-matrix) |
| `illinoisgrmhd-test-magnetized-tov` | `illinoisgrmhd-test-parfiles` | `IllinoisGRMHD/test/magnetizedTOV.par` | [Recheck](../wiki/validation/balsara-and-tov-cases.md#magnetized-tov-shape) |
| `illinoisgrmhd-fixture-balsara1` | `illinoisgrmhd-test-companions` | `IllinoisGRMHD/test/Balsara1/Balsara1.par` | [Recheck](../wiki/validation/test-harness-and-oracles.md#file-role-inventory) |
| `illinoisgrmhd-fixture-balsara2` | `illinoisgrmhd-test-companions` | `IllinoisGRMHD/test/Balsara2/Balsara2.par` | [Recheck](../wiki/validation/test-harness-and-oracles.md#file-role-inventory) |
| `illinoisgrmhd-fixture-balsara3` | `illinoisgrmhd-test-companions` | `IllinoisGRMHD/test/Balsara3/Balsara3.par` | [Recheck](../wiki/validation/test-harness-and-oracles.md#file-role-inventory) |
| `illinoisgrmhd-fixture-balsara5` | `illinoisgrmhd-test-companions` | `IllinoisGRMHD/test/Balsara5/Balsara5.par` | [Recheck](../wiki/validation/test-harness-and-oracles.md#file-role-inventory) |
| `illinoisgrmhd-fixture-magnetized-tov` | `illinoisgrmhd-test-companions` | `IllinoisGRMHD/test/magnetizedTOV/magnetizedTOV.par` | [Recheck](../wiki/validation/test-harness-and-oracles.md#file-role-inventory) |
| `illinoisgrmhd-eos-support` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/check_eos_support.c` | [Recheck](../wiki/evolution/state-and-eos-modes.md#supported-entropy-boundary-and-simple-thermodynamics) |
| `illinoisgrmhd-outflow` | `illinoisgrmhd-common-runtime` | `IllinoisGRMHD/src/enforce_outflow.c` | [Recheck](../wiki/evolution/matter-boundaries-and-perturbations.md#joint-outflow-constraint) |
