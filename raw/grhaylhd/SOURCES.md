# GRHayLHD Source Registry

Each row assigns one owner to a tracked file or file pattern within `GRHayLHD/**`.
See the [aggregate map](../../wiki/grhaylhd/source-map.md) for family scope.

## Registered Sources

| Source ID | Path or glob | Provenance class | Authority tier | Status | Ingest |
| --- | --- | --- | --- | --- | --- |
| `grhaylhd-readme` | `GRHayLHD/README` | narrative | primary-doc | living | registered |
| `grhaylhd-thornguide` | `GRHayLHD/doc/documentation.tex` | narrative | primary-doc | living | registered |
| `grhaylhd-ccl` | `GRHayLHD/*.ccl` | declaration | primary-code | living | registered |
| `grhaylhd-build-root` | `GRHayLHD/src/make.code.defn` | build input | primary-code | living | registered |
| `grhaylhd-build-variants` | `GRHayLHD/src/*/make.code.defn` | build input | primary-code | living | registered |
| `grhaylhd-common-header` | `GRHayLHD/src/GRHayLHD.h` | implementation | primary-code | living | registered |
| `grhaylhd-common-c` | `GRHayLHD/src/*.c` | implementation | primary-code | living | registered |
| `grhaylhd-variant-c` | `GRHayLHD/src/*/*.c` | implementation | primary-code | living | registered |
| `grhaylhd-example-par` | `GRHayLHD/par/Balsara0.par` | shipped configuration | primary-test | living | registered |
| `grhaylhd-test-inputs` | `GRHayLHD/test/*.par` | authored test input | primary-test | living | registered |
| `grhaylhd-test-companions` | `GRHayLHD/test/*/*.par` | checked-in companion configuration | primary-test | frozen | registered |
| `grhaylhd-test-declarations` | `GRHayLHD/test/test.ccl` | test declaration | primary-test | living | registered |
| `grhaylhd-oracles` | `GRHayLHD/test/*/*.asc` | checked-in numeric observation | generated-evidence | frozen | registered |
