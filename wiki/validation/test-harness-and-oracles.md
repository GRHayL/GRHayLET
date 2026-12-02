# Test Harness and Oracles

> IllinoisGRMHD test declarations and stored observations · Status: confirmed
> Up: [Validation](index.md)

## Summary

`test.ccl` declares the comparisons. Authored test inputs supply their
configuration. The checked-in companion parameter files and `.asc` outputs
record generated reference evidence. Current build and comparison results
require execution evidence.

## Detail

### `test.ccl` contract

Thorn-wide tolerances are `ABSTOL 1e-11` and `RELTOL 1e-11`.
Evidence (descriptive behavior): `test:IllinoisGRMHD/test/test.ccl#setting=ABSTOL`, `test:IllinoisGRMHD/test/test.ccl#setting=RELTOL`

| Declaration | State | Process setting |
| --- | --- | --- |
| `TEST Balsara1` | active | `NPROCS 1` (Ev: `test:IllinoisGRMHD/test/test.ccl#case=Balsara1`) |
| `TEST Balsara2` | active | `NPROCS 1` (Ev: `test:IllinoisGRMHD/test/test.ccl#case=Balsara2`) |
| `TEST Balsara3` | active | `NPROCS 1` (Ev: `test:IllinoisGRMHD/test/test.ccl#case=Balsara3`) |
| `TEST Balsara4` | commented out | commented `NPROCS 1` (Ev: `test:IllinoisGRMHD/test/test.ccl#commented-case=Balsara4`) |
| `TEST Balsara5` | active | `NPROCS 1` (Ev: `test:IllinoisGRMHD/test/test.ccl#case=Balsara5`) |

Comment above Balsara4 says test is too sensitive while using PPM
reconstruction. This is checked-in rationale, not measured diagnosis from a
new run.

Official Cactus Users' Guide says `test.ccl` can set thorn/test tolerances and
processor count, `TEST` names test examples, and reference ASCII output is
placed under directory named for parameter-file base. It also says absent
`NPROCS` means a test is assumed to run with any processor count. Those are
generic harness semantics only. Repository-specific active rows and files
come from local tree.

### File-role inventory

| Layer | Role |
| --- | --- |
| `par/*.par` | Shipped example configurations: Balsara1–5 and `magnetizedTOV`. Not harness declarations. |
| `test/*.par` | Top-level checked-in test inputs/wrappers: Balsara1–5 and `magnetizedTOV`. |
| `test/<case>/<case>.par` | Checked-in per-case fixtures for Balsara1, 2, 3, 5, and `magnetizedTOV`; their headers report automatic generation by Cactus, but this KB does not infer which harness action created them. |
| `test/<case>/*.asc` | Checked-in generated evidence used as reference outputs/oracles for visible fixture context. |
| `test/test.ccl` | Test registration and comparison options. |

Balsara1, Balsara2, Balsara3, and Balsara5 have x profiles for `rho`,
`press`, `vx`, `vy`, `vz`, and centered `Bx`, `By`, `Bz`. Magnetized
TOV stores minimum and maximum values for `rho` and the centered B components.

`.asc` headers identify CarpetIOASCII or CarpetIOScalar, source parameter
filename, variables, and recorded samples. They are generated evidence for
that historical context. Without executing comparison in a recorded build,
they establish neither current pass nor numerical validity. KB work must not
regenerate or overwrite them.

| Case | Authored input | Checked-in companion | Stored density output |
| --- | --- | --- | --- |
| Balsara1 | Top-level input (Ev: `par:IllinoisGRMHD/test/Balsara1.par#file`) | Generated header (Ev: `par:IllinoisGRMHD/test/Balsara1/Balsara1.par#file`) | Density reference (Ev: `oracle:IllinoisGRMHD/test/Balsara1/rho.x.asc#file`) |
| Balsara2 | Top-level input (Ev: `par:IllinoisGRMHD/test/Balsara2.par#file`) | Generated header (Ev: `par:IllinoisGRMHD/test/Balsara2/Balsara2.par#file`) | Density reference (Ev: `oracle:IllinoisGRMHD/test/Balsara2/rho.x.asc#file`) |
| Balsara3 | Top-level input (Ev: `par:IllinoisGRMHD/test/Balsara3.par#file`) | Generated header (Ev: `par:IllinoisGRMHD/test/Balsara3/Balsara3.par#file`) | Density reference (Ev: `oracle:IllinoisGRMHD/test/Balsara3/rho.x.asc#file`) |
| Balsara4 | Top-level input (Ev: `par:IllinoisGRMHD/test/Balsara4.par#file`) | No tracked companion | No tracked reference under this case |
| Balsara5 | Top-level input (Ev: `par:IllinoisGRMHD/test/Balsara5.par#file`) | Generated header (Ev: `par:IllinoisGRMHD/test/Balsara5/Balsara5.par#file`) | Density reference (Ev: `oracle:IllinoisGRMHD/test/Balsara5/rho.x.asc#file`) |
| magnetizedTOV | Top-level input (Ev: `par:IllinoisGRMHD/test/magnetizedTOV.par#file`) | Generated header (Ev: `par:IllinoisGRMHD/test/magnetizedTOV/magnetizedTOV.par#file`) | Density reference (Ev: `oracle:IllinoisGRMHD/test/magnetizedTOV/rho.maximum.asc#file`) |

### Visible gaps

- Balsara4 has example and top-level test `.par` files, but its `TEST` block
  is commented and no `test/Balsara4/` oracle directory is visible.
- `test.ccl` has no block for `magnetizedTOV`; that case uses the thorn-wide
  `ABSTOL 1e-11` / `RELTOL 1e-11` and has no test-specific `NPROCS`.
  This declaration does not establish harness discovery or execution.

The Balsara4 TEST block is commented and the tracked case has no oracle directory. Its
shipped inputs remain discoverable in the
[case matrix](balsara-and-tov-cases.md#balsara-exampletest-matrix).
Evidence (descriptive behavior): `test:IllinoisGRMHD/test/test.ccl#commented-case=Balsara4`

There is no magnetizedTOV block with per-case tolerances or a process-count setting in
this test declaration file.
Evidence (descriptive behavior): `test:IllinoisGRMHD/test/test.ccl#file`, `par:IllinoisGRMHD/test/magnetizedTOV.par#file`

## Sources

- [test/Balsara1.par](../../IllinoisGRMHD/test/Balsara1.par)
- [test/Balsara1/Balsara1.par](../../IllinoisGRMHD/test/Balsara1/Balsara1.par)
- [test/Balsara1/rho.x.asc](../../IllinoisGRMHD/test/Balsara1/rho.x.asc)
- [test/Balsara2.par](../../IllinoisGRMHD/test/Balsara2.par)
- [test/Balsara2/Balsara2.par](../../IllinoisGRMHD/test/Balsara2/Balsara2.par)
- [test/Balsara2/rho.x.asc](../../IllinoisGRMHD/test/Balsara2/rho.x.asc)
- [test/Balsara3.par](../../IllinoisGRMHD/test/Balsara3.par)
- [test/Balsara3/Balsara3.par](../../IllinoisGRMHD/test/Balsara3/Balsara3.par)
- [test/Balsara3/rho.x.asc](../../IllinoisGRMHD/test/Balsara3/rho.x.asc)
- [Balsara4.par](../../IllinoisGRMHD/test/Balsara4.par)
- [test/Balsara5.par](../../IllinoisGRMHD/test/Balsara5.par)
- [test/Balsara5/Balsara5.par](../../IllinoisGRMHD/test/Balsara5/Balsara5.par)
- [test/Balsara5/rho.x.asc](../../IllinoisGRMHD/test/Balsara5/rho.x.asc)
- [test/magnetizedTOV.par](../../IllinoisGRMHD/test/magnetizedTOV.par)
- [test/magnetizedTOV/magnetizedTOV.par](../../IllinoisGRMHD/test/magnetizedTOV/magnetizedTOV.par)
- [rho.maximum.asc](../../IllinoisGRMHD/test/magnetizedTOV/rho.maximum.asc)
- [test.ccl](../../IllinoisGRMHD/test/test.ccl)
- External · [Cactus Users' Guide, Adding a Test Suite](https://einsteintoolkit.org/usersguide/UsersGuide.html#x1-350000C1.8.5)

## See Also

- See also: [Balsara and TOV Cases](balsara-and-tov-cases.md)
- See also: [Schedule Lifecycle](../architecture/schedule-lifecycle.md)
- See also: [Reconstruction, Fluxes, and Sources](../evolution/reconstruction-fluxes-and-sources.md)
