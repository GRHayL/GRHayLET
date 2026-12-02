# Matter Boundaries and Symmetry

> GRHayLHD matter boundary reconstruction and selectable symmetry · Status: confirmed
> Up: [Evolution](index.md)

## Summary

`Matter_BC` permits `copy`, `outflow`, or `frozen`. Variant routines return for
frozen, otherwise copy adjacent primitives at six physical faces; outflow also
zeros a normal velocity whose sign points inward. Helpers then limit primitives
and recompute boundary conservatives. `Symmetry` permits only `none`, although
local code retains dormant equatorial branches.

## Detail

### Common gates

The parameter admits `copy`, `outflow`, and `frozen`.
Claim EV-BC-01 · declared · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=Matter_BC`

The Hybrid/Simple and Hybrid/Simple+Entropy bodies return for frozen and set the
outflow clamp only for outflow, so copy retains the adjacent normal velocity.
Evidence (descriptive behavior): `c:GRHayLHD/src/Hybrid/outer_boundaries.c#symbol=GRHayLHD_hybrid_outer_boundaries`, `c:GRHayLHD/src/HybridEntropy/outer_boundaries.c#symbol=GRHayLHD_hybrid_entropy_outer_boundaries`

The Tabulated and Tabulated+Entropy bodies apply the same frozen and outflow gates.
Evidence (descriptive behavior): `c:GRHayLHD/src/Tabulated/outer_boundaries.c#symbol=GRHayLHD_tabulated_outer_boundaries`, `c:GRHayLHD/src/TabulatedEntropy/outer_boundaries.c#symbol=GRHayLHD_tabulated_entropy_outer_boundaries`

Every body also returns at iteration zero or nonzero refinement level, requires
equal ghost-zone counts, and gates each face by `cctk_bbox`. Lower z requires
`Symmetry_none`.

### Six-face copy and inflow signs

| Face | Adjacent source | Outflow clamp on normal component |
| --- | --- | --- |
| x maximum | one x point inward | clamp `vx < 0` to zero |
| x minimum | one x point inward | clamp `vx > 0` to zero |
| y maximum | one y point inward | clamp `vy < 0` to zero |
| y minimum | one y point inward | clamp `vy > 0` to zero |
| z maximum | one z point inward | clamp `vz < 0` to zero |
| z minimum | one z point inward | clamp `vz > 0` to zero; only when symmetry is none |

Tangential velocities and mode scalar primitives copy unchanged from adjacent
point. Each local primitive object has `BU[0..2]` set zero. Mode helper builds
metric and auxiliaries at boundary point, calls primitive-limit/`u0` helper,
computes conservatives, and writes limited primitives plus core and optional
conservatives.

### Declared sync boundary

| Mode | Visible reprojection | CCL synchronization |
| --- | --- | --- |
| Hybrid/Simple | Core state at six faces. (Claim EV-BC-02 · visible-implementation · visible-dataflow · Hybrid/Simple) (Ev: `c:GRHayLHD/src/Hybrid/outer_boundaries.c#symbol=GRHayLHD_hybrid_outer_boundaries`) | Primitive fields for this mode (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_outer_boundaries`) |
| Hybrid/Simple+Entropy | Core and entropy state. (Claim EV-BC-03 · visible-implementation · visible-dataflow · Hybrid/Simple+Entropy) (Ev: `c:GRHayLHD/src/HybridEntropy/outer_boundaries.c#symbol=GRHayLHD_hybrid_entropy_outer_boundaries`) | Primitive fields for this mode (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_hybrid_entropy_outer_boundaries`) |
| Tabulated | Core, electron fraction, and temperature. (Claim EV-BC-04 · visible-implementation · visible-dataflow · Tabulated) (Ev: `c:GRHayLHD/src/Tabulated/outer_boundaries.c#symbol=GRHayLHD_tabulated_outer_boundaries`) | Primitive fields for this mode (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_outer_boundaries`) |
| Tabulated+Entropy | Core and both optional families. (Claim EV-BC-05 · visible-implementation · visible-dataflow · Tabulated+Entropy) (Ev: `c:GRHayLHD/src/TabulatedEntropy/outer_boundaries.c#symbol=GRHayLHD_tabulated_entropy_outer_boundaries`) | Primitive fields for this mode (Ev: `ccl:GRHayLHD/schedule.ccl#schedule=GRHayLHD_tabulated_entropy_outer_boundaries`) |

The schedule places outer boundaries after recovery. These blocks declare
primitive synchronization. The visible conservative reprojection has no
corresponding conservative sync in these blocks.

### Selectable symmetry and dormant code

The public `Symmetry` parameter permits only `none`.
Claim EV-SYM-01 · declared · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/param.ccl#parameter=Symmetry`

The setup body registers positive Cartesian flags for core and active optional groups.
Its dormant equatorial branch changes the z velocity/momentum parity and names
`Stildez`. See the
[PPM precondition](rhs-fluxes-and-sources.md#ghost-zone-precondition) for the separate
ghost-zone check.
Claim EV-SYM-02 · visible-implementation · visible-dataflow · Common
Evidence (descriptive behavior): `c:GRHayLHD/src/InitSymBound.c#symbol=GRHayLHD_InitSymBound`

The public range gates the dormant setup and recovery paths. Recheck the parameter,
parity setup, and
[recovery group lookup](conservative-recovery.md#dormant-symmetry-group-name) together
before describing equatorial support.
Claim status: unresolved; finding: GRH-0001.
[GRH-0001](../contradictions.md#grh-0001)

Refinement-level, symmetry registration, and synchronization results require
framework evidence.

## Sources

- [param.ccl](../../../GRHayLHD/param.ccl)
- [schedule.ccl](../../../GRHayLHD/schedule.ccl)
- [src/Hybrid/outer_boundaries.c](../../../GRHayLHD/src/Hybrid/outer_boundaries.c)
- [src/HybridEntropy/outer_boundaries.c](../../../GRHayLHD/src/HybridEntropy/outer_boundaries.c)
- [InitSymBound.c](../../../GRHayLHD/src/InitSymBound.c)
- [src/Tabulated/outer_boundaries.c](../../../GRHayLHD/src/Tabulated/outer_boundaries.c)
- [src/TabulatedEntropy/outer_boundaries.c](../../../GRHayLHD/src/TabulatedEntropy/outer_boundaries.c)

## See Also

- See also: [Conservative Recovery](conservative-recovery.md)
- See also: [EOS and Entropy Variants](eos-entropy-variants.md)
- See also: [Architecture Variables and Storage](../architecture/variables-and-storage.md)
