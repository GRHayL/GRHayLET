# Electromagnetic Boundaries and Symmetry

> IllinoisGRMHD electromagnetic boundaries and symmetry · Status: confirmed
> Up: [Magnetics](index.md)

## Summary

`EM_BC=frozen` skips A/`phitilde` outer filling; public `copy` selection runs
linear extrapolation for those evolved potentials, after which magnetic
reconstruction supplies copy-style lower B edges. Public `Symmetry` accepts only
`none`. Dormant equatorial branches exist but do not constitute supported
equatorial operation.

## Detail

### EM outer boundaries

`IllinoisGRMHD_A_i_outer_boundaries` returns immediately for
`EM_BC=frozen`. Otherwise, including the public `copy` selection, it:

1. returns at iteration zero or on any nonzero refinement level;
2. rejects unequal x/y/z ghost widths;
3. processes every physical ghost layer in x-max, y-max, z-max, x-min, y-min,
   z-min order; and
4. sets `phitilde` and all three A components by linear extrapolation,
   `2*adjacent - next-adjacent`.

z-min filling runs only for `Symmetry=none`. `cctk_bbox` gates every physical
face. Shared frozen pairing and minimum ghost-zone requirements belong to
[Matter Boundaries and Perturbations](../evolution/matter-boundaries-and-perturbations.md).

B itself is rebuilt [after this A fill](staggered-state-and-magnetic-reconstruction.md#declared-invocation-points).
[Its curl loop](staggered-state-and-magnetic-reconstruction.md#illinoisgrmhd_compute_b_and_bstagger_from_a)
copies only at the lower edge of each differenced axis; the routine then averages
to centers.

The EM selector and A edge body establish the applicable boundary and extrapolation
path.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/param.ccl#parameter=EM_BC`, `c:IllinoisGRMHD/src/A_i_outer_boundaries.c#symbol=IllinoisGRMHD_A_i_outer_boundaries`, `c:IllinoisGRMHD/src/compute_B_and_Bstagger_from_A.c#symbol=IllinoisGRMHD_compute_B_and_Bstagger_from_A`

### Driver and sync declarations

`IllinoisGRMHD_specify_driver_BCs` registers Driver BC `none` for `Ax`, `Ay`,
`Az`, `phitilde`, centered B, and staggered B because local routines handle
them manually. The function also ends with an unconditional `printf("3\n")`;
this is a code-visible setup output, not validation that registration worked.
The recurring Con2Prim schedule declares a `SYNC` of
conservatives, conditional extras, A, and `phitilde` through the empty C entry
point `IllinoisGRMHD_sync`; reconstruction blocks separately declare `SYNC`
for both B groups. These are CCL/Driver registrations and declarations, not an
observed communication trace.

Driver registrations select BCs by variable/group and the sync entry carries the CCL
handoff.
Evidence (scientific/interface requirement): `c:IllinoisGRMHD/src/specify_driver_BCs.c#symbol=IllinoisGRMHD_specify_driver_BCs`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_sync`

### Public symmetry boundary and dormant code

`param.ccl` exposes only `Symmetry="none"` and describes equatorial support as
work in progress. If an out-of-schema caller nevertheless forces
`equatorial`, `IllinoisGRMHD_InitSymBound` enters its equatorial branch: it
assigns B-center z parities using `Sym_Bz` and odd z parity for `Stildez` and
`vz`. Its “impossible symmetry” error applies only to strings that are neither
`equatorial` nor `none`; forcing `equatorial` does not enter that error branch.

This does not make equatorial symmetry operational. The separate
`IllinoisGRMHD_set_symmetry_gzs_staggered` helper explicitly calls
`CCTK_VERROR` when `Symmetry=equatorial`, with a source warning that support is
unsafe and the error would need removal. When allowed past that guard, it
derives the number of negative-z ghost points and reflects with
`(2*num_gzs - stagger_z) - k`; only `stagger_z` changes that formula, while
its `stagger_x` and `stagger_y` arguments are source-marked unused.

Parity data are spread across local routines:

- `IllinoisGRMHD_InitSymBound` initially registers even group parity, then the
  forced-equatorial overrides described above.
- `IllinoisGRMHD_compute_B_and_Bstagger_from_A` supplies component parity
  arrays for A, `phitilde`, centered B, and staggered B around curl work.
- `IllinoisGRMHD_set_gz_symmetries`, scheduled after initial recovery, calls
  the staggered helper for `phitilde`, A, and centered/staggered B only inside
  its equatorial branch.

Therefore valid public input supports `none`; partial forced-equatorial code
and an explicit helper abort are a support limitation, not a contradiction.

The keyword permits `none`. The separate C setup contains dormant parity code and the
staggered ghost helper diagnoses equatorial use.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/param.ccl#parameter=Symmetry`, `c:IllinoisGRMHD/src/InitSymBound.c#symbol=IllinoisGRMHD_InitSymBound`, `c:IllinoisGRMHD/src/symmetry_gzs_staggered.c#symbol=IllinoisGRMHD_set_symmetry_gzs_staggered`

The post-initial declaration calls the named symmetry routine and `Sym_Bz` supplies the
parity selection.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_set_gz_symmetries`, `c:IllinoisGRMHD/src/set_gz_symmetries.c#symbol=IllinoisGRMHD_set_gz_symmetries`, `ccl:IllinoisGRMHD/param.ccl#parameter=Sym_Bz`

## Sources

- [param.ccl](../../IllinoisGRMHD/param.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [A_i_outer_boundaries.c](../../IllinoisGRMHD/src/A_i_outer_boundaries.c)
- [InitSymBound.c](../../IllinoisGRMHD/src/InitSymBound.c)
- [compute_B_and_Bstagger_from_A.c](../../IllinoisGRMHD/src/compute_B_and_Bstagger_from_A.c)
- [set_gz_symmetries.c](../../IllinoisGRMHD/src/set_gz_symmetries.c)
- [specify_driver_BCs.c](../../IllinoisGRMHD/src/specify_driver_BCs.c)
- [symmetry_gzs_staggered.c](../../IllinoisGRMHD/src/symmetry_gzs_staggered.c)

## See Also

- See also: [Staggered State and Magnetic Reconstruction](staggered-state-and-magnetic-reconstruction.md)
- See also: [Matter Boundaries and Perturbations](../evolution/matter-boundaries-and-perturbations.md)
- See also: [Parameters and Runtime Controls](../integration/parameters-and-runtime-controls.md)
