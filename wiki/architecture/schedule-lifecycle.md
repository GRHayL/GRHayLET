# Schedule Lifecycle

> IllinoisGRMHD declared ordering, storage, and registration · Status: confirmed
> Up: [Architecture](index.md)

## Summary

`schedule.ccl` declares registration, initial conversion, recurring recovery,
optional stress-energy coupling, MoL RHS, analysis conversion, four conditional
variant handoffs, and a backward-compatible branch. `MoL_registration.c`
declares evolved/RHS, constrained, and save/restore registrations. These are
schedule and call-shape claims only; no runtime execution was observed.

## Detail

### Storage and Registration

Unconditional storage covers HydroBase magnetic/vector-potential groups,
three-timelevel hydrodynamic conservatives and EM potential state, primitives,
centered/staggered B, RHS, reconstructed/characteristic/flux temporaries,
`Ye_star_flux`, `ent_star_flux`, and `failure_checker`. Tabulated selection adds
three-timelevel `Ye_star` and `Ye_star_rhs` while repeating `Ye_star_flux` in
its conditional storage clause; entropy evolution likewise adds `ent_star` and
`ent_star_rhs` while repeating `ent_star_flux`. Non-tabulated entropy
selection additionally stores the thorn-owned `hybrid_entropy` proxy.

Setup declares:

1. `IllinoisGRMHD_RegisterVars` in `MoL_Register`;
2. Driver BC registration in `Driver_BoundarySelect`;
3. `IllinoisGRMHD_InitSymBound` at `BASEGRID`.
4. `IllinoisGRMHD_check_eos_support` at `CCTK_WRAGH` after modern or legacy
   GRHayL initialization, before grid setup.

`IllinoisGRMHD_RegisterVars` registers `Ax`, `Ay`, `Az`, and `phitilde` against
their scalar RHS variables, and registers conservative groups against their RHS
groups. Entropy and electron-fraction groups are conditional. HydroBase rho,
pressure, and eps are constrained; entropy and Y_e/temperature are conditional.
With entropy enabled and a non-tabulated EOS, `hybrid_entropy` is also
registered as constrained;
Tmunu groups are constrained when enabled, but the three Tmunu registration
return values are not accumulated into `ierr`. Failures returned by those calls
therefore do not reach the later `CCTK_ERROR` checks through `ierr`. ADMBase
lapse, shift, metric, and curvature are save-and-restore groups. Every other
registration call accumulates its return value into `ierr` before a check.

The MoL entry declares registration and the interface exposes the alias used by the C
body.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_RegisterVars`, `ccl:IllinoisGRMHD/interface.ccl#uses-function=MoLRegisterEvolved`

The three Tmunu returns are excluded from the local accumulated registration status.
Evidence (descriptive behavior): `c:IllinoisGRMHD/src/MoL_registration.c#symbol=IllinoisGRMHD_RegisterVars`

### Declared Phase Graph

1. **Initial data:** `IllinoisGRMHD_Prim2Con2Prim` runs in
   `HydroBase_Prim2ConInitial`: HydroBase ingress; optional primitive
   perturbation follows ingress, synchronizes changed potentials, and is
   explicitly before A-to-B reconstruction. The curl precedes Prim2Con, followed by Con2Prim and optional HydroBase
   egress.
2. **Post-initial symmetry:** `IllinoisGRMHD_set_gz_symmetries` is declared at
   `CCTK_POSTPOSTINITIAL` after `Con2Prim`.
3. **Recurring recovery:** `IllinoisGRMHD_Con2Prim` runs in
   `HydroBase_Con2Prim`: declared sync, A outer boundary, B reconstruction,
   optional conservative perturbation, Con2Prim, then matter outer boundary.
4. **Optional coupling:** `IllinoisGRMHD_compute_Tmunu` is in `AddToTmunu` when
   `update_Tmunu` is true.
5. **RHS:** `IllinoisGRMHD_RHS` is in `MoL_CalcRHS`; sources precede fluxes;
   an active `NRPyLeakageET` condition adds HydroBase egress with metric,
   lapse, shift, native velocity, and centered B reads, plus velocity,
   Lorentz-factor, and magnetic writes; EM gauge RHS is after flux evaluation.
6. **Analysis:** positive `Convert_to_HydroBase_every` or active leakage declares
   egress at `CCTK_ANALYSIS`, before leakage luminosities and named diagnostics,
   with named before/after constraints.
7. **Variants and compatibility:** EOS/entropy conditions schedule one family
   into each Prim2Con, Con2Prim, hydro-boundary, source, flux, and perturbation
   handoff. Exact selection and state extras belong to
   [State and EOS Modes](../evolution/state-and-eos-modes.md). An active
   `ID_converter_ILGRMHD` condition declares compatibility storage,
   initialization/data copies, forced conversions, and Hybrid-family handoffs.

The [compatibility sunset discussion](../integration/migration-and-backward-compatibility.md#sunset-statement-versus-release-support)
separates the present schedule from the unresolved release policy.

The initial conversion group and RHS group establish separate lifecycle positions.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_Prim2Con2Prim`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_RHS`

The [converters and cadence](../integration/hydrobase-grhaylib-and-tmunu.md#declared-egress-placements)
and [Tmunu handoff](../integration/hydrobase-grhaylib-and-tmunu.md#tmunu-handoff)
give the visible destinations and guards. Recheck these consumers when the
respective exported fields or contribution order changes.

The [recovery family bodies](../evolution/con2prim-recovery-and-diagnostics.md#recovery-ladder-shared-by-all-families)
show the per-call recovery and recomputation behind the declared recovery bin.
Impact (illinoisgrmhd-hybrid-entropy): Recheck optional entropy reads, writes, and synchronization against the scheduled recovery handoff.

### Sync Handoffs

The initial B reconstruction declares synchronization of centered and staggered
B. Recurring `IllinoisGRMHD_sync` unconditionally lists conservatives,
`Ye_star`, `ent_star` (groups whose storage is conditional), and EM potential
state in its `SYNC` clause. Its scheduling alias
`IllinoisGRMHD_sync_conservatives` is the explicit predecessor of A boundaries.
Its local C function body is empty; synchronization is expressed by the CCL
`SYNC` clause. Variant Prim2Con
and hydro-boundary entries add mode-specific `SYNC` lists. These are declared
handoffs, not observed communication.

HybridEntropy recovery requires no incoming proxy value: its first loop writes
`hybrid_entropy` at every local point before the second loop consumes it, and
its C2P occurrence declares this field only as output. Both modern and legacy
Hybrid Prim2Con occurrences declare velocity inputs.

The conservative sync uses an empty local body and declares its sync and alias in
Con2Prim.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_sync`, `c:IllinoisGRMHD/src/sync.c#symbol=IllinoisGRMHD_sync`

### Ownership Boundaries

This page owns phase/order and handoff declarations. It does not restate exact
2x2 EOS/entropy dispatch, conversion kernels, recovery ladders, matter-boundary
return rules, magnetic algorithms, or external scheduler semantics. Schedule
verbs here mean “declares” or “schedules,” never “was observed to execute.”

The (initial) perturbation group follows import and precedes curl. Each primitive
perturbation placement declares the A/phi sync.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_perturb_primitives`

| Family | Primitives declaration |
| --- | --- |
| Hybrid | Primary placement and compatibility placement (Ev: `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_perturb_primitives?occurrence=1`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_perturb_primitives?occurrence=2`) |
| HybridEntropy | Primary placement (Ev: `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_entropy_perturb_primitives`) |
| Tabulated | Primary placement (Ev: `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_tabulated_perturb_primitives`) |
| TabulatedEntropy | Primary placement (Ev: `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_tabulated_entropy_perturb_primitives`) |

| Family | Prim2Con declaration |
| --- | --- |
| Hybrid | Primary placement and compatibility placement (Ev: `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_prims_to_conservs?occurrence=1`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_prims_to_conservs?occurrence=2`) |
| HybridEntropy | Primary placement (Ev: `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_entropy_prims_to_conservs`) |
| Tabulated | Primary placement (Ev: `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_tabulated_prims_to_conservs`) |
| TabulatedEntropy | Primary placement (Ev: `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_tabulated_entropy_prims_to_conservs`) |

HybridEntropy recovery declares the proxy output without an entry-state read.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_entropy_conservs_to_prims`

Both Hybrid Prim2Con placements declare velocity reads.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_prims_to_conservs?occurrence=1`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_hybrid_prims_to_conservs?occurrence=2`

The A boundary follows the conservative sync alias. The stress-energy operation
declares reads and writes for the additive destinations.
Evidence (scientific/interface requirement): `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_A_i_outer_boundaries`, `ccl:IllinoisGRMHD/schedule.ccl#schedule=IllinoisGRMHD_compute_Tmunu`

See the [HydroBase export placements](../integration/hydrobase-grhaylib-and-tmunu.md#declared-egress-placements) for converter field sets and modern, leakage, and compatibility guards.

## Sources

- [interface.ccl](../../IllinoisGRMHD/interface.ccl)
- [schedule.ccl](../../IllinoisGRMHD/schedule.ccl)
- [MoL_registration.c](../../IllinoisGRMHD/src/MoL_registration.c)
- [sync.c](../../IllinoisGRMHD/src/sync.c)

## See Also

- See also: [State and EOS Modes](../evolution/state-and-eos-modes.md)
- See also: [Cactus Surface and Build](cactus-surface-and-build.md)
- See also: [HydroBase, GRHayLib, and Tmunu](../integration/hydrobase-grhaylib-and-tmunu.md)
- See also: [Matter Boundaries and Perturbations](../evolution/matter-boundaries-and-perturbations.md)
