# IllinoisGRMHD Catalog

| Page | Scope | Query terms |
| --- | --- | --- |
| [Cactus Surface and Build](architecture/cactus-surface-and-build.md) | Declared CCL/build/header surfaces and evidence limits. | implements, inherits, aliases, timelevels, make.code.defn, REAL_PRECISION |
| [IllinoisGRMHD Overview](architecture/overview.md) | Purpose, provenance, repository map, and attributed design intent. | IllinoisGRMHD, GRMHD, authors, license, repository shape |
| [Schedule Lifecycle](architecture/schedule-lifecycle.md) | Declared phase ordering, MoL registration, handoffs, and sync. | IllinoisGRMHD_RHS, IllinoisGRMHD_Con2Prim, AddToTmunu, sync |
| [Con2Prim Recovery and Diagnostics](evolution/con2prim-recovery-and-diagnostics.md) | Recovery ladder, fallbacks, counters, and actual repair encoding. | IllinoisGRMHD_Con2Prim, failure_checker, Font1D, atmosphere reset |
| [Matter Boundaries and Perturbations](evolution/matter-boundaries-and-perturbations.md) | Matter BC guards/fills and primitive/conservative perturbations. | Matter_BC, random_seed, random_pert, ghost zones |
| [Primitive-Conservative Conversion](evolution/primitive-conservative-conversion.md) | Ordinary Prim2Con and post-recovery conservative recomputation. | Prim2Con, prims_to_conservs, rho_star, ent_star, Ye_star |
| [Reconstruction, Fluxes, and Sources](evolution/reconstruction-fluxes-and-sources.md) | Metric sources, PPM reconstruction, HLLE fluxes, and divergence. | PPM, HLLE, HLL, calculate_fluxes_rhs, source terms |
| [State and EOS Modes](evolution/state-and-eos-modes.md) | State roles and primary family selection for locally handled EOS/entropy values. | EOS_type, evolve_entropy, HybridEntropy, TabulatedEntropy, hybrid_entropy |
| [HydroBase, GRHayLib, and Tmunu Boundary](integration/hydrobase-grhaylib-and-tmunu.md) | Conversion conventions, magnetic rescaling, cadence, and Tmunu. | HydroBase, GRHayLib, TmunuBase, Convert_to_HydroBase_every, smallbPoynET, Tmunu |
| [Migration and Backward Compatibility](integration/migration-and-backward-compatibility.md) | Old-to-new mappings and current retained compatibility surfaces. | ID_converter_ILGRMHD, old parfiles, ET_2024_11 |
| [Parameters and Runtime Controls](integration/parameters-and-runtime-controls.md) | Local parameter declarations and shared-selector boundaries. | EOS_type, evolve_entropy, Matter_BC, EM_BC, Convert_to_HydroBase_every |
| [Electromagnetic Boundaries and Symmetry](magnetics/electromagnetic-boundaries-and-symmetry.md) | EM fills, Driver registrations, parity, and symmetry limits. | EM_BC, Symmetry, equatorial, parity |
| [Induction and Lorenz-Gauge RHS](magnetics/induction-and-lorenz-gauge-rhs.md) | HLL A-flux, gauge gradients, and `phitilde` RHS. | A_flux_rhs, phitilde_rhs, Lorenz damping |
| [Staggered State and Magnetic Reconstruction](magnetics/staggered-state-and-magnetic-reconstruction.md) | A/B placement, curl, and centering. | Ax, phitilde, Bx_stagger, densitized B, constrained transport, A/B staggering |
| [Balsara and TOV Cases](validation/balsara-and-tov-cases.md) | Shipped configuration matrix and visible coverage limits. | Balsara, Balsara1, Balsara4, magnetizedTOV, Simple, Hybrid |
| [Test Harness and Oracles](validation/test-harness-and-oracles.md) | Test declarations, tolerances, file roles, and naming gaps. | test oracle, ABSTOL, RELTOL, NPROCS |
