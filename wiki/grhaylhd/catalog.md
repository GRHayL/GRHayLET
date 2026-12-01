# GRHayLHD Catalog

> Page status: reviewed

| Page | Scope | Query terms |
| --- | --- | --- |
| [Purpose and Build Surface](architecture/purpose-build-surface.md) | Stated scope, thorn interface, dependencies, and checked-in compilation manifests. | GRHD; non-magnetic; manifests; HDF5 |
| [Variables and Storage](architecture/variables-and-storage.md) | Owned state, conditional storage, timelevels, tags, and local registration consumers. | conservatives; RHS; flux; storage; timelevels |
| [Declared Schedule Lifecycle](architecture/schedule-lifecycle.md) | Schedule phases, guards, ordering, and declared read/write/sync sets. | schedule; guards; ordering; reads; writes; syncs |
| [EOS and Entropy Variants](evolution/eos-entropy-variants.md) | Canonical four-mode dispatch, state, operations, recovery, and test-selection matrix. | Hybrid; Simple; Tabulated; entropy; mode matrix |
| [Primitive-Conservative Conversion](evolution/primitive-conservative-conversion.md) | Metric and primitive setup, zero-field invariant, limits, conservative computation, and writeback. | Prim2Con; zero BU; limits; u0; writeback |
| [Conservative Recovery](evolution/conservative-recovery.md) | Atmosphere paths, solver retries, mode fallbacks, writeback, recomputation, and diagnostics. | Con2Prim; atmosphere; averaging; Font1D; diagnostics |
| [RHS Fluxes and Sources](evolution/rhs-fluxes-and-sources.md) | Source-before-flux declarations, metric helpers, reconstruction, fluxes, and RHS accumulation. | source RHS; flux RHS; PPM; HLLE; interpolation |
| [Matter Boundaries and Symmetry](evolution/matter-boundaries-and-symmetry.md) | Copy/outflow/frozen faces, inflow signs, conservative recomputation, and selectable symmetry. | copy; outflow; frozen; faces; inflow; symmetry |
| [Perturbations and Diagnostics](evolution/perturbations-and-diagnostics.md) | Schedule positions, four-family perturbed fields, RNG use, and diagnostic boundary. | perturbation; random seed; OpenMP; failure checker |
| [HydroBase Velocity Conversion](integration/hydrobase-velocity-conversion.md) | Native/Valencia conversion, Lorentz factor, and diagnostic cadence. | native velocity; Valencia; Lorentz factor; cadence |
| [GRHayLib Contract](integration/grhaylib-contract.md) | Local parameter/EOS handles, visible API-call families, and external-library proof boundary. | GRHayLib; API calls; EOS handle; delegation; REAL_PRECISION |
| [ADM, MoL, and Tmunu Contracts](integration/adm-mol-tmunu-contracts.md) | ADM reads, registration classes, aliases, `u0`, and additive stress-energy contribution. | ADMBase; MoL; TmunuBase; registration; u0, Tmunu |
| [Parameters and Configurations](integration/parameters-and-configurations.md) | Local controls, shared selections, parfile roles, and provenance limits. | local parameters; shared selections; parfiles; provenance |
| [Test Inventory and Oracles](validation/test-inventory-and-oracles.md) | Declared cases, authored and companion inputs, stored profiles, and provenance. | Balsara; Balsara0; TOV; parfiles; ASCII; RELTOL |
| [Coverage Gaps](validation/coverage-gaps.md) | Ranked proposals for missing mode, state, lifecycle, provenance, and scientific evidence. | missing modes; internal state; lifecycle; proposals; risk |
