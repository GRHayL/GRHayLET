# GRHayLID Catalog

> Page status: reviewed

| Page | Scope | Query terms |
| --- | --- | --- |
| [Purpose and Build Surface](architecture/purpose-and-build-surface.md) | Local setups, CCL interfaces, dependencies, and build inputs. | GRHayLID; initial data; HDF5; manifest; shared storage; REAL_PRECISION |
| [Declared Schedule Lifecycle](architecture/schedule-lifecycle.md) | Schedule guards, bins, ordering, and declared read/write sets. | schedule; guards; ordering; reads; writes; entropy dispatch |
| [One-Dimensional Hydro Tests](initial-data/one-d-tests-hydro.md) | Eight live dispatch arms, EOS-consistent energy selection, and direction rotation. | Balsara; shock tube; sound wave; equilibrium; direction |
| [One-Dimensional Magnetic Tests](initial-data/one-d-tests-magnetic.md) | Magnetic guards, Avec/Bvec initialization, rotations, coordinate use, and staggering intent. | vector potential; Avec; Bvec; staggering; rotation |
| [Isotropic Gas](initial-data/isotropic-gas.md) | Uniform thermodynamic state, preconditions, EOS call boundary, and zero velocity. | IsotropicGas; uniform state; zero velocity |
| [Constant-Density Sphere](initial-data/constant-density-sphere.md) | Interior/exterior state, radius branch, velocities, and EOS call boundaries. | ConstantDensitySphere; interior; exterior; radius |
| [Beta Equilibrium](initial-data/beta-equilibrium.md) | Tabulated guard, bounds/sentinel ordering, atmosphere branch, and visible writes. | beta equilibrium; atmosphere; constant temperature; standalone feature |
| [Entropy Computation](initial-data/entropy-computation.md) | Simple/Hybrid native proxy opt-in and Tabulated entropy with deliberate primitive replacement. | entropy; Hybrid; Tabulated; bounds enforcement, allow_native_entropy_proxy |
| [HydroBase Keyword Extensions](integration/hydrobase-keyword-extensions.md) | Six keyword extensions, their guards, and scheduled HydroBase writes. | EXTENDS KEYWORD; initial_hydro; initial entropy; Avec; Bvec, Balsara |
| [GRHayLib Contract](integration/grhaylib-contract.md) | Shared EOS keyword, include chain, visible handle reads and API calls, and external boundary. | EOS_type; ghl_eos; API calls; HDF5; delegation; REAL_PRECISION |
| [Parameters and Configurations](integration/parameters-and-configurations.md) | Restricted controls, sentinel checks, consumers, and input limits. | parameters; sentinel; stagger_A_fields; parfile absence |
| [Coverage Gaps](validation/coverage-gaps.md) | Checked-in test/configuration/oracle absence, uncovered axes, and ranked evidence proposals. | test absence; parfile absence; untested axes; proposals |
