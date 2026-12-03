# GRHayLID Glossary

> Page status: reviewed

## Terms

| Term | Meaning |
| --- | --- |
| GRHayLID | Local initial-data thorn and sole domain tree for this branch. [Purpose and build surface](architecture/purpose-and-build-surface.md) |
| initial data (ID) | State setup purpose documented for the local thorn. [Purpose and build surface](architecture/purpose-and-build-surface.md) |
| shared storage | No private gridfunction groups; beta requests shared Ye/T storage. [Purpose and build surface](architecture/purpose-and-build-surface.md) |
| HydroBase_Initial | Declared group receiving initial-hydro schedules. [Schedule lifecycle](architecture/schedule-lifecycle.md) |
| HydroBase_Prim2ConInitial | Declared ordering target after beta-equilibrium setup. [Schedule lifecycle](architecture/schedule-lifecycle.md) |
| mode | Feature or selection axis used by applicability rows and schedule guards. [Schedule lifecycle](architecture/schedule-lifecycle.md) |
| HydroTest1D | HydroBase `initial_hydro` keyword extension selecting local one-dimensional tests. [One-Dimensional Hydrodynamic Tests](initial-data/one-d-tests-hydro.md) |
| Balsara tests | Five named one-dimensional live dispatch arms. [One-Dimensional Hydrodynamic Tests](initial-data/one-d-tests-hydro.md) |
| shock tube | One-dimensional live dispatch arm with a selectable discontinuity. [One-Dimensional Hydrodynamic Tests](initial-data/one-d-tests-hydro.md) |
| sound wave | Live direction-selected sinusoidal velocity perturbation. [One-Dimensional Hydrodynamic Tests](initial-data/one-d-tests-hydro.md) |
| equilibrium test | Live one-dimensional arm with its local state setup. [One-Dimensional Hydrodynamic Tests](initial-data/one-d-tests-hydro.md) |
| shock direction | Parameter selecting coordinate rotation for one-dimensional states. [One-Dimensional Hydrodynamic Tests](initial-data/one-d-tests-hydro.md) |
| vector potential | Locally written magnetic potential fields. [One-Dimensional Magnetic Tests](initial-data/one-d-tests-magnetic.md) |
| staggering | Component-specific transverse half-cell offsets for Avec. [One-Dimensional Magnetic Tests](initial-data/one-d-tests-magnetic.md) |
| Avec | HydroBase vector-potential destination written by magnetic setup. [One-Dimensional Magnetic Tests](initial-data/one-d-tests-magnetic.md) |
| Bvec | HydroBase magnetic-field destination written by magnetic setup. [One-Dimensional Magnetic Tests](initial-data/one-d-tests-magnetic.md) |
| IsotropicGas | Uniform three-dimensional gas setup. [Isotropic gas](initial-data/isotropic-gas.md) |
| ConstantDensitySphere | Interior/exterior three-dimensional sphere setup. [Constant density sphere](initial-data/constant-density-sphere.md) |
| beta equilibrium | Constant-temperature electron-fraction setup for tabulated EOS selection. [Beta equilibrium](initial-data/beta-equilibrium.md) |
| atmosphere | Branch using visible atmosphere-handle fields below the local density threshold. [Beta equilibrium](initial-data/beta-equilibrium.md) |
| entropy computation | Simple/Hybrid native proxy and Tabulated entropy with explicit consumer contracts. [Entropy computation](initial-data/entropy-computation.md) |
| keyword extension | Shared HydroBase selector value added by a local `EXTENDS KEYWORD` clause. [HydroBase Keyword Extensions](integration/hydrobase-keyword-extensions.md) |
| initial_hydro | HydroBase selection extended with three local setup families. [HydroBase Keyword Extensions](integration/hydrobase-keyword-extensions.md) |
| GRHayLib | External library boundary visible through declarations, handles, and `ghl_*` calls. [GRHayLib Contract](integration/grhaylib-contract.md) |
| ghl_eos handle | External handle whose fields are visibly read by local functions. [GRHayLib Contract](integration/grhaylib-contract.md) |
| EOS_type | Shared GRHayLib keyword used by local guards and entropy schedule dispatch. [GRHayLib Contract](integration/grhaylib-contract.md) |
| CHECK_PARAMETER | Header macro that checks the local `-1` sentinel convention. [Parameters and configurations](integration/parameters-and-configurations.md) |
| -1 sentinel | Forbidden real-parameter value used to mark required unset inputs. [Parameters and configurations](integration/parameters-and-configurations.md) |
| coverage gap | Missing checked-in evidence dimension, not proof of a defect. [Coverage gaps](validation/coverage-gaps.md) |

## See Also

- See also: [Catalog](catalog.md)
- See also: [Workflows](workflows.md)
