# GRHayLib Contract

> GRHayLID delegated EOS APIs, representation, and table metadata · Status: confirmed
> Up: [Integration](index.md)

## Summary

The GRHayLID integration uses the shared GRHayLib EOS selection, effective
table metadata, and typed output temporaries. The local call sites establish
input/output boundaries and status checks.

## Detail

### Shared selection and precision

GRHayLID uses GRHayLib's `EOS_type`. See the
[configuration and header declarations](../architecture/purpose-and-build-surface.md#compilation-and-header-surface)
for the header include, the declared HDF5 requirement, and the required eight-byte
Cactus real. The declaration leaves dependency discovery and link success open.
Claim GRHAYLIB-CONTRACT-01 · declared · parameter · Common
Evidence (scientific/interface requirement): `ccl:GRHayLID/param.ccl#parameter=EOS_type`

The gas and sphere output-pointer calls use `CCTK_REAL` temporaries. The
[hydro generator](../initial-data/one-d-tests-hydro.md#sound-wave-and-eos),
[beta residual](../initial-data/beta-equilibrium.md#pointwise-state-construction), and
[Tabulated entropy](../initial-data/entropy-computation.md#tabulated-entropy-publication)
use local doubles. The precision guard covers those API surfaces. No pointer
cast bridges the representations.

### Local calls and external metadata

The local beta code uses EOS bounds and atmosphere metadata, and reads the table's Ye
nodes. Recheck the caller entry guards, final residual check, and root scan together
when the handle reads or call order changes. Table provenance, interpolation,
initialized pointers, and ABI remain external.
Claim GRHAYLIB-CONTRACT-06 · out-of-scope · external-behavior · BetaEquilibrium
Evidence (descriptive behavior): `c:GRHayLID/src/BetaEquilibrium.c#symbol=GRHayLID_BetaEquilibrium`, `c:GRHayLID/src/BetaEquilibrium.c#symbol=GRHayLID_beta_root`, `c:GRHayLID/src/ComputeEntropy.c#symbol=GRHayLID_compute_entropy_tabulated`

| Operation | Library API |
| --- | --- |
| Hybrid cold and thermal state | `ghl_hybrid_compute_P_cold_and_eps_cold`, `ghl_hybrid_compute_epsilon` |
| Native entropy | `ghl_hybrid_compute_entropy_function` |
| Tabulated thermodynamics | `ghl_tabulated_compute_P_eps_from_T`, `ghl_tabulated_compute_P_eps_S_from_T` |
| Base chemical potentials | `ghl_tabulated_compute_P_eps_muhat_mue_mup_mun_from_T` |
| Effective bounds | `ghl_tabulated_enforce_bounds_rho_Ye_T` |

## Sources

- [param.ccl](../../../GRHayLID/param.ccl)
- [BetaEquilibrium.c](../../../GRHayLID/src/BetaEquilibrium.c)
- [ComputeEntropy.c](../../../GRHayLID/src/ComputeEntropy.c)

## See Also

- See also: [Keyword Extensions](hydrobase-keyword-extensions.md)
- See also: [Parameters](parameters-and-configurations.md)
- See also: [Beta](../initial-data/beta-equilibrium.md)
- See also: [Entropy](../initial-data/entropy-computation.md)
