# Conservative Recovery

> GRHayLHD recovery, atmosphere paths, and diagnostic publication · Status: confirmed
> Up: [Evolution](index.md)

## Summary

All four recovery families undensitize positive-density data, try multi-method
recovery, and retry from bounded neighborhood blends. Hybrid EOS adds an explicit
Font1D fallback. Terminal failure resets to atmosphere. Recovered primitives
feed a separate conservative recomputation and local diagnostics.

## Detail

### Primary path and atmosphere path

Each function rejects `ghl_params->calc_prim_guess == false` before recovery.
It initializes complete primitive/conservative objects to zero, then loads
active mode conservatives, diagnostics, metric, and auxiliaries. Active
guesses are delegated to GRHayL; the guard does not implement previous-state guesses. Condition `cons.rho > 0.0`
enters solver path; its complement sets constant atmosphere, adds one to local
failure code, increments density-fix count, and marks success. The visible atmosphere gate and decoder both use non-positive density.

Positive-density Hybrid paths call `ghl_apply_conservative_limits` before
undensitization. Tabulated paths visibly skip that helper. All call
`ghl_undensitize_conservatives` and `ghl_con2prim_multi_method`. A product of
required recovered primitive fields is tested with `isnan`; optional entropy,
electron fraction, and temperature join product in relevant modes. NaN forces
local singular-error code.

### Bounded-neighborhood retries

On error, code bounds each coordinate to local grid and scans clipped
`i-1..i+1`, `j-1..j+1`, `k-1..k+1` neighborhood, excluding center. It sums
every active conservative field. A loop with `avg_weight` values 1 through 4
constructs `w*(neighbor_sum/n_avg) + (1-w)*center` for each active field,
with fixed neighbor count and `w = avg_weight/4`. With no neighbors it skips
these retries. It undensitizes, retries multi-method recovery, and repeats the NaN screen.
This is visible algorithmic structure; no numerical-quality or race-free claim
is inferred from comments.

For Hybrid EOS only, Hybrid and HybridEntropy reload/apply conservative
limits, undensitize, and call `ghl_hybrid_Font1D`. Simple skips this cold
fallback. Remaining errors or a failed NaN screen lead to atmosphere. Tabulated and TabulatedEntropy proceed directly from exhausted
weighted retries to atmosphere. All terminal paths update aggregate failures and the failure count above
`psi6threshold`. The regional denominator counts every grid point above that
threshold, including successful recoveries, and is labelled `AbovePsi6Threshold`.

### Post-recovery writes and recomputation

All paths call `ghl_enforce_primitive_limits_and_compute_u0` and abort through
helper on returned error. They write `rho`, `press`, `eps`, `u0`, and native
velocity. Entropy and tabulated families additionally write their mode
primitives.

A second OpenMP loop reconstructs metric and primitives, again zeros `BU`,
calls `ghl_compute_conservs`, and overwrites five core conservative fields plus
active `ent_star` and/or `Ye_star`. Before overwrite it snapshots original
conservatives; after computation it accumulates absolute differences and
denominators. Under `verbose == yes`, each variant prints aggregate backup,
limit, failure, iteration, and conservative-difference summaries; exact fields
follow mode.

### `failure_checker` legend versus write order

The Hybrid and HybridEntropy in-body legends record 1 for a nonpositive-density
atmosphere reset, 10 for speed limiting, 100 for exhausted recovery, 1000 for
backup use, 10000 for a tau fix, and 100000 for a momentum fix. Their terminal
branches add 100 before the sole final point assignment.
Evidence (descriptive behavior): `c:GRHayLHD/src/Hybrid/conservs_to_prims.c#symbol=GRHayLHD_hybrid_conservs_to_prims`, `c:GRHayLHD/src/HybridEntropy/conservs_to_prims.c#symbol=GRHayLHD_hybrid_entropy_conservs_to_prims`

The Tabulated and TabulatedEntropy bodies carry the same legend and write order.
Evidence (descriptive behavior): `c:GRHayLHD/src/Tabulated/conservs_to_prims.c#symbol=GRHayLHD_tabulated_conservs_to_prims`, `c:GRHayLHD/src/TabulatedEntropy/conservs_to_prims.c#symbol=GRHayLHD_tabulated_entropy_conservs_to_prims`
Impact (grhaylhd-variant-c): Recheck each recovery body's terminal marker, publication, regional failure denominator, and legend together.

### Dormant symmetry group name

All four variants visibly request `GRHayLHD::grmhd_conservatives` in their
equatorial blocks, matching the [declared state group](../architecture/variables-and-storage.md#owned-state-and-tags).
The [symmetry selector](matter-boundaries-and-symmetry.md#selectable-symmetry-and-dormant-code)
keeps these paths dormant.

### Mode-specific recovery

| Mode | Path and optional state |
| --- | --- |
| Hybrid/Simple | Core state, conservative limits, and a Hybrid-only Font1D attempt after weighted retries. (Claim EV-C2P-01 · visible-implementation · visible-call-order · Hybrid/Simple) (Ev: `c:GRHayLHD/src/Hybrid/conservs_to_prims.c#symbol=GRHayLHD_hybrid_conservs_to_prims`) |
| Hybrid/Simple+Entropy | Hybrid/Simple recovery with entropy included in the active inputs, NaN screen, and recomputation. (Claim EV-C2P-02 · visible-implementation · visible-call-order · Hybrid/Simple+Entropy) (Ev: `c:GRHayLHD/src/HybridEntropy/conservs_to_prims.c#symbol=GRHayLHD_hybrid_entropy_conservs_to_prims`) |
| Tabulated | Electron fraction and temperature join the mode dataflow. Exhausted retries go to atmosphere. (Claim EV-C2P-03 · visible-implementation · visible-call-order · Tabulated) (Ev: `c:GRHayLHD/src/Tabulated/conservs_to_prims.c#symbol=GRHayLHD_tabulated_conservs_to_prims`) |
| Tabulated+Entropy | Electron fraction, temperature, and entropy join the dataflow. Exhausted retries go to atmosphere. (Claim EV-C2P-04 · visible-implementation · visible-call-order · Tabulated+Entropy) (Ev: `c:GRHayLHD/src/TabulatedEntropy/conservs_to_prims.c#symbol=GRHayLHD_tabulated_entropy_conservs_to_prims`) |

The external multi-method implementation determines any behavior inside the delegated calls.

The interface describes `failure_checker` as overwritten at each substep.
Claim EV-C2P-05 · declared · cactus-interface · Common
Evidence (scientific/interface requirement): `ccl:GRHayLHD/interface.ccl#group=failure_checker`

## Sources

- [interface.ccl](../../../GRHayLHD/interface.ccl)
- [src/Hybrid/conservs_to_prims.c](../../../GRHayLHD/src/Hybrid/conservs_to_prims.c)
- [src/HybridEntropy/conservs_to_prims.c](../../../GRHayLHD/src/HybridEntropy/conservs_to_prims.c)
- [src/Tabulated/conservs_to_prims.c](../../../GRHayLHD/src/Tabulated/conservs_to_prims.c)
- [src/TabulatedEntropy/conservs_to_prims.c](../../../GRHayLHD/src/TabulatedEntropy/conservs_to_prims.c)

## See Also

- See also: [EOS and Entropy Variants](eos-entropy-variants.md)
- See also: [Primitive-Conservative Conversion](primitive-conservative-conversion.md)
- See also: [Architecture Variables and Storage](../architecture/variables-and-storage.md)
