# Entropy Computation

> GRHayLID native entropy representation, Tabulated dispatch, and publication · Status: confirmed
> Up: [Initial Data](index.md)

## Summary

The HydroBase entropy selection activates either the Simple/Hybrid native
proxy or the Tabulated entropy path. The former requires opt-in. The
Tabulated path stages and validates the tuple before publication.

## Detail

### Dispatch and preconditions

The `initial_entropy=GRHayLID` selector dispatches to the native routine only for
Simple and Hybrid EOS. See the
[keyword declaration](../integration/hydrobase-keyword-extensions.md#hydrobase-keyword-declarations).
Claim ENTROPY-COMPUTATION-04 · declared · schedule-intent · Entropy/Hybrid
Evidence (scientific/interface requirement): `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_compute_entropy_hybrid`

The Tabulated arm declares reads of rho, Ye, and T and writes all three plus pressure,
energy, and entropy. The
[schedule overview](../architecture/schedule-lifecycle.md#initialization-dependencies)
specifies ordering after the hydro producer and beta alias.
Evidence (scientific/interface requirement): `ccl:GRHayLID/schedule.ccl#schedule=GRHayLID_compute_entropy_tabulated`

ParamCheck diagnoses missing hydro, unsupported EOS, and native proxy without opt-in.
Without beta, Tabulated also requires non-none Ye/T producers. The body separately
checks destination storage.
Evidence (scientific/interface requirement): `c:GRHayLID/src/ParamCheck.c#symbol=GRHayLID_ParamCheck`, `c:GRHayLID/src/ComputeEntropy.c#symbol=GRHayLID_compute_entropy_tabulated`

See the [native proxy default](../integration/parameters-and-configurations.md#beta-and-entropy-controls)
and the [shared keyword declaration](../integration/hydrobase-keyword-extensions.md#hydrobase-keyword-declarations).
Recheck the keyword against the schedule guard and the local opt-in against the
native proxy body.

### Native proxy representation

The README calls the Simple/Hybrid result `P/rho^(Gamma_piece-1)`, a GRHayL native
proxy. Its consumer must expect that representation. Physical specific entropy in
`k_b/baryon` is a separate quantity.
Claim ENTROPY-COMPUTATION-05 · declared · stated-purpose · Entropy/Hybrid
Evidence (descriptive behavior): `doc:GRHayLID/README#section=1. Purpose`

The native body requires enabled opt-in, positive finite density, nonnegative finite
pressure, and a finite helper result. The
[declared opt-in default](../integration/parameters-and-configurations.md#beta-and-entropy-controls)
is no.
Claim ENTROPY-COMPUTATION-02 · visible-implementation · visible-dataflow · Entropy/Hybrid
Evidence (descriptive behavior): `c:GRHayLID/src/ComputeEntropy.c#symbol=GRHayLID_compute_entropy_hybrid`

### Tabulated entropy publication

The body stages finite initialized rho, Ye, and T as doubles. Without beta it passes
local copies through the bounds helper and checks effective bounds. With beta it checks
the same bounds without clamping. EOS pressure, energy, and entropy are separate
doubles. It checks returned status and finiteness before committing all six fields.
Claim ENTROPY-COMPUTATION-03, GRHAYLIB-CONTRACT-05 · visible-implementation · visible-dataflow · Entropy/Tabulated
Evidence (descriptive behavior): `c:GRHayLID/src/ComputeEntropy.c#symbol=GRHayLID_compute_entropy_tabulated`

With beta active, the routine preserves rho, Ye, and T while recomputing
thermodynamics. Initialized producer ownership and external interpolation
need separately established evidence.

## Sources

- [README](../../../GRHayLID/README)
- [schedule.ccl](../../../GRHayLID/schedule.ccl)
- [ComputeEntropy.c](../../../GRHayLID/src/ComputeEntropy.c)
- [ParamCheck.c](../../../GRHayLID/src/ParamCheck.c)

## See Also

- See also: [Beta Equilibrium](beta-equilibrium.md)
- See also: [Keyword Extensions](../integration/hydrobase-keyword-extensions.md)
