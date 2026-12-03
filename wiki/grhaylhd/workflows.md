# GRHayLHD KB Workflows

> Page status: reviewed

## Register Sources

Follow the [shared registration workflow](../workflows.md#register-and-ingest-a-source).
Compare tracked and visible paths under `GRHayLHD/`. Assign one owner
and preserve lifecycle and ingest in the registry.

## Add or Reconcile Pages

Start at the [branch index](index.md) and apply the [schema](SCHEMA.md).
Reopen the specific local declaration or body. Update evidence, routes,
catalog aliases, defining sections and issue backlinks together. Follow
[shared source-change lookup](../workflows.md#living-source-reconciliation).
For retiring issues, record the durable locator and reconcile the affected
leaves and IDs in the same change.

## Verify Safely

Follow the [shared safe verification](../workflows.md#safe-verification) and run
both canonical lint modes as described in [checks](lint/CHECKS.md). Review claim
semantics against `GRHayLHD/**` and keep its sources, inputs, and observations intact.

## Publication

Follow the
[shared namespaced-branch publication workflow](../workflows.md#namespaced-branch-publication)
while preserving this branch's independent publication line at the branch index
and its `GRHayLHD/**` evidence scope.
