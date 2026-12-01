# GRHayLID KB Lint Checks

> Page status: reviewed

## Canonical Command

Run `python tools/kb_lint.py` from the root. `--all` is an identical alias.

## Automated Checks

Use the [shared check contract](../../lint/CHECKS.md#hard-failures).
This profile checks required branch inputs and publication, tracked and visible
source inventory, exact typed evidence and Sources links, and controlled claim
statuses, kinds, and modes. It traces active issue markers in both directions
and requires typed consumers independent of the leaf-only catalog.

## Manual Boundary

Review the actual source evidence, selector and dataflow claims, and qualified
limits. Follow the [local schema](../SCHEMA.md#proof-boundary).

## Negative Fixtures

Reproduce malformed selectors, changed file roles, missing consumers,
publication defects, and issue mismatches in disposable storage outside the
repository.

## See Also

- See also: [Schema](../SCHEMA.md)
- See also: [Workflows](../workflows.md#verify-safely)
