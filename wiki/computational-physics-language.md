# Computational Physics Language

> Shared guidance for evidence-isolated GRHayLET documentation.

## Name the operation

Use the parameter, field, function, scheduled group, or operation that controls
the result. State the selector values and guard that apply. For a vector
assignment, distinguish components, coordinates, and placements. For an
operator, say what is held fixed, what changes, and where the result is
written. Preserve units and exact symbols when the source supplies them.

## Match the verb to the evidence

| Evidence | Wording |
| --- | --- |
| CCL | Declares a read, a storage request, or an ordering constraint. |
| C body | Reads a field, computes a formula, calls a routine, or assigns an output. |
| Parfile | Sets a named parameter or omits an explicit assignment. |
| Stored observation | Contains the named header, recorded fields, or iteration blocks. |
| Thorn documentation | Describes intent, supported configurations, or migration guidance. |
| Checked execution | Reports a measured result within the command, inputs, and environment recorded for it. |

For an external API, describe the local arguments, status checks, and writeback.
For numerical claims, identify the compared quantity, scope, and tolerance from
the evidence. Use the term the source supports.

## File the answer once

Place the deciding locator by the statement. Use a targeted link at neighboring
topics and retain conditions that change their own answers. Explain a coverage
gap through the missing observation or execution and the case that would supply
it. Follow the [schema](SCHEMA.md) and [workflows](workflows.md).
