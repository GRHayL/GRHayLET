# GRHayLET KB Lint Checks

## Canonical Command

Run `python tools/kb_lint.py` from the repository root. `--all` is an identical
compatibility alias. Path resolution uses the checker's checkout regardless
of the current directory. Diagnostics use deterministic path and line order.

## Hard Failures

The checker validates the independent wiki and registry inventories, root
selector and immediate routes, parent links, anchors, branch isolation, UTF-8
layout and text hygiene, leaf-only catalogs, glossary ownership, and support
table widths. It checks publication for each required namespaced branch,
including its internal routes, support review markers, and leaf statuses.

It expands registry patterns against contained tracked files, checks one owner
per file, validates the alias targets, and compares aggregate summaries against
the registry. It verifies evidence placement, supported locator types and
selectors, exact Sources correspondence, and required typed consumers. It
checks controlled namespaced claim metadata and the active issue rows,
details, markers and reciprocal links, retired IDs, and reserved IDs.

The checker reads top-level Markdown headings and pipe tables for checked
structure. Row cells must fit the header. Nested headings also contribute to
anchors. Use inline Markdown links for checked routes and citations. Give each
link visible text or a Markdown image label. Label text may include balanced
brackets and inline code. Use repository paths or anchors for local destinations.
The checker decodes entities within visible text spans and link attributes.
Inline code preserves its literal text. Use forward slashes to separate local
path components and reserve a trailing slash for directories. The checker
resolves URL dot segments relative to the repository before filesystem lookup.
Invalid local Markdown and HTML destinations get a diagnostic at the link or
image. URLs with schemes or network authorities are external.
Convert link reference definitions to inline links. Image descriptions and code
examples are illustrative. The checker checks literal source paths, displayed
text, titles, image descriptions, and destinations for branch scope. It checks
clickable destinations for duplicate routes, parents, and issue backlinks.
Detail byte counts include code and link titles and exclude rendered HTML
comments.

## Manual and Report-Only Review

Review each source's authority, applicability, declaration or dataflow, and
the specific limit of any observation, absence, or execution claim. Review
that a locator actually supports the attached statement, validated links have
an admissible executed record, and change lookup reaches decision-relevant
dependents. Follow [safe verification](../workflows.md#safe-verification).
Use only outside-repository disposable fixtures for checker regressions.

## See Also

- See also: [Schema](../SCHEMA.md)
- See also: [Workflows](../workflows.md)
