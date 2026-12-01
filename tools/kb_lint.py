#!/usr/bin/env python3
"""Deterministic GRHayLET knowledge-base checker."""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
import unicodedata
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from html import unescape
from html.entities import html5
from html.parser import HTMLParser
from itertools import accumulate
from pathlib import Path
from stat import S_ISDIR
from string import punctuation
from urllib.parse import unquote


ROOT = Path(__file__).resolve().parents[1]
AGENTS = ROOT / "AGENTS.md"
WIKI = ROOT / "wiki"
LEAF_SECTIONS = ["Summary", "Detail", "Sources", "See Also"]
PAGE_STATUSES = {"confirmed", "provisional", "contested", "stale"}
GLOBAL_WIKI = {
    "SCHEMA.md",
    "catalog.md",
    "computational-physics-language.md",
    "contradictions.md",
    "glossary.md",
    "source-map.md",
    "workflows.md",
    "lint/CHECKS.md",
}
BRANCH_CHILDREN = {
    "architecture": {
        "overview.md",
        "cactus-surface-and-build.md",
        "schedule-lifecycle.md",
    },
    "evolution": {
        "state-and-eos-modes.md",
        "primitive-conservative-conversion.md",
        "con2prim-recovery-and-diagnostics.md",
        "reconstruction-fluxes-and-sources.md",
        "matter-boundaries-and-perturbations.md",
    },
    "magnetics": {
        "staggered-state-and-magnetic-reconstruction.md",
        "induction-and-lorenz-gauge-rhs.md",
        "electromagnetic-boundaries-and-symmetry.md",
    },
    "integration": {
        "hydrobase-grhaylib-and-tmunu.md",
        "parameters-and-runtime-controls.md",
        "migration-and-backward-compatibility.md",
    },
    "validation": {
        "test-harness-and-oracles.md",
        "balsara-and-tov-cases.md",
    },
}
GR_TARGET = {
    "SCHEMA.md", "lint/CHECKS.md", "catalog.md", "source-map.md",
    "index.md",
    "glossary.md",
    "workflows.md",
    "contradictions.md",
    "architecture/index.md",
    "architecture/purpose-build-surface.md",
    "architecture/variables-and-storage.md",
    "architecture/schedule-lifecycle.md",
    "evolution/index.md",
    "evolution/eos-entropy-variants.md",
    "evolution/primitive-conservative-conversion.md",
    "evolution/conservative-recovery.md",
    "evolution/rhs-fluxes-and-sources.md",
    "evolution/matter-boundaries-and-symmetry.md",
    "evolution/perturbations-and-diagnostics.md",
    "integration/index.md",
    "integration/hydrobase-velocity-conversion.md",
    "integration/grhaylib-contract.md",
    "integration/adm-mol-tmunu-contracts.md",
    "integration/parameters-and-configurations.md",
    "validation/index.md",
    "validation/test-inventory-and-oracles.md",
    "validation/coverage-gaps.md",
}
GID_TARGET = {
    "SCHEMA.md", "lint/CHECKS.md", "catalog.md", "source-map.md",
    "index.md", "glossary.md", "workflows.md", "contradictions.md",
    "architecture/index.md", "architecture/purpose-and-build-surface.md",
    "architecture/schedule-lifecycle.md", "initial-data/index.md",
    "initial-data/one-d-tests-hydro.md", "initial-data/one-d-tests-magnetic.md",
    "initial-data/isotropic-gas.md", "initial-data/constant-density-sphere.md",
    "initial-data/beta-equilibrium.md", "initial-data/entropy-computation.md",
    "integration/index.md", "integration/hydrobase-keyword-extensions.md",
    "integration/grhaylib-contract.md", "integration/parameters-and-configurations.md",
    "validation/index.md", "validation/coverage-gaps.md",
}
GR_CLAIM_STATUSES = {
    "declared",
    "visible-implementation",
    "checked-in-observation",
    "unresolved",
    "coverage-gap",
    "out-of-scope",
}
GR_CLAIM_KINDS = {
    "stated-purpose",
    "cactus-interface",
    "parameter",
    "schedule-intent",
    "build-surface",
    "visible-dataflow",
    "visible-formula",
    "visible-call-order",
    "shipped-configuration",
    "test-declaration",
    "numeric-observation",
    "external-behavior",
}
GR_APPLICABILITY = {
    "Common",
    "Hybrid/Simple",
    "Hybrid/Simple+Entropy",
    "Tabulated",
    "Tabulated+Entropy",
}
GID_CLAIM_STATUSES = {
    "declared", "visible-implementation", "unresolved", "coverage-gap",
    "out-of-scope",
}
GID_CLAIM_KINDS = {
    "stated-purpose", "cactus-interface", "parameter", "schedule-intent",
    "build-surface", "visible-dataflow", "visible-formula",
    "visible-call-order", "external-behavior",
}
GID_APPLICABILITY = {
    "Common", "HydroTest1D", "HydroTest1D+Magnetic", "IsotropicGas",
    "ConstantDensitySphere", "BetaEquilibrium", "Entropy/Hybrid",
    "Entropy/Tabulated",
}
COMMISSIONED = {
    "plan1.md",
    "plan2.md",
    "plan3.md",
    "plan_synth.md",
    "tasks1.md",
    "tasks2.md",
    "tasks3.md",
    "tasks4.md",
}
INLINE_LITERAL_RE = re.compile(r"`([^`\n]+)`")
ATX_HEADING_RE = re.compile(r" {0,3}(#{1,6})(?=[ \t]|$)(.*)")
SETEXT_UNDERLINE_RE = re.compile(r" {0,3}(=+|-+)[ \t]*")
FENCE_RE = re.compile(r"^ {0,3}(\x60{3,}|~{3,})(.*)$")
QUOTE_RE = re.compile(r" {0,3}> ?")
LIST_RE = re.compile(r" {0,3}([-+*]|([0-9]{1,9})[.)])(?= |$)( *)")
THEMATIC_BREAK_RE = re.compile(
    r" {0,3}(?:(?:_ *){3,}|(?:- *){3,}|(?:\* *){3,})"
)
PREFORMATTED_HTML_RE = re.compile(r"^ {0,3}<(pre|script|style|textarea)(?=[ \t/>]|$)", re.IGNORECASE)
HTML_TAG_RE = re.compile(r"^ {0,3}</?([A-Za-z][A-Za-z0-9-]*)(?=[ \t/>]|$)")
HTML_BLOCK_TAGS = frozenset("""
    address article aside base basefont blockquote body caption center col colgroup dd details dialog dir div dl dt
    fieldset figcaption figure footer form frame frameset h1 h2 h3 h4 h5 h6 head header hr html iframe legend li
    link main menu menuitem nav noframes ol optgroup option p param search section summary table tbody td tfoot
    th thead title tr track ul
""".split())
BLANK_LINE_RE = re.compile(r"^[ \t]*$")
HTML_ELEMENT = (
    r"(?:</[A-Za-z][A-Za-z0-9-]*[ \t\r\n]*"
    r"|<[A-Za-z][A-Za-z0-9-]*(?:[ \t\r\n]+[A-Za-z_:][A-Za-z0-9_.:-]*"
    r"""(?:[ \t\r\n]*=[ \t\r\n]*(?:"[^"]*"|'[^']*'|[^ \t\r\n"'=<>\x60]+))?)*[ \t\r\n]*/?)>"""
)
STANDALONE_HTML_RE = re.compile(rf" {{0,3}}{HTML_ELEMENT}[ \t]*")
MARKDOWN_PUNCTUATION = rf"[{re.escape(punctuation)}]"
PUNCTUATION_ESCAPE = rf"\\{MARKDOWN_PUNCTUATION}"
PUNCTUATION_ESCAPE_RE = re.compile(PUNCTUATION_ESCAPE)
MARKDOWN_ENTITY = r"&(?:[A-Za-z][A-Za-z0-9]{1,31}|#[0-9]{1,7}|#[xX][0-9a-fA-F]{1,6});"
MARKDOWN_ENTITY_RE = re.compile(MARKDOWN_ENTITY)
LINK_MARKUP_RE = re.compile(rf"(?P<escape>{PUNCTUATION_ESCAPE})|{MARKDOWN_ENTITY}")
LITERAL_BACKSLASH = rf"\\(?!{MARKDOWN_PUNCTUATION})"
TICK_RUN_RE = re.compile(r"\x60+")
EMPHASIS_RUN_RE = re.compile(r"_+|\*+|~+")
INLINE_HTML_COMMENT = r"(?:<!---->|<!--(?:-?[^>-])(?:-?[^-])*-->)"
RAW_HTML_COMMENT = r"<!--(?:-?>|.*?(?:--!?>|\Z))"
INLINE_TOKEN_RE = re.compile(
    rf"(?P<escape>{PUNCTUATION_ESCAPE})|(?P<ticks>\x60+)|(?P<opener>!?\[)|(?P<closer>\])"
    rf"|(?P<tag>{HTML_ELEMENT})|(?P<comment>{INLINE_HTML_COMMENT})",
    re.DOTALL,
)
URL_SCHEME = re.compile(r"^[A-Za-z][A-Za-z0-9+.-]*:")
INLINE_WHITESPACE = re.compile(r"[ \t\r\n]*")
ANGLE_DESTINATION = re.compile(rf"<(?:{PUNCTUATION_ESCAPE}|{LITERAL_BACKSLASH}|[^<>\\\r\n])*>")
LINK_TITLE = re.compile(
    rf'(?:"(?:{PUNCTUATION_ESCAPE}|{LITERAL_BACKSLASH}|[^"\\])*"'
    rf"|'(?:{PUNCTUATION_ESCAPE}|{LITERAL_BACKSLASH}|[^'\\])*'"
    rf"|\((?:{PUNCTUATION_ESCAPE}|{LITERAL_BACKSLASH}|[^()\\])*\))"
)
REFERENCE_DEFINITION = re.compile(
    rf" {{0,3}}\[(?P<label>(?:{PUNCTUATION_ESCAPE}|{LITERAL_BACKSLASH}|[^\[\]\\])+)\]:"
)
REFERENCE_LINE_TAIL = re.compile(r"[ \t]*(?:\n|$)")
HTML_MARKUP_RE = re.compile(rf"(?P<tag>{HTML_ELEMENT})|(?P<comment>{RAW_HTML_COMMENT})", re.DOTALL)
HTML_NAME_RE = re.compile(r"</?([A-Za-z][A-Za-z0-9-]*)")
TABLE_PIPE_RE = re.compile(r"\\[\\|]|\|")
DELIMITED_HTML = (
    (re.compile(r"^ {0,3}<!--"), re.compile("-->"), True),
    (re.compile(r"^ {0,3}<\?"), re.compile(r"\?>"), False),
    (re.compile(r"^ {0,3}<!\[CDATA\["), re.compile(r"\]\]>"), False),
    (re.compile(r"^ {0,3}<![A-Z]"), re.compile(">"), False),
)
FINGERPRINT_VALUE_RE = re.compile(
    r"\b(?:sha-?\d+|md5|blake\w*|hash|digest)\b"
    r"(?:\s*[:=]\s*|\s+)[`*_~]{0,3}(?:0x)?[0-9a-f]{8,}\b",
    re.IGNORECASE,
)


def rel(path: Path) -> str:
    """Return repository-relative POSIX path when possible."""
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def inside(path: Path, parent: Path) -> bool:
    """Return whether resolved path lies at or below parent."""
    try:
        path.resolve().relative_to(parent.resolve())
    except ValueError:
        return False
    return True


def fail(failures: list[str], path: Path, message: str, line: int | None = None) -> None:
    """Append stable diagnostic."""
    location = rel(path)
    if line is not None:
        location += f":{line}"
    failures.append(f"{location}: {message}")


def read(path: Path) -> str:
    """Read UTF-8 text."""
    return path.read_text(encoding="utf-8")


@dataclass(frozen=True)
class Markdown:
    """The Markdown structure, authored text for scope checks, and comment spans."""

    structure: str
    link_text: str
    scope: str
    visible_scope: str
    headings: tuple[tuple[int, str, int, int], ...]
    anchor_titles: tuple[str, ...]
    table_lines: frozenset[int]
    overwide_rows: frozenset[int]
    comments: tuple[tuple[int, int], ...]
    html_tags: tuple[tuple[int, str], ...]
    inline_links: tuple[InlineLink, ...]
    reference_lines: tuple[int, ...]
    empty_link_labels: tuple[int, ...]

    def content(self, raw: str, start: int, end: int) -> str:
        """Return a raw slice with actual HTML comments removed."""
        return remove_regions(raw, start, end, self.comments)


def unmasked_parts(raw, start, end, regions):
    """Yield contiguous source text outside the marked spans."""
    for left, right in regions:
        if right <= start:
            continue
        if left >= end:
            break
        if left > start:
            yield raw[start:left]
        start = min(end, right)
    if start < end:
        yield raw[start:end]


def remove_regions(raw, start, end, regions):
    """Remove marked spans from a raw slice."""
    return "".join(unmasked_parts(raw, start, end, regions))


@dataclass
class LinkOpener:
    start: int
    label_start: int
    image: bool
    active: bool = True
    contains_link: bool = False


@dataclass(frozen=True)
class InlineLink:
    start: int
    label_start: int
    label_end: int
    end: int
    destination: str
    image: bool
    title: tuple[int, int] | None


def inline_destination_end(text: str, start: int, end: int) -> int | None:
    if start < end and text[start] == "<":
        angle = ANGLE_DESTINATION.match(text, start, end)
        return angle.end() if angle else None
    depth = 0
    position = start
    while position < end:
        char = text[position]
        if ord(char) <= 0x20 or ord(char) == 0x7f:
            break
        escape = PUNCTUATION_ESCAPE_RE.match(text, position, end) if char == "\\" else None
        if escape:
            position += 2
            continue
        if char == "(":
            depth += 1
        elif char == ")":
            if not depth:
                break
            depth -= 1
        position += 1
    return None if depth else position


def leading_reference_rows(text: str):
    """Find complete reference definitions before the first prose in a block."""
    start = 0
    while label := REFERENCE_DEFINITION.match(text, start):
        if not label["label"].strip():
            break
        destination = INLINE_WHITESPACE.match(text, label.end()).end()
        end = inline_destination_end(text, destination, len(text))
        if end is None or end == destination:
            break
        title_start = INLINE_WHITESPACE.match(text, end).end()
        title = LINK_TITLE.match(text, title_start) if title_start > end else None
        tail = REFERENCE_LINE_TAIL.match(text, title.end()) if title else None
        tail = tail or REFERENCE_LINE_TAIL.match(text, end)
        if not tail:
            break
        yield text.count("\n", 0, start)
        start = tail.end()


def inline_link(text, opener, closer, end) -> InlineLink | None:
    tail = closer.end()
    if tail >= end or text[tail] != "(":
        return None
    start = INLINE_WHITESPACE.match(text, tail + 1, end).end()
    destination_end = inline_destination_end(text, start, end)
    if destination_end is None:
        return None
    finish = INLINE_WHITESPACE.match(text, destination_end, end).end()
    title = LINK_TITLE.match(text, finish, end) if finish > destination_end else None
    if title:
        finish = INLINE_WHITESPACE.match(text, title.end(), end).end()
    if finish >= end or text[finish] != ")":
        return None
    return InlineLink(opener.start, opener.label_start, closer.start(), finish + 1,
                      text[start:destination_end], opener.image, title.span() if title else None)


def mark_outer_links(openers: list[LinkOpener]) -> None:
    """Disallow a surrounding link, deferring that decision through an image label."""
    for opener in reversed(openers):
        if opener.image:
            opener.contains_link = True
            break
        opener.active = False


def inline_tokens(text, start, end):
    """Read atomic markup and use a bracket stack for inline links and images."""
    tokens = []
    links = []
    openers = []
    while (token := INLINE_TOKEN_RE.search(text, start, end)) is not None:
        start = token.end()
        if token["ticks"] is not None:
            width = len(token["ticks"])
            for closing in TICK_RUN_RE.finditer(text, start, end):
                if len(closing[0]) == width:
                    start = closing.end()
                    break
            else:
                continue
        elif token["opener"] is not None:
            openers.append(LinkOpener(token.start(), start, token[0].startswith("!")))
            continue
        elif token["closer"] is not None:
            opener = openers.pop() if openers else None
            if opener and opener.active and (link := inline_link(text, opener, token, end)):
                start = link.end
                links.append(link)
                if not link.image:
                    mark_outer_links(openers)
            elif opener and opener.image and opener.contains_link:
                mark_outer_links(openers)
            continue
        tokens.append((token, start))
    links.sort(key=lambda link: link.start)
    images = [link for link in links if link.image]
    links = [link for link in links if not image_at(images, link.start)]
    tokens = [(token, tail) for token, tail in tokens if not image_at(images, token.start())]
    return tokens, links


def image_at(images: list[InlineLink], position: int) -> bool:
    return any(image.label_start <= position < image.label_end for image in images)


@dataclass
class EmphasisOpener:
    symbol: str
    start: int
    remaining: int
    original_width: int
    can_close: bool


def markup_punctuation(char):
    return char in punctuation or unicodedata.category(char).startswith(("P", "S"))


def emphasis_runs(text, start, end, protected):
    for left, right in sorted(protected):
        if start < left:
            yield from EMPHASIS_RUN_RE.finditer(text, start, left)
        start = max(start, right)
    yield from EMPHASIS_RUN_RE.finditer(text, start, end)


def emphasis_spans(text, start, end, protected):
    """Find paired CommonMark emphasis delimiters around visible inline text."""
    openers = []
    for run in emphasis_runs(text, start, end, protected):
        before = text[run.start() - 1] if run.start() > start else " "
        after = text[run.end()] if run.end() < end else " "
        before_punctuation = markup_punctuation(before)
        after_punctuation = markup_punctuation(after)
        left = not after.isspace() and (not after_punctuation or before.isspace() or before_punctuation)
        right = not before.isspace() and (not before_punctuation or after.isspace() or after_punctuation)
        symbol = run[0][0]
        can_open = left and (symbol != "_" or not right or before_punctuation)
        can_close = right and (symbol != "_" or not left or after_punctuation)
        width = remaining = len(run[0])
        if symbol == "~" and width > 2:
            continue
        while can_close and remaining:
            for index in range(len(openers) - 1, -1, -1):
                opener = openers[index]
                ambiguous = (opener.can_close or can_open) and (opener.original_width + width) % 3 == 0
                if opener.symbol != symbol:
                    continue
                if symbol == "~":
                    if opener.remaining == width:
                        break
                elif not ambiguous or width % 3 == 0:
                    break
            else:
                break
            paired = 2 if opener.remaining >= 2 and remaining >= 2 else 1
            opener.remaining -= paired
            first = opener.start + opener.remaining
            yield first, first + paired
            last = run.end() - remaining
            yield last, last + paired
            remaining -= paired
            del openers[index + 1:]
            if opener.remaining == 0:
                openers.pop()
        if can_open and remaining:
            openers.append(EmphasisOpener(symbol, run.end() - remaining, remaining, width, can_close))


def inline_markup(text, start, end):
    """Collect inline links and the source spans they hide from displayed text."""
    tokens, links = inline_tokens(text, start, end)
    hidden = []
    protected = [(token.start(), tail) for token, tail in tokens]
    for token, tail in tokens:
        if token["ticks"] is not None:
            hidden.extend(((token.start(), token.end()), (tail - len(token["ticks"]), tail)))
        elif token["escape"] is not None:
            hidden.append((token.start(), token.start() + 1))
    for link in links:
        if link.image:
            hidden.append((link.start, link.end))
        else:
            hidden.extend(((link.start, link.label_start), (link.label_end, link.end)))
    spans = protected + [(link.start, link.end) for link in links]
    contexts = [(start, end), *((link.label_start, link.label_end) for link in links if not link.image)]
    for left, right in contexts:
        hidden.extend(emphasis_spans(text, left, right, [(a, b) for a, b in spans if left <= a < b <= right]))
    return tokens, hidden, links


def blank_regions(raw: str, regions: list[tuple[int, int]]) -> str:
    """Hide marked spans while preserving line and character offsets."""
    pieces = []
    position = 0
    for start, end in sorted(regions):
        if position < start:
            pieces.append(raw[position:start])
        if position < end:
            pieces.append(re.sub(r"[^\r\n]", " ", raw[max(position, start):end]))
            position = end
    pieces.append(raw[position:])
    return "".join(pieces)


def html_block_start(content: str, in_paragraph: bool) -> tuple[re.Pattern[str], int, bool] | None:
    """Return the close pattern, search start, and HTML comment handling."""
    opening = PREFORMATTED_HTML_RE.match(content)
    if opening:
        closer = re.compile(rf"</{opening[1]}[ \t]*>", re.IGNORECASE)
        return closer, opening.end(), opening[1].lower() == "pre"
    for opener, closer, scan_comments in DELIMITED_HTML:
        if opener.match(content):
            return closer, 0, scan_comments
    tag = HTML_TAG_RE.match(content)
    if tag and tag[1].lower() in HTML_BLOCK_TAGS:
        return BLANK_LINE_RE, 0, True
    if not in_paragraph and STANDALONE_HTML_RE.fullmatch(content):
        return BLANK_LINE_RE, 0, True
    return None


def markdown_fence(content: str) -> re.Match[str] | None:
    match = FENCE_RE.match(content)
    if match and (match[1][0] != "\x60" or "\x60" not in match[2]):
        return match
    return None


def table_cell_spans(line: str) -> list[tuple[int, int]]:
    """Find Markdown table cells, preserving empty cells and escaped pipes."""
    end = len(line.rstrip(" \t"))
    opener = re.match(r"[ \t]*\|", line)
    cells = []
    start = opener.end() if opener else 0
    for delimiter in TABLE_PIPE_RE.finditer(line, start, end):
        if delimiter[0] == "|":
            cells.append((start, delimiter.start()))
            start = delimiter.end()
    if start < end or not cells:
        cells.append((start, end))
    return cells


def table_cells(line: str) -> list[str]:
    return [line[left:right].strip() for left, right in table_cell_spans(line)]


def table_delimiter(cells: list[str] | None) -> bool:
    return bool(cells) and all(re.fullmatch(r":?-{3,}:?", cell) for cell in cells)


@lru_cache(maxsize=128)
def scan_markdown(raw: str) -> Markdown:
    """Find the KB's checked Markdown blocks and retain original source offsets."""
    lines = raw.splitlines(keepends=True)
    offsets = list(accumulate(map(len, lines), initial=0))
    original = [line.rstrip("\r\n") for line in lines]
    expanded = [line.expandtabs(4) for line in original]
    code_blocks = []
    html_blocks = []
    html_comments = []
    inline_blocks = []
    reference_lines = set()
    container_prefixes = []
    title_spans = []
    table_lines = set()
    overwide_rows = set()
    discarded_cells = []

    def position(index: int, column: int) -> int:
        if original[index] == expanded[index]:
            return offsets[index] + column
        expanded_column = 0
        for offset, char in enumerate(original[index]):
            if expanded_column >= column:
                return offsets[index] + offset
            expanded_column += 4 - expanded_column % 4 if char == "\t" else 1
        return offsets[index] + len(original[index])

    def continuation(index: int, containers: tuple[int | None, ...]) -> tuple[int, bool]:
        """Strip explicit quote markers and list indentation up to the active container."""
        line = expanded[index]
        column = 0
        for indent in containers:
            if indent is None:
                marker = QUOTE_RE.match(line, column)
                if marker is None:
                    return column, False
                column = marker.end()
            elif line[column:column + indent] == " " * indent:
                column += indent
            elif line[column:].strip(" "):
                return column, False
            else:
                column = len(line)
        return column, True

    def block_end(index, containers, closer, opening_column):
        if opening_column is not None and closer.search(expanded[index][opening_column:]):
            return index + 1
        for line in range(index + 1, len(lines)):
            column, explicit = continuation(line, containers)
            if not explicit:
                return line
            if column:
                container_prefixes.append((offsets[line], position(line, column)))
            if closer.search(expanded[line][column:]):
                return line + 1
        return len(lines)

    def table_line(index, column, top_level, width):
        if top_level:
            table_lines.add(index + 1)
        content = original[index][position(index, column) - offsets[index]:]
        start = position(index, column)
        spans = table_cell_spans(content)
        if len(spans) > width:
            if top_level:
                overwide_rows.add(index + 1)
            discarded_cells.append((start + spans[width][0], start + len(content)))
        inline_blocks.extend((start + left, start + right) for left, right in spans[:width])

    def record_references(paragraph):
        first, start = paragraph[0]
        if expanded[first][start:].lstrip(" ").startswith("["):
            normalized = "\n".join(expanded[row][column:] for row, column in paragraph)
            reference_lines.update(paragraph[row][0] + 1 for row in leading_reference_rows(normalized))

    def scan_blocks(index, containers=(), opening_column=None):
        paragraph = []
        table_width = 0
        top_level = not containers

        def finish_paragraph(end):
            if paragraph:
                first, column = paragraph[0]
                span = (position(first, column), offsets[end])
                inline_blocks.append(span)
                record_references(paragraph)
                paragraph.clear()

        while index < len(lines):
            if opening_column is not None:
                column, explicit = opening_column, True
                opening_column = None
            else:
                column, explicit = continuation(index, containers)
            content = expanded[index][column:]
            end = offsets[index] + len(original[index])
            blank = not content.strip(" ")
            fence = markdown_fence(content)
            html = html_block_start(content, bool(paragraph))
            heading = ATX_HEADING_RE.fullmatch(content)
            thematic = THEMATIC_BREAK_RE.fullmatch(content)
            marker = LIST_RE.match(content) if not thematic else None
            if marker and paragraph and (marker[2] not in {None, "1"} or marker.end() == len(content)):
                marker = None
            quote = QUOTE_RE.match(content)

            if column:
                container_prefixes.append((offsets[index], position(index, column)))
            if not explicit:
                if not paragraph or (blank or fence or html or heading or thematic or marker or quote):
                    break
                # A list or quote can continue a paragraph without another marker.
                paragraph.append((index, column))
                index += 1
                continue

            next_line = index + 1
            if fence:
                closer = re.compile(rf"^ {{0,3}}{re.escape(fence[1][0])}{{{len(fence[1])},}} *$")
                next_line = block_end(index, containers, closer, None)
                code_blocks.append((offsets[index], offsets[next_line]))
            elif html:
                closer, search_start, scan_comments = html
                next_line = block_end(index, containers, closer, column + search_start)
                block = (offsets[index], offsets[next_line])
                html_blocks.append(block)
                if scan_comments:
                    html_comments.append(block)
            elif content.startswith("    ") and not paragraph and not table_width and not blank:
                code_blocks.append((offsets[index], offsets[next_line]))
            elif heading:
                body = re.sub(r" +#+ *$", "", heading[2])
                left = position(index, column + heading.start(2))
                right = position(index, column + heading.start(2) + len(body))
                title_spans.append((len(heading[1]), offsets[index], end, [(left, right)], top_level))
                inline_blocks.append((left, right))
            elif paragraph and (underline := SETEXT_UNDERLINE_RE.fullmatch(content)):
                record_references(paragraph)
                level = 1 if underline[1][0] == "=" else 2
                parts = [(position(line, start), offsets[line] + len(original[line])) for line, start in paragraph]
                title_spans.append((level, offsets[paragraph[0][0]], end, parts, top_level))
            elif quote or marker:
                finish_paragraph(index)
                if quote:
                    next_line = scan_blocks(index, (*containers, None), column + quote.end())
                else:
                    padding = len(marker[3])
                    indent = marker.end(1) + (padding if 1 <= padding <= 4 else 1)
                    next_line = scan_blocks(index, (*containers, indent), column + min(indent, len(content)))
            elif not blank and not thematic:
                if table_width:
                    table_line(index, column, top_level, table_width)
                elif paragraph and table_delimiter(cells := table_cells(content)):
                    previous, previous_column = paragraph[-1]
                    header = expanded[previous][previous_column:]
                    has_pipe = any(mark[0] == "|" for mark in TABLE_PIPE_RE.finditer(header))
                    if has_pipe and len(table_cells(header)) == len(cells):
                        table_width = len(cells)
                        paragraph.pop()
                        finish_paragraph(previous)
                        table_line(previous, previous_column, top_level, table_width)
                        if top_level:
                            table_lines.add(next_line)
                    else:
                        paragraph.append((index, column))
                else:
                    paragraph.append((index, column))
                index = next_line
                continue

            finish_paragraph(index)
            table_width = 0
            index = next_line
        finish_paragraph(index)
        return index

    scan_blocks(0)
    comments = []
    inline_masks = []
    html_tags = []
    document_links = []
    visible_hidden = []
    visible_breaks = []
    visible_literals = []
    inline_source = blank_regions(raw, container_prefixes)

    def html_token(token):
        span = token.span()
        if token["comment"] is not None:
            comments.append(span)
            visible_hidden.append(span)
        else:
            tag = token["tag"]
            html_tags.append((token.start(), tag))
            inline_masks.append(span)
            name = HTML_NAME_RE.match(tag)[1].lower()
            if name in HTML_BLOCK_TAGS or name in {"br", "pre"}:
                visible_breaks.append(span)
            else:
                visible_hidden.append(span)

    for start, end in html_comments:
        for token in HTML_MARKUP_RE.finditer(inline_source, start, end):
            html_token(token)
    for start, end in inline_blocks:
        tokens, delimiters, links = inline_markup(inline_source, start, end)
        visible_hidden.extend(delimiters)
        visible_literals.extend(inline_literal_spans(tokens))
        document_links.extend(links)
        for link in links:
            if link.image:
                inline_masks.append((link.start, link.end))
            elif link.title is not None:
                inline_masks.append(link.title)
        for token, tail in tokens:
            if token["comment"] is not None or token["tag"] is not None:
                html_token(token)
                continue
            if token["ticks"] is not None or (token["escape"] or "")[-1:] in {"[", "!"}:
                inline_masks.append((token.start(), tail))
    comments.sort()
    scope = blank_regions(raw, code_blocks + comments)
    visible_scope = displayed_text(
        blank_regions(scope, visible_breaks + discarded_cells), visible_hidden, visible_literals, html_blocks,
    )
    structure = blank_regions(raw, code_blocks + html_blocks + comments + discarded_cells)
    link_text = blank_regions(structure, inline_masks)
    headings = []
    anchor_titles = []
    for level, start, end, parts, top_level in title_spans:
        title = " ".join(remove_regions(raw, left, right, comments).strip() for left, right in parts).strip()
        anchor_titles.append(" ".join(raw[left:right].strip() for left, right in parts).strip())
        if top_level:
            headings.append((level, title, start, end))
    empty_link_labels = set()
    for link in document_links:
        if not link.image:
            label, has_image = displayed_inline(inline_source[link.label_start:link.label_end])
            if not has_image and not has_visible_label_text(label):
                empty_link_labels.add(raw.count("\n", 0, link.start) + 1)
    return Markdown(structure, link_text, scope, visible_scope, tuple(headings), tuple(anchor_titles),
                    frozenset(table_lines), frozenset(overwide_rows), tuple(comments), tuple(html_tags),
                    tuple(sorted(document_links, key=lambda link: link.start)), tuple(sorted(reference_lines)),
                    tuple(sorted(empty_link_labels)))


def mask_code(text: str) -> str:
    """Return the source that can participate in Markdown structure."""
    return scan_markdown(text).structure


def slug(title: str) -> str:
    """Return GitHub-style heading slug sufficient for this KB."""
    value = re.sub(r"[^\w \t-]", "", title.strip().lower())
    return value.replace(" ", "-").replace("\t", "-")


def decode_markdown_entity(match: re.Match[str]) -> str:
    """Decode a complete entity without changing an unknown name or invalid code point."""
    entity = match[0]
    if not entity.startswith("&#"):
        return html5.get(entity[1:], entity)
    digits = entity[2:-1]
    code_point = int(digits[1:], 16) if digits[0].lower() == "x" else int(digits)
    decoded = unescape(entity)
    return decoded if len(decoded) == 1 and ord(decoded) == code_point else entity


def inline_literal_spans(tokens):
    """Keep code and escaped ampersands literal during entity decoding."""
    for token, end in tokens:
        if token["ticks"] is not None:
            yield token.end(), end - len(token["ticks"])
        elif token["escape"] == r"\&":
            yield end - 1, end


def displayed_text(text, hidden, literal_spans, html_blocks=()):
    """Decode each original visible span before joining it to its neighbors."""
    hidden = sorted(hidden)
    special = [(left, right, False) for left, right in literal_spans]
    special.extend((left, right, True) for left, right in html_blocks)
    words = []
    start = 0
    for left, right, raw_html in sorted(special):
        words.extend(MARKDOWN_ENTITY_RE.sub(decode_markdown_entity, part)
                     for part in unmasked_parts(text, start, left, hidden))
        if raw_html:
            words.extend(unescape(part) for part in unmasked_parts(text, left, right, hidden))
        else:
            value = text[left:right]
            if value.startswith(" ") and value.endswith(" ") and value.strip(" "):
                value = value[1:-1]
            words.append(value)
        start = right
    words.extend(MARKDOWN_ENTITY_RE.sub(decode_markdown_entity, part)
                 for part in unmasked_parts(text, start, len(text), hidden))
    return "".join(words)


def displayed_inline(text: str) -> tuple[str, bool]:
    """Return the displayed words and presence of an image in inline Markdown."""
    tokens, hidden, links = inline_markup(text, 0, len(text))
    hidden.extend(token.span() for token, _ in tokens if token["tag"] is not None or token["comment"] is not None)
    return displayed_text(text, hidden, inline_literal_spans(tokens)), any(link.image for link in links)


def has_visible_label_text(label: str) -> bool:
    """Require a visible base character in a textual link label."""
    for character in label:
        # Hangul fillers and the blank Braille cell have no visible glyph.
        if character in "\u115f\u1160\u2800\u3164\uffa0":
            continue
        if unicodedata.category(character).startswith(("L", "N", "P", "S")):
            return True
    return False


def heading_slug(title: str) -> str:
    """Slug the heading's displayed text."""
    words, _ = displayed_inline(title)
    return slug(words)


@lru_cache(maxsize=None)
def anchors(path: Path) -> set[str]:
    """Return Markdown heading anchors."""
    values: set[str] = set()
    counts: Counter[str] = Counter()
    for title in scan_markdown(read(path)).anchor_titles:
        base = heading_slug(title)
        anchor = base
        while anchor in values:
            counts[base] += 1
            anchor = f"{base}-{counts[base]}"
        values.add(anchor)
    return values


def decode_link_markup(text: str) -> str:
    """Decode escapes and entities in Markdown link destinations and titles."""
    return LINK_MARKUP_RE.sub(
        lambda match: match[0][1] if match["escape"] else decode_markdown_entity(match),
        text,
    )


def resolve_link(
    source: Path, target: str, *, failures: list[str] | None = None, line: int | None = None,
) -> tuple[Path | None, str]:
    """Resolve local Markdown link target and anchor."""
    target = target.strip()
    if target.startswith("<") and target.endswith(">"):
        target = target[1:-1]
    return resolve_destination(source, decode_link_markup(target), failures=failures, line=line)


def resolve_destination(
    source: Path, destination: str, *, failures: list[str] | None = None, line: int | None = None,
) -> tuple[Path | None, str]:
    """Resolve a scheme-free repository destination without changing its file name."""
    destination = destination.strip(" \t\r\n")
    if destination.startswith("//") or URL_SCHEME.match(destination):
        return None, ""
    before_anchor, _, fragment = destination.partition("#")
    raw_path = before_anchor.partition("?")[0]
    anchor = unquote(fragment)
    try:
        parts = [unquote(part, errors="strict") for part in raw_path.removeprefix("/").split("/")]
        if not any(ord(char) < 32 for char in raw_path) and not any(
            char in part for part in parts for char in "/\\\x00"
        ):
            root_relative = raw_path.startswith("/")
            segments = [] if root_relative else list(source.parent.relative_to(ROOT).parts)
            # Empty URL segments count when removing dot segments.
            for part in parts:
                if part == "..":
                    if segments:
                        segments.pop()
                    elif not root_relative:
                        if failures is not None:
                            fail(failures, source, f"link target escapes repository: {destination!r}", line)
                        return None, ""
                elif part != ".":
                    segments.append(part)
            path = ROOT.joinpath(*segments) if raw_path else source
            path = path.resolve()
            try:
                mode = path.stat().st_mode
            except FileNotFoundError:
                return path, anchor  # Missing destinations get the ordinary link-target diagnostic.
            needs_directory = bool(raw_path) and parts[-1] in {"", ".", ".."}
            if not needs_directory or S_ISDIR(mode):
                return path, anchor
    except (OSError, RuntimeError, ValueError):
        pass
    if failures is not None:
        fail(failures, source, f"invalid local link destination: {destination!r}", line)
    return None, ""


def links(
    path: Path, *, failures: list[str] | None = None,
) -> list[tuple[int, str, str, Path | None, str]]:
    """Return rendered inline Markdown links with their source line and destination."""
    raw = read(path)
    result = []
    for link in scan_markdown(raw).inline_links:
        if link.image and failures is None:
            continue
        number = raw.count("\n", 0, link.start) + 1
        target, anchor = resolve_link(path, link.destination, failures=failures, line=number)
        if not link.image:
            result.append((number, raw[link.label_start:link.label_end], link.destination, target, anchor))
    return result


class HTMLAttributes(HTMLParser):
    """Collect destination and text attributes from an admitted HTML tag."""

    def __init__(self):
        super().__init__()
        self.values: list[tuple[str, str]] = []

    def handle_starttag(self, tag, attrs):
        self.values.extend((name, value) for name, value in attrs if name in {"href", "src", "title", "alt"} and value)


def html_attributes(raw: str):
    """Yield decoded HTML attributes with their source lines."""
    for start, tag in scan_markdown(raw).html_tags:
        attributes = HTMLAttributes()
        attributes.feed(tag)
        line = raw.count("\n", 0, start) + 1
        for name, value in attributes.values:
            yield line, name, value


def html_links(path: Path, *, failures: list[str] | None = None) -> tuple[tuple[Path, str], ...]:
    """Return HTML destinations and fragments for scope and duplicate checks."""
    destinations = []
    for line, name, value in html_attributes(read(path)):
        if name not in {"href", "src"}:
            continue
        target, anchor = resolve_destination(path, value, failures=failures, line=line)
        if target is not None:
            destinations.append((target, anchor))
    return tuple(destinations)


def html_link_targets(path: Path) -> set[Path]:
    return {target for target, _ in html_links(path)}


def clickable_cell_links(cell: str) -> list[InlineLink]:
    """Read the same displayed link tokens in a table cell or an issue field."""
    _, links = inline_tokens(cell, 0, len(cell))
    return [link for link in links if not link.image]


def exact_link_match(cell: str) -> InlineLink | None:
    """Return one clickable Markdown link only when it fills the cell."""
    links = clickable_cell_links(cell)
    if len(links) == 1 and links[0].start == 0 and links[0].end == len(cell):
        return links[0]
    return None


def tables(path: Path, *, section_name=None) -> list[tuple[list[str], list[tuple[int, list[str]]]]]:
    """Parse simple Markdown tables with a required delimiter row."""
    raw = read(path)
    markdown = scan_markdown(raw)
    start, end = 0, len(raw)
    if section_name is not None:
        span = section_span(markdown, section_name)
        if span is None:
            return []
        start, end = span
    first_line = raw.count("\n", 0, start) + 1
    result: list[tuple[list[str], list[tuple[int, list[str]]]]] = []
    header: list[str] | None = None
    rows: list[tuple[int, list[str]]] = []
    separator_seen = False

    lines = zip(raw[start:end].splitlines(), markdown.structure[start:end].splitlines())
    for number, (line, shown) in enumerate(lines, start=first_line):
        if number not in markdown.table_lines:
            if header is not None and separator_seen:
                result.append((header, rows))
            header, rows, separator_seen = None, [], False
            continue

        spans = table_cell_spans(line)
        cells = [shown[left:right].strip() for left, right in spans]
        if header is None:
            header = cells
        elif not separator_seen:
            if table_delimiter(cells) and len(cells) == len(header):
                separator_seen = True
            else:
                header, rows, separator_seen = None, [], False
        else:
            rows.append((number, cells))

    if header is not None and separator_seen:
        result.append((header, rows))
    return result


def section_span(markdown: Markdown, name: str) -> tuple[int, int] | None:
    """Return the body offsets of one named H2 section."""
    headings = [heading for heading in markdown.headings if heading[0] <= 2]
    matches = [index for index, (level, title, _, _) in enumerate(headings) if level == 2 and title == name]
    if len(matches) != 1:
        return None
    index = matches[0]
    length = len(markdown.structure)
    start = headings[index][3]
    if markdown.structure.startswith("\r\n", start):
        start += 2
    elif markdown.structure.startswith("\n", start):
        start += 1
    end = headings[index + 1][2] if index + 1 < len(headings) else length
    return start, end


def section(markdown: Markdown, name: str) -> str:
    """Return the structural text of one named H2 section."""
    span = section_span(markdown, name)
    return markdown.structure[span[0]:span[1]].strip() if span is not None else ""


def gr_normalize_heading(value: str) -> str:
    """Apply schema heading normalization."""
    return re.sub(r"[ \t]+", " ", unicodedata.normalize("NFKC", value).strip())


def gr_doc_headings(path: Path) -> list[str]:
    """Extract admitted Markdown, setext, README, and TeX headings."""
    text = mask_code(read(path))
    headings = [match.group(1).strip() for match in re.finditer(r"^#{1,6}\s+(.+?)\s*#*\s*$", text, re.MULTILINE)]
    lines = text.splitlines()
    for index in range(len(lines) - 1):
        if lines[index].strip() and re.fullmatch(r"[=-]{3,}", lines[index + 1].strip()):
            headings.append(lines[index].strip())
    headings.extend(
        match.group(1).strip()
        for match in re.finditer(r"^\s*\\(?:part|chapter|section|subsection|subsubsection)\*?\{([^}]+)\}", text, re.MULTILINE)
    )
    return headings


def gr_ccl_schedule_container(text: str, match: re.Match[str]) -> str | None:
    """Return exact CCL schedule bin/group from one declaration line."""
    line_end = text.find("\n", match.start())
    declaration = text[match.start():line_end if line_end >= 0 else len(text)].split("#", 1)[0]
    container = re.search(
        r"\b(?:in|at)\s+([A-Za-z_]\w*)\b", declaration, re.IGNORECASE
    )
    return container.group(1) if container else None


def gr_mask_c_literals(text: str) -> str:
    """Mask C comments and literals while retaining offsets and newlines."""
    pattern = re.compile(
        r"//[^\n]*|/\*.*?(?:\*/|$)|\"(?:\\.|[^\"\\])*\"|"
        r"'(?:\\.|[^'\\])*'",
        re.DOTALL,
    )
    return pattern.sub(
        lambda match: "".join(
            "\n" if char == "\n" else " " for char in match.group(0)
        ),
        text,
    )


TIER_BY_CLASS = {
    "narrative": "primary-doc",
    "declaration": "primary-code",
    "build input": "primary-code",
    "implementation": "primary-code",
    "code and build inputs": "primary-code",
    "shipped configuration": "primary-test",
    "authored test input": "primary-test",
    "checked-in companion configuration": "primary-test",
    "test declaration": "primary-test",
    "checked-in numeric observation": "generated-evidence",
}
MANIFEST_COLUMNS = ["Source ID", "Path or glob", "Provenance class", "Authority tier", "Status", "Ingest"]
MAP_COLUMNS = ["Source or aggregate", "Glob pattern", "Authority tier", "Status", "Ingest", "Uncovered scope"]
EVIDENCE_ROLES = {
    "descriptive behavior", "normative rule", "scientific/interface requirement",
    "CI behavior", "generated evidence",
}
NEIGHBOR_TYPES = "Depends on|Implements|Validated by|Example|Contrasts with|See also"
COMMON_GUIDANCE = {WIKI / name for name in (
    "SCHEMA.md", "workflows.md", "lint/CHECKS.md", "computational-physics-language.md",
)}
FINDING_KINDS = {"hazard", "lifecycle-ambiguity", "provenance-ambiguity", "unresolved-limit"}
SELECTOR = ["Branch", "Exclusive evidence scope", "Start here"]
PUBLICATION = {"ready", "unpublished"}
TOKEN = r"`([^`\n]+)`"
ISSUE = r"(?:CONTR|GRH|GID)-[0-9]{4}"
LIVING_STATES = {"living", "frozen", "frozen-historical"}
INGEST_STATES = {"registered", "partial", "ingested"}
APPLICABILITY_HEADER = {"Mode", "Variant", "Applicability"}
NAMESPACE_FOUNDATION = {"index.md", "SCHEMA.md", "lint/CHECKS.md", "catalog.md", "source-map.md"}


@dataclass(frozen=True)
class Branch:
    tree: str
    namespace: str
    issue_prefix: str
    pages: frozenset[str]
    claim_statuses: frozenset[str] = frozenset()
    claim_kinds: frozenset[str] = frozenset()
    modes: frozenset[str] = frozenset()

    @property
    def root(self) -> Path:
        return ROOT / self.tree

    @property
    def wiki(self) -> Path:
        return WIKI / self.namespace

    @property
    def manifest(self) -> Path:
        return ROOT / "raw" / self.namespace / "SOURCES.md"

    @property
    def source_id(self) -> str:
        return rf"{self.tree.lower()}-[a-z0-9]+(?:-[a-z0-9]+)*"

    @property
    def support(self) -> set[str]:
        return {name for name in self.pages if "/" not in name and name != "index.md"} | {"lint/CHECKS.md"}

    @property
    def leaves(self) -> set[Path]:
        return {self.wiki / name for name in self.pages - self.support if Path(name).name != "index.md"}


BRANCHES = (
    Branch(
        "IllinoisGRMHD", "", "CONTR",
        frozenset(GLOBAL_WIKI | {
            f"{topic}/{child}"
            for topic, children in BRANCH_CHILDREN.items()
            for child in children | {"index.md"}
        }),
    ),
    Branch(
        "GRHayLHD", "grhaylhd", "GRH", frozenset(GR_TARGET),
        frozenset(GR_CLAIM_STATUSES), frozenset(GR_CLAIM_KINDS), frozenset(GR_APPLICABILITY),
    ),
    Branch(
        "GRHayLID", "grhaylid", "GID", frozenset(GID_TARGET),
        frozenset(GID_CLAIM_STATUSES), frozenset(GID_CLAIM_KINDS), frozenset(GID_APPLICABILITY),
    ),
)


@dataclass(frozen=True)
class Source:
    pattern: str
    provenance: str
    tier: str
    status: str
    ingest: str
    members: frozenset[str]

    def member_class(self, member: str) -> str:
        if self.provenance == "code and build inputs":
            return "build input" if Path(member).name == "make.code.defn" else "implementation"
        return self.provenance


def size(text: str) -> int:
    return len(text.encode("utf-8"))


def local_file(path: Path, parent: Path) -> bool:
    return path.is_file() and inside(path, parent)


def require_table(failures, path, columns, width, *, optional=False, section_name=None):
    """Read exactly one table with the requested columns and check its rows."""
    matches = [rows for head, rows in tables(path) if head == columns]
    if optional and not matches:
        return []
    scoped = (matches if section_name is None else
              [rows for head, rows in tables(path, section_name=section_name) if head == columns])
    if len(matches) != 1 or len(scoped) != 1:
        where = f" in {section_name}" if section_name is not None else ""
        fail(failures, path, f"expected one table with columns {' | '.join(columns)}{where}")
        return []
    lines = read(path).splitlines()
    valid = []
    for number, cells in scoped[0]:
        if len(cells) != len(columns) or any(not cell for cell in cells):
            fail(failures, path, "malformed table row or empty cell", number)
            continue
        if size(lines[number - 1]) > width:
            fail(failures, path, f"table row exceeds {width} UTF-8 bytes", number)
        valid.append((number, cells))
    return valid


def check_text(failures, path):
    data = path.read_bytes()
    if not data.endswith(b"\n"):
        fail(failures, path, "missing final newline")
    try:
        raw = data.decode("utf-8")
    except UnicodeDecodeError as error:
        fail(failures, path, f"invalid UTF-8: {error}")
        return False
    previous_blank = False
    markdown = scan_markdown(raw)
    if path.suffix == ".md":
        for number in markdown.reference_lines:
            fail(failures, path, "use an inline Markdown link instead of a link reference definition", number)
        for number in markdown.empty_link_labels:
            fail(failures, path, "inline link requires a visible label or image", number)
        for number in sorted(markdown.overwide_rows):
            fail(failures, path, "table row has more cells than the header", number)
    lines = zip(raw.splitlines(), markdown.link_text.splitlines(), markdown.scope.splitlines())
    for number, (line, masked, visible) in enumerate(lines, 1):
        if line.rstrip(" \t") != line:
            fail(failures, path, "trailing horizontal whitespace", number)
        if path.suffix != ".md":
            continue
        if inside(path, WIKI) and size(line) > 1_000:
            fail(failures, path, "wiki line exceeds 1,000 UTF-8 bytes", number)
        if inside(path, WIKI) and not line and previous_blank:
            fail(failures, path, "consecutive blank lines", number)
        previous_blank = not line
        if re.search(r"\[\[[^\]]+\]\]", masked):
            fail(failures, path, "Obsidian wikilink found", number)
        if re.search(r"\b(?:TODO|TBD|PLACEHOLDER|XX-XX-XXXX)\b", line, re.IGNORECASE):
            fail(failures, path, "unfilled template marker", number)
        if re.search(r"\b(?:\d{4}-\d{2}-\d{2}|\d{2}-\d{2}-\d{4})\b", line):
            fail(failures, path, "volatile date literal found", number)
        if re.search(
            r"\b(?:Last (?:reviewed|reconciled|checked|audited)|Dimensions|Resolution locator|"
            r"Executed check|Validation)[ \t]*:", visible
        ) or re.search(
            r"\|\s*(?:Review date|Last check|Opened|Resolved|Resolution locator)\s*\|", visible
        ):
            fail(failures, path, "volatile maintenance or execution field", number)
        if FINGERPRINT_VALUE_RE.search(line) or re.search(
            r"\|\s*(?:Mtime|Hash|Digest)\s*\||\b(?:mtime|modification[- ]time)\s*[:=]\s*\S+",
            line, re.IGNORECASE,
        ):
            fail(failures, path, "stored source fingerprint or modification time", number)
    return True


def check_inventory(failures):
    expected = {AGENTS, Path(__file__).resolve()}
    required = set(expected)
    for branch in BRANCHES:
        expected.add(branch.manifest)
        expected.update(branch.wiki / name for name in branch.pages)
        required.add(branch.manifest)
        mandatory = NAMESPACE_FOUNDATION if branch.namespace else branch.pages
        required.update(branch.wiki / name for name in mandatory)
    actual = {path for area in (WIKI, ROOT / "raw") for path in area.rglob("*")
              if path.is_file() or path.is_symlink()}
    for path in sorted(required):
        if not path.exists():
            fail(failures, path, "required KB node missing")
    for path in sorted(actual - expected):
        fail(failures, path, "unexpected file outside exact KB inventory")
        if "magnetic" in path.name.casefold() and inside(path, WIKI / "grhaylhd"):
            fail(failures, path, "Magnetics branch forbidden for GRHayLHD")
    for path in sorted(required | (actual & expected)):
        if not local_file(path, ROOT) or path.is_symlink():
            fail(failures, path, "required KB node must be a local regular file")
    for path in sorted(ROOT.glob("*.md")):
        if path.name in {"AGENTS.md", "README.md", "CITATION.md"} | COMMISSIONED:
            continue
        if re.fullmatch(r"(?:plan|tasks?)(?:\d+|[._-].*)?", path.stem.casefold()) or re.search(
            r"(?:^|[_-])(?:audit|report|scan|rank|log)(?:[_.-]|$)", path.name, re.IGNORECASE,
        ):
            fail(failures, path, "uncommissioned root maintenance artifact")
    return expected


def check_links(failures, files):
    graph = defaultdict(set)
    for path in sorted(files):
        html_links(path, failures=failures)
        for number, _, raw, target, anchor in links(path, failures=failures):
            if target is None:
                continue
            if not inside(target, ROOT):
                fail(failures, path, f"link target escapes repository: {raw}", number)
            elif not target.exists():
                fail(failures, path, f"link target missing: {raw}", number)
            elif anchor and (not target.is_file() or anchor not in anchors(target)):
                fail(failures, path, f"link anchor missing: {raw}", number)
            elif target.name in COMMISSIONED:
                fail(failures, path, f"coordination artifact enters KB routing: {target.name}", number)
            else:
                graph[path].add(target)
    return graph


def file_inventory(failures, branch):
    git = subprocess.run(
        ["git", "ls-files", "-z", "--", branch.tree], cwd=ROOT,
        capture_output=True, text=True, check=False,
    )
    if git.returncode:
        fail(failures, branch.manifest, f"tracked source inventory unavailable: {git.stderr.strip()}")
        return set()
    tracked = set(filter(None, git.stdout.split("\0")))
    if not tracked:
        fail(failures, branch.manifest, "empty tracked source inventory")
    if branch.namespace:
        rg = subprocess.run(
            ["rg", "--files", "--null", branch.tree], cwd=ROOT,
            capture_output=True, text=True, check=False,
        )
        if rg.returncode not in {0, 1}:
            fail(failures, branch.manifest, f"rg --files failed: {rg.stderr.strip()}")
        visible = set(filter(None, rg.stdout.split("\0")))
        for member in sorted(visible - tracked):
            fail(failures, ROOT / member, "visible untracked source is outside the registry")
        for member in sorted(tracked - visible):
            fail(failures, ROOT / member, "tracked source is outside the visible inventory")
    for member in sorted(tracked):
        if not local_file(ROOT / member, branch.root) or (ROOT / member).is_symlink():
            fail(failures, ROOT / member, "tracked source is missing or not a contained regular file")
    return tracked


def valid_pattern(pattern, tree):
    parts = pattern.split("/")
    return (
        len(parts) >= 2 and parts[0] == tree
        and all(part not in {"", ".", ".."} for part in parts)
        and all("**" not in part or part == "**" for part in parts)
        and bool(re.fullmatch(r"(?:[\w./*?+-]|\[[!\w.+-]+\])+", pattern))
    )


def known_class(branch, member):
    """Return the local evidence class implied by a tracked file's role."""
    path = Path(member)
    parts = path.parts
    if path.name == "README" or path.suffix in {".md", ".tex"}:
        return "narrative"
    if path.name == "make.code.defn" and parts[1] == "src":
        return "build input"
    if branch.namespace != "grhaylid":
        if parts[1:] == ("test", "test.ccl"):
            return "test declaration"
        if path.suffix == ".par" and parts[1] == "par":
            return "shipped configuration"
        if path.suffix == ".par" and parts[1] == "test":
            return "authored test input" if len(parts) == 3 else "checked-in companion configuration"
        if path.suffix in {".asc", ".tsv"} and len(parts) >= 4 and parts[1] == "test":
            return "checked-in numeric observation"
    if path.suffix == ".ccl" and len(parts) == 2:
        return "declaration"
    if path.suffix in {".c", ".h"} and parts[1] == "src":
        return "implementation"
    return None


def check_registry(failures, branch):
    path = branch.manifest
    tracked = file_inventory(failures, branch)
    records, owners = {}, {}
    for number, row in require_table(failures, path, MANIFEST_COLUMNS, 450):
        source_id, pattern, provenance, tier, status, ingest = row
        sid = re.fullmatch(rf"`({branch.source_id})`", source_id)
        glob = re.fullmatch(TOKEN, pattern)
        if sid is None or glob is None or not valid_pattern(glob[1], branch.tree):
            fail(failures, path, "invalid source ID or escaping/malformed pattern", number)
            continue
        identifier, pattern = sid[1], glob[1]
        if identifier in records:
            fail(failures, path, f"duplicate source ID: {identifier}", number)
            continue
        if (TIER_BY_CLASS.get(provenance) != tier or status not in LIVING_STATES
                or ingest not in INGEST_STATES
                or (branch.namespace and provenance == "code and build inputs")):
            fail(failures, path, "invalid provenance, authority tier, lifecycle, or ingest", number)
            continue
        try:
            matches = sorted(ROOT.glob(pattern))
        except (OSError, ValueError, NotImplementedError) as error:
            fail(failures, path, f"invalid source pattern: {error}", number)
            continue
        members = set()
        for match in matches:
            if not inside(match, branch.root):
                fail(failures, path, f"source pattern escapes {branch.tree}: {match.name}", number)
                continue
            if branch.namespace == "grhaylid" and not match.is_file():
                fail(failures, path, f"GRHayLID pattern also matches non-file: {rel(match)}", number)
            member = match.relative_to(ROOT).as_posix()
            if member in tracked and match.is_file() and not match.is_symlink():
                members.add(member)
        if not members:
            fail(failures, path, f"source pattern covers no tracked regular files: {pattern}", number)
        if len(members) == 1 and pattern not in members:
            fail(failures, path, f"singleton registration needs an exact path: {pattern}", number)
        record = Source(pattern, provenance, tier, status, ingest, frozenset(members))
        records[identifier] = record
        for member in sorted(members):
            if record.member_class(member) != known_class(branch, member):
                fail(failures, path, f"wrong provenance class for {member}", number)
            if member in owners:
                fail(failures, path, f"overlapping source registrations for {member}", number)
            owners[member] = identifier
    for member in sorted(tracked - owners.keys()):
        fail(failures, path, f"tracked path is unregistered: {member}")
    return records, owners


def check_aliases(failures, branch, records, owners):
    path = branch.manifest
    aliases = set()
    columns = ["Former ID", "Canonical ID", "Original path", "Recheck"]
    for number, row in require_table(failures, path, columns, 450, optional=bool(branch.namespace)):
        former = re.fullmatch(rf"`({branch.source_id})`", row[0])
        canonical = re.fullmatch(TOKEN, row[1])
        original = re.fullmatch(TOKEN, row[2])
        if (former is None or canonical is None or original is None
                or former[1] in aliases or former[1] in records
                or canonical[1] not in records or owners.get(original[1]) != canonical[1]):
            fail(failures, path, "invalid, duplicate, or misowned source alias", number)
            continue
        aliases.add(former[1])
        rechecks = [resolve_link(path, link.destination) for link in clickable_cell_links(row[3])]
        if not rechecks or any(
            not anchor or target not in branch.leaves | {branch.wiki / "contradictions.md"}
            for target, anchor in rechecks
        ):
            fail(failures, path, "source alias needs a scoped defining section for recheck", number)
    return aliases


def check_source_map(failures, branch, records):
    path = branch.wiki / "source-map.md"
    aggregates = {sid: record for sid, record in records.items() if len(record.members) > 1}
    seen = set()
    for number, row in require_table(failures, path, MAP_COLUMNS, 450):
        identifier = row[0].strip("`")
        record = aggregates.get(identifier)
        if record is None or identifier in seen or row[:5] != [
            f"`{identifier}`", f"`{record.pattern}`", record.tier, record.status, record.ingest,
        ]:
            fail(failures, path, "aggregate row must match one multi-file manifest record", number)
        seen.add(identifier)
    for identifier in sorted(aggregates.keys() - seen):
        fail(failures, path, f"missing aggregate row: {identifier}")


LOCATOR_KEYS = {
    "doc": {"section"},
    "ccl": {"group", "parameter", "schedule", "storage", "implementation",
            "requirement", "inherits", "uses-include", "function-prototype",
            "uses-function", "schedule-alias"},
    "build": {"field"},
    "c": {"symbol", "call", "prototype", "enum"},
    "macro": {"name", "include", "ifndef"},
    "par": {"parameter", "file"},
    "test": {"case", "commented-case", "setting", "file"},
    "oracle": {"dataset", "file"},
}
CCL_FILES = {
    "interface.ccl": {"implementation", "group", "inherits", "uses-include",
                      "function-prototype", "uses-function"},
    "schedule.ccl": {"storage", "schedule", "schedule-alias"},
    "param.ccl": {"parameter"},
    "configuration.ccl": {"requirement"},
}
LOCATOR_RE = re.compile(r"([a-z]+):([^#?]+)#([^#?]+)(?:\?([^#?]+))?")
IDENT = r"[A-Za-z_]\w*"


def locator_admitted(branch, target, provenance, scheme, key, value):
    if key not in LOCATOR_KEYS.get(scheme, set()):
        return False
    if scheme == "ccl":
        if provenance != "declaration" or key not in CCL_FILES.get(target.name, set()):
            return False
        if branch.namespace == "grhaylid" and key in {"group", "storage"}:
            return key == "storage" and value in {"HydroBase::temperature", "HydroBase::Y_e"}
        return True
    if scheme == "c":
        return provenance == "implementation" and (
            target.suffix == ".h" if key in {"prototype", "enum"} else target.suffix in {".c", ".h"}
        )
    if scheme == "macro":
        return provenance == "implementation" and target.suffix in {".c", ".h"}
    if scheme == "build":
        return provenance == "build input" and value in {"SRCS", "SUBDIRS"}
    if scheme == "doc":
        return provenance == "narrative"
    if scheme == "par":
        return target.suffix == ".par" and provenance in {
            "shipped configuration", "authored test input", "checked-in companion configuration",
        }
    if scheme == "test":
        return provenance == "test declaration" and target == branch.root / "test/test.ccl"
    return provenance == "checked-in numeric observation" and target.suffix in {".asc", ".tsv"}


def locator_query(raw, scheme, key):
    if not raw:
        return {} if scheme != "c" or key != "call" else None
    if scheme == "c" and key == "call":
        match = re.fullmatch(rf"function=({IDENT})", raw)
        return {"function": match[1]} if match else None
    if scheme == "ccl" and key == "schedule":
        match = re.fullmatch(rf"context=({IDENT})", raw)
        if match:
            return {"context": match[1]}
    if scheme in {"doc", "ccl", "build", "par", "test"} and key not in {"file", "setting"}:
        match = re.fullmatch(r"occurrence=([1-9][0-9]{0,8})", raw)
        if match:
            return {"occurrence": int(match[1])}
    return None


def definition_pattern(name, terminator):
    return (
        rf"^[ \t]*(?!(?:if|for|while|switch|return)\b)"
        rf"(?:{IDENT}[ \t\n*]+)+{name}[ \t\n]*\([^;{{}}]*?\)[ \t\n]*{terminator}"
    )


def c_occurrences(text, key, escaped, query):
    if key == "enum":
        return len(re.findall(rf"\benum[ \t\n]+{escaped}[ \t\n]*\{{", text))
    if key == "prototype":
        return len(re.findall(definition_pattern(escaped, ";"), text, re.MULTILINE))
    if key == "symbol":
        return len(re.findall(definition_pattern(escaped, r"\{"), text, re.MULTILINE))
    starts = list(re.finditer(
        definition_pattern(re.escape(query["function"]), r"\{"), text, re.MULTILINE,
    ))
    if len(starts) != 1:
        return 0
    start = starts[0].end()
    depth = 1
    for brace in re.finditer(r"[{}]", text[start:]):
        depth += 1 if brace[0] == "{" else -1
        if depth == 0:
            return len(re.findall(rf"\b{escaped}[ \t\n]*\(", text[start:start + brace.start()]))
    return 0


def ccl_occurrences(text, key, escaped, query):
    patterns = {
        "group": rf"CCTK_[A-Z0-9_]+[ \t]+{escaped}[ \t]+type[ \t]*=",
        "parameter": (
            rf"(?:(?:USES|EXTENDS)[ \t]+)?(?:INT|REAL|KEYWORD|STRING|"
            rf"CCTK_(?:BOOLEAN|INT|REAL|STRING))[ \t]+{escaped}\b"
        ),
        "schedule": rf"schedule[ \t]+(?:group[ \t]+)?{escaped}\b",
        "storage": rf"STORAGE:[ \t]*(?:[^#\r\n]*,[ \t]*)?{escaped}(?:\[\d+\])?(?=[ \t]*(?:,|#|$))",
        "implementation": rf"IMPLEMENTS:[ \t]*{escaped}[ \t]*(?:#.*)?$",
        "requirement": rf"requires[ \t]+{escaped}[ \t]*(?:#.*)?$",
        "inherits": rf"inherits:[ \t]*{escaped}[ \t]*(?:#.*)?$",
        "uses-include": rf"USES[ \t]+INCLUDE:[ \t]*{escaped}[ \t]*(?:#.*)?$",
        "function-prototype": rf"CCTK_\w+[ \t]+FUNCTION[ \t]+{escaped}[ \t]*\(",
        "uses-function": rf"USES[ \t]+FUNCTION[ \t]+{escaped}[ \t]*(?:#.*)?$",
        "schedule-alias": rf"schedule[ \t]+[^#\r\n]*\bas[ \t]+{escaped}\b",
    }
    matches = list(re.finditer(r"^[ \t]*" + patterns[key], text, re.MULTILINE | re.IGNORECASE))
    if "context" in query:
        return sum(
            (gr_ccl_schedule_container(text, match) or "").casefold() == query["context"].casefold()
            for match in matches
        )
    return len(matches)


@lru_cache(maxsize=None)
def source_text(path):
    return read(path)


def gr_occurrence_count(path, scheme, key, value, query):
    """Count active, exact occurrences within the selected local source."""
    text = source_text(path)
    escaped = re.escape(value)
    if key == "file":
        return 1
    if scheme == "doc":
        wanted = gr_normalize_heading(value)
        return sum(gr_normalize_heading(item) == wanted for item in gr_doc_headings(path))
    if scheme == "ccl":
        return ccl_occurrences(text, key, escaped, query)
    if scheme == "c":
        return c_occurrences(gr_mask_c_literals(text), key, escaped, query)
    if scheme == "macro":
        masked = gr_mask_c_literals(text)
        if key == "include":
            matches = re.finditer(
                rf'^[ \t]*#[ \t]*include[ \t]+(?:<{escaped}>|"{escaped}")[ \t]*(?://.*|/\*.*)?$',
                text, re.MULTILINE,
            )
            return sum("#" in masked[match.start():match.end()] for match in matches)
        directive = "define" if key == "name" else "ifndef"
        return len(re.findall(rf"^[ \t]*#[ \t]*{directive}[ \t]+{escaped}\b", masked, re.MULTILINE))
    if scheme == "build":
        pattern = rf"^[ \t]*{escaped}[ \t]*="
    elif scheme == "par":
        pattern = rf"^[ \t]*{escaped}[ \t]*="
    elif scheme == "test":
        if key == "setting":
            if value not in {"ABSTOL", "RELTOL"}:
                return 0
            active = re.sub(r"#[^\n]*", "", text)
            # Top-level tolerance settings exclude settings inside TEST braces.
            top_level = re.sub(r"\{[^{}]*\}", "", active)
            return len(re.findall(rf"^[ \t]*{escaped}[ \t]+\S+", top_level, re.MULTILINE))
        comment = r"\#[ \t]*" if key == "commented-case" else ""
        pattern = rf"^[ \t]*{comment}TEST[ \t]+{escaped}[ \t]*(?:\{{|#|$)"
    else:
        pattern = rf"(?:^|\s)(?:dataset|name)[ \t]*[:=][ \t]*{escaped}(?:\s|$)"
    return len(re.findall(pattern, text, re.MULTILINE | re.IGNORECASE))


def gr_resolve_locator(failures, branch, records, owners, locator, path, number):
    """Check file role, registry ownership and unambiguous selection."""
    match = LOCATOR_RE.fullmatch(locator)
    if match is None:
        fail(failures, path, f"malformed typed locator: {locator}", number)
        return None
    scheme, member, fragment, raw_query = match.groups()
    identifier = owners.get(member)
    if identifier is None:
        fail(failures, path, f"locator path is outside scope or unregistered: {member}", number)
        return None
    key, separator, value = fragment.partition("=")
    target = ROOT / member
    query = locator_query(raw_query, scheme, key)
    if (key == "file" and separator) or (key != "file" and (not separator or not value)):
        fail(failures, path, f"malformed locator qualifier: {locator}", number)
        return None
    if not locator_admitted(branch, target, records[identifier].member_class(member), scheme, key, value):
        fail(failures, path, f"locator qualifier or source file role is inadmissible: {locator}", number)
        return None
    if query is None:
        fail(failures, path, f"invalid locator query: {locator}", number)
        return None
    try:
        count = gr_occurrence_count(target, scheme, key, value, query)
    except (OSError, UnicodeError) as error:
        fail(failures, path, f"unable to read locator source: {error}", number)
        return None
    occurrence = query.get("occurrence")
    if (occurrence and occurrence > count) or (not occurrence and count != 1):
        fail(failures, path, f"unresolved or ambiguous typed locator ({count} matches): {locator}", number)
        return None
    return member


def one_h1(raw):
    headings = [(title, start) for level, title, start, _ in scan_markdown(raw).headings if level == 1]
    return len(headings) == 1 and bool(headings[0][0]) and headings[0][1] == 0 and bool(
        re.match(r"^ {0,3}#[ \t]+", raw)
    )


def check_preamble(failures, path, parent, status, publication=None):
    raw = read(path)
    lines = raw.splitlines()
    up = re.fullmatch(r"> Up: (.+)", lines[3]) if len(lines) > 3 else None
    link = exact_link_match(up[1]) if up else None
    if (not one_h1(raw) or len(lines) < 5 or lines[1]
            or not re.fullmatch(rf"> .+ · Status: (?:{status})", lines[2])
            or link is None or resolve_link(path, link.destination) != (parent, "")
            or sum(line.startswith("> Up:") for line in mask_code(raw).splitlines()) != 1):
        fail(failures, path, "invalid H1, scope/status, or exact Up link in preamble")
        return
    tail = lines[4:]
    if publication is not None:
        if tail[0] != f"> Publication: {publication}":
            fail(failures, path, "publication marker must follow Up in the router preamble")
        tail = tail[1:]
    if not tail or tail[0]:
        fail(failures, path, "preamble must end with a blank line")
    ordinary_parents = sum(target == parent for _, _, _, target, _ in links(path))
    html_parents = sum(target == parent for target, _ in html_links(path))
    if ordinary_parents != 1 or html_parents:
        fail(failures, path, "page must link its parent only in Up")


def check_routes(failures, path, expected, *, section_name=None):
    rows = require_table(failures, path, ["Page", "Use it for"], 450, section_name=section_name)
    targets = Counter()
    for number, row in rows:
        link = exact_link_match(row[0])
        target, anchor = resolve_link(path, link.destination) if link else (None, "")
        if target not in expected or anchor:
            fail(failures, path, "router row must link one immediate child", number)
        else:
            targets[target] += 1
    clicked = Counter(target for _, _, _, target, _ in links(path))
    clicked.update(target for target, _ in html_links(path))
    for child in sorted(expected):
        if targets[child] != 1:
            fail(failures, path, f"router needs one row for {rel(child)}, found {targets[child]}")
        elif clicked[child] != 1:
            fail(failures, path, f"router needs exactly one clickable route to {rel(child)}")
    return [number for number, _ in rows]


def check_catalog(failures, branch, leaves):
    path = branch.wiki / "catalog.md"
    targets = Counter()
    for number, row in require_table(failures, path, ["Page", "Scope", "Query terms"], 240):
        link = exact_link_match(row[0])
        target, anchor = resolve_link(path, link.destination) if link else (None, "")
        if target not in leaves or anchor:
            fail(failures, path, "catalog row must link a branch leaf", number)
        else:
            targets[target] += 1
    for leaf in sorted(leaves):
        if targets[leaf] != 1:
            fail(failures, path, f"catalog needs one row for {rel(leaf)}, found {targets[leaf]}")


def check_neighbors(failures, path, branch, parent):
    body = section(scan_markdown(read(path)), "See Also")
    lines = body.splitlines()
    if not 1 <= len(lines) <= 6:
        fail(failures, path, "See Also needs one to six typed neighbor bullets")
    seen = set()
    for line in lines:
        item = re.fullmatch(rf"- (?:{NEIGHBOR_TYPES}): (.+)", line)
        match = exact_link_match(item[1]) if item else None
        target, _ = resolve_link(path, match.destination) if match else (None, "")
        if target is None or target in {parent, path} or target in seen or target not in {
            branch.wiki / name for name in branch.pages
        }:
            fail(failures, path, f"invalid, parent, or repeated See Also neighbor: {line}")
        seen.add(target)


def check_glossary(failures, branch):
    path = branch.wiki / "glossary.md"
    terms = set()
    for number, (term, meaning) in require_table(failures, path, ["Term", "Meaning"], 450):
        key = term.strip("`").casefold()
        if not key or key in terms:
            fail(failures, path, f"duplicate or empty glossary term: {term}", number)
        terms.add(key)
        found = clickable_cell_links(meaning)
        external = re.match(r"(?:External|Background)\b", meaning) and not found
        owner = resolve_link(path, found[0].destination)[0] if len(found) == 1 else None
        if size(meaning) > 180 or (owner not in branch.leaves and not external):
            fail(failures, path, "meaning needs one defining leaf or an external/background label and at most 180 bytes", number)
    if not terms or any(
        level == 2 and title == "Sources" for level, title, _, _ in scan_markdown(read(path)).headings
    ):
        fail(failures, path, "glossary needs terms and must omit Sources")
    check_neighbors(failures, path, branch, None)


def check_leaf(failures, path, branch, publication, files):
    raw = path.read_bytes().decode("utf-8")
    parent = path.parent / "index.md"
    if parent not in files:
        fail(failures, path, "leaf requires a governed parent router file")
    check_preamble(failures, path, parent, "|".join(sorted(PAGE_STATUSES)))
    markdown = scan_markdown(raw)
    headings = [title for level, title, _, _ in markdown.headings if level == 2]
    sections = {name: section_span(markdown, name) for name in LEAF_SECTIONS}
    if headings != LEAF_SECTIONS or not all(
        span is not None and markdown.content(raw, *span).strip() for span in sections.values()
    ):
        fail(failures, path, "leaf needs exactly Summary, Detail, Sources, and See Also")
    if size(raw) > 20_000:
        fail(failures, path, "leaf exceeds 20,000 UTF-8 bytes")
    detail_span = sections["Detail"]
    if detail_span is not None:
        start, end = detail_span
        boundaries = [position for level, _, position, _ in markdown.headings
                      if level == 3 and start <= position < end]
        if size(markdown.content(raw, start, end)) > 4_000 and not boundaries:
            fail(failures, path, "Detail above 4,000 bytes needs named subsections")
        starts = sorted({start, *boundaries, end})
        if any(size(markdown.content(raw, left, right)) > 6_000
               for left, right in zip(starts, starts[1:])):
            fail(failures, path, "Detail chunk exceeds 6,000 UTF-8 bytes")
    if (branch.namespace and publication == "ready"
            and re.search(r"^> .+ · Status: provisional\r?$", markdown.structure, re.MULTILINE)):
        fail(failures, path, "ready branch contains a provisional leaf")
    for header, rows in tables(path):
        if header[0] in APPLICABILITY_HEADER and branch.modes:
            for number, row in rows:
                if len(row) != len(header) or row[0] not in branch.modes or any(not cell for cell in row):
                    fail(failures, path, "unknown or malformed applicability row", number)
    check_neighbors(failures, path, branch, path.parent / "index.md")


def evidence_list(payload):
    """Parse backticked locators or return None for a malformed evidence list."""
    if not re.fullmatch(rf"{TOKEN}(?:, {TOKEN})*(?:; corroboration: {TOKEN}(?:, {TOKEN})*)?", payload):
        return None
    return INLINE_LITERAL_RE.findall(payload)


def check_claim(failures, path, number, claim, branch, ids):
    fields = claim.removeprefix("Claim ").strip().split(" · ")
    if len(fields) != 4:
        fail(failures, path, "claim metadata needs IDs, status, kind, and applicability", number)
        return
    aliases, status, kind, modes = fields
    identifiers = aliases.split(", ")
    applicable = modes.split(", ")
    if (
        not all(re.fullmatch(r"[A-Z][A-Z0-9-]*-[0-9]+", item) for item in identifiers)
        or status not in branch.claim_statuses or kind not in branch.claim_kinds
        or not set(applicable) <= branch.modes or len(set(applicable)) != len(applicable)
        or ("Common" in applicable and len(applicable) != 1)
    ):
        fail(failures, path, "unknown claim ID, status, kind, or applicability", number)
    for item in identifiers:
        if item in ids:
            fail(failures, path, f"duplicate Claim ID or alias: {item}", number)
        ids.add(item)


def check_evidence(failures, path, branch, records, owners, *, leaf):
    """Bind occurrence-level evidence and clickable Sources bidirectionally."""
    raw = read(path)
    raw_lines = raw.splitlines()
    markdown = scan_markdown(raw)
    masked = markdown.structure
    lines = masked.splitlines()
    link_lines = markdown.link_text.splitlines()
    headings = {}
    heading_lines = set()
    for level, title, start, end in markdown.headings:
        first = masked.count("\n", 0, start) + 1
        last = masked.count("\n", 0, end) + 1
        headings[first] = (level, title)
        heading_lines.update(range(first, last + 1))
    table_rows = {
        number: cells
        for header, rows in tables(path)
        for number, cells in rows
        if len(cells) == len(header)
    }
    cites = set()
    source_links = Counter()
    links_by_line = defaultdict(list)
    for number, _, _, target, anchor in links(path):
        links_by_line[number].append((target, anchor))
    ids = set()
    in_sources = False
    heading = ""
    active_issue = False
    for index, (line, visible) in enumerate(zip(lines, link_lines)):
        number = index + 1
        level, title = headings.get(number, (0, ""))
        if level in {1, 2}:
            heading = title if level == 2 else ""
            in_sources = heading == "Sources"
            active_issue = False
        if level == 3 and not leaf:
            active_issue = bool(re.fullmatch(rf"{branch.issue_prefix}-[0-9]{{4}}", title))
        if number in heading_lines:
            continue
        if in_sources:
            for target, anchor in links_by_line[number]:
                if target is None:
                    if not re.match(r"- (?:External|Background) · ", line):
                        fail(failures, path, "external Sources link needs a context label", number)
                    continue
                member = rel(target)
                if anchor or member not in owners:
                    fail(failures, path, "Sources must link a registered exact file", number)
                else:
                    source_links[member] += 1
            continue
        if (visible.startswith("Claim ") and not visible.startswith("Claim status:")) or " (Claim " in visible:
            if not leaf or not branch.namespace:
                fail(failures, path, "claim metadata is admitted on namespaced leaves", number)
            elif visible.startswith("Claim "):
                check_claim(failures, path, number, line, branch, ids)
                previous = lines[index - 1] if index else ""
                if (not previous.strip() or number - 1 in heading_lines
                        or previous.startswith(("#", ">", "Claim ", "Evidence ("))
                        or index + 1 >= len(lines) or not link_lines[index + 1].startswith("Evidence (")):
                    fail(failures, path, "claim metadata must join the statement and its evidence", number)
        payloads = []
        if visible.startswith("Evidence ("):
            match = re.fullmatch(r"Evidence \(([^)]+)\): (.+)", line)
            previous = lines[index - 1] if index else ""
            if (match is None or match[1] not in EVIDENCE_ROLES
                    or not previous.strip() or number - 1 in heading_lines or number in markdown.table_lines
                    or previous.startswith(("#", ">", "Evidence (", "Impact ("))
                    or (not leaf and not active_issue)):
                fail(failures, path, "evidence needs a known role beside a supported occurrence", number)
            elif leaf and heading not in {"Summary", "Detail"}:
                fail(failures, path, "leaf evidence belongs in Summary or Detail", number)
            else:
                payloads.append(match[2])
            if size(line) > 300:
                fail(failures, path, "evidence line exceeds 300 UTF-8 bytes", number)
        if "(Ev:" in visible:
            if (number not in table_rows or (not leaf and not active_issue)
                    or (leaf and heading not in {"Summary", "Detail"})):
                fail(failures, path, "inline evidence belongs in the claim's table cell", number)
            else:
                spans = table_cell_spans(raw_lines[index])
                for cell, (left, right) in zip(table_rows[number], spans):
                    shown = visible[left:right]
                    if "(Ev:" not in shown and " (Claim " not in shown:
                        continue
                    ev = re.fullmatch(r"(.+?) \(Ev: (.+)\)", cell)
                    if ev and shown.count("(Ev:") == 1:
                        payloads.append(ev[2])
                        if size(f"(Ev: {ev[2]})") > 300:
                            fail(failures, path, "inline evidence exceeds 300 UTF-8 bytes", number)
                    elif "(Ev:" in shown:
                        fail(failures, path, "malformed inline evidence", number)
                    metadata = re.search(r" \((Claim [^)]+)\)$", ev[1] if ev else cell)
                    if metadata and leaf and branch.namespace:
                        check_claim(failures, path, number, metadata[1], branch, ids)
                    elif " (Claim " in cell:
                        fail(failures, path, "inline claim metadata needs evidence in the same cell", number)
        elif " (Claim " in visible:
            fail(failures, path, "inline claim metadata needs evidence in the same cell", number)
        for payload in payloads:
            locators = evidence_list(payload)
            if locators is None or len(set(locators)) != len(locators):
                fail(failures, path, "invalid or repeated typed evidence token list", number)
                continue
            for locator in locators:
                member = gr_resolve_locator(failures, branch, records, owners, locator, path, number)
                if member is not None:
                    cites.add(member)
    if leaf and not cites:
        fail(failures, path, "leaf needs at least one valid typed occurrence")
    if leaf and branch.namespace and not ids:
        fail(failures, path, "namespaced leaf needs controlled claim metadata")
    for member in sorted(cites - source_links.keys()):
        fail(failures, path, f"typed occurrence has no exact Sources link: {member}")
    for member in sorted(source_links.keys() - cites):
        fail(failures, path, f"Sources link has no typed occurrence for that exact file: {member}")
    for member, count in sorted(source_links.items()):
        if count != 1:
            fail(failures, path, f"Sources repeats the same file: {member}")
    if leaf:
        local_targets = html_link_targets(path) | {
            target for _, _, _, target, _ in links(path) if target is not None
        }
        linked_sources = {rel(target) for target in local_targets if inside(target, branch.root)}
        for member in sorted(linked_sources - source_links.keys() - cites):
            fail(failures, path, f"domain link has no typed occurrence for that exact file: {member}")
    if any(records[owners[member]].status == "frozen-historical" for member in cites):
        if "Status: confirmed" in read(path).split("\n", 5)[2] and "Historical provenance:" not in "\n".join(lines):
            fail(failures, path, "confirmed page must label historical source provenance")
    return cites & source_links.keys()


def literal_local_target(path, literal):
    """Resolve existing path-like literals using repository or page-relative paths."""
    candidate = literal.split("::", 1)[0].strip().rstrip(".,;:")
    if "/" not in candidate:
        return None
    parent = path.parent if candidate.startswith(".") else ROOT
    try:
        return (parent / candidate).resolve(strict=True)
    except (OSError, RuntimeError, ValueError):
        return None


def link_scope_text(raw, markdown):
    """Yield parsed link and image text that sits outside the displayed prose."""
    for link in markdown.inline_links:
        line = raw.count("\n", 0, link.start) + 1
        yield line, decode_link_markup(link.destination)
        if link.title is not None:
            left, right = link.title
            yield raw.count("\n", 0, left) + 1, decode_link_markup(raw[left + 1:right - 1])
        if link.image:
            label, _ = displayed_inline(raw[link.label_start:link.label_end])
            yield line, label
    for line, _, value in html_attributes(raw):
        yield line, value


def check_scope(failures, path, branch, graph, owners, identifiers):
    allowed = {branch.manifest, ROOT / "tools/kb_lint.py", ROOT / ".agents/grhaylet-evidence.md"}
    if path not in branch.leaves:
        allowed |= COMMON_GUIDANCE
    if path == WIKI / "SCHEMA.md":
        allowed.update(profile.wiki / "SCHEMA.md" for profile in BRANCHES if profile.namespace)
    if path.name == "index.md" or not branch.namespace:
        allowed.add(AGENTS)
    allowed |= {branch.wiki / name for name in branch.pages}
    raw = read(path)
    markdown = scan_markdown(raw)
    images = {target for link in markdown.inline_links
              if link.image and (target := resolve_link(path, link.destination)[0]) is not None}
    for target in sorted(graph.get(path, set()) | html_link_targets(path) | images):
        if target in allowed:
            continue
        if inside(target, branch.root) and (target.is_dir() or rel(target) in owners):
            continue
        fail(failures, path, f"navigation or citation escapes evidence scope: {rel(target)}")
    sibling_names = {"IllinoisGRMHD", "GRHayLHD", "GRHayLID", "GRHayLHDX", "GRHayLIDX",
                     "NRPyLeakageET", "nrpy", "bns_parfiles"} - {branch.tree}
    sibling_pattern = re.compile(rf"(?<![\w/.])(?:(?:\.\./)+|\./|/)?(?:{'|'.join(sorted(sibling_names))})/[\w/.*?+\[\]-]")
    reference = re.compile(rf"(?<![\w-])({branch.source_id})(?![\w-])")
    saw_sibling_path = False
    unknown_displayed = set(reference.findall(markdown.visible_scope)) - identifiers
    for number, value in link_scope_text(raw, markdown):
        if sibling_pattern.search(value):
            fail(failures, path, "sibling source path outside evidence scope", number)
            saw_sibling_path = True
        unknown_attributes = set(reference.findall(value)) - identifiers
        for identifier in sorted(unknown_attributes):
            fail(failures, path, f"unknown manifest identifier: {identifier}", number)
        unknown_displayed.difference_update(unknown_attributes)
    for number, line in enumerate(markdown.scope.splitlines(), 1):
        if sibling_pattern.search(line):
            fail(failures, path, "sibling source path outside evidence scope", number)
            saw_sibling_path = True
        if line.startswith("Impact ("):
            note = re.fullmatch(r"Impact \(([^)]+)\): (.+)", line)
            if note is None or note[1] not in identifiers or len(note[2].split()) < 3:
                fail(failures, path, "impact note needs a registered ID and a named operation or limit", number)
        for literal in INLINE_LITERAL_RE.findall(line):
            if LOCATOR_RE.fullmatch(literal):
                if (path not in branch.leaves and path != branch.wiki / "contradictions.md"
                        or not line.startswith("Evidence (") and "(Ev:" not in line):
                    fail(failures, path, "typed locator must occur in an evidence tag", number)
                continue
            target = literal_local_target(path, literal)
            if target is None or target in allowed or target == branch.wiki:
                continue
            if not inside(target, branch.root) or (target.is_file() and rel(target) not in owners):
                fail(failures, path, f"literal source reference escapes evidence scope: {literal}", number)
    if not saw_sibling_path and sibling_pattern.search(markdown.visible_scope):
        fail(failures, path, "sibling source path outside evidence scope in displayed text")
    for identifier in sorted(unknown_displayed):
        fail(failures, path, f"unknown manifest identifier in displayed text: {identifier}")


CONFLICT_COLUMNS = ["ID", "Claim status", "Affected pages", "Summary"]
FINDING_COLUMNS = ["ID", "Kind", "Disposition", "Affected pages", "Summary"]
MARKER = re.compile(rf"Claim status: (stale|contested|unresolved); (contradiction|finding): ({ISSUE})\.")
RETIRED_ISSUES = {
    "CONTR": {2},
    "GRH": {2, 3, 4, 5, 6, 8, 11, 14},
    "GID": set(range(1, 16)),
}


def issue_targets(failures, path, text, leaves):
    matches = clickable_cell_links(text)
    resolved = [resolve_link(path, link.destination) for link in matches]
    targets = {target for target, anchor in resolved if not anchor and target in leaves}
    if not targets or len(targets) != len(resolved):
        fail(failures, path, "affected pages need distinct governed leaf links")
    return targets


def check_issues(failures, branch, leaves):
    path = branch.wiki / "contradictions.md"
    markdown = scan_markdown(read(path))
    text = markdown.structure
    visible = markdown.link_text
    anchor_counts = Counter(map(heading_slug, markdown.anchor_titles))
    headings = [heading for heading in markdown.headings if heading[0] <= 3]
    sections = {}
    parent = ""
    for index, (level, title, _, end) in enumerate(headings):
        if level <= 2:
            parent = title if level == 2 else ""
            continue
        if not re.fullmatch(ISSUE, title):
            continue
        if title in sections:
            fail(failures, path, f"duplicate issue subsection: {title}")
        if anchor_counts[slug(title)] != 1:
            fail(failures, path, f"{title} needs a unique issue heading anchor")
        following = headings[index + 1][2] if index + 1 < len(headings) else len(text)
        sections[title] = (parent, visible[end:following])
    active = {}
    for finding, columns in ((False, CONFLICT_COLUMNS), (True, FINDING_COLUMNS)):
        section_name = "Open Findings" if finding else "Register"
        for number, row in require_table(failures, path, columns, 220, section_name=section_name):
            identifier = row[0].strip("`")
            if row[0] != f"`{identifier}`" or not re.fullmatch(rf"{branch.issue_prefix}-[0-9]{{4}}", identifier):
                fail(failures, path, "issue ID does not belong to this branch", number)
                continue
            if identifier in active:
                fail(failures, path, f"duplicate active issue: {identifier}", number)
            parent, body = sections.get(identifier, ("", ""))
            if parent != section_name:
                fail(failures, path, f"{identifier} subsection must be in {section_name}")
            kind = re.findall(r"^Kind: (.+)$", body, re.MULTILINE)
            disposition = re.findall(r"^Disposition: (.+)$", body, re.MULTILINE)
            full_set = re.findall(r"^Affected pages: (.+)$", body, re.MULTILINE)
            if not all(re.search(rf"^{label}: .+", body, re.MULTILINE)
                       for label in ("Safe wording", "Impact", "Trigger", "Resolution check")):
                fail(failures, path, f"{identifier} lacks issue details")
            if len(kind) != 1 or len(disposition) != 1 or disposition[0] not in {"open", "accepted"}:
                fail(failures, path, f"{identifier} needs one valid kind and disposition")
            affected = issue_targets(failures, path, full_set[0], leaves) if len(full_set) == 1 else set()
            if not affected:
                fail(failures, path, f"{identifier} lacks its complete affected-page set")
            row_targets = row[3] if finding else row[2]
            shortcut = exact_link_match(row_targets)
            if shortcut is None or resolve_link(path, shortcut.destination) != (path, slug(identifier)):
                if affected != issue_targets(failures, path, row_targets, leaves):
                    fail(failures, path, f"{identifier} row and subsection affected pages differ")
            if finding:
                if row[1] not in FINDING_KINDS or kind != [row[1]] or disposition != [row[2]]:
                    fail(failures, path, f"{identifier} finding kind/disposition mismatch")
                status, marker_type = "unresolved", "finding"
            else:
                if (row[1] not in {"stale", "contested"} or kind not in [["contradiction"], ["mismatch"]]
                        or not re.search(r"^Authority decision: .+", body, re.MULTILINE)):
                    fail(failures, path, f"{identifier} contradiction needs claim status, kind, and authority decision")
                status, marker_type = row[1], "contradiction"
            if not re.search(r"^Evidence \(", body, re.MULTILINE):
                fail(failures, path, f"{identifier} needs exact typed evidence")
            active[identifier] = (status, marker_type, affected)
    for identifier in sorted(sections.keys() - active.keys()):
        fail(failures, path, f"orphan issue subsection: {identifier}")
    occupied = set(active)
    retired = set()
    for label in ("Retired IDs", "Reserved IDs"):
        prefix = f"{label}: "
        lines = [line.removeprefix(prefix) for line, shown in zip(text.splitlines(), visible.splitlines())
                 if shown.startswith(prefix)]
        if len(lines) != 1:
            fail(failures, path, f"missing or duplicate {label} list")
            continue
        if lines[0] == "None.":
            continue
        tokens = lines[0].split(", ")
        for token in tokens:
            match = re.fullmatch(rf"`({branch.issue_prefix}-[0-9]{{4}})`", token)
            if match is None or match[1] in occupied:
                fail(failures, path, f"invalid or reused issue ID in {label}: {token}")
            else:
                occupied.add(match[1])
                if label == "Retired IDs":
                    retired.add(match[1])
    for n in sorted(RETIRED_ISSUES[branch.issue_prefix]):
        identifier = f"{branch.issue_prefix}-{n:04d}"
        if identifier not in retired:
            fail(failures, path, f"previously retired issue ID must remain retired: {identifier}")
    return active


def check_issue_backlinks(failures, path, leaves, active):
    for page in sorted(leaves):
        markdown = scan_markdown(read(page))
        body = markdown.link_text
        wanted = {
            identifier: (status, marker)
            for identifier, (status, marker, affected) in active.items() if page in affected
        }
        markers = Counter()
        for line in body.splitlines():
            match = MARKER.fullmatch(line)
            if match:
                status, marker, identifier = match.groups()
                if wanted.get(identifier) != (status, marker):
                    fail(failures, page, f"orphan or incorrect issue marker: {identifier}")
                markers[identifier] += 1
            elif line.startswith("Claim status:"):
                fail(failures, page, f"malformed issue marker: {line}")
        backlinks = Counter(anchor for _, _, _, target, anchor in links(page) if target == path and anchor)
        html_backlinks = {anchor for target, anchor in html_links(page) if target == path and anchor}
        for identifier in sorted(wanted):
            anchor = slug(identifier)
            if markers[identifier] != 1 or backlinks[anchor] != 1 or anchor in html_backlinks:
                fail(failures, page, f"expected one marker and exact issue backlink: {identifier}")
        for anchor in sorted((backlinks.keys() | html_backlinks) - {slug(identifier) for identifier in wanted}):
            fail(failures, page, f"orphan issue backlink: #{anchor}")
        status_match = re.search(r"^> .+ · Status: (\w+)$", body, re.MULTILINE)
        status = status_match[1] if status_match else ""
        conflicts = {identifier: kind for identifier, (kind, marker) in wanted.items() if marker == "contradiction"}
        if status in {"contested", "stale"} and status not in conflicts.values():
            fail(failures, page, f"{status} leaf needs a matching contradiction")
        if status == "confirmed":
            span = section_span(markdown, "Detail")
            detail = set(body[span[0]:span[1]].splitlines()) if span else set()
            if len(conflicts) > 1 or any(
                f"Claim status: {kind}; contradiction: {identifier}." not in detail
                for identifier, kind in conflicts.items()
            ):
                fail(failures, page, "confirmed leaf may carry one bounded contradiction in Detail")


def check_branch(failures, branch, files, graph):
    live = {branch.wiki / name for name in branch.pages} & files
    if branch.manifest not in files:
        return "unpublished"
    records, owners = check_registry(failures, branch)
    aliases = check_aliases(failures, branch, records, owners)
    root_index = branch.wiki / "index.md"
    publication = "ready" if not branch.namespace else "unpublished"
    if root_index in live:
        markers = re.findall(r"^> Publication: (.+)$", mask_code(read(root_index)), re.MULTILINE)
        if len(markers) != 1 or markers[0] not in PUBLICATION:
            fail(failures, root_index, "expected one ready or unpublished branch marker")
        else:
            publication = markers[0]
    expected = {branch.wiki / name for name in branch.pages}
    if publication == "ready":
        for missing in sorted(expected - live):
            fail(failures, missing, "ready branch target missing or invalid")
    routed = expected if publication == "ready" else live
    leaves = branch.leaves & routed
    check_scope(failures, branch.manifest, branch, graph, owners, records.keys() | aliases)
    consumers = set()
    for path in sorted(live):
        check_scope(failures, path, branch, graph, owners, records.keys() | aliases)
        if path in branch.leaves:
            check_leaf(failures, path, branch, publication, live)
            cited = check_evidence(failures, path, branch, records, owners, leaf=True)
            consumers.update(owners[member] for member in cited)
        elif path.name == "index.md":
            parent = root_index if branch.namespace and path != root_index else AGENTS
            marker = publication if path == root_index else None
            check_preamble(failures, path, parent, "router", marker)
            if path == root_index:
                children = {branch.wiki / name for name in branch.pages
                            if name != "index.md" and (name in branch.support or Path(name).name == "index.md")}
            else:
                children = {child for child in branch.leaves if child.parent == path.parent}
            children &= routed
            row_numbers = check_routes(failures, path, children)
            preamble_lines = 6 if marker is not None else 5
            table_start = preamble_lines + 1
            line_count = len(read(path).splitlines())
            expected_rows = list(range(table_start + 2, line_count + 1))
            if line_count < table_start + 1 or row_numbers != expected_rows:
                fail(failures, path, "router body must contain only its immediate-child table")
            for target in sorted((graph.get(path, set()) | html_link_targets(path)) - children - {parent}):
                fail(failures, path, f"router link is outside its immediate children: {rel(target)}")
        elif branch.namespace:
            marks = re.findall(r"^> Page status: (.+)$", mask_code(read(path)), re.MULTILINE)
            permitted = {"reviewed"} if publication == "ready" else {"reviewed", "draft"}
            if len(marks) != 1 or marks[0] not in permitted:
                fail(failures, path, "support page needs a valid dateless review marker")

    if branch.wiki / "catalog.md" in live:
        check_catalog(failures, branch, leaves)
    if branch.wiki / "glossary.md" in live:
        check_glossary(failures, branch)
    if branch.wiki / "source-map.md" in live:
        check_source_map(failures, branch, records)
    issues = branch.wiki / "contradictions.md"
    active_issues = {}
    if issues in live:
        cited = check_evidence(failures, issues, branch, records, owners, leaf=False)
        consumers.update(owners[member] for member in cited)
        active_issues = check_issues(failures, branch, live & leaves)
    check_issue_backlinks(failures, issues, live & leaves, active_issues)
    complete = live == expected
    for identifier, record in records.items():
        if identifier not in consumers and (record.ingest == "ingested" or (branch.namespace and complete)):
            fail(failures, branch.manifest, f"source registration requires a typed consumer: {identifier}")
    return publication


def check_root(failures, publications, graph):
    raw = read(AGENTS)
    if not one_h1(raw) or size(raw) > 4_800:
        fail(failures, AGENTS, "root needs one H1 and at most 4,800 UTF-8 bytes")
    root_titles = scan_markdown(raw).anchor_titles
    if sum(heading_slug(title) == "illinoisgrmhd-knowledge-base" for title in root_titles) != 1:
        fail(failures, AGENTS, "IllinoisGRMHD root route needs a unique heading anchor")
    allowed_policy = {
        ROOT / ".agents/grhaylet-evidence.md", ROOT / ".agents/review-protocol.md",
        ROOT / ".agents/skills/borda/SKILL.md", ROOT / ".agents/skills/dialectic/SKILL.md",
        ROOT / ".agents/skills/trialectic/SKILL.md",
    }
    default = BRANCHES[0]
    expected_names = {branch.tree: branch for branch in publications if publications[branch] == "ready"}
    selector_rows = require_table(failures, AGENTS, SELECTOR, 450, section_name="Branch Selector")
    names = Counter()
    for number, (name, scope, route) in selector_rows:
        branch = expected_names.get(name)
        link = exact_link_match(route)
        if branch is None or scope != f"`{name}/**`" or link is None:
            fail(failures, AGENTS, "invalid root selector row or unpublished branch", number)
            continue
        expected = (branch.wiki / "index.md", "") if branch.namespace else (AGENTS, "illinoisgrmhd-knowledge-base")
        if resolve_link(AGENTS, link.destination) != expected:
            fail(failures, AGENTS, "incorrect exact branch selector link", number)
        names[name] += 1
    for name in sorted(expected_names):
        if names[name] != 1:
            fail(failures, AGENTS, f"expected exactly one root selector row for {name}")
    topics = {WIKI / topic / "index.md" for topic in BRANCH_CHILDREN}
    check_routes(failures, AGENTS, topics, section_name="IllinoisGRMHD Knowledge Base")
    required_support = {WIKI / name for name in default.support} | {default.manifest}
    for target in sorted(required_support - graph.get(AGENTS, set())):
        fail(failures, AGENTS, f"root support route missing: {rel(target)}")
    allowed = required_support | allowed_policy | topics | {AGENTS}
    supplemental = html_links(AGENTS)
    for branch in BRANCHES[1:]:
        index = branch.wiki / "index.md"
        count = sum(target == index for _, _, _, target, _ in links(AGENTS))
        if publications[branch] == "ready" and count == 1 and all(target != index for target, _ in supplemental):
            allowed.add(index)
        elif publications[branch] == "ready":
            fail(failures, AGENTS, f"ready branch needs exactly one root route: {branch.tree}")
    for target in sorted((graph.get(AGENTS, set()) | html_link_targets(AGENTS)) - allowed):
        fail(failures, AGENTS, f"unexpected or unpublished root route: {rel(target)}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="compatibility alias; identical deterministic coverage")
    parser.parse_args()
    failures = []
    expected = check_inventory(failures)
    files = {
        path for path in sorted(expected)
        if local_file(path, ROOT) and not path.is_symlink() and check_text(failures, path)
    }
    graph = check_links(failures, {path for path in files if path.suffix == ".md"})
    publications = {branch: check_branch(failures, branch, files, graph) for branch in BRANCHES}
    if AGENTS in files:
        check_root(failures, publications, graph)
    if failures:
        print("KB lint failed:")
        for message in sorted(set(failures)):
            print(f"- {message}")
        return 1
    print("KB lint passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
