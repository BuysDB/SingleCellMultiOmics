#!/usr/bin/env python3
"""Shorten sphinx-apidoc titles for a less dense sidebar.

sphinx-apidoc titles every page and submodule section with its full dotted path
(e.g. ``singlecellmultiomics.molecule.chic module``), which makes the Read the
Docs sidebar very repetitive. This rewrites only *heading* lines (a title line
immediately followed by an underline) to drop the leading ``singlecellmultiomics.``
token, so entries read ``molecule.chic module`` / ``molecule package`` instead.

Only heading text is touched: underlines are left as-is (docutils allows an
underline longer than its title), and body lines such as
``.. automodule:: singlecellmultiomics.molecule.chic`` are untouched, so
cross-references keep their fully qualified targets.

Run after sphinx-apidoc; invoked from the docs Makefile ``apidoc`` target.
"""
import sys
from pathlib import Path

PREFIX = 'singlecellmultiomics.'
# docutils section underline characters
UNDERLINE_CHARS = set('!"#$%&\'()*+,-./:;<=>?@[\\]^_`{|}~')


def _is_underline(line):
    stripped = line.strip()
    return len(stripped) >= 1 and len(set(stripped)) == 1 and stripped[0] in UNDERLINE_CHARS


def shorten_file(path):
    lines = path.read_text(encoding='utf-8').splitlines(keepends=True)
    changed = False
    for i, line in enumerate(lines):
        title = line.rstrip('\r\n')
        if not title.strip():
            continue
        # a heading is a non-blank line immediately followed by an underline run
        if i + 1 >= len(lines) or not _is_underline(lines[i + 1]):
            continue
        if title == PREFIX[:-1] + ' package':  # the root package page
            new = 'Package overview'
        elif title.startswith(PREFIX):
            new = title[len(PREFIX):]
        else:
            continue
        if new != title:
            lines[i] = new + line[len(title):]
            changed = True
    if changed:
        path.write_text(''.join(lines), encoding='utf-8')
    return changed


def main(argv):
    source_dir = Path(argv[1]) if len(argv) > 1 else Path(__file__).parent / 'source'
    n = sum(shorten_file(rst) for rst in sorted(source_dir.glob('*.rst')))
    print(f'shortened titles in {n} file(s) under {source_dir}')


if __name__ == '__main__':
    main(sys.argv)
