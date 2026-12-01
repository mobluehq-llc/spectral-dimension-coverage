#!/bin/sh
# Regenerates xref_S.tex and xref_M.tex (cross-document labels) from the two .aux files.
# Replaces \externaldocument, which needs the other file's .aux; arXiv strips uploaded .aux files.
# Usage: sh make_xref.sh   (after building both documents once)
set -e
grep '^\\newlabel' supplement.aux | sed 's/^\\newlabel{/\\newlabel{S-/' > xref_S.tex
grep '^\\newlabel' main.aux | sed 's/^\\newlabel{/\\newlabel{M-/' > xref_M.tex
