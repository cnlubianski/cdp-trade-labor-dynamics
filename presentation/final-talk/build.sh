#!/bin/sh
# Builds the slides (main.pdf) and the notes-only PDF (main_notes.pdf).  Needs pdflatex only.
set -e
cd "$(dirname "$0")"
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null; done
pdflatex -interaction=nonstopmode -halt-on-error -jobname=main_notes "\def\withnotes{1}\input{main.tex}" >/dev/null
pdfinfo main.pdf | grep Pages; pdfinfo main_notes.pdf | grep Pages
