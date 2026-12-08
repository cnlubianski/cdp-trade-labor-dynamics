# Slides

## `final-talk/`

The deck I presented at the end of the course: motivation, the model and the exact solution, results over the ν grid,
the nested-logit (spatial) extension, and an appendix of 16 backup slides. It is 58 pages in all. The
main slides have hyperlink buttons (top right) to the relevant appendix slide, and the appendix slides have a button back.

- `slides.pdf` is the deck, `speaker-notes.pdf` the notes only, one page per slide, so that I could run the slides on one screen and the notes on another.
- `main.tex` pulls in `sec1_motivation.tex` to `sec4_spatial.tex` and `appendix.tex`. `\note{...}` blocks hold the speaker notes.
- `sh build.sh` builds both PDFs as `main.pdf` and `main_notes.pdf` (they are git-ignored; the copies I keep are the two above). Needs pdflatex with beamer, TikZ and pgfplots, nothing else.
- Every chart is a pgfplots chart reading a CSV from `data/`. `python3 make_data.py` rebuilds all of those CSVs from `../../exact-solution/results/` and gives back the files that are checked in.

Frame labels in the `.tex` files can't contain colons (beamer silently drops the frame), in case you add slides.

## `progress-talk-replication.pdf`

The earlier talk, from the middle of the project, when the replication was done and the ν work was only a plan. Source not
included.
