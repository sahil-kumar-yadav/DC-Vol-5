# Digital Communication: From First Principles to 6G
## Volume 5 -- Information Theory and Error-Control Coding

One LaTeX/Overleaf project holding Volume 5 (40 chapters in seven parts). It assumes no
engineering mathematics; every idea comes with a small numerical example and a diagram.

**Status:** Volume 5: Chapters 1-27 drafted (of 40); Batches 1-4 complete. See [`docs/Outline.md`](docs/Outline.md).

## Build

- **Overleaf:** import this repository. The main document is `main.tex` (compiler: pdfLaTeX).
- **Locally:** `make` (or `latexmk -pdf main.tex`). `make clean` removes auxiliary files.

## Layout

```
main.tex                 master file
preamble.tex             packages, typography, teaching boxes, notation macros
frontmatter/             titlepage.tex, preface.tex, notation.tex (notation register)
chapters/chapters.tex    the chapter list (one \input per written chapter, \part lines interleaved)
chapters/chNN.tex        one file per chapter
code/                    Python labs (standard library only), one per chapter
references/references.bib   BibTeX database
templates/               chapter template
tools/new_chapter.py     creates / registers a chapter
tools/lab_output.py      fills and checks the "Expected output" blocks against fresh runs
docs/                    Outline.md (status) and Writing_Standards.md
```

## Tools

```
python3 tools/new_chapter.py 7              # create chapter 7 from the template and register it
python3 tools/new_chapter.py 7 --register-only
python3 tools/lab_output.py fill 7          # paste real lab output for %%LAB:name%% tokens
python3 tools/lab_output.py check           # diff every pasted output against a fresh run
```
