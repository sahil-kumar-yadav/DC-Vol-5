#!/usr/bin/env python3
"""Create a new chapter file from the template.

Usage:
    python3 tools/new_chapter.py CHAPTER [--title "Custom title"] [--register-only]

Example:
    python3 tools/new_chapter.py 4

What it does:
  * reads the chapter title from docs/Outline.md (or --title);
  * creates chapters/chCC.tex from templates/chapter_template.tex;
  * activates the chapter's \\input line in chapters/chapters.tex;
  * switches on the \\part line that sits just before the chapter, if any;
  * marks the chapter as "Draft" in docs/Outline.md.
With --register-only the chapter file is not created (use this when the
chapter file has been written by hand). It never overwrites a chapter file.
"""
import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("chapter", type=int, help="chapter number")
    ap.add_argument("--title", help="override the title from docs/Outline.md")
    ap.add_argument("--register-only", action="store_true",
                    help="do not create the chapter file; only register it")
    args = ap.parse_args()

    outline = ROOT / "docs" / "Outline.md"
    row = re.compile(rf"^\|\s*{args.chapter}\s*\|\s*(.+?)\s*\|\s*(\w+)\s*\|\s*$")
    lines = outline.read_text(encoding="utf-8").splitlines()

    title = args.title
    if title is None:
        for line in lines:
            m = row.match(line)
            if m:
                title = m.group(1)
                break
    if title is None:
        sys.exit(f"error: chapter {args.chapter} not found in {outline}; use --title")

    target = ROOT / "chapters" / f"ch{args.chapter:02d}.tex"
    if not args.register_only:
        if target.exists():
            sys.exit(f"error: {target} already exists; not overwriting")
        template = (ROOT / "templates" / "chapter_template.tex").read_text(encoding="utf-8")
        body = template.replace("@TITLE@", title.replace("&", r"\&")).replace(
            "@LABEL@", f"ch:{slug(title)}"
        )
        target.write_text(body, encoding="utf-8")

    # activate the \input line in chapters/chapters.tex
    chapters_tex = ROOT / "chapters" / "chapters.tex"
    pattern = re.compile(
        rf"^%\s*(\\input\{{chapters/ch{args.chapter:02d}\}})\s*%.*$", re.MULTILINE
    )
    text = chapters_tex.read_text(encoding="utf-8")
    new_text, n = pattern.subn(r"\1", text)
    if n == 0:
        new_text = text.rstrip("\n") + f"\n\\input{{chapters/ch{args.chapter:02d}}}\n"
    # switch on the \\part line that starts at this chapter ("% \\part{..}  % Chapters N--M")
    part_pat = re.compile(
        rf"^%\s*(\\part\{{.*?\}})\s*%\s*Chapters\s+{args.chapter}--\d+\s*$", re.MULTILINE
    )
    new_text = part_pat.sub(lambda m: m.group(1), new_text)
    chapters_tex.write_text(new_text, encoding="utf-8")

    # update status in the outline
    out_lines = []
    for line in lines:
        m = row.match(line)
        if m:
            line = f"| {args.chapter} | {m.group(1)} | Draft |"
        out_lines.append(line)
    outline.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    if args.register_only:
        print(f"Registered chapter {args.chapter} ({title})")
    else:
        print(f"Created {target.relative_to(ROOT)} ({title})")
    print(f"Activated it in {chapters_tex.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
