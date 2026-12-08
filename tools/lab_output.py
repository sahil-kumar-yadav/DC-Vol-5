#!/usr/bin/env python3
"""Fill or check the "Expected output" blocks of the chapter labs.

Usage:
    python3 tools/lab_output.py fill  [CHAPTER ...]   # replace %%LAB:codefile%% tokens
    python3 tools/lab_output.py check [CHAPTER ...]   # diff pasted output against a fresh run

A chapter file holds, after the words "Expected output:", a block

    \\begin{lstlisting}[...]
    %%LAB:ch03_entropy%%
    \\end{lstlisting}

`fill` runs code/ch03_entropy.py and pastes the real output in place of the token.
`check` re-runs every lab that is referenced by an \\lstinputlisting in the chapter and
compares its output, line by line, with the pasted block. Exit status 1 on any mismatch.
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CODE = ROOT / "code"


def run(name: str) -> str:
    res = subprocess.run(
        [sys.executable, "-I", str(CODE / f"{name}.py")],
        capture_output=True, text=True, cwd=CODE, check=True,
    )
    return res.stdout.rstrip("\n")


def chapters(args):
    if args:
        return [ROOT / "chapters" / f"ch{int(a):02d}.tex" for a in args]
    return sorted((ROOT / "chapters").glob("ch[0-9][0-9].tex"))


def fill(path: Path) -> int:
    text = path.read_text(encoding="utf-8")
    n = 0

    def repl(m):
        nonlocal n
        n += 1
        return run(m.group(1))

    new = re.sub(r"%%LAB:([A-Za-z0-9_]+)%%", repl, text)
    if n:
        path.write_text(new, encoding="utf-8")
    return n


def check(path: Path) -> int:
    text = path.read_text(encoding="utf-8")
    bad = 0
    for m in re.finditer(r"\\lstinputlisting\[[^\]]*\]\{code/([A-Za-z0-9_]+)\.py\}", text):
        name = m.group(1)
        tail = text[m.end():]
        blk = re.search(r"Expected output:\s*\\begin\{lstlisting\}[^\n]*\n(.*?)\n\\end\{lstlisting\}",
                        tail, re.S)
        if not blk:
            print(f"{path.name}: no expected-output block after {name}")
            bad += 1
            continue
        pasted = blk.group(1).rstrip("\n").split("\n")
        fresh = run(name).split("\n")
        if pasted != fresh:
            bad += 1
            print(f"{path.name}: MISMATCH for {name}")
            for i, (a, b) in enumerate(zip(pasted, fresh), 1):
                if a != b:
                    print(f"  line {i}: pasted {a!r}\n          fresh  {b!r}")
                    break
            if len(pasted) != len(fresh):
                print(f"  line counts differ: pasted {len(pasted)}, fresh {len(fresh)}")
        else:
            print(f"{path.name}: {name} output identical ({len(fresh)} lines)")
    return bad


def main() -> int:
    if len(sys.argv) < 2 or sys.argv[1] not in ("fill", "check"):
        print(__doc__)
        return 2
    mode, rest = sys.argv[1], sys.argv[2:]
    status = 0
    for p in chapters(rest):
        if mode == "fill":
            k = fill(p)
            if k:
                print(f"{p.name}: filled {k} block(s)")
        else:
            status |= 1 if check(p) else 0
    return status


if __name__ == "__main__":
    sys.exit(main())
