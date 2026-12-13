"""Portable build script for SCS2-Core native C11 accelerator."""

from __future__ import annotations

import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src" / "scs2_core.c"
PKG = ROOT / "scs2core"


def find_cc() -> str:
    for cand in ("x86_64-w64-mingw32-gcc", r"C:\Users\Mikhail\w64devkit\bin\gcc.exe", "gcc", "clang"):
        found = shutil.which(cand) if not os.path.isabs(cand) else (cand if Path(cand).is_file() else None)
        if found:
            return found
    raise RuntimeError("No C11 compiler found (x86_64-w64-mingw32-gcc / gcc / clang)")


def main() -> None:
    cc = find_cc()
    if sys.platform == "win32":
        out = PKG / "scs2_core.dll"
        cmd = [cc, "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror", "-DSCS2_BUILDING_DLL", "-shared", str(SRC), "-static-libgcc", "-o", str(out)]
    elif sys.platform == "darwin":
        out = PKG / "libscs2_core.dylib"
        cmd = [cc, "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror", "-fPIC", "-dynamiclib", str(SRC), "-o", str(out)]
    else:
        out = PKG / "libscs2_core.so"
        cmd = [cc, "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror", "-fPIC", "-shared", str(SRC), "-o", str(out)]
    print("+", " ".join(cmd))
    subprocess.run(cmd, check=True)
    print(f"Built native C11 accelerator: {out}")


if __name__ == "__main__":
    main()
