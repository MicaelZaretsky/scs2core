"""Portable build script for the SCS2-Core native C11 accelerator."""

from __future__ import annotations

import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src" / "scs2_core.c"
PKG = ROOT / "scs2core"


def _can_compile_shared(cc: str, extra_flags: list[str]) -> bool:
    """Verify the candidate compiler can actually link a shared library cleanly."""
    with tempfile.TemporaryDirectory(prefix="scs2_cc_probe_") as td:
        src = Path(td) / "probe.c"
        out = Path(td) / ("probe.dll" if sys.platform == "win32" else "probe.so")
        src.write_text("int scs2_probe(void) { return 42; }\n", encoding="utf-8")
        cmd = [cc, "-std=c11", "-shared", str(src), "-o", str(out), *extra_flags]
        try:
            res = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
            return res.returncode == 0 and out.is_file()
        except OSError:
            return False


def find_cc() -> str:
    env_cc = os.environ.get("CC", "").strip()
    if env_cc:
        resolved = shutil.which(env_cc) if not os.path.isabs(env_cc) else (env_cc if Path(env_cc).is_file() else None)
        if resolved:
            return resolved
        raise RuntimeError(f"Compiler from CC={env_cc!r} not found")

    candidates: list[str] = []
    if sys.platform == "win32":
        # Prefer native w64devkit / MinGW-w64 compilers before generic PATH fallbacks
        home_w64 = Path.home() / "w64devkit" / "bin" / "gcc.exe"
        if home_w64.is_file():
            candidates.append(str(home_w64))
        candidates.extend(["gcc", "x86_64-w64-mingw32-gcc", "clang"])
    else:
        candidates.extend(["cc", "gcc", "clang"])

    seen: set[str] = set()
    probe_flags = ["-static-libgcc"] if sys.platform == "win32" else ["-fPIC"]
    for cand in candidates:
        found = cand if os.path.isabs(cand) else shutil.which(cand)
        if not found or found in seen:
            continue
        seen.add(found)
        if _can_compile_shared(found, probe_flags):
            return found

    raise RuntimeError("No working C11 compiler found (set CC=... or install gcc / clang / w64devkit)")


def main() -> None:
    cc = find_cc()
    extra_cflags = shlex.split(os.environ.get("CFLAGS", ""))
    extra_ldflags = shlex.split(os.environ.get("LDFLAGS", ""))

    if sys.platform == "win32":
        out = PKG / "scs2_core.dll"
        cmd = [
            cc, "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror",
            "-DSCS2_BUILDING_DLL", "-shared", str(SRC), "-static-libgcc",
            *extra_cflags, *extra_ldflags, "-o", str(out),
        ]
    elif sys.platform == "darwin":
        out = PKG / "libscs2_core.dylib"
        cmd = [
            cc, "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror",
            "-fPIC", "-dynamiclib", str(SRC),
            *extra_cflags, *extra_ldflags, "-o", str(out),
        ]
    else:
        out = PKG / "libscs2_core.so"
        cmd = [
            cc, "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror",
            "-fPIC", "-shared", str(SRC),
            *extra_cflags, *extra_ldflags, "-o", str(out),
        ]
    print("+", " ".join(cmd))
    subprocess.run(cmd, check=True)
    print(f"Built native C11 accelerator: {out}")


if __name__ == "__main__":
    main()
