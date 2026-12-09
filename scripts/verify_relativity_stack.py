#!/usr/bin/env python3
"""Verify Relativistic Physics & Numerical Relativity stack."""

from __future__ import annotations

import importlib
import shutil


def main() -> int:
    print("=== Compilers & NR Tools ===")
    for tool in ("g++", "cmake", "ninja", "mpic++", "svn"):
        print(f"  {tool:10s}: {shutil.which(tool) or 'not found'}")

    print("\n=== Python GR & NR Libraries ===")
    for mod in ("numpy", "scipy", "sympy", "numba", "astropy", "einsteinpy", "nrpy", "kuibit", "h5py", "pyvista"):
        try:
            importlib.import_module(mod)
            print(f"  {mod:10s}: installed")
        except Exception as exc:
            print(f"  {mod:10s}: unavailable ({exc})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
