"""Build the two shared libraries used by the simulation risk backends."""

import argparse
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys


SOURCES = Path(__file__).resolve().parent
FLAGS = ["-std=c++17", "-O2", "-fno-fast-math", "-ffp-contract=off"]


def build_c(out, compiler, sources=SOURCES):
    if sys.platform == "win32":
        suffix, flags, libraries = ".dll", ["-shared"], ["-static-libgcc", "-static-libstdc++"]
    elif sys.platform == "darwin":
        suffix, flags, libraries = ".dylib", ["-fPIC", "-dynamiclib"], []
    else:
        suffix, flags, libraries = ".so", ["-fPIC", "-shared"], []
    library = out / ("ordinvrisk_core_c" + suffix)
    command = [*compiler, *FLAGS, *flags, "-o", str(library),
               str(sources / "risk_c_api.cpp"), *libraries]
    print(subprocess.list2cmdline(command), flush=True)
    subprocess.run(command, check=True)
    return library


def build_r(out, r, sources=SOURCES):
    r_dir = out / "r-build"
    r_dir.mkdir(exist_ok=True)
    for name in ("risk_r_api.cpp", "risk_core.hpp"):
        shutil.copyfile(sources / name, r_dir / name)

    suffix = ".dll" if sys.platform == "win32" else ".so"
    library = out / ("ordinvrisk_core_r" + suffix)
    makevars = r_dir / "Makevars"
    original = os.environ.get("R_MAKEVARS_USER")
    overrides = [f"CXXFLAGS = {' '.join(FLAGS)}"]
    if original:
        overrides.insert(0, f"include {Path(original).resolve().as_posix()}")
    makevars.write_text("\n".join(overrides) + "\n", encoding="utf-8")
    env = {
        **os.environ,
        "R_MAKEVARS_USER": makevars.as_posix(),
        "PKG_CXXFLAGS": " ".join(FLAGS),
        "PKG_LIBS": "$(BLAS_LIBS)",
    }
    # Pass only the filename so the shell used by make does not interpret path separators.
    command = [r, "CMD", "SHLIB", "--preclean", "-o", library.name, "risk_r_api.cpp"]
    print(subprocess.list2cmdline(command), flush=True)
    subprocess.run(command, cwd=r_dir, env=env, check=True)
    os.replace(r_dir / library.name, library)
    return library


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--interface", choices=("c", "r", "both"), default="both")
    parser.add_argument("--cxx", help="C++ compiler executable")
    parser.add_argument("--r", default="R", help="R executable")
    args = parser.parse_args()
    out = args.out.resolve()
    if out == SOURCES or SOURCES in out.parents:
        parser.error("Place build results outside the source directory.")
    out.mkdir(parents=True, exist_ok=True)
    if args.interface in ("c", "both"):
        compiler = [args.cxx] if args.cxx else shlex.split(os.environ.get("CXX", "c++"))
        build_c(out, compiler)
    if args.interface in ("r", "both"):
        build_r(out, args.r)


if __name__ == "__main__":
    main()
