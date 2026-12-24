"""
Build the Fortran programs when they are missing.

"pip install -e ." builds all of them in fortran/bin (setup.py).  If one is
not there when a step needs it, it is built here.  A program given by
another path in params.in is used as it is.
"""
import logging
import os
import shutil
import subprocess

from .params import REPO_DIR

log = logging.getLogger(__name__)

FORTRAN_DIR = os.path.join(REPO_DIR, "fortran")


def build(targets=()):
    """Run make in the fortran directory (all programs by default)."""
    if shutil.which("gfortran") is None:
        raise SystemExit("gfortran is not on the PATH; it is needed to build "
                         "the Fortran programs in " + FORTRAN_DIR)
    res = subprocess.run(["make", "-C", FORTRAN_DIR, *targets],
                         capture_output=True, text=True)
    if res.returncode != 0:
        raise SystemExit(f"building {' '.join(targets) or 'the programs'} "
                         f"failed:\n{res.stdout[-2000:]}{res.stderr[-2000:]}")


def ensure_tool(params, key):
    """Path of an executable program, built first if it is a repo default
    that is not there yet."""
    exe = params[key]
    if os.path.isfile(exe) and os.access(exe, os.X_OK):
        return exe
    in_repo = os.path.dirname(exe) == os.path.join(FORTRAN_DIR, "bin")
    if not in_repo:
        raise SystemExit(f"{key} is not an executable file: {exe}")
    log.info(f"  building {key} (make -C fortran bin/{key})")
    build([f"bin/{key}"])
    if not os.access(exe, os.X_OK):
        raise SystemExit(f"make did not produce {exe}")
    return exe
