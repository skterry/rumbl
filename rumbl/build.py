"""
Build the Fortran programs when they are needed.

The sources come with the package, in rumbl/fortran.  A program is compiled
the first time a step needs it and kept in
    ~/.cache/rumbl/bin-<system>-<machine>-<hash of the sources>
($XDG_CACHE_HOME/rumbl/... if that is set), so editing a source file or
installing a new version gives a new build.  A program given by another path
in params.in is used as it is.
"""
import hashlib
import logging
import os
import platform
import shutil
import subprocess
import tempfile

log = logging.getLogger(__name__)

FORTRAN_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "fortran")
CACHE_DIR = os.path.join(os.environ.get("XDG_CACHE_HOME")
                         or os.path.expanduser("~/.cache"), "rumbl")


def source_files():
    """The Makefile and the source files, sorted by name."""
    return sorted(f for f in os.listdir(FORTRAN_DIR)
                  if f == "Makefile" or f.endswith((".F", ".f", ".f90", ".c")))


def source_hash():
    """Short hash of the names and contents of the sources."""
    h = hashlib.sha256()
    for name in source_files():
        with open(os.path.join(FORTRAN_DIR, name), "rb") as f:
            data = f.read()
        h.update(f"{name} {len(data)}\n".encode())
        h.update(data)
    return h.hexdigest()[:12]


BIN_DIR = os.path.join(CACHE_DIR, f"bin-{platform.system()}-"
                                  f"{platform.machine()}-{source_hash()}")


def build(name):
    """Compile one program into BIN_DIR.

    It is made in a temporary copy of the sources (the package directory may
    be read-only) and moved into place when it is complete.
    """
    for tool in ("gfortran", "make"):
        if shutil.which(tool) is None:
            raise SystemExit(f"{tool} is not on the PATH; it is needed to "
                             f"build {name} (conda install -c "
                             f"conda-forge gfortran make; on a Mac also "
                             f"brew install gcc, xcode-select --install)")
    os.makedirs(BIN_DIR, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=BIN_DIR, prefix="build-") as tmp:
        for f in source_files():
            shutil.copy(os.path.join(FORTRAN_DIR, f), tmp)
        res = subprocess.run(["make", "-C", tmp, f"bin/{name}"],
                             capture_output=True, text=True)
        if res.returncode != 0:
            raise SystemExit(f"building {name} failed:\n"
                             f"{res.stdout[-2000:]}{res.stderr[-2000:]}")
        os.replace(os.path.join(tmp, "bin", name), os.path.join(BIN_DIR, name))


def ensure_tool(params, key):
    """Path of an executable program, built first if it is a default that is
    not there yet."""
    exe = params[key]
    if os.path.isfile(exe) and os.access(exe, os.X_OK):
        return exe
    if exe != os.path.join(BIN_DIR, key):
        raise SystemExit(f"{key} is not an executable file: {exe}")
    log.info(f"  building {key} in {BIN_DIR} (first use)")
    build(key)
    return exe
