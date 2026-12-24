"""
Read the params.in file that drives the pipeline.

Format: one "key = value" per line.  Everything after a "#" is a comment.
Blank lines and lines in [brackets] (section titles, for the reader only)
are ignored.  Keys are case-insensitive.  A key that is not in PARAMETERS
is an error, so a typo does not silently leave a default in place.

Value types:
    int, float, str      as written
    bool                 yes/no, true/false, on/off, 1/0
    ints                 numbers and ranges, separated by commas or
                         spaces: "1-48", "1, 2, 9, 10", "2-216:4" (every
                         4th from 2 to 216)
    words                a list of words: "fetch, sourcefind, align"
    path                 ~ is expanded; a relative path is taken relative
                         to the directory of the params file
    template             AUTO, NONE, or a path with {filter} (e.g. F106)
                         and {det} (detector number; {det:02d} for 01..18)
                         filled in per detector
"""
import os
import re
from dataclasses import dataclass

from .build import BIN_DIR, CACHE_DIR

STEPS = ("fetch", "sourcefind", "align", "search")

# Downloaded PSF/GDC files: lib/ in a clone of the repo, else (pip install
# rumbl) in the cache directory.
REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIB_DIR = os.path.join(
    REPO_DIR if os.path.isfile(os.path.join(REPO_DIR, "pyproject.toml"))
    else CACHE_DIR, "lib")


@dataclass
class Parameter:
    """One parameter: default value, type, section and description."""
    default: object
    kind: str
    help: str


# key -> Parameter.  The order here is the order of params.in.example.
PARAMETERS = {
    # --- which data --------------------------------------------------------
    "product_prefix": Parameter(
        None, "str",
        "r + programID(5) + plan(2) + pass(3) + segment(3) + "
        "observation(3), e.g. r0108301002001001"),
    "visits": Parameter([1], "ints", "visit numbers; takes lists and ranges: "
                        "1, 3, 5-9, 2-216:4"),
    "exposures": Parameter(None, "ints",
                           "exposure numbers; takes lists and ranges, "
                           "e.g. 1-48"),
    "filter": Parameter(None, "str", "filter, e.g. F106"),
    "detectors": Parameter(None, "ints", "WFI detectors (1-18); takes lists and "
                           "ranges: 1, 2, 3-9"),
    "work_dir": Parameter(None, "path",
                          "directory to save all files and outputs"),

    # --- external programs and calibration files ---------------------------
    "asdf2fits": Parameter(os.path.join(BIN_DIR, "asdf2fits"), "path",
                           "asdf2fits executable (default: built on first use)"),
    "rst1pass": Parameter(os.path.join(BIN_DIR, "rst1pass"), "path",
                          "rst1pass executable (default: built on first use)"),
    "xym2mat": Parameter(os.path.join(BIN_DIR, "xym2mat"), "path",
                         "xym2mat executable (default: built on first use)"),
    "xym2bar": Parameter(os.path.join(BIN_DIR, "xym2bar"), "path",
                         "xym2bar executable (default: built on first use)"),
    "psf": Parameter("AUTO", "template",
                     "PSF file per detector: AUTO (download from "
                     "calib_url) or a path template"),
    "gdc": Parameter("AUTO", "template",
                     "STDGDC distortion file per detector: AUTO (download "
                     "from calib_url), a path template, or NONE"),
    "calib_dir": Parameter(LIB_DIR, "path",
                           "where AUTO PSF/GDC files are kept, shared by all "
                           "runs (default: lib/ in a clone of the repo, else "
                           "~/.cache/rumbl/lib)"),
    "calib_url": Parameter("https://www.stsci.edu/~jayander/RST1PASS/LIB/",
                           "str", "library the AUTO PSF/GDC files come from"),

    # --- step 1: fetch -----------------------------------------------------
    "asdf2fits_mode": Parameter(
        "P", "str",
        "P: real*4 _cal.fits (useful for faint moving objects); S: int*2 "
        "_ci2.fits (too coarse for long exposures)"),
    "keep_asdf": Parameter(False, "bool",
                           "keep the .asdf files in DATA/ASDF?"),
    "fetch_workers": Parameter(8, "int",
                               "multiprocess data download: number of workers"),

    # --- step 2: sourcefind (rst1pass) -------------------------------------
    "hmin": Parameter(5, "int", "rst1pass HMIN: isolation, pix"),
    "fmin": Parameter(25, "float", "rst1pass FMIN: faintest central flux"),
    "rst1pass_extra": Parameter(["DOSATD-"], "words",
                                "do sat. star photometry? DOSATD+ is yes, "
                                "DOSATD- is no (takes any other rst1pass "
                                "arguments too)"),
    "sourcefind_workers": Parameter(12, "int",
                                    "multiprocess star finding: number of "
                                    "workers"),

    # --- step 3: align (xym2mat, xym2bar) ----------------------------------
    "catalog_flags": Parameter(["c50", "f0"], "words",
                               "dist. and filter flags (do not change)"),
    "mat_mag_window": Parameter(
        "AUTO", "str",
        "instrumental mags xym2mat matches with, e.g. "
        "-13.5,-10; AUTO: -13.5,-10 if the first catalog has 100 "
        "well-measured stars in it, else the faint end moved out until it "
        "has; NONE for all stars"),
    "xym2mat_iter": Parameter(12, "int",
                              "N rejection iterations to cull the set of "
                              "star matches"),
    "xym2bar_min_frac": Parameter(
        0.8, "float",
        "xym2bar NIMMIN; stars found in this fraction of the exposures are "
        "kept (0.8 = 80%)"),

    # --- step 4: search (find_movers) --------------------------------------
    "method": Parameter("streak", "str", "streak (high-cadence images) or link (sparse "
                        "visits)"),
    "vmax": Parameter(150.0, "float", "arcsec/hr, fastest motion searched for"),
    "t_streak": Parameter(4.5, "float",
                          "sigma, streak method: threshold of a streak "
                          "pixel"),
    "t_peak": Parameter(6.0, "float",
                        "sigma, link method: threshold of a detection"),
    "known_objects": Parameter(True, "bool",
                               "query JPL for known objects in the field at the "
                               "given obs time"),
    "plots": Parameter(True, "bool", "write the PDF of stamps"),
    "save_maps": Parameter(False, "bool",
                           "also write the MAX/IMAX/SUM maps (streak)"),
    "search_extra": Parameter([], "words",
                              "more find_movers arguments, as written"),

    # --- what to run -------------------------------------------------------
    "steps": Parameter(list(STEPS), "words",
                       "steps to run, in order: " + ", ".join(STEPS)),
    "overwrite": Parameter(False, "bool",
                           "re-download images, re-run star finding and "
                           "overwrite previous run?"),
}

TRUE = {"yes", "true", "on", "1", "y", "t"}
FALSE = {"no", "false", "off", "0", "n", "f"}


class ParamError(ValueError):
    """A mistake in the params file."""


def parse_ints(text):
    """'1-48', '1, 2, 9', '2-216:4' -> list of ints (order kept, no
    repeats)."""
    values = []
    for item in re.split(r"[,\s]+", text.strip()):
        if not item:
            continue
        m = re.fullmatch(r"(\d+)(?:-(\d+)(?::(\d+))?)?", item)
        if not m:
            raise ParamError(f"cannot read {item!r} as a number or a range "
                             f"like 1-48 or 2-216:4")
        first = int(m.group(1))
        last = int(m.group(2)) if m.group(2) else first
        step = int(m.group(3)) if m.group(3) else 1
        if last < first or step < 1:
            raise ParamError(f"empty range {item!r}")
        values.extend(range(first, last + 1, step))
    return list(dict.fromkeys(values))


def convert(key, text, base_dir):
    """The value of one key, from its text in the params file."""
    kind = PARAMETERS[key].kind
    try:
        if kind == "int":
            return int(text)
        if kind == "float":
            return float(text)
        if kind == "bool":
            if text.lower() in TRUE:
                return True
            if text.lower() in FALSE:
                return False
            raise ParamError(f"expected yes or no, got {text!r}")
        if kind == "ints":
            return parse_ints(text)
        if kind == "words":
            return [w for w in re.split(r"[,\s]+", text) if w]
        if kind == "path":
            return resolve(text, base_dir)
        if kind == "template":
            if text.upper() in ("NONE", "AUTO"):
                return text.upper()
            return resolve(text, base_dir)
        return text
    except ValueError as err:
        raise ParamError(f"{key}: {err}") from None


def resolve(path, base_dir):
    """Absolute path, relative ones taken from base_dir."""
    path = os.path.expanduser(path)
    return os.path.normpath(os.path.join(base_dir, path))


def read_params(filename):
    """Dictionary of every parameter: the file's value, else the default.

    Raises ParamError for an unknown key, an unreadable value or a
    required key (default None) that is missing.
    """
    base_dir = os.path.dirname(os.path.abspath(filename))
    given = {}
    with open(filename) as f:
        for lineno, line in enumerate(f, 1):
            line = line.split("#", 1)[0].strip()
            if not line or (line.startswith("[") and line.endswith("]")):
                continue
            if "=" not in line:
                raise ParamError(f"{filename}:{lineno}: expected "
                                 f"'key = value', got {line!r}")
            key, text = (s.strip() for s in line.split("=", 1))
            key = key.lower()
            if key not in PARAMETERS:
                raise ParamError(f"{filename}:{lineno}: unknown key {key!r}")
            if key in given:
                raise ParamError(f"{filename}:{lineno}: {key} given twice")
            given[key] = convert(key, text, base_dir)

    params = {}
    for key, p in PARAMETERS.items():
        if key in given:
            params[key] = given[key]
        elif p.default is None:
            raise ParamError(f"{filename}: {key} is required ({p.help})")
        else:
            params[key] = p.default
    check(params)
    params["params_file"] = os.path.abspath(filename)
    return params


def check(params):
    """Consistency checks that do not need the file system."""
    params["filter"] = params["filter"].upper()
    if not re.fullmatch(r"r\d{16}", params["product_prefix"]):
        raise ParamError("product_prefix must be r + 16 digits, e.g. "
                         "r0108301002001001")
    bad = [d for d in params["detectors"] if not 1 <= d <= 18]
    if bad:
        raise ParamError(f"detectors must be 1-18, got {bad}")
    if params["psf"] == "NONE":
        raise ParamError("psf cannot be NONE (rst1pass needs a PSF)")
    if params["asdf2fits_mode"].upper() not in ("P", "S"):
        raise ParamError("asdf2fits_mode must be P or S")
    params["asdf2fits_mode"] = params["asdf2fits_mode"].upper()
    if params["method"] not in ("streak", "link"):
        raise ParamError("method must be streak or link")
    bad = [s for s in params["steps"] if s not in STEPS]
    if bad:
        raise ParamError(f"unknown steps {bad}; choose from {', '.join(STEPS)}")
    if not 0 < params["xym2bar_min_frac"] <= 1:
        raise ParamError("xym2bar_min_frac must be in (0, 1]")

