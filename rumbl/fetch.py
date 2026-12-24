"""
Step 1: download the _cal.asdf files from MAST and convert them to FITS.

The data are public: no token is needed.  asdf2fits mode P writes real*4
_cal.fits, S writes int*2 _ci2.fits; both with saturated pixels = 10001 and
missing ones = -100, which find_movers masks.  The .asdf is then deleted, or
moved to DATA/ASDF (keep_asdf).  The PSF and GDC files are downloaded too
(calib.py).

Images that are already there are skipped.  Failures are reported and listed
in DATA/fetch_failed.txt; the other images go on.
"""
import logging
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed

from . import calib, layout
from .build import ensure_tool

log = logging.getLogger(__name__)

MAST_URL = ("https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product"
            "?product_name={}")
TIMEOUT = 60              # s, per HTTP request (not for the whole download)
CONVERT_TIMEOUT = 900     # s, one asdf2fits run


def mast_url(name):
    """The download URL MAST redirects to for one product."""
    import requests
    resp = requests.get(MAST_URL.format(name), allow_redirects=False,
                        timeout=TIMEOUT)
    if "Location" not in resp.headers:
        raise RuntimeError(f"MAST has no download for {name} "
                           f"(HTTP {resp.status_code}): {resp.text[:200]}")
    return resp.headers["Location"]


def download(name, out):
    """Download product name to the file out (via out.part)."""
    import requests
    tmp = out + ".part"
    with requests.get(mast_url(name), stream=True, timeout=TIMEOUT) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    os.replace(tmp, out)


def fits_is_complete(path, mode):
    """True if path is there and at least as big as a full image."""
    nbytes = layout.FITS_FORMATS[mode][1] * layout.NPIX ** 2
    return os.path.exists(path) and os.path.getsize(path) >= nbytes


def convert(asdf, fits, params):
    """Run asdf2fits on asdf; the result is renamed to fits.

    asdf2fits writes into the current directory and exits 0 even when it
    fails, so it is run in a scratch directory and its output is checked
    before it is moved into place (an interrupted run leaves nothing).
    """
    mode = params["asdf2fits_mode"]
    expected = layout.fits_name(params, os.path.basename(asdf)[:-len(
        "_cal.asdf")])
    with tempfile.TemporaryDirectory(dir=os.path.dirname(asdf),
                                     prefix=".convert_") as tmp:
        # a short relative path: asdf2fits keeps file names in 80- and
        # 200-character strings
        res = subprocess.run(
            [params["asdf2fits"], mode, "DEF",
             os.path.join("..", os.path.basename(asdf))],
            cwd=tmp, capture_output=True, text=True, errors="replace",
            timeout=CONVERT_TIMEOUT)
        out = os.path.join(tmp, expected)
        if res.returncode != 0 or not fits_is_complete(out, mode):
            raise RuntimeError(f"asdf2fits failed on {os.path.basename(asdf)}"
                               f" (asdf kept): "
                               f"{(res.stdout + res.stderr)[-300:]}")
        os.replace(out, fits)


def fetch_one(root, params, det):
    """Make the FITS image of one exposure; returns 'skipped' or 'done'."""
    data = layout.data_dir(params, det)
    fits = os.path.join(data, layout.fits_name(params, root))
    if fits_is_complete(fits, params["asdf2fits_mode"]) \
            and not params["overwrite"]:
        return "skipped"
    name = layout.asdf_name(root)
    kept = os.path.join(data, "ASDF", name)
    asdf = os.path.join(data, name)
    if os.path.exists(kept):                  # from an earlier keep_asdf run
        asdf = kept
    elif not os.path.exists(asdf):
        download(name, asdf)
    convert(asdf, fits, params)
    if params["keep_asdf"]:
        if asdf != kept:
            os.makedirs(os.path.dirname(kept), exist_ok=True)
            os.replace(asdf, kept)
    else:
        os.remove(asdf)
    return "done"


def check_tools(params):
    """Build asdf2fits if it is missing."""
    ensure_tool(params, "asdf2fits")
    try:
        import requests  # noqa: F401
    except ImportError:
        raise SystemExit("the fetch step needs the requests package")


def run(params, detectors, dry_run=False):
    """Fetch every exposure of every detector (one pool of workers for
    all of them)."""
    jobs = [(root, det) for det in detectors
            for root in layout.exposure_names(params, det)]
    log.info(f"fetch: {len(jobs)} images ({len(detectors)} detectors x "
             f"{len(jobs) // max(len(detectors), 1)} exposures), "
             f"asdf2fits {params['asdf2fits_mode']} DEF")
    if params["asdf2fits_mode"] == "S":
        log.warning("fetch: asdf2fits_mode = S (int*2) is too coarse for "
                    "faint movers on long exposures; P is recommended")
    if dry_run:
        for line in calib.describe(params, detectors):
            log.info(line)
        for det in detectors:
            roots = layout.exposure_names(params, det)
            have = sum(fits_is_complete(os.path.join(
                layout.data_dir(params, det), layout.fits_name(params, r)),
                params["asdf2fits_mode"]) for r in roots)
            todo = len(roots) if params["overwrite"] else len(roots) - have
            log.info(f"  WFI{det:02d}: {have} of {len(roots)} images already "
                     f"in {layout.data_dir(params, det)}, {todo} to fetch")
        return
    check_tools(params)
    log.info("fetch: PSF and GDC files")
    calib.ensure(params, detectors, check_remote=True)
    for det in detectors:
        os.makedirs(layout.data_dir(params, det), exist_ok=True)

    try:
        from tqdm import tqdm
    except ImportError:
        tqdm = None
    counts = {"done": 0, "skipped": 0}
    failed = []
    with ThreadPoolExecutor(max_workers=params["fetch_workers"]) as pool:
        futures = {pool.submit(fetch_one, root, params, det): (root, det)
                   for root, det in jobs}
        bar = tqdm(total=len(jobs), desc="fetch", unit="img") if tqdm \
            else None
        for fut in as_completed(futures):
            root, det = futures[fut]
            try:
                counts[fut.result()] += 1
            except Exception as err:          # report, keep going
                failed.append((root, det, repr(err)))
                log.warning(f"fetch: {root}: {err}")
            if bar:
                bar.update()
        if bar:
            bar.close()

    log.info(f"fetch: {counts['done']} converted, {counts['skipped']} "
             f"already there, {len(failed)} failed")
    for det in detectors:
        report = os.path.join(layout.data_dir(params, det),
                              "fetch_failed.txt")
        mine = [f for f in failed if f[1] == det]
        if mine:
            with open(report, "w") as fh:
                for root, _, err in mine:
                    fh.write(f"{root}  {err}\n")
            log.warning(f"fetch: WFI{det:02d}: {len(mine)} failed, see "
                        f"{report}")
        elif os.path.exists(report):
            os.remove(report)
        # leftovers of an interrupted run
        for name in os.listdir(layout.data_dir(params, det)):
            if name.endswith(".part") or name.startswith(".convert_"):
                path = os.path.join(layout.data_dir(params, det), name)
                if os.path.isdir(path):
                    shutil.rmtree(path, ignore_errors=True)
                else:
                    os.remove(path)
