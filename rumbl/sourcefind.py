"""
Step 2: find the stars in every image with rst1pass.

Run in WFInn/XYM, several images at a time; writes <image>.xympqrds and
<image>.log.  The catalogs keep the raw detector positions: the GDC file is
noted in their header and applied in the align step.  Images that have a
catalog are skipped.
"""
import logging
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed

from . import calib, layout
from .build import ensure_tool

log = logging.getLogger(__name__)


def catalog_ok(path):
    """True if path is an rst1pass catalog with at least one star."""
    if not os.path.exists(path):
        return False
    with open(path) as f:
        return any(line.strip() and not line.startswith("#") for line in f)


def command(params, det, image):
    """The rst1pass command line for one image (run in XYM)."""
    psf = calib.psf_file(params, det)
    gdc = calib.gdc_file(params, det)
    cmd = [params["rst1pass"], f"HMIN={params['hmin']}",
           f"FMIN={params['fmin']:g}", f"PSF={psf}"]
    if gdc:
        cmd.append(f"GDC={gdc}")
    cmd.append("OUT=xympqrds")
    cmd += params["rst1pass_extra"]
    cmd.append(os.path.join("..", "DATA", os.path.basename(image)))
    return cmd


def images(params, det):
    """The images of this detector that are in DATA, and the names of
    those that are not."""
    data = layout.data_dir(params, det)
    present, missing = [], []
    for root in layout.exposure_names(params, det):
        path = os.path.join(data, layout.fits_name(params, root))
        (present if os.path.exists(path) else missing).append(
            path if os.path.exists(path) else root)
    return present, missing


def run_one(cmd, xym, image):
    """Run rst1pass on one image, with its output in <image>.log."""
    catalog = os.path.join(xym, layout.catalog_name(image))
    logfile = os.path.splitext(catalog)[0] + ".log"
    with open(logfile, "w") as fh:
        subprocess.run(cmd, cwd=xym, stdout=fh, stderr=subprocess.STDOUT)
    if not catalog_ok(catalog):
        raise RuntimeError(f"rst1pass made no stars for "
                           f"{os.path.basename(image)}, see {logfile}")
    return catalog


def check_files(params, det):
    """rst1pass (built if needed), and the PSF/GDC files (downloaded if
    AUTO and missing)."""
    ensure_tool(params, "rst1pass")
    calib.ensure(params, [det])


def run(params, detectors, dry_run=False):
    """rst1pass on the images that have no catalog yet."""
    for det in detectors:
        xym = layout.xym_dir(params, det)
        present, missing = images(params, det)
        todo = [im for im in present
                if params["overwrite"]
                or not catalog_ok(os.path.join(xym, layout.catalog_name(im)))]
        log.info(f"sourcefind WFI{det:02d}: {len(present)} images, "
                 f"{len(present) - len(todo)} already have a catalog, "
                 f"{len(todo)} to run"
                 + (f"; {len(missing)} not in DATA" if missing else ""))
        if not todo:
            continue
        if dry_run:
            log.info("  e.g. (in " + xym + "):\n    "
                     + " ".join(command(params, det, todo[0])))
            continue
        check_files(params, det)
        os.makedirs(xym, exist_ok=True)
        failed = []
        with ThreadPoolExecutor(params["sourcefind_workers"]) as pool:
            futures = {pool.submit(run_one, command(params, det, im), xym, im):
                       im for im in todo}
            for i, fut in enumerate(as_completed(futures), 1):
                try:
                    fut.result()
                except RuntimeError as err:
                    failed.append(futures[fut])
                    log.warning(f"sourcefind: {err}")
                if i % 10 == 0 or i == len(todo):
                    log.info(f"  WFI{det:02d}: {i}/{len(todo)} done")
        if failed:
            log.warning(f"sourcefind WFI{det:02d}: {len(failed)} images "
                        f"failed (their .log files say why)")
