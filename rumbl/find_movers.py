#!/usr/bin/env python
"""
Search registered exposures for moving objects by difference imaging.

Star catalogs cannot be used: an object that moves never enters MATCHUP,
and a main-belt asteroid is trailed in a single exposure.  So this works on
the pixels:

  1. register   resample every image onto the reference frame with its
                MAT.nnn fit (and distortion file)
  2. model      per-pixel median of the exposures and scatter (MAD) about it;
                hot/cold detector pixels (often RTS) far from it in half the
                exposures are masked and the model is made again (needed
                with dithers: the median no longer removes them)
  then, with --method streak (default; long continuous sequences):
  S3. maps      significance map of every exposure, and their per-pixel
                maximum: a mover is a line in it
  S4. streaks   pieces of the max map that lie on a line in time order
  S5. measure   measure every exposure along each line, and refit the line
  S6. confirm   stack along the line.  Kept if the stack reaches SNR_MIN,
                shows in MIN_BIN_FRAC of the time bins, moves DET_SPAN_MIN
                pix on the detector (a detector defect does not), and is
                MOTION_GAIN times stronger than without the motion (a star
                residual is not), and is not fixed to the detector: its
                detections do not sit on one raw pixel, nor repeat on raw
                pixels where the line says they should move (DETFIX_*)
  or with --method link (short bursts of exposures in several visits):
  ("visits" are time groups, from the exposure times, see time_groups)
  3. detect     blobs above T_PEAK in every difference image; drop the
                single-pixel ones (cosmic-ray residuals, RTS: SPIKE_R)
  4. clean      drop those at the same place in another visit
  5. tracklets  join those on a straight line within a visit
  6. tracks     join tracklets of different visits with the same motion,
                and keep those that pass the checks of S6 (confirm_link_tracks)
  and last:
  7. identify   match with the known objects JPL has in the field

Usually run by "rumbl params.in --steps search".  By itself, in WFInn/XYM:
    python -m rumbl.find_movers --input-list IN.xym2mat.2

Outputs, in a new directory <out>_YYYYMMDD_HHMMSS:
    <out>_tracks.txt       one row per candidate: position, rates, quality,
                           known object ("-" none, "?" not checked)
    <out>_detections.txt   the measurements of every candidate, by exposure
    <out>_streaks.txt      stack S/N and checks of S6 (streak)
    <out>_known.txt        JPL's known objects in and around the field
    <out>_maxmap.png       the max map with the tracks as arrows (streak);
                           _maxmap_labeled.png has the JPL names
    <out>.pdf              stamps of every candidate in every exposure
    <out>.reg              DS9 regions, in reference-frame pixels
    <out>_tracklets.txt, <out>_all_detections.txt   steps 5 and 3 (link)
    <out>_maps.fits        MAX, IMAX, SUM maps (--save-maps)
    <out>_state.pkl.gz     what "rumbl --match-known" needs
All of it is written before JPL is asked; the names are added after that.

Positions are 1-based pixels of the reference frame, rates arcsec/hr.
"minst" is -2.5 log10 of the flux above the detection threshold, so it is
somewhat fainter than an rst1pass magnitude.

Images without a DQ extension (asdf2fits) are masked where they hold its
values for missing (-100) and saturated (10001) pixels.
"""
import argparse
import glob
import gzip
import itertools
import math
import os
import pickle
import re
import warnings
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from astropy.coordinates import get_body_barycentric_posvel
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy import ndimage
from scipy.spatial import cKDTree

from . import roman_gdc
from .xymio import read_gdc_files, read_input_list

# asdf2fits writes dates and times without quotes; astropy reads them
# correctly but warns about every card
warnings.filterwarnings("ignore", category=fits.verify.VerifyWarning)

try:
    import smplotlib  # noqa: F401
except ImportError:
    pass

try:
    import requests
except ImportError:
    requests = None

try:
    from tqdm import tqdm
except ImportError:
    def tqdm(iterable, **kwargs):   # no progress bars without tqdm
        return iterable

OK_BITS = 4               # JUMP_DET; pixels with any other DQ bit are masked
CI2_BAD = -99.5           # images without DQ (asdf2fits ci2): NaN -> -100
CI2_SAT = 10000.5         # and saturated -> 10001 (10000.94 after BSCALE)
STRIP = 256               # rows the median is computed for at a time
MIN_VALID = 0.6           # fraction of the exposures a pixel must be good in
SMOOTH = 1.0              # pix; sigma of the detection kernel
T_LOW = 3.0               # footprint threshold (sigma of the smoothed map)
T_PEAK = 6.0              # a detection's peak must be above this
NPIX_MIN = 4              # and its footprint at least this many pixels
EDGE = 8                  # pix; detections closer to the frame edge are cut
R_STAT = 1.5              # pix; same place in another visit (time group)
#                           = stationary
R_RAW = 0.7               # pix; same detector pixel after a dither of
RAW_SHIFT = 1.5           # pix or more = fixed to the detector
N_RAW = 2                 # exposures it must repeat in to be dropped
VMAX = 150.0              # arcsec/hr; fastest motion searched for
TOL = 1.5                 # pix; detection to fitted line, within a visit
TOL_TRAIL = 0.25          # extra tolerance along the motion, x trail length
TOL_TRACK = 3.0           # pix; detection to line over the whole sequence
#                           (looser: the motion is not exactly linear)
V_TOL = 2.0               # tracklet velocities agree within V_TOL*TOL/span
MIN_TRACKLET = 3          # detections in a tracklet
MIN_DET = 6               # detections in a track
MIN_VISITS = 2            # visits (time groups) in a track
GROUP_GAP = 3.0           # a new time group ("visit") starts after a gap of
#                           this many times the spacing within a burst,
GROUP_HOURS = 1.0         # and longer groups are cut into equal parts
MOVING = 2.0              # pix a tracklet must move in its visit to be
#                           listed as "moving" when it is in no track
SPIKE_R = 0.5             # link: a detection whose brightest raw pixel has
#                           less than this times its own excess in its 8
#                           neighbors together is a single-pixel event
#                           (cosmic-ray residual, RTS); stars have 1.3-2
JPL_URL = "https://ssd-api.jpl.nasa.gov/sb_ident.api"
JPL_TIMEOUT = 180         # s; the answer takes about two minutes
JPL_VMAG = 26.0           # faintest known object asked for
MATCH_SEP = 10.0          # arcsec; track to known object
MATCH_RATE = 15.0         # arcsec/hr; loose, a 3-detection tracklet has a
#                           poor rate and the position decides anyway
STAMP = 20                # pix; half size of the stamps in the PDF
STAMP_RANGE = (-3, 12)    # gray scale of the stamps, in sigma
MAX_COLUMNS = 12          # stamps per row in the PDF (longer time groups
#                           wrap)
MAXMAP_DPI = 400          # resolution of the _maxmap.png overview
ARROW_MAX = 5.0           # arrowhead size (mutation_scale) on the max map
ARROW_MIN = 1.0           # ... smallest, for the shortest tracks
ARROW_PIX = 14.0          # track length (pix) per unit of arrowhead size

# streak search (--method streak, the default)
STREAK_T = 4.5            # sigma; pixels of the max map that can be a streak
STREAK_DILATE = 5         # pix; joins the per-exposure pieces of one trail
STREAK_MIN_EXP = 4        # exposures a piece of a streak must span
STREAK_MIN_SPAN = 8.0     # pix a piece must move over its exposures,
STREAK_SPAN_RMS = 4.0     # and at least this many times its rms about a line
STREAK_TOL = 3.0          # pix; a point on the line
STREAK_JOIN_R = 50.0      # pix; pieces this close to each other's line are
STREAK_JOIN_FRAC = 0.9    # joined if this fraction of their points then fit
BLOB_CHAIN = 4            # blobs (exposures 1-2 apart) that start a line
#                           through the max-map blobs (dotted, faint streaks)
SEARCH_R = (8.0, 5.0)     # pix; re-measurement radii before the final TOL
T_MEAS = 3.5              # sigma; peak of a re-measured exposure
STACK_HALF = 12           # pix; half size of the shifted stacks
NBIN = 6                  # time bins of the shifted-stack check
BIN_SNR = 3.0             # a bin counts if its shifted stack peaks above this
MIN_BIN_FRAC = 0.6        # and a track needs this fraction of good bins
SNR_MIN = 7.0             # peak of the whole-sequence shifted stack
DET_SPAN_MIN = 3.0        # pix a track must move on the detector itself
MOTION_GAIN = 2.0         # the stack along the track must peak this many
#                           times higher than one at its fixed mid position
#                           (a stationary residual stacks as well in place)
DETFIX_GAIN = 1.0         # fixed to the detector: the detections scatter
#                           less about one raw pixel than this many times
#                           their scatter about the line on the sky
DETFIX_NEAR = 3           # exposures apart that are compared for repeats:
DETFIX_R = 0.7            # pix; a detection repeats if it is this close to
DETFIX_SHIFT = 2.0        # another in raw pixels where the line predicts
#                           this much or more (motion + dither) between them
DETFIX_FRAC = 0.35        # a track with this fraction of repeats is dropped

# detector defects (hot, cold and RTS pixels: asdf2fits images have no DQ,
# and once the exposures are dithered the median no longer removes them)
DEFECT_T = 5.0            # sigma; a raw pixel this far from the median sky
DEFECT_FRAC = 0.5         # in this fraction of the exposures is masked
DEFECT_NEXP = 40          # exposures (spread over the sequence) looked at
DEFECT_MIN = 5            # a pixel needs this many of them on the frame


def linear_fit(x, y, u, v):
    """Coefficients (a, b, c) of u = a*x + b*y + c, and the same for v."""
    design = np.column_stack([x, y, np.ones(len(x))])
    cu = np.linalg.lstsq(design, u, rcond=None)[0]
    cv = np.linalg.lstsq(design, v, rcond=None)[0]
    return cu, cv


def apply_fit(coeffs, x, y):
    """Apply a "to_raw" or "to_ref" transformation of read_exposures().

    coeffs is the linear fit (cu, cv), followed by the distortion solution
    and "to_raw" or "to_ref" if the exposure has one.  The linear fit is
    between the reference frame and the distortion-corrected frame of the
    exposure then, so "to_raw" ends with the inverse correction and
    "to_ref" starts with the forward one.
    """
    cu, cv = coeffs[:2]
    gdc, sense = coeffs[2:] if len(coeffs) > 2 else (None, None)
    if sense == "to_ref":
        x, y = gdc.forward(x, y)
    u, v = cu[0] * x + cu[1] * y + cu[2], cv[0] * x + cv[1] * y + cv[2]
    if sense == "to_raw":
        u, v = gdc.reverse(u, v)
    return u, v


def exposure_root(name):
    """r0105402002001002004_0001_wfi08_f146_ci2_cut.xympqrds ->
    r0105402002001002004_0001_wfi08 (visit, exposure, detector)."""
    return "_".join(os.path.basename(name).split("_")[:3])


def find_image(starlist, data_dir):
    """Path of the FITS image a star list was made from, in data_dir or
    below it: <starlist name>.fits, else the one .fits of the same
    exposure (whatever its suffix: _cal, _ci2, _ci2_cut, ...)."""
    name = os.path.basename(starlist).rsplit(".", 1)[0] + ".fits"
    for pattern in (name, exposure_root(starlist) + "_*.fits"):
        found = sorted(glob.glob(os.path.join(data_dir, pattern)))
        if not found:
            found = sorted(glob.glob(os.path.join(data_dir, "**", pattern),
                                     recursive=True))
        if len(found) == 1 or (found and pattern == name):
            return found[0]
        if found:
            raise SystemExit(
                f"{len(found)} images of {exposure_root(starlist)} in "
                f"{data_dir}, cannot tell which one {starlist} is from:\n  "
                + "\n  ".join(found))
    raise SystemExit(f"no image for {starlist} in {data_dir} or below it "
                     f"(looked for {name} and "
                     f"{exposure_root(starlist)}_*.fits)")


def header_text(header, *keys):
    """The first of keys that is in the header, as a plain string (ci2
    headers can have unquoted text cards)."""
    for key in keys:
        try:
            value = header[key]
        except KeyError:
            continue
        except Exception:      # unparsable card: take its raw text
            value = header.cards[key].image[10:].split("/")[0]
        return str(value).strip().strip("'").strip()
    raise KeyError(f"none of {', '.join(keys)} in the header")


def exposure_time_info(image):
    """Mid-exposure MJD (UTC) and exposure time from the primary header
    (_cal.fits: BEG_DATE/BEG_TIME/..., ci2: DATE_BEG/TIME_BEG/...)."""
    header = fits.getheader(image, 0)
    beg = Time(f"{header_text(header, 'BEG_DATE', 'DATE_BEG')}T"
               f"{header_text(header, 'BEG_TIME', 'TIME_BEG')}", scale="utc")
    end = Time(f"{header_text(header, 'END_DATE', 'DATE_END')}T"
               f"{header_text(header, 'END_TIME', 'TIME_END')}", scale="utc")
    exptime = float(header_text(header, "EXPTIME", "EXP_TIME"))
    return 0.5 * (beg.mjd + end.mjd), exptime


def image_hdu(hdul):
    """The SCI extension if there is one, else the first HDU with data."""
    if "SCI" in hdul:
        return hdul["SCI"]
    for hdu in hdul:
        if hdu.data is not None and hdu.data.ndim == 2:
            return hdu
    raise SystemExit(f"no 2-d image in {hdul.filename()}")


def read_image(path, use_dq=True):
    """Image (float32) with NaN on bad pixels: DQ bits other than OK_BITS
    if there is a DQ extension (not applied with use_dq=False), else the
    ci2 NaN/saturated values."""
    with fits.open(path) as hdul:
        image = image_hdu(hdul).data.astype(np.float32)
        if "DQ" in hdul:
            if use_dq:
                image[(hdul["DQ"].data | OK_BITS) != OK_BITS] = np.nan
        else:
            image[(image <= CI2_BAD) | (image >= CI2_SAT)] = np.nan
    return image


def image_wcs(path):
    """WCS of the image HDU (SCI or primary)."""
    with fits.open(path) as hdul:
        return WCS(image_hdu(hdul).header)


def read_exposures(input_list, mat_dir, data_dir):
    """Image, visit, time and transformations of every exposure.

    The transformations are for apply_fit(): "to_raw" takes reference
    positions to that exposure's pixels, "to_ref" the other way.  They are
    linear fits to the MAT.nnn file (columns 1-2 the reference position,
    3-4 the position xym2mat used for the exposure), plus the distortion
    file of the exposure if the input list has one ("s").
    """
    gdc_files = read_gdc_files(input_list)
    exposures = []
    for num, starlist in sorted(read_input_list(input_list).items()):
        if num == 0:      # the reference list
            continue
        mat = np.loadtxt(os.path.join(mat_dir, f"MAT.{num:03d}"),
                         usecols=(0, 1, 2, 3))
        image = find_image(starlist, data_dir)
        mjd, exptime = exposure_time_info(image)
        to_raw = linear_fit(mat[:, 0], mat[:, 1], mat[:, 2], mat[:, 3])
        to_ref = linear_fit(mat[:, 2], mat[:, 3], mat[:, 0], mat[:, 1])
        if gdc_files.get(num):
            gdc = roman_gdc.load(gdc_files[num])
            to_raw += (gdc, "to_raw")
            to_ref += (gdc, "to_ref")
        exposures.append({
            "num": num, "image": image, "mjd": mjd, "exptime": exptime,
            # r0105402002001002004_0001_wfi08_... -> r0105402002001002004
            "visit": os.path.basename(image).split("_")[0],
            "gdc": gdc_files.get(num),
            "to_raw": to_raw, "to_ref": to_ref})
    if not exposures:
        raise SystemExit(f"no exposures in {input_list}")
    groups = time_groups(np.array([e["mjd"] for e in exposures]))
    for e, g in zip(exposures, groups):
        e["ivisit"] = int(g)          # the time group (see time_groups)
        e["t"] = (e["mjd"] - exposures[0]["mjd"]) * 86400.0     # seconds
    return exposures


def time_groups(mjd, gap=GROUP_GAP, hours=GROUP_HOURS):
    """Time group (0, 1, ... in time order) of every exposure: what the
    search calls a "visit".  The file names are not used: a sequence can
    have one exposure per visit.  A group ends at a gap longer than gap
    times the typical spacing (the 25th percentile, the spacing within a
    burst), and a group longer than hours is cut into equal parts."""
    mjd = np.asarray(mjd, float)
    order = np.argsort(mjd, kind="stable")
    t = mjd[order] * 24.0
    groups = np.zeros(len(t), int)
    if len(t) < 2:
        return groups
    dt = np.diff(t)
    spacing = np.percentile(dt, 25)
    breaks = np.where(dt > gap * spacing)[0] + 1 if spacing > 0 else []
    g = 0
    for run in np.split(np.arange(len(t)), breaks):
        parts = min(len(run), max(1, math.ceil((t[run[-1]] - t[run[0]])
                                               / hours - 1e-9)))
        for part in np.array_split(run, parts):
            groups[part] = g
            g += 1
    out = np.empty(len(t), int)
    out[order] = groups
    return out


def register(exposures):
    """Resample every exposure onto the reference frame.

    Returns the cube (exposure, y, x) with each exposure's median level
    taken out, NaN where there is no good pixel.
    """
    shape = read_image(exposures[0]["image"]).shape
    yref, xref = np.mgrid[1:shape[0] + 1, 1:shape[1] + 1].astype(np.float32)
    cube = np.empty((len(exposures),) + shape, np.float32)
    for i, e in enumerate(tqdm(exposures, desc="registering", unit="image")):
        image = read_image(e["image"])
        xraw, yraw = apply_fit(e["to_raw"], xref, yref)
        cube[i] = ndimage.map_coordinates(image, [yraw - 1, xraw - 1], order=1,
                                          mode="constant", cval=np.nan)
        cube[i] -= np.nanmedian(cube[i][::4, ::4])
    return cube


def median_and_scatter(cube):
    """Per-pixel median and 1.4826*MAD of the cube, NaNs left out."""
    nexp = cube.shape[0]
    med = np.full(cube.shape[1:], np.nan, np.float32)
    sig = np.full(cube.shape[1:], np.nan, np.float32)

    def nan_median(values):
        # NaNs sort to the end, so the median is in the middle of the
        # first n values of each pixel
        values = np.sort(values, axis=0)
        n = np.isfinite(values).sum(axis=0)
        lo = np.take_along_axis(values, np.maximum(n - 1, 0)[None] // 2, 0)[0]
        hi = np.take_along_axis(values, np.minimum(n // 2, nexp - 1)[None],
                                0)[0]
        return np.where(n >= MIN_VALID * nexp, 0.5 * (lo + hi), np.nan)

    for y0 in tqdm(range(0, cube.shape[1], STRIP), desc="median", unit="strip"):
        strip = cube[:, y0:y0 + STRIP]
        med[y0:y0 + STRIP] = nan_median(strip)
        sig[y0:y0 + STRIP] = 1.4826 * nan_median(
            np.abs(strip - med[y0:y0 + STRIP]))
    # a pixel's scatter is measured from few values: do not trust very
    # small ones
    return med, np.maximum(sig, 0.5 * np.nanmedian(sig))


def detector_defects(cube, med, sig, exposures):
    """Raw pixels (bool image) that are hot or cold: their difference from
    the median sky is beyond DEFECT_T sigma, with the same sign, in
    DEFECT_FRAC of the exposures.  The differences are taken in the
    reference frame (stars cancel) and mapped back to the detector.

    With dithers the median does not remove a defect, which then turns up
    in every difference image at a place that follows the dither (and the
    drift of the pointing).  Without dithers the median removes it and this
    finds nothing; a moving object is not on one pixel long enough."""
    nexp = len(exposures)
    use = np.unique(np.linspace(0, nexp - 1, min(nexp, DEFECT_NEXP))
                    .round().astype(int))
    shape = med.shape
    yraw, xraw = np.mgrid[1:shape[0] + 1, 1:shape[1] + 1].astype(np.float32)
    nvalid = np.zeros(shape, np.int16)
    hot = np.zeros(shape, np.int16)
    cold = np.zeros(shape, np.int16)
    for i in tqdm(use, desc="defects", unit="image"):
        xref, yref = apply_fit(exposures[i]["to_ref"], xraw, yraw)
        z = ndimage.map_coordinates((cube[i] - med) / sig,
                                    [yref - 1, xref - 1], order=1,
                                    mode="constant", cval=np.nan)
        nvalid += np.isfinite(z)
        hot += z > DEFECT_T
        cold += z < -DEFECT_T
    enough = nvalid >= max(DEFECT_MIN, 1)
    return enough & ((hot >= DEFECT_FRAC * nvalid)
                     | (cold >= DEFECT_FRAC * nvalid))


def mask_defects(cube, bad, exposures):
    """NaN in the cube wherever the registration used a bad raw pixel
    (the 3x3 reference pixels around where it lands)."""
    ybad, xbad = np.nonzero(bad)
    xbad, ybad = xbad + 1.0, ybad + 1.0                 # 1-based
    _, ny, nx = cube.shape
    for i, e in enumerate(exposures):
        xref, yref = apply_fit(e["to_ref"], xbad, ybad)
        ix0 = np.round(np.asarray(xref)).astype(int) - 1
        iy0 = np.round(np.asarray(yref)).astype(int) - 1
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                ix, iy = ix0 + dx, iy0 + dy
                on = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
                cube[i][iy[on], ix[on]] = np.nan


def registered_model(exposures, defects=True):
    """register(), median_and_scatter() and, with defects, the detector
    defects masked and the median and scatter made again without them.
    Returns cube, med, sig and the defect image (None without defects)."""
    cube = register(exposures)
    med, sig = median_and_scatter(cube)
    if not defects:
        return cube, med, sig, None
    bad = detector_defects(cube, med, sig, exposures)
    nbad = int(bad.sum())
    print(f"{nbad} detector defects (hot, cold or RTS pixels) masked")
    if nbad:
        mask_defects(cube, bad, exposures)
        med, sig = median_and_scatter(cube)
    return cube, med, sig, bad


def significance(diff, sig):
    """Smoothed difference image in units of its own scatter."""
    bad = ~np.isfinite(diff) | ~np.isfinite(sig)
    num = ndimage.gaussian_filter(np.where(bad, 0.0, diff), SMOOTH)
    # variance of a Gaussian-weighted sum: the weights squared are a
    # Gaussian of sigma/sqrt(2) with total 1/(4 pi sigma^2)
    var = ndimage.gaussian_filter(np.where(bad, np.nanmedian(sig), sig) ** 2,
                                  SMOOTH / np.sqrt(2))
    snr = num / np.sqrt(var / (4 * np.pi * SMOOTH ** 2))
    snr[bad] = 0.0
    # neighboring pixels are correlated after the resampling, so put the
    # map on the scale of its own robust scatter
    sample = snr[::7, ::7]
    sample = sample[sample != 0]
    snr /= 1.4826 * np.median(np.abs(sample - np.median(sample)))
    return snr


def detect(diff, sig, t_peak):
    """Detections in one difference image.

    Returns rows of [x, y, flux, peak, npix, length, angle]: centroid in
    reference pixels, flux inside the footprint, peak significance, trail
    length (pix) and its position angle (deg, from +x towards +y) from the
    second moments.
    """
    snr = significance(diff, sig)
    labels, nlab = ndimage.label(snr > T_LOW, structure=np.ones((3, 3)))
    index = np.arange(1, nlab + 1)
    peak = ndimage.maximum(snr, labels, index)
    npix = np.bincount(labels.ravel(), minlength=nlab + 1)[1:]
    slices = ndimage.find_objects(labels)
    ny, nx = diff.shape
    rows = []
    for k in np.where((peak >= t_peak) & (npix >= NPIX_MIN))[0]:
        sl = slices[k]
        inside = labels[sl] == k + 1
        weight = np.where(inside, np.nan_to_num(diff[sl]), 0.0)
        flux = weight.sum()
        weight = np.clip(weight, 0, None)
        if weight.sum() <= 0:
            continue
        yy, xx = np.mgrid[sl[0].start:sl[0].stop, sl[1].start:sl[1].stop]
        x = (weight * xx).sum() / weight.sum()
        y = (weight * yy).sum() / weight.sum()
        if not (EDGE <= x < nx - EDGE and EDGE <= y < ny - EDGE):
            continue
        mxx = (weight * (xx - x) ** 2).sum() / weight.sum()
        myy = (weight * (yy - y) ** 2).sum() / weight.sum()
        mxy = (weight * (xx - x) * (yy - y)).sum() / weight.sum()
        half = np.hypot(0.5 * (mxx - myy), mxy)
        # a uniform trail of length L adds L^2/12 to the variance along it
        length = np.sqrt(12 * 2 * half)
        angle = 0.5 * np.degrees(np.arctan2(2 * mxy, mxx - myy))
        rows.append([x + 1, y + 1, flux, peak[k], npix[k], length, angle])
    return np.array(rows).reshape(-1, 7)


def detect_all(cube, med, sig, exposures, t_peak):
    """Detections of every exposure, as a dict of arrays."""
    rows = []
    for i, e in enumerate(tqdm(exposures, desc="detecting", unit="image")):
        found = detect(cube[i] - med, sig, t_peak)
        rows.append(np.column_stack([np.full(len(found), i), found]))
    rows = np.vstack(rows)
    det = {name: rows[:, k] for k, name in enumerate(
        ["iexp", "x", "y", "flux", "peak", "npix", "length", "angle"])}
    det["iexp"] = det["iexp"].astype(int)
    det["t"] = np.array([e["t"] for e in exposures])[det["iexp"]]
    det["ivisit"] = np.array([e["ivisit"] for e in exposures])[det["iexp"]]
    return det


def spike_ratio(image, x, y, search=2):
    """(Sum of the 8 neighbors) / (the pixel) of the brightest raw pixel
    within search of the 1-based raw (x, y), both above the local
    background (median of 9x9).  NaN where it cannot be measured."""
    ny, nx = image.shape
    ix, iy = int(round(x)) - 1, int(round(y)) - 1
    if not (search + 4 <= ix < nx - search - 4
            and search + 4 <= iy < ny - search - 4):
        return np.nan
    box = image[iy - search:iy + search + 1, ix - search:ix + search + 1]
    if not np.isfinite(box).all():
        return np.nan
    j = np.unravel_index(np.argmax(box), box.shape)
    cy, cx = iy - search + j[0], ix - search + j[1]
    core = image[cy - 1:cy + 2, cx - 1:cx + 2]
    if not np.isfinite(core).all():
        return np.nan
    core = core - np.nanmedian(image[cy - 4:cy + 5, cx - 4:cx + 5])
    peak = core[1, 1]
    return (core.sum() - peak) / peak if peak > 0 else np.nan


def drop_spikes(det, exposures):
    """Link method: remove the detections that are one raw pixel (no light
    in its neighbors, see SPIKE_R).  Measured on the raw images, where a
    star always spreads into its neighbors; the registered images spread a
    single pixel over up to four."""
    spike = np.zeros(len(det["x"]), bool)
    for i, e in enumerate(tqdm(exposures, desc="spikes", unit="image")):
        idx = np.where(det["iexp"] == i)[0]
        if not len(idx):
            continue
        image = read_image(e["image"])
        xr, yr = apply_fit(e["to_raw"], det["x"][idx], det["y"][idx])
        ratio = np.array([spike_ratio(image, a, b)
                          for a, b in zip(np.ravel(xr), np.ravel(yr))])
        spike[idx] = ratio < SPIKE_R           # NaN: kept
    print(f"{spike.sum()} of {len(spike)} detections are single-pixel "
          f"events (cosmic-ray residuals, RTS pixels), dropped")
    return {k: v[~spike] for k, v in det.items()}


def confirm_link_tracks(tracks, det, cube, med, sig, exposures):
    """Link method: the checks of the streak method (S6) on every track.
    Its line is stacked in the significance maps of all the exposures it
    is on the frame in; kept if the stack reaches SNR_MIN, shows in
    MIN_BIN_FRAC of the time bins, moves DET_SPAN_MIN on the detector,
    stacks MOTION_GAIN times better than in place, and is not fixed to
    the detector (detector_fixed).  Chance lines through unrelated
    detections do not build up in the stack."""
    if not tracks:
        return tracks
    t_h = np.array([e["t"] for e in exposures]) / 3600.0
    lines = []
    for track in tracks:
        position, time, velocity = track["fit"][:3]
        lines.append((time / 3600.0, position[0], position[1],
                      velocity[0] * 3600.0, velocity[1] * 3600.0))
    _, ny, nx = cube.shape
    stamps = [[] for _ in tracks]           # (iexp, moving, static)
    for i in tqdm(range(len(exposures)), desc="confirming", unit="image"):
        smap = significance(cube[i] - med, sig)
        for k, line in enumerate(lines):
            px, py = line_at(line, t_h[i])[0]
            if EDGE < px < nx - EDGE and EDGE < py < ny - EDGE:
                stamps[k].append((i, stamp_at(smap, px, py, STACK_HALF),
                                  stamp_at(smap, line[1], line[2],
                                           STACK_HALF)))
    kept, rejected = [], {}
    for track, line, stamp_list in zip(tracks, lines, stamps):
        members = track["members"]
        p = np.column_stack([det["t"][members] / 3600.0, det["x"][members],
                             det["y"][members], det["peak"][members],
                             det["iexp"][members]])
        why = None
        if not stamp_list:
            why = "never on the frame"
        else:
            moving = np.array([s for _, s, _ in stamp_list])
            nbins = max(1, min(NBIN, len(moving) // 3))
            with warnings.catch_warnings():     # all-NaN pixels
                warnings.simplefilter("ignore", RuntimeWarning)
                full = np.nanmean(moving, axis=0)
                static = np.nanmean([s for _, _, s in stamp_list], axis=0)
                bins = [np.nanmean(moving[idx], axis=0) for idx in
                        np.array_split(np.arange(len(moving)), nbins)]
            snr, snr_static = stack_snr(full), stack_snr(static)
            bins_ok = sum(stack_snr(b) >= BIN_SNR for b in bins)
            on = [i for i, _, _ in stamp_list]
            ends = [apply_fit(exposures[i]["to_raw"], *line_at(line, t_h[i]).T)
                    for i in (on[0], on[-1])]
            det_span = np.hypot(ends[1][0] - ends[0][0],
                                ends[1][1] - ends[0][1])[0]
            if snr < SNR_MIN:
                why = f"shifted stack below {SNR_MIN:g} sigma"
            elif bins_ok < MIN_BIN_FRAC * nbins:
                why = "not in enough time bins"
            elif det_span < DET_SPAN_MIN:
                why = "does not move on the detector"
            elif snr < MOTION_GAIN * snr_static:
                why = "stacks as well without the motion (stationary)"
            else:
                one_pixel, repeat = detector_fixed(p, line, exposures, t_h)
                if one_pixel:
                    why = "fixed to one detector pixel"
                elif repeat >= DETFIX_FRAC:
                    why = "repeats on detector pixels (defects)"
        if why:
            rejected[why] = rejected.get(why, 0) + 1
        else:
            kept.append(track)
    print(f"{len(kept)} of {len(tracks)} tracks confirmed"
          + ("; rejected: " + ", ".join(f"{n} {why}" for why, n in
                                        rejected.items()) if rejected else ""))
    return kept


def flag_stationary(det, exposures):
    """Mark the detections that are fixed on the sky or on the detector.

    Fixed on the sky: another detection within R_STAT at the same reference
    position in a different visit.  Fixed on the detector: another
    detection within R_RAW at the same raw pixel in N_RAW or more
    exposures that are dithered by more than RAW_SHIFT.
    """
    nexp = len(exposures)
    xy = np.column_stack([det["x"], det["y"]])
    raw = np.empty_like(xy)
    of_exp = [np.where(det["iexp"] == i)[0] for i in range(nexp)]
    for i, e in enumerate(exposures):
        raw[of_exp[i], 0], raw[of_exp[i], 1] = apply_fit(
            e["to_raw"], xy[of_exp[i], 0], xy[of_exp[i], 1])
    shift = np.array([[e["to_ref"][0][2], e["to_ref"][1][2]]
                      for e in exposures])
    on_sky = np.zeros(len(xy), bool)
    n_raw = np.zeros(len(xy), int)
    for i, j in itertools.permutations(range(nexp), 2):
        if len(of_exp[i]) == 0 or len(of_exp[j]) == 0:
            continue
        if exposures[i]["ivisit"] != exposures[j]["ivisit"]:
            dist, _ = cKDTree(xy[of_exp[j]]).query(xy[of_exp[i]])
            on_sky[of_exp[i]] |= dist <= R_STAT
        if np.hypot(*(shift[i] - shift[j])) > RAW_SHIFT:
            dist, _ = cKDTree(raw[of_exp[j]]).query(raw[of_exp[i]])
            n_raw[of_exp[i]] += dist <= R_RAW
    det["stat"] = on_sky | (n_raw >= N_RAW)
    return det


class Linker:
    """Straight-line tracklets and tracks among the moving detections."""

    def __init__(self, det, exposures, vmax, pixel_scale):
        self.det = det
        self.exposures = exposures
        self.vmax = vmax / 3600.0 / pixel_scale     # pix/s
        self.use = np.where(~det["stat"])[0]
        self.x, self.y, self.t = det["x"], det["y"], det["t"]
        self.of_exp, self.tree = [], []
        for i in range(len(exposures)):
            index = self.use[det["iexp"][self.use] == i]
            self.of_exp.append(index)
            self.tree.append(cKDTree(np.column_stack([self.x[index],
                                                      self.y[index]]))
                             if len(index) else None)

    def fit(self, members):
        """Linear motion through the members.

        Returns position at the mean time, the mean time, the velocity and
        the residuals along and across the motion.
        """
        members = np.array(sorted(members))
        t = self.t[members]
        design = np.column_stack([np.ones(len(t)), t - t.mean()])
        cx = np.linalg.lstsq(design, self.x[members], rcond=None)[0]
        cy = np.linalg.lstsq(design, self.y[members], rcond=None)[0]
        velocity = np.array([cx[1], cy[1]])
        speed = np.hypot(*velocity)
        along = velocity / speed if speed > 0 else np.array([1.0, 0.0])
        dx = self.x[members] - design @ cx
        dy = self.y[members] - design @ cy
        return (np.array([cx[0], cy[0]]), t.mean(), velocity,
                dx * along[0] + dy * along[1], dx * along[1] - dy * along[0])

    def collect(self, position, time, velocity, iexps, tol):
        """Closest moving detection to the predicted place in each exposure,
        if within tol (plus the trail allowance along the motion)."""
        speed = np.hypot(*velocity)
        along = velocity / speed if speed > 0 else np.array([1.0, 0.0])
        members = []
        for i in iexps:
            if self.tree[i] is None:
                continue
            e = self.exposures[i]
            extra = TOL_TRAIL * speed * e["exptime"]
            predicted = position + velocity * (e["t"] - time)
            best, best_dist = None, np.inf
            for k in self.tree[i].query_ball_point(predicted, tol + extra):
                j = self.of_exp[i][k]
                dx, dy = self.x[j] - predicted[0], self.y[j] - predicted[1]
                if (abs(dx * along[1] - dy * along[0]) <= tol
                        and np.hypot(dx, dy) < best_dist):
                    best, best_dist = j, np.hypot(dx, dy)
            if best is not None:
                members.append(best)
        return members

    def tracklets(self):
        """Sets of >= MIN_TRACKLET detections of one visit on a line."""
        found = {}
        nvisit = max(e["ivisit"] for e in self.exposures) + 1
        for ivisit in range(nvisit):
            iexps = [i for i, e in enumerate(self.exposures)
                     if e["ivisit"] == ivisit]
            for a, b in itertools.combinations(iexps, 2):
                if self.tree[a] is None or self.tree[b] is None:
                    continue
                dt = self.exposures[b]["t"] - self.exposures[a]["t"]
                others = [i for i in iexps if i not in (a, b)]
                pairs = self.tree[a].query_ball_tree(self.tree[b],
                                                     self.vmax * dt + TOL)
                for ka, partners in enumerate(pairs):
                    ja = self.of_exp[a][ka]
                    start = np.array([self.x[ja], self.y[ja]])
                    for kb in partners:
                        jb = self.of_exp[b][kb]
                        velocity = (np.array([self.x[jb], self.y[jb]])
                                    - start) / dt
                        members = [ja, jb] + self.collect(
                            start, self.t[ja], velocity, others, 2 * TOL)
                        key = frozenset(members)
                        if len(key) < MIN_TRACKLET or key in found:
                            continue
                        fit = self.fit(members)
                        trail = np.hypot(*fit[2]) * self.exposures[a]["exptime"]
                        if (np.abs(fit[4]).max() <= TOL and
                                np.abs(fit[3]).max() <= TOL + TOL_TRAIL * trail):
                            found[key] = fit
        # a tracklet inside a longer one adds nothing
        kept = []
        for key in sorted(found, key=len, reverse=True):
            if not any(key < other for other in kept):
                kept.append(key)
        return [{"members": np.array(sorted(key)), "fit": found[key],
                 "ivisit": self.det["ivisit"][next(iter(key))]}
                for key in kept]

    def tracks(self, tracklets):
        """Join tracklets of different visits that share one linear motion."""
        everywhere = range(len(self.exposures))
        found = {}
        for one, two in itertools.combinations(tracklets, 2):
            if one["ivisit"] == two["ivisit"]:
                continue
            p1, t1, v1 = one["fit"][:3]
            p2, t2, v2 = two["fit"][:3]
            velocity = (p2 - p1) / (t2 - t1)
            if np.hypot(*velocity) > self.vmax:
                continue
            agree = True
            for tracklet, v in ((one, v1), (two, v2)):
                span = np.ptp(self.t[tracklet["members"]])
                trail = np.hypot(*velocity) * self.exposures[0]["exptime"]
                if (np.hypot(*(velocity - v))
                        > V_TOL * (TOL + TOL_TRAIL * trail) / span):
                    agree = False
            if not agree:
                continue
            members = self.collect(p1, t1, velocity, everywhere, TOL_TRACK)
            for _ in range(2):          # refit and collect again
                if len(members) < MIN_TRACKLET:
                    break
                fit = self.fit(members)
                members = self.collect(fit[0], fit[1], fit[2], everywhere,
                                       TOL_TRACK)
            nvisits = len(set(self.det["ivisit"][members]))
            if len(members) >= MIN_DET and nvisits >= MIN_VISITS:
                found[frozenset(members)] = self.fit(members)
        # the same object found from different tracklet pairs: keep the
        # longest version
        kept = []
        for key in sorted(found, key=len, reverse=True):
            if not any(len(key & other) >= 0.5 * len(key) for other in kept):
                kept.append(key)
        return [{"members": np.array(sorted(key)), "fit": found[key]}
                for key in kept]


# ---------------------------------------------------------------------------
# Streak search
# ---------------------------------------------------------------------------
def significance_maps(cube, med, sig):
    """Significance map of every exposure (float16 cube), their per-pixel
    maximum, the exposure that gave it (1-based) and their sum / sqrt(n)."""
    n = len(cube)
    smaps = np.empty(cube.shape, np.float16)
    smax = np.full(med.shape, -np.inf, np.float32)
    imax = np.zeros(med.shape, np.int16)
    ssum = np.zeros(med.shape, np.float32)
    for i in tqdm(range(n), desc="significance", unit="image"):
        s = significance(cube[i] - med, sig).astype(np.float32)
        smaps[i] = np.clip(s, -6e4, 6e4)
        better = s > smax
        smax[better] = s[better]
        imax[better] = i + 1
        ssum += s
    return smaps, smax, imax, ssum / np.sqrt(n)


def line_at(line, t):
    """Positions (n, 2) of line = (t0, x0, y0, vx, vy) at times t (hours)."""
    t0, x0, y0, vx, vy = line
    t = np.atleast_1d(t)
    return np.column_stack([x0 + vx * (t - t0), y0 + vy * (t - t0)])


def best_pair_inliers(p, tol, max_pairs=800):
    """Points within tol of the best line through two of the points (the
    pair with the most points near its line): a start for the fit that
    stray points cannot pull off."""
    n = len(p)
    a, b = np.triu_indices(n, 1)
    dt = p[b, 0] - p[a, 0]
    a, b, dt = a[dt != 0], b[dt != 0], dt[dt != 0]
    if len(a) == 0:
        return np.zeros(n, bool)
    if len(a) > max_pairs:
        pick = np.random.default_rng(0).choice(len(a), max_pairs, replace=False)
        a, b, dt = a[pick], b[pick], dt[pick]
    v = (p[b, 1:3] - p[a, 1:3]) / dt[:, None]
    span = p[None, :, 0] - p[a, 0][:, None]                       # (m, n)
    res = np.hypot(p[a, 1][:, None] + v[:, 0, None] * span - p[None, :, 1],
                   p[a, 2][:, None] + v[:, 1, None] * span - p[None, :, 2])
    inside = res < tol
    score = inside.sum(1) - 1e-3 * np.where(inside, res, 0).sum(1)
    return inside[np.argmax(score)]


def robust_line(p, tol=STREAK_TOL, weighted=True):
    """Straight line through points p (rows t [h], x, y, weight, iexp, ...)
    with rejection beyond tol, started from best_pair_inliers().  Returns
    (line, kept) or (None, kept)."""
    keep = best_pair_inliers(p, tol) if len(p) >= 3 else np.ones(len(p), bool)
    line = None
    for _ in range(6):
        q = p[keep]
        if len(q) < 3 or np.ptp(q[:, 0]) == 0:
            return None, keep
        t0 = q[:, 0].mean()
        design = np.column_stack([np.ones(len(q)), q[:, 0] - t0])
        w = np.sqrt(q[:, 3])[:, None] if weighted else np.ones((len(q), 1))
        cx = np.linalg.lstsq(design * w, q[:, 1] * w[:, 0], rcond=None)[0]
        cy = np.linalg.lstsq(design * w, q[:, 2] * w[:, 0], rcond=None)[0]
        line = (t0, cx[0], cy[0], cx[1], cy[1])
        res = np.hypot(*(p[:, 1:3] - line_at(line, p[:, 0])).T)
        new = res < tol
        if (new == keep).all():
            break
        keep = new
    return line, keep


def streak_pieces(smax, imax, t_h, threshold):
    """Pieces of streaks in the max map: connected groups of pixels above
    threshold, one weighted centroid per exposure that gave the max there,
    kept if they move along a line (see STREAK_*)."""
    mask = smax > threshold
    labels, _ = ndimage.label(ndimage.binary_dilation(mask,
                                                      iterations=STREAK_DILATE))
    pieces = []
    for k, sl in enumerate(ndimage.find_objects(labels), 1):
        if sl is None:
            continue
        sub = (labels[sl] == k) & mask[sl]
        iexp = imax[sl][sub].astype(int) - 1
        if len(np.unique(iexp)) < STREAK_MIN_EXP:
            continue
        yy, xx = np.nonzero(sub)
        w = smax[sl][sub]
        x, y = xx + sl[1].start + 1.0, yy + sl[0].start + 1.0
        p = np.array([(t_h[e], np.average(x[iexp == e], weights=w[iexp == e]),
                       np.average(y[iexp == e], weights=w[iexp == e]),
                       w[iexp == e].sum(), e) for e in np.unique(iexp)])
        line, keep = robust_line(p)
        if line is None or keep.sum() < STREAK_MIN_EXP:
            continue
        res = np.hypot(*(p[keep, 1:3] - line_at(line, p[keep, 0])).T)
        span = np.hypot(line[3], line[4]) * np.ptp(p[keep, 0])
        if (span >= STREAK_MIN_SPAN
                and span >= STREAK_SPAN_RMS * np.sqrt(np.mean(res ** 2))):
            pieces.append(p[keep])
    return pieces


def join_pieces(pieces):
    """Join pieces that lie on one line with one motion (a streak broken
    by noise, by a gap between visits or by a star in the way)."""
    lines = [robust_line(p)[0] for p in pieces]
    joined = True
    while joined:
        joined = False
        for a, b in itertools.combinations(range(len(pieces)), 2):
            pa, pb = pieces[a], pieces[b]
            if len(set(pa[:, 4]) & set(pb[:, 4])) > 2:
                continue
            gap = min(
                np.median(np.hypot(*(line_at(lines[a], pb[:, 0])
                                     - pb[:, 1:3]).T)),
                np.median(np.hypot(*(line_at(lines[b], pa[:, 0])
                                     - pa[:, 1:3]).T)))
            if gap > STREAK_JOIN_R:
                continue
            both = np.vstack([pa, pb])
            line, keep = robust_line(both)
            if line is None or keep.sum() < STREAK_JOIN_FRAC * len(both):
                continue
            pieces[a], lines[a] = both[keep], line
            del pieces[b], lines[b]
            joined = True
            break
    return lines


def blob_points(smax, imax, t_h, threshold):
    """One point per (blob of the max map above threshold, exposure that
    gave the max there): rows t [h], x, y, summed significance, iexp."""
    mask = smax > threshold
    labels, _ = ndimage.label(mask, structure=np.ones((3, 3)))
    yy, xx = np.nonzero(mask)
    n_exp = len(t_h)
    key = labels[mask].astype(np.int64) * (n_exp + 1) + imax[mask]
    _, inverse = np.unique(key, return_inverse=True)
    w = smax[mask].astype(float)
    total = np.bincount(inverse, weights=w)
    x = np.bincount(inverse, weights=w * (xx + 1)) / total
    y = np.bincount(inverse, weights=w * (yy + 1)) / total
    iexp = np.bincount(inverse, weights=imax[mask].astype(float)) \
        / np.bincount(inverse) - 1
    iexp = np.rint(iexp).astype(int)
    return np.column_stack([t_h[iexp], x, y, total, iexp])


def blob_lines(pts, t_h, vmax_pix, min_speed):
    """Lines through the max-map blobs (for streaks too faint to be
    continuous): chains of BLOB_CHAIN blobs in exposures 1-2 apart, each
    within STREAK_TOL of where the chain so far predicts it, are grown over
    the whole sequence (time windows doubling) and kept with >= MIN_DET
    points that move >= STREAK_MIN_SPAN."""
    n_exp = len(t_h)
    by = [np.where(pts[:, 4] == i)[0] for i in range(n_exp)]
    trees = [cKDTree(pts[ix, 1:3]) if len(ix) else None for ix in by]

    def nearest(i, xy, tol):
        """Blob index nearest each xy in exposure i, -1 beyond tol."""
        if i >= n_exp or trees[i] is None:
            return np.full(len(xy), -1)
        d, k = trees[i].query(xy, distance_upper_bound=tol)
        return np.where(np.isfinite(d), by[i][np.minimum(k, len(by[i]) - 1)], -1)

    chains = []
    for i in range(n_exp):
        for j in (i + 1, i + 2):
            if j >= n_exp or trees[i] is None or trees[j] is None:
                continue
            dt = t_h[j] - t_h[i]
            pairs = trees[i].query_ball_tree(trees[j], vmax_pix * dt + STREAK_TOL)
            a = np.repeat(by[i], [len(q) for q in pairs])
            if len(a) == 0:
                continue
            b = by[j][np.concatenate(pairs).astype(int)]
            v = (pts[b, 1:3] - pts[a, 1:3]) / dt
            ok = np.hypot(v[:, 0], v[:, 1]) >= min_speed
            chain = [a[ok], b[ok]]
            for _ in range(BLOB_CHAIN - 2):
                first, last = chain[0], chain[-1]
                v = ((pts[last, 1:3] - pts[first, 1:3])
                     / (pts[last, 0] - pts[first, 0])[:, None])
                found = np.full(len(last), -1)
                for gap in (1, 2):
                    for e in np.unique(pts[last, 4]).astype(int):
                        sel = (pts[last, 4] == e) & (found < 0)
                        if not sel.any() or e + gap >= n_exp:
                            continue
                        xy = pts[last[sel], 1:3] + v[sel] * (t_h[e + gap] - t_h[e])
                        found[sel] = nearest(e + gap, xy, STREAK_TOL)
                ok = found >= 0
                chain = [c[ok] for c in chain] + [found[ok]]
            chains.extend(np.column_stack(chain).tolist())

    lines, used = [], set()
    for chain in sorted(chains, key=lambda c: -pts[c, 3].sum()):
        if used.intersection(chain):
            continue
        line, keep = robust_line(pts[chain])
        if line is None:
            continue
        mid, members, horizon = line[0], None, 0.5
        while True:
            near = [i for i in range(n_exp) if abs(t_h[i] - mid) <= horizon]
            xy = line_at(line, t_h[near])
            got = [nearest(i, xy[n:n + 1], STREAK_TOL)[0]
                   for n, i in enumerate(near)]
            got = [g for g in got if g >= 0]
            new, keep = robust_line(pts[got]) if len(got) >= 3 else (None, None)
            if new is None:
                break
            line, members = new, np.array(got)[keep]
            if horizon >= t_h[-1] - t_h[0]:
                break
            horizon *= 2
        if members is None or len(members) < MIN_DET:
            continue
        if np.hypot(line[3], line[4]) * np.ptp(pts[members, 0]) < STREAK_MIN_SPAN:
            continue
        lines.append(line)
        used.update(members.tolist())
    return lines


def stamp_at(image, px, py, half):
    """image resampled (bilinear, float32) on a (2 half + 1)^2 grid centered
    on the 1-based (px, py); NaN off the image."""
    ny, nx = image.shape
    ix, iy = int(np.floor(px - 1)), int(np.floor(py - 1))
    x0, y0 = ix - half - 1, iy - half - 1
    x1, y1 = ix + half + 3, iy + half + 3
    sub = np.full((y1 - y0, x1 - x0), np.nan, np.float32)
    sx0, sy0, sx1, sy1 = max(x0, 0), max(y0, 0), min(x1, nx), min(y1, ny)
    if sx1 > sx0 and sy1 > sy0:
        sub[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = image[sy0:sy1, sx0:sx1]
    g = np.arange(-half, half + 1, dtype=float)
    gy, gx = np.meshgrid(g, g, indexing="ij")
    return ndimage.map_coordinates(sub, [py - 1 - y0 + gy, px - 1 - x0 + gx],
                                   order=1, cval=np.nan)


def measure(smap, image, med, px, py, radius, trail, direction):
    """The object near (px, py) in one exposure: the highest significance
    peak within radius across the motion and radius + trail/2 along it
    (>= T_MEAS), its footprint (> T_LOW, within that box + 2 pix) in the
    difference image.  direction is the unit vector of the motion.
    Returns [x, y, flux, peak, npix, length, angle] as detect() does, or
    None."""
    ny, nx = smap.shape
    w = int(np.ceil(radius + 0.5 * trail)) + 4
    ix, iy = int(round(px)) - 1, int(round(py)) - 1
    x0, x1 = max(ix - w, 0), min(ix + w + 1, nx)
    y0, y1 = max(iy - w, 0), min(iy + w + 1, ny)
    if x1 - x0 < 3 or y1 - y0 < 3:
        return None
    s = smap[y0:y1, x0:x1].astype(np.float32)
    yy, xx = np.mgrid[y0 + 1:y1 + 1, x0 + 1:x1 + 1].astype(float)   # 1-based
    along = np.abs((xx - px) * direction[0] + (yy - py) * direction[1])
    across = np.abs((xx - px) * direction[1] - (yy - py) * direction[0])
    near = np.where((across <= radius) & (along <= radius + 0.5 * trail),
                    s, -np.inf)
    k = np.argmax(near)
    if not near.flat[k] >= T_MEAS:
        return None
    labels, _ = ndimage.label(s > T_LOW, structure=np.ones((3, 3)))
    inside = ((labels == labels.flat[k]) & (across <= radius + 2)
              & (along <= radius + 0.5 * trail + 2))
    d = np.where(inside, np.nan_to_num(image[y0:y1, x0:x1]
                                       - med[y0:y1, x0:x1]), 0.0)
    weight = np.clip(d, 0, None)
    total = weight.sum()
    if total <= 0:
        return None
    x, y = (weight * xx).sum() / total, (weight * yy).sum() / total
    mxx = (weight * (xx - x) ** 2).sum() / total
    myy = (weight * (yy - y) ** 2).sum() / total
    mxy = (weight * (xx - x) * (yy - y)).sum() / total
    length = np.sqrt(12 * 2 * np.hypot(0.5 * (mxx - myy), mxy))
    angle = 0.5 * np.degrees(np.arctan2(2 * mxy, mxx - myy))
    return [x, y, d.sum(), near.flat[k], inside.sum(), length, angle]


def measure_lines(lines, smaps, cube, med, exposures, t_h, radius, stamps):
    """Measure every line in every exposure where it is on the frame.
    Returns per line the points (rows t, x, y, peak, iexp, flux, peak,
    npix, length, angle) and, with stamps, the significance stamps along
    the line [(iexp, stamp, stamp at the line's fixed mid position), ...]."""
    _, ny, nx = smaps.shape
    points = [[] for _ in lines]
    stack = [[] for _ in lines]
    for i, e in enumerate(exposures):
        for k, line in enumerate(lines):
            px, py = line_at(line, t_h[i])[0]
            if not (EDGE < px < nx - EDGE and EDGE < py < ny - EDGE):
                continue
            speed = np.hypot(line[3], line[4])
            trail = speed * e["exptime"] / 3600
            direction = (np.array(line[3:5]) / speed if speed > 0
                         else np.array([1.0, 0.0]))
            m = measure(smaps[i], cube[i], med, px, py, radius, trail,
                        direction)
            if m is not None:
                points[k].append([t_h[i], m[0], m[1], max(m[3], 0.1), i] + m[2:])
            if stamps:
                stack[k].append((i, stamp_at(smaps[i], px, py, STACK_HALF),
                                 stamp_at(smaps[i], line[1], line[2],
                                          STACK_HALF)))
    return [np.array(p).reshape(-1, 10) for p in points], stack


def stack_snr(img):
    """Peak of a shifted stack (center 5x5) over its robust scatter in the
    outer ring."""
    h = img.shape[0] // 2
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    ring = img[(np.hypot(xx, yy) > h / 2) & np.isfinite(img)]
    if len(ring) < 20:
        return 0.0
    scatter = 1.4826 * np.median(np.abs(ring - np.median(ring)))
    center = img[h - 2:h + 3, h - 2:h + 3]
    if not np.isfinite(center).any() or scatter <= 0:
        return 0.0
    return float((np.nanmax(center) - np.median(ring)) / scatter)


def detector_fixed(p, line, exposures, t_h):
    """How much the detections p (rows t [h], x, y, peak, iexp, ...) of a
    line look fixed to the detector.  Returns
      one_pixel   True if they scatter less about one raw pixel than
                  DETFIX_GAIN times their scatter about the line on the sky
                  (one defect: with dithers and a drifting pointing it
                  moves slowly on the sky)
      repeat      fraction of detections at the same raw pixel (DETFIX_R)
                  as one up to DETFIX_NEAR exposures away, where the line
                  predicts DETFIX_SHIFT or more between them (a line
                  through several defects)."""
    iexp = p[:, 4].astype(int)
    raw = np.array([np.ravel(apply_fit(exposures[i]["to_raw"],
                                       np.array([x]), np.array([y])))
                    for i, x, y in zip(iexp, p[:, 1], p[:, 2])])
    pred = np.array([np.ravel(apply_fit(exposures[i]["to_raw"],
                                        *line_at(line, t_h[i]).T))
                     for i in iexp])
    sky_rms = np.sqrt(np.mean(np.sum(
        (p[:, 1:3] - line_at(line, p[:, 0])) ** 2, axis=1)))
    raw_rms = np.sqrt(np.mean(np.sum((raw - np.median(raw, axis=0)) ** 2,
                                     axis=1)))
    one_pixel = raw_rms < DETFIX_GAIN * sky_rms
    near = np.abs(iexp[:, None] - iexp[None, :])
    near = (near > 0) & (near <= DETFIX_NEAR)
    measured = np.hypot(*(raw[:, None, :] - raw[None, :, :]).transpose(2, 0, 1))
    predicted = np.hypot(*(pred[:, None, :] - pred[None, :, :])
                         .transpose(2, 0, 1))
    same = near & (measured <= DETFIX_R) & (predicted >= DETFIX_SHIFT)
    return one_pixel, float(same.any(axis=1).mean()) if len(p) else 0.0


def streak_search(cube, med, sig, exposures, vmax, pixel_scale, threshold):
    """Moving objects as streaks in the max map, confirmed exposure by
    exposure.  Returns the candidates (dicts: line, points, snr, bins_ok,
    nbins, det_span, stacks) and the maps (MAX, IMAX, SUM)."""
    t_h = np.array([e["t"] for e in exposures]) / 3600.0
    smaps, smax, imax, ssum = significance_maps(cube, med, sig)
    lines = streak_lines(smax, imax, t_h, threshold, vmax / pixel_scale)
    candidates = confirm_lines(lines, smaps, cube, med, exposures, t_h,
                               vmax / pixel_scale)
    return candidates, {"MAX": smax, "IMAX": imax, "SUM": ssum}


def streak_lines(smax, imax, t_h, threshold, vmax_pix):
    """Candidate lines: joined pieces of continuous streaks, plus lines
    through the max-map blobs (dotted streaks)."""
    pieces = streak_pieces(smax, imax, t_h, threshold)
    lines = join_pieces(pieces)
    print(f"{len(pieces)} pieces of streaks in the max map, {len(lines)} "
          f"after joining")
    pts = blob_points(smax, imax, t_h, threshold)
    more = blob_lines(pts, t_h, vmax_pix,
                      STREAK_MIN_SPAN / max(t_h[-1] - t_h[0], 1e-3))
    print(f"{len(pts)} max-map blobs, {len(more)} lines through them")
    return lines + more


def confirm_lines(lines, smaps, cube, med, exposures, t_h, vmax_pix):
    """Measure the lines in every exposure and keep the real movers (see
    S5 and S6 in the module docstring), strongest first."""
    # measure each line in every exposure, refit, narrow the radius
    for radius in SEARCH_R + (STREAK_TOL,):
        final = radius == STREAK_TOL
        points, stamps = measure_lines(lines, smaps, cube, med, exposures,
                                       t_h, radius, final)
        kept = []
        for k, p in enumerate(points):
            line, keep = robust_line(p, weighted=False) if len(p) >= 3 \
                else (None, None)
            if line is None or keep.sum() < 3:
                continue
            kept.append((line, p[keep], stamps[k] if final else None))
        lines = [c[0] for c in kept]
    print(f"{len(kept)} lines measured in the exposures")

    candidates, rejected = [], {}
    for line, p, stamp_list in kept:
        speed = np.hypot(line[3], line[4])
        stamps = np.array([s for _, s, _ in stamp_list])
        nbins = max(1, min(NBIN, len(stamps) // 3))
        with warnings.catch_warnings():         # all-NaN pixels off the frame
            warnings.simplefilter("ignore", RuntimeWarning)
            full = np.nanmean(stamps, axis=0) if len(stamps) else None
            static = (np.nanmean([s for _, _, s in stamp_list], axis=0)
                      if len(stamps) else None)
            bins = [np.nanmean(stamps[idx], axis=0)
                    for idx in np.array_split(np.arange(len(stamps)), nbins)] \
                if len(stamps) else []
        bins_ok = sum(stack_snr(b) >= BIN_SNR for b in bins)
        # how far it moves on the detector between its first and last
        # exposures on the frame (a defect fixed to the detector does not)
        on = [i for i, _, _ in stamp_list]
        ends = [apply_fit(exposures[i]["to_raw"], *line_at(line, t_h[i]).T)
                for i in (on[0], on[-1])] if on else None
        det_span = (np.hypot(ends[1][0] - ends[0][0], ends[1][1] - ends[0][1])[0]
                    if ends else 0.0)
        cand = {"line": line, "points": p, "snr": stack_snr(full) if full is
                not None else 0.0, "bins_ok": bins_ok, "nbins": nbins,
                "det_span": det_span, "stacks": bins + [full], "n_on": len(on),
                "snr_static": stack_snr(static) if static is not None else 0.0}
        why = None
        if len(p) < MIN_DET:
            why = f"fewer than {MIN_DET} exposures"
        elif speed > vmax_pix:
            why = "faster than --vmax"
        elif cand["snr"] < SNR_MIN:
            why = f"shifted stack below {SNR_MIN:g} sigma"
        elif bins_ok < MIN_BIN_FRAC * nbins:
            why = "not in enough time bins"
        elif det_span < DET_SPAN_MIN:
            why = "does not move on the detector"
        elif cand["snr"] < MOTION_GAIN * cand["snr_static"]:
            why = "stacks as well without the motion (stationary)"
        else:
            one_pixel, repeat = detector_fixed(p, line, exposures, t_h)
            if one_pixel:
                why = "fixed to one detector pixel"
            elif repeat >= DETFIX_FRAC:
                why = "repeats on detector pixels (defects)"
        if why:
            rejected[why] = rejected.get(why, 0) + 1
        else:
            candidates.append(cand)

    # one object found from two lines (e.g. slightly different rates):
    # keep the stronger.  Same object = the lines are within 2 STREAK_TOL
    # plus half a trail of each other in at least a third of the exposures
    candidates.sort(key=lambda c: -c["snr"])
    exptime = np.mean([e["exptime"] for e in exposures]) / 3600
    unique = []
    for c in candidates:
        tol = 2 * STREAK_TOL + 0.5 * np.hypot(*c["line"][3:5]) * exptime
        if not any(np.mean(np.hypot(*(line_at(c["line"], t_h)
                                     - line_at(u["line"], t_h)).T)
                           < tol) >= 1 / 3 for u in unique):
            unique.append(c)
    print(f"{len(unique)} streak tracks"
          + (f" ({len(candidates) - len(unique)} duplicates dropped)"
             if len(candidates) > len(unique) else "")
          + ("; rejected: " + ", ".join(f"{v} {k}" for k, v in rejected.items())
             if rejected else ""))
    return unique


def streak_tracks(candidates, exposures, vmax, pixel_scale):
    """Detections dict and tracks (as the linker makes them) of the streak
    candidates, so the rest of the script treats both methods alike."""
    rows = np.vstack([c["points"] for c in candidates]) if candidates \
        else np.zeros((0, 10))
    det = {"iexp": rows[:, 4].astype(int), "x": rows[:, 1], "y": rows[:, 2],
           "flux": rows[:, 5], "peak": rows[:, 6], "npix": rows[:, 7],
           "length": rows[:, 8], "angle": rows[:, 9]}
    det["t"] = np.array([e["t"] for e in exposures])[det["iexp"]]
    det["ivisit"] = np.array([e["ivisit"] for e in exposures])[det["iexp"]]
    det["stat"] = np.zeros(len(rows), bool)
    linker = Linker(det, exposures, vmax, pixel_scale)
    tracks, start = [], 0
    for c in candidates:
        members = np.arange(start, start + len(c["points"]))
        start += len(c["points"])
        tracks.append({"members": members, "fit": linker.fit(members)})
    return det, tracks


def write_streaks(prefix, summaries, candidates):
    """Quality of every streak track (same order and ids as _tracks.txt)."""
    with open(prefix + "_streaks.txt", "w") as f:
        f.write("# id   ndet n_on   rate   snr_stack snr_static bins_ok "
                "det_span  known\n"
                "#                (\"/hr)  (sigma)    (sigma)             (pix)\n")
        for k, (s, c) in enumerate(zip(summaries, candidates)):
            f.write(f"M{k + 1:03d}  {s['ndet']:4d} {c['n_on']:4d} "
                    f"{s['rate']:7.2f} {c['snr']:9.1f} {c['snr_static']:10.1f} "
                    f"{c['bins_ok']:3d}/{c['nbins']:<3d} {c['det_span']:8.1f}"
                    f"  {s['known']}\n")
    print(f"  wrote {prefix}_streaks.txt")


def maxmap_shade(smax, dpi=MAXMAP_DPI):
    """The max map as the gray levels (0-255) plot_maxmap shows: full
    resolution when the figure has about as many pixels as the detector
    (dpi >= 300), else binned 2x2 (max of each bin)."""
    step = 1 if dpi >= 300 else 2
    z = ndimage.maximum_filter(smax, 2)[::step, ::step]
    shade = np.clip((z.astype(np.float32) - STREAK_T) / 3, 0, 1)
    return np.round(np.nan_to_num(shade) * 255).astype(np.uint8)


def plot_maxmap(prefix, shade, shape, tracks, det, n, dpi=MAXMAP_DPI,
                summaries=None, labeled_only=False):
    """The max map in gray (darker = more significant), with every track as
    a line with an arrowhead at its last position (its direction of
    motion), labeled.  Two figures with the same map and arrows:
        <prefix>_maxmap.png          tracks labeled M001, M002, ...
        <prefix>_maxmap_labeled.png  tracks matched to a JPL object labeled
                                     with its name, the others
                                     "M004 (candidate)" (needs summaries)

    shade is from maxmap_shade(), shape the (ny, nx) of the map itself.
    With labeled_only just the second figure is written."""
    ny, nx = shape
    fig, ax = plt.subplots(figsize=(10, 10.6))
    ax.imshow(shade, origin="lower", cmap="gray_r", vmin=0, vmax=255,
              interpolation="antialiased",
              extent=(0.5, nx + 0.5, 0.5, ny + 0.5))
    places = []
    for k, track in enumerate(tracks):
        m = track["members"]
        m = m[np.argsort(det["t"][m], kind="stable")]       # in time order
        x, y = det["x"][m], det["y"][m]
        # arrowhead about a quarter of the track at most (a short, slow
        # track would be hidden under a full-size one)
        length = np.hypot(x[-1] - x[0], y[-1] - y[0])
        head = float(np.clip(length / ARROW_PIX, ARROW_MIN, ARROW_MAX))
        ax.annotate("", xy=(x[-1], y[-1]), xytext=(x[0], y[0]),
                    arrowprops=dict(arrowstyle="-|>", color="tab:red",
                                    lw=0.5, mutation_scale=head,
                                    shrinkA=0, shrinkB=0))
        places.append((x.mean(), y.mean()))

    def put_labels(labels):
        """Labels beside the tracks (on the left near the right edge)."""
        texts = []
        for (xm, ym), label in zip(places, labels):
            right = xm > 0.75 * nx
            texts.append(ax.text(xm - 25 if right else xm + 25, ym + 25,
                                 label, fontsize=7,
                                 ha="right" if right else "left"))
        return texts

    title = (f"max significance over {n} exposures; arrows point the way "
             f"each track moves")
    texts = put_labels([f"M{k + 1:03d}" for k in range(len(tracks))])
    ax.set_title(title, fontsize=10)
    ax.set_xlim(0.5, nx + 0.5)
    ax.set_ylim(0.5, ny + 0.5)
    for spine in ax.spines.values():
        spine.set_linewidth(2.4)
    ax.tick_params(width=2.4)
    fig.tight_layout()
    if not labeled_only:
        fig.savefig(prefix + "_maxmap.png", dpi=dpi)
        print(f"  wrote {prefix}_maxmap.png ({dpi:g} dpi)")
    if summaries is not None:
        # the same figure, with the names of the known objects
        for text in texts:
            text.remove()
        labels = []
        for k, s in enumerate(summaries):
            known = s.get("known", "-")
            labels.append(known if known not in ("-", "?", "")
                          else f"M{k + 1:03d} (candidate)")
        put_labels(labels)
        unchecked = any(s.get("known") == "?" for s in summaries)
        ax.set_title(title + ("\nJPL names for the known objects"
                              + (" (not checked with JPL: all candidates)"
                                 if unchecked else "")), fontsize=10)
        fig.savefig(prefix + "_maxmap_labeled.png", dpi=dpi)
        print(f"  wrote {prefix}_maxmap_labeled.png ({dpi:g} dpi)")
    plt.close(fig)


def sky_position(exposure, wcs, x, y):
    """RA, Dec (deg) of reference positions, through one exposure's WCS."""
    xraw, yraw = apply_fit(exposure["to_raw"], np.atleast_1d(x),
                           np.atleast_1d(y))
    return wcs.all_pix2world(xraw, yraw, 1)


def sky_motion(exposure, wcs, position, velocity):
    """RA, Dec (deg) of a reference position and its rates (arcsec/hr;
    the RA rate is on the sky) for a velocity in pix/s."""
    ra, dec = sky_position(exposure, wcs, position[0], position[1])
    ra1, dec1 = sky_position(exposure, wcs, position[0] + velocity[0],
                             position[1] + velocity[1])     # 1 s later
    rate_ra = (ra1[0] - ra[0]) * np.cos(np.radians(dec[0])) * 3600 * 3600
    rate_dec = (dec1[0] - dec[0]) * 3600 * 3600
    return ra[0], dec[0], rate_ra, rate_dec


def describe(track, det, exposures, wcs, pixel_scale):
    """The numbers of one track that go in the tables."""
    members = track["members"]
    position, time, velocity, along, across = track["fit"]
    t = det["t"][members]
    # second-order fit, to show how far the motion is from linear
    resid2 = []
    for values in (det["x"][members], det["y"][members]):
        order = 2 if len(set(det["ivisit"][members])) >= 3 else 1
        resid2.append(values - np.polyval(np.polyfit(t - time, values, order),
                                          t - time))
    ra, dec, rate_ra, rate_dec = sky_motion(exposures[0], wcs, position,
                                            velocity)
    speed = np.hypot(*velocity)
    trail = speed * np.mean([e["exptime"] for e in exposures])
    motion_angle = np.degrees(np.arctan2(velocity[1], velocity[0]))
    # trail angle against the direction of motion (both modulo 180 deg)
    off_angle = np.abs((det["angle"][members] - motion_angle + 90) % 180 - 90)
    flux = det["flux"][members]
    return {
        "ndet": len(members), "nvis": len(set(det["ivisit"][members])),
        "x": position[0], "y": position[1],
        "mjd": exposures[0]["mjd"] + time / 86400.0,
        "vx": velocity[0] * 3600, "vy": velocity[1] * 3600,     # pix/hr
        "ra": ra, "dec": dec, "rate_ra": rate_ra, "rate_dec": rate_dec,
        "rate": speed * 3600 * pixel_scale, "trail": trail,
        "rms_along": along.std(), "rms_across": across.std(),
        "rms_quad": np.sqrt(np.mean(resid2[0] ** 2 + resid2[1] ** 2)),
        "length": np.median(det["length"][members]),
        "off_angle": np.median(off_angle),
        "minst": -2.5 * np.log10(np.median(flux[flux > 0])) if (flux > 0).any()
        else np.nan,
        "peak": np.median(det["peak"][members])}


def observer_state(exposure):
    """Geocentric position (km) and velocity (km/s) of the telescope at one
    exposure, equatorial J2000.

    The header has them from the solar-system barycenter; JPL wants them
    from the center of the Earth.  An observatory code cannot be used
    instead: the parallax from L2 moves a main-belt asteroid by more than
    the detector.
    """
    state = ephemeris_from_fits(exposure["image"])
    if state is None:
        state = ephemeris_from_asdf(exposure["image"])
    if state is None:
        header = fits.getheader(exposure["image"], 0)
        found = [key for key in header if key.startswith("EPH")]
        raise LookupError(
            f"no telescope ephemeris for {exposure['image']}: the header "
            f"needs {' '.join(EPHEMERIS)} and has "
            f"{' '.join(found) if found else 'no EPH keywords'}, and there "
            f"is no .asdf of the same exposure with meta.ephemeris next "
            f"to it")
    time = Time(state[0], format="mjd", scale="utc")
    earth, earth_velocity = get_body_barycentric_posvel("earth", time)
    position = state[1:4] - earth.xyz.to_value("km")
    velocity = state[4:7] - earth_velocity.xyz.to_value("km/s")
    return position, velocity


# header keyword -> name in meta.ephemeris of the ASDF file, in the order
# time (MJD), position (km), velocity (km/s)
EPHEMERIS = {"EPH_TIME": "time",
             "EPH_SP_X": "spatial_x", "EPH_SP_Y": "spatial_y",
             "EPH_SP_Z": "spatial_z", "EPH_VELX": "velocity_x",
             "EPH_VELY": "velocity_y", "EPH_VELZ": "velocity_z"}


def ephemeris_from_fits(image):
    """The seven EPHEMERIS numbers of the primary header, None if any is
    missing or blank."""
    header = fits.getheader(image, 0)
    try:
        state = np.array([float(header[key]) for key in EPHEMERIS])
    except (KeyError, TypeError, ValueError):
        return None
    return state if np.isfinite(state).all() else None


def ephemeris_from_asdf(image):
    """The same numbers from the ASDF file the image was made from, looked
    for next to it; None if it is not there or has no ephemeris.

    Only the text at the top of the file is read, so the asdf package is
    not needed.
    """
    path = os.path.splitext(image)[0] + ".asdf"
    if not os.path.exists(path):          # e.g. ..._ci2.fits / ..._cal.asdf
        found = sorted(glob.glob(os.path.join(
            os.path.dirname(image), exposure_root(image) + "_*.asdf")))
        if not found:
            return None
        path = found[0]
    with open(path, "rb") as stream:
        text = stream.read(20000000).split(b"\n...")[0].decode("latin-1")
    # "ephemeris: {time: 61299.0, ...}" or one "time: 61299.0" per line
    start = text.find(" ephemeris:")
    if start < 0:
        return None
    values = dict(re.findall(r"(\w+): *([-+.\deE]+)[,}\s]",
                             text[start:start + 2000]))
    try:
        state = np.array([float(values[name]) for name in EPHEMERIS.values()])
    except (KeyError, ValueError):
        return None
    return state if np.isfinite(state).all() else None


def to_sexagesimal(value):
    """dd-mm-ss.ss of a positive number, as the JPL API wants it."""
    degrees, rest = divmod(int(round(value * 360000)), 360000)
    minutes, seconds = divmod(rest, 6000)
    return f"{degrees:02d}-{minutes:02d}-{seconds / 100:05.2f}"


def from_sexagesimal(text):
    """Value of "17:45:32.57" or "-29 01'23.2\""."""
    d, m, s = (float(v) for v in re.findall(r"[\d.]+", text)[:3])
    return (-1 if text.strip().startswith("-") else 1) * (d + m / 60 + s / 3600)


def known_objects(exposures, wcs, shape, vmax):
    """Known small bodies in and around the frame, from JPL.

    One query, for the middle exposure and the telescope's place at that
    time, of a field that holds the frame and what the fastest object
    moves in half the sequence.  Returns None if JPL could not be asked,
    else a list of dicts: name, vmag, mjd, RA and Dec (deg) at that time,
    rates (arcsec/hr), the predicted reference position (x, y) at that
    time and the number of exposures it is on the frame in (n_on).  The
    object is moved to the other exposures with its rates.
    """
    if requests is None:
        print("known objects: the requests package is missing, not checked")
        return None
    middle = exposures[len(exposures) // 2]
    ny, nx = shape
    ra, dec = sky_position(exposures[0], wcs, [nx / 2, 1, nx, 1, nx],
                           [ny / 2, 1, 1, ny, ny])     # center and corners
    span = (exposures[-1]["mjd"] - exposures[0]["mjd"]) * 24      # hours
    margin = vmax * 0.5 * span / 3600                             # deg
    half_dec = np.abs(dec[1:] - dec[0]).max() + margin
    half_ra = (np.abs((ra[1:] - ra[0] + 180) % 360 - 180).max()
               + margin / np.cos(np.radians(dec[0])))
    try:
        position, velocity = observer_state(middle)
    except LookupError as error:
        print(f"known objects: {error}, not checked")
        return None
    time = Time(middle["mjd"], format="mjd", scale="utc")
    params = {
        "obs-time": time.strftime("%Y-%m-%d_%H:%M:%S"),
        "xobs": ",".join([f"{v:.3f}" for v in position]
                         + [f"{v:.6f}" for v in velocity]),
        "fov-ra-center": to_sexagesimal(ra[0] / 15),
        # "M" is the minus sign
        "fov-dec-center": ("M" if dec[0] < 0 else "")
        + to_sexagesimal(abs(dec[0])),
        "fov-ra-hwidth": f"{half_ra:.4f}", "fov-dec-hwidth": f"{half_dec:.4f}",
        "two-pass": "true", "suppress-first-pass": "true",
        "req-elem": "false", "vmag-lim": f"{JPL_VMAG:g}"}
    print(f"asking JPL for the known objects in the field (usually about 2 "
          f"minutes; gives up after {JPL_TIMEOUT / 60:.0f}; Ctrl-C skips it)",
          flush=True)
    try:
        reply = requests.get(JPL_URL, params=params, timeout=JPL_TIMEOUT)
        if reply.status_code != 200:
            print(f"known objects: JPL answered {reply.status_code}: "
                  f"{reply.text[:200]}")
            return None
        rows = reply.json().get("data_second_pass", [])
    except (requests.RequestException, ValueError) as error:
        print(f"known objects: no answer from JPL ({error}), not checked")
        return None
    except KeyboardInterrupt:
        print("\nknown objects: lookup skipped (Ctrl-C), not checked")
        return None

    hours = (np.array([e["mjd"] for e in exposures]) - middle["mjd"]) * 24
    known = []
    for row in rows:
        # name, RA, Dec, three offsets from the center, V, RA and Dec rates
        obj = {"name": row[0], "mjd": middle["mjd"],
               "ra": 15 * from_sexagesimal(row[1]),
               "dec": from_sexagesimal(row[2]), "vmag": row[6],
               "rate_ra": float(row[7]), "rate_dec": float(row[8])}
        xraw, yraw = wcs.all_world2pix(
            obj["ra"] + obj["rate_ra"] * hours / 3600
            / np.cos(np.radians(obj["dec"])),
            obj["dec"] + obj["rate_dec"] * hours / 3600, 1, quiet=True)
        to_ref = exposures[0]["to_ref"]
        x, y = apply_fit(to_ref, xraw, yraw)
        obj["n_on"] = int(((x >= 1) & (x <= nx) & (y >= 1) & (y <= ny)).sum())
        if len(to_ref) > 2:
            # off the detector the distortion is not defined (-9999): the
            # linear fit alone there, good to the size of the correction
            off = to_ref[2].forward(xraw, yraw)[0] == -9999
            x[off], y[off] = apply_fit(to_ref[:2], xraw[off], yraw[off])
        obj["x"], obj["y"] = x[len(exposures) // 2], y[len(exposures) // 2]
        obj["found"] = []
        known.append(obj)
    return known


def identify(known, exposures, wcs, fit):
    """The known object a fitted motion is, with its distance (arcsec) and
    rate difference (arcsec/hr) from the JPL prediction; None if there is
    none within MATCH_SEP and MATCH_RATE."""
    position, time, velocity = fit[:3]
    ra, dec, rate_ra, rate_dec = sky_motion(exposures[0], wcs, position,
                                            velocity)
    mjd = exposures[0]["mjd"] + time / 86400.0
    best = None
    for obj in known:
        hours = (mjd - obj["mjd"]) * 24
        sep = np.hypot(
            (ra - obj["ra"]) * np.cos(np.radians(dec)) * 3600
            - obj["rate_ra"] * hours,
            (dec - obj["dec"]) * 3600 - obj["rate_dec"] * hours)
        drate = np.hypot(rate_ra - obj["rate_ra"], rate_dec - obj["rate_dec"])
        if (sep <= MATCH_SEP and drate <= MATCH_RATE
                and (best is None or sep < best[1])):
            best = (obj, sep, drate)
    return best


def label_known(known, tracks, tracklets, summaries, det, exposures, wcs):
    """Put the name of its known object in every track's summary and in
    every tracklet ("known"), and list the tracks and unlinked moving
    tracklets under every known object."""
    in_track = set()
    for k, (track, s) in enumerate(zip(tracks, summaries)):
        in_track.update(track["members"].tolist())
        s["known"] = "?" if known is None else "-"
        match = identify(known or [], exposures, wcs, track["fit"])
        if match:
            obj, sep, drate = match
            s["known"] = obj["name"]
            obj["found"].append(f"M{k + 1:03d}")
            print(f"  M{k + 1:03d}  {obj['name']}  V {obj['vmag']}  "
                  f"{sep:.1f}\" and {drate:.2f}\"/hr from the JPL prediction")
        elif known is not None:
            print(f"  M{k + 1:03d}  no known object")
    for k, tracklet in enumerate(tracklets):
        members = tracklet["members"]
        tracklet["known"] = "?" if known is None else "-"
        # a tracklet that is a piece of a track is what the track is
        names = [s["known"] for track, s in zip(tracks, summaries)
                 if set(members.tolist()) <= set(track["members"].tolist())]
        if names:
            tracklet["known"] = next((name for name in names
                                      if name not in ("-", "?")),
                                     tracklet["known"])
            continue
        moved = np.hypot(*tracklet["fit"][2]) * np.ptp(det["t"][members])
        if moved < MOVING or all(j in in_track for j in members):
            continue
        match = identify(known or [], exposures, wcs, tracklet["fit"])
        if match:
            obj, sep, _ = match
            tracklet["known"] = obj["name"]
            obj["found"].append(f"T{k + 1:04d}")
            print(f"  T{k + 1:04d} (in no track)  {obj['name']}  "
                  f"V {obj['vmag']}  {sep:.1f}\" from the JPL prediction")


def write_known(prefix, known):
    """Write the table of known objects."""
    with open(prefix + "_known.txt", "w") as f:
        f.write("#         ra         dec          mjd  rate_ra rate_dec     V"
                "        x        y  n_on  found       name\n"
                "#            (deg)                     (arcsec/hr)          "
                "  (pix, reference frame)\n")
        for obj in known:
            f.write(f"{obj['ra']:12.7f} {obj['dec']:11.7f} {obj['mjd']:12.6f} "
                    f"{obj['rate_ra']:8.2f} {obj['rate_dec']:8.2f} "
                    f"{obj['vmag']:>5s} {obj['x']:8.1f} {obj['y']:8.1f} "
                    f"{obj['n_on']:5d}  {','.join(obj['found']) or '-':10s} "
                    f"{obj['name']}\n")
    print(f"  wrote {prefix}_known.txt")


def write_tracks(prefix, summaries):
    """Write the table of tracks."""
    with open(prefix + "_tracks.txt", "w") as f:
        f.write("# id  ndet nvis       x        y          mjd      vx      vy"
                "          ra         dec  rate_ra rate_dec    rate  trail"
                "  rms_al  rms_ac rms_quad  length  off_ang   minst   peak  known\n"
                "#                   (pix, reference frame)     (pix/hr)   "
                "          (deg)        (arcsec/hr)             (pix) "
                "        (pix)           (pix)    (deg)\n")
        for k, s in enumerate(summaries):
            f.write(f"M{k + 1:03d}  {s['ndet']:4d} {s['nvis']:4d} "
                    f"{s['x']:8.2f} {s['y']:8.2f} {s['mjd']:12.6f} "
                    f"{s['vx']:7.2f} {s['vy']:7.2f} {s['ra']:11.7f} "
                    f"{s['dec']:11.7f} {s['rate_ra']:8.2f} "
                    f"{s['rate_dec']:8.2f} {s['rate']:7.2f} {s['trail']:6.2f} "
                    f"{s['rms_along']:7.2f} {s['rms_across']:7.2f} "
                    f"{s['rms_quad']:8.2f} {s['length']:7.2f} "
                    f"{s['off_angle']:8.1f} {s['minst']:7.2f} "
                    f"{s['peak']:6.1f}  {s['known']}\n")
    print(f"  wrote {prefix}_tracks.txt")


def write_tracklets(prefix, tracks, tracklets, det, pixel_scale):
    """Write the table of single-visit tracklets (link method)."""
    in_track = set()
    for track in tracks:
        in_track.update(track["members"].tolist())
    with open(prefix + "_tracklets.txt", "w") as f:
        f.write("# id    visit ndet        x        y      vx      vy    rate"
                "  moved  in_track  known\n"
                "#                        (pix)         (pix/hr)  (\"/hr)  "
                "(pix)\n")
        for k, tracklet in enumerate(tracklets):
            position, _, velocity = tracklet["fit"][:3]
            members = tracklet["members"]
            moved = np.hypot(*velocity) * np.ptp(det["t"][members])
            linked = all(j in in_track for j in members)
            f.write(f"T{k + 1:04d}  {tracklet['ivisit'] + 1:4d} "
                    f"{len(members):4d} {position[0]:8.2f} {position[1]:8.2f} "
                    f"{velocity[0] * 3600:7.1f} {velocity[1] * 3600:7.1f} "
                    f"{np.hypot(*velocity) * 3600 * pixel_scale:7.2f} "
                    f"{moved:6.1f}  {int(linked):8d}  "
                    f"{tracklet['known']}\n")
    print(f"  wrote {prefix}_tracklets.txt")


def write_tables(prefix, tracks, tracklets, det, exposures, summaries,
                 pixel_scale):
    """Write the track, detection, tracklet and region files."""
    write_tracks(prefix, summaries)
    write_tracklets(prefix, tracks, tracklets, det, pixel_scale)

    row = ("{:5s} {:3d} {:12.6f} {:8.2f} {:8.2f} {:10.1f} {:7.1f} {:5.0f} "
           "{:6.2f} {:7.1f}")
    header = ("# id   exp          mjd        x        y       flux    peak "
              " npix length   angle")

    def detection_rows(f, name, members):
        for j in members:
            e = exposures[det["iexp"][j]]
            f.write(row.format(name, e["num"], e["mjd"], det["x"][j],
                               det["y"][j], det["flux"][j], det["peak"][j],
                               det["npix"][j], det["length"][j],
                               det["angle"][j]))

    with open(prefix + "_detections.txt", "w") as f:
        f.write(header + "    along  across\n")
        for k, track in enumerate(tracks):
            along, across = track["fit"][3:]
            for n, j in enumerate(track["members"]):
                detection_rows(f, f"M{k + 1:03d}", [j])
                f.write(f" {along[n]:7.2f} {across[n]:7.2f}\n")
    print(f"  wrote {prefix}_detections.txt")

    with open(prefix + "_all_detections.txt", "w") as f:
        f.write(header + "  stat\n")
        for j in range(len(det["x"])):
            detection_rows(f, "-", [j])
            f.write(f" {int(det['stat'][j]):5d}\n")
    print(f"  wrote {prefix}_all_detections.txt")

    with open(prefix + ".reg", "w") as f:
        f.write("# Region file format: DS9 version 4.1\nimage\n")
        for k, track in enumerate(tracks):
            members = track["members"]
            position, time, velocity = track["fit"][:3]
            ends = [position + velocity * (det["t"][members].min() - time),
                    position + velocity * (det["t"][members].max() - time)]
            f.write(f"line({ends[0][0]:.2f},{ends[0][1]:.2f},{ends[1][0]:.2f},"
                    f"{ends[1][1]:.2f}) # line=0 1 color=cyan "
                    f"text={{M{k + 1:03d}}}\n")
            for j in members:
                f.write(f"circle({det['x'][j]:.2f},{det['y'][j]:.2f},6) "
                        f"# color=cyan\n")
    print(f"  wrote {prefix}.reg")


def cut_stamps(tracks, cube, med, sig, exposures):
    """The difference image, in sigma, around the predicted position of
    every track in every exposure: per track a dict exposure index ->
    (stamp, extent), without the exposures it is off the frame in."""
    ny, nx = med.shape
    stamps = []
    for track in tracks:
        position, time, velocity = track["fit"][:3]
        mine = {}
        for i, e in enumerate(exposures):
            px, py = position + velocity * (e["t"] - time)
            ix, iy = int(round(px)) - 1, int(round(py)) - 1
            x0, x1 = max(ix - STAMP, 0), min(ix + STAMP + 1, nx)
            y0, y1 = max(iy - STAMP, 0), min(iy + STAMP + 1, ny)
            if x1 <= x0 or y1 <= y0:
                continue
            mine[i] = ((cube[i, y0:y1, x0:x1] - med[y0:y1, x0:x1])
                       / sig[y0:y1, x0:x1],
                       (x0 + 0.5, x1 + 0.5, y0 + 0.5, y1 + 0.5))
        stamps.append(mine)
    return stamps


def plot_tracks(prefix, tracks, summaries, det, stamps, exposures,
                candidates=None):
    """One page per candidate: the difference image, in sigma, around the
    predicted position in every exposure (stamps, from cut_stamps(); one
    row per visit, wrapped at MAX_COLUMNS).  For streak tracks (candidates) a first row has the
    shifted stacks of the NBIN time bins and of the whole sequence."""
    nvisit = max(e["ivisit"] for e in exposures) + 1
    per_visit = [[i for i, e in enumerate(exposures) if e["ivisit"] == v]
                 for v in range(nvisit)]
    rows = [v[c:c + MAX_COLUMNS] for v in per_visit
            for c in range(0, len(v), MAX_COLUMNS)]
    nstack = 1 if candidates else 0
    ncols = max([len(r) for r in rows]
                + ([NBIN + 1] if candidates else []))
    with PdfPages(prefix + ".pdf") as pdf:
        for k, (track, s) in enumerate(zip(tqdm(tracks, desc="plotting",
                                                unit="track"), summaries)):
            found = {det["iexp"][j]: j for j in track["members"]}
            nrows = len(rows) + nstack
            fig, axes = plt.subplots(nrows, ncols, squeeze=False,
                                     figsize=(1.7 * ncols, 1.8 * nrows + 0.7))
            for ax in axes.ravel():
                ax.set_axis_off()
            if candidates:
                c = candidates[k]
                labels = [f"bin {b + 1}" for b in range(len(c["stacks"]) - 1)]
                for b, (img, label) in enumerate(zip(c["stacks"],
                                                     labels + ["all, shifted"])):
                    ax = axes[0, b]
                    ax.set_axis_on()
                    scale = stack_snr(img) / max(np.nanmax(img[STACK_HALF - 2:
                                                               STACK_HALF + 3,
                                                               STACK_HALF - 2:
                                                               STACK_HALF + 3]),
                                                 1e-6)
                    ax.imshow(np.nan_to_num(img) * scale, origin="lower",
                              cmap="gray_r", vmin=STAMP_RANGE[0],
                              vmax=STAMP_RANGE[1])
                    ax.set_xticks([])
                    ax.set_yticks([])
                    ax.set_title(f"{label}  {stack_snr(img):.0f}σ", fontsize=7,
                                 pad=2)
            for v, iexps in enumerate(rows):
                for c, i in enumerate(iexps):
                    ax = axes[v + nstack, c]
                    if i not in stamps[k]:
                        continue
                    stamp, extent = stamps[k][i]
                    ax.set_axis_on()
                    ax.imshow(stamp, origin="lower", cmap="gray_r",
                              vmin=STAMP_RANGE[0], vmax=STAMP_RANGE[1],
                              extent=extent)
                    if i in found:
                        ax.plot(det["x"][found[i]], det["y"][found[i]], "o",
                                mfc="none", mec="#2a78d6", ms=16, mew=0.8)
                    ax.set_xticks([])
                    ax.set_yticks([])
                    ax.set_title(f"{exposures[i]['num']:03d}   "
                                 f"+{exposures[i]['t'] / 3600:.2f} h",
                                 fontsize=8, pad=2)
            fig.suptitle(
                f"M{k + 1:03d}   {s['ndet']} detections in {s['nvis']} time groups"
                f"   ({s['x']:.1f}, {s['y']:.1f})   "
                f"RA {s['ra']:.6f}  Dec {s['dec']:.6f}\n"
                f"rate {s['rate']:.2f}\"/hr  (RA {s['rate_ra']:+.2f}, "
                f"Dec {s['rate_dec']:+.2f})   trail {s['trail']:.1f} pix"
                f"   rms {s['rms_along']:.2f} / {s['rms_across']:.2f} pix"
                f"   minst {s['minst']:.2f}   known: {s['known']}"
                + (f"\nshifted stack {candidates[k]['snr']:.1f}σ, in "
                   f"{candidates[k]['bins_ok']}/{candidates[k]['nbins']} time "
                   f"bins, moves {candidates[k]['det_span']:.1f} pix on the "
                   f"detector" if candidates else ""),
                fontsize=9)
            fig.tight_layout(rect=(0, 0, 1, 0.94))
            pdf.savefig(fig)
            plt.close(fig)
    print(f"  wrote {prefix}.pdf")


def save_state(prefix, state):
    """What update_known() needs to put the JPL names in later: the tracks
    and the figure data, not the images."""
    with gzip.open(prefix + "_state.pkl.gz", "wb", compresslevel=4) as f:
        pickle.dump(state, f)
    print(f"  wrote {prefix}_state.pkl.gz")


def write_names(prefix, known, state):
    """Write the known objects, and write again the files that show their
    names: the tracks, streaks and tracklets tables, the labeled max map
    and the PDF.  The names are already in state (label_known)."""
    tracks, summaries = state["tracks"], state["summaries"]
    write_known(prefix, known)
    write_tracks(prefix, summaries)
    if state["tracklets"]:
        write_tracklets(prefix, tracks, state["tracklets"], state["det"],
                        state["pixel_scale"])
    if state["candidates"] is not None:
        write_streaks(prefix, summaries, state["candidates"])
        plot_maxmap(prefix, state["shade"], state["shape"], tracks,
                    state["det"], len(state["exposures"]), state["dpi"],
                    summaries, labeled_only=True)
    if state["stamps"]:
        plot_tracks(prefix, tracks, summaries, state["det"], state["stamps"],
                    state["exposures"], state["candidates"])


TABLE_COLUMNS = {"_tracks.txt": 21, "_streaks.txt": 8}    # before "known"


def tracks_from_table(filename, exposures):
    """The tracks of a _tracks.txt, as far as label_known() needs them."""
    tracks = []
    with open(filename) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            v = [float(x) for x in line.split()[3:8]]     # x, y, mjd, vx, vy
            tracks.append({
                "members": np.zeros(0, int),
                "fit": (np.array(v[:2]),
                        (v[2] - exposures[0]["mjd"]) * 86400.0,
                        np.array(v[3:]) / 3600)})
    return tracks


def rename_in_table(filename, ncol, names):
    """Replace the last column ("known") of a table, row by row."""
    with open(filename) as f:
        lines = f.read().splitlines()
    names = iter(names)
    for i, line in enumerate(lines):
        if line.strip() and not line.startswith("#"):
            lines[i] = (re.match(rf"(?:\S+\s+){{{ncol}}}", line).group()
                        + next(names))
    with open(filename, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"  wrote {filename}")


def load_state(prefix):
    """The state save_state() wrote, None if there is none."""
    if not os.path.exists(prefix + "_state.pkl.gz"):
        return None
    with gzip.open(prefix + "_state.pkl.gz", "rb") as f:
        return pickle.load(f)


def run_prefix(run_dir):
    """<run_dir>/<out> of a search output directory."""
    found = glob.glob(os.path.join(run_dir, "*_tracks.txt"))
    if len(found) != 1:
        raise SystemExit(f"{run_dir} is not a search output directory (no "
                         f"_tracks.txt)")
    return found[0][:-len("_tracks.txt")]


def run_inputs(run_dir, state=None):
    """Input list, MAT directory and image directory of a finished run:
    those it was made with, else by where it is (WFInn/MOVERS/<run> or
    WFInn/XYM/<run>)."""
    if state and all(os.path.exists(path) for path in state["inputs"]):
        return state["inputs"]
    parent = os.path.dirname(os.path.abspath(run_dir))
    base = os.path.dirname(parent)
    for xym in (os.path.join(base, "XYM"), parent):
        inputs = (os.path.join(xym, "IN.xym2mat.2"), xym,
                  os.path.join(base, "DATA"))
        if all(os.path.exists(path) for path in inputs):
            return inputs
    raise SystemExit(f"cannot find the images and registration of {run_dir}: "
                     f"no XYM/IN.xym2mat.2 and DATA in {base}")


def update_known(run_dir):
    """Ask JPL (again) for the known objects of a finished run and put the
    names in its files, without repeating the search.  True if JPL
    answered; if not, the files are left as they are.

    A run from before the _state.pkl.gz file existed gets the names in its
    _tracks and _streaks tables and a _known.txt; its figures cannot be
    drawn again.
    """
    run_dir = os.path.abspath(run_dir)
    prefix = run_prefix(run_dir)
    state = load_state(prefix)
    exposures = read_exposures(*run_inputs(run_dir, state))
    wcs = image_wcs(exposures[0]["image"])
    if state:
        shape, vmax = state["shape"], state["vmax"]
        tracks, summaries = state["tracks"], state["summaries"]
        tracklets, det = state["tracklets"], state["det"]
    else:
        with fits.open(exposures[0]["image"]) as hdul:
            shape = image_hdu(hdul).shape
        vmax, tracklets, det = VMAX, [], None
        tracks = tracks_from_table(prefix + "_tracks.txt", exposures)
        summaries = [{} for _ in tracks]
    print(f"{run_dir}: {len(tracks)} tracks")
    known = known_objects(exposures, wcs, shape, vmax)
    if known is None:
        print("the files of this run are unchanged")
        return False
    label_known(known, tracks, tracklets, summaries, det, exposures, wcs)
    if state:
        write_names(prefix, known, state)
        return True
    write_known(prefix, known)
    for suffix, ncol in TABLE_COLUMNS.items():
        if os.path.exists(prefix + suffix):
            rename_in_table(prefix + suffix, ncol,
                            [s["known"] for s in summaries])
    print("  this run has no _state.pkl.gz: its figures still show the "
          "tracks without names")
    return True


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--method", choices=["streak", "link"],
                        default="streak",
                        help="streak: lines in the max map of the "
                             "difference images, confirmed exposure by "
                             "exposure (default; best for long continuous "
                             "sequences and faint or slow objects); link: "
                             "per-exposure detections linked into "
                             "tracklets and tracks (short bursts)")
    parser.add_argument("--vmax", type=float, default=VMAX,
                        help=f"fastest motion searched for, arcsec/hr "
                             f"(default {VMAX:g})")
    parser.add_argument("--t-peak", type=float, default=T_PEAK,
                        help=f"peak significance of a detection, link "
                             f"method (default {T_PEAK:g})")
    parser.add_argument("--t-streak", type=float, default=STREAK_T,
                        help=f"max-map significance a streak pixel needs, "
                             f"streak method (default {STREAK_T:g})")
    parser.add_argument("--save-maps", action="store_true",
                        help="streak method: also write the max, "
                             "max-exposure and sum maps (<out>_maps.fits)")
    parser.add_argument("--maxmap-dpi", type=float, default=MAXMAP_DPI,
                        help=f"streak method: resolution of <out>_maxmap.png "
                             f"(default {MAXMAP_DPI:g}; below 300 the map is "
                             f"binned 2x2)")
    parser.add_argument("--no-defect-mask", action="store_true",
                        help="do not find and mask hot/cold detector "
                             "pixels (they matter for dithered exposures)")
    parser.add_argument("--no-plots", action="store_true",
                        help="write the tables only, not the PDF of stamps")
    parser.add_argument("--no-known", action="store_true",
                        help="do not ask JPL for the known objects in the "
                             "field")
    parser.add_argument("--mat-dir", default=".",
                        help="directory holding the MAT.nnn files")
    parser.add_argument("--input-list", default="IN.xym2mat",
                        help="xym2mat input file, for the image numbers")
    parser.add_argument("--data-dir", default="../DATA",
                        help="directory holding the images (any *.fits: "
                             "_cal, _ci2, _ci2_cut, ...); subdirectories "
                             "are searched too")
    parser.add_argument("--out", default="movers",
                        help="prefix of the output files; they go in a new "
                             "directory <out>_YYYYMMDD_HHMMSS")
    args = parser.parse_args(argv)

    # one directory per run, stamped with the start time
    run_dir = f"{args.out}_{datetime.now():%Y%m%d_%H%M%S}"
    prefix = os.path.join(run_dir, os.path.basename(args.out))

    exposures = read_exposures(args.input_list, args.mat_dir, args.data_dir)
    nvisit = max(e["ivisit"] for e in exposures) + 1
    hours = (exposures[-1]["mjd"] - exposures[0]["mjd"]) * 24
    print(f"{len(exposures)} exposures in {nvisit} time groups over "
          f"{hours:.2f} h")
    wcs = image_wcs(exposures[0]["image"])
    pixel_scale = np.sqrt(np.abs(np.linalg.det(
        wcs.pixel_scale_matrix))) * 3600          # arcsec/pix

    cube, med, sig, _ = registered_model(exposures,
                                         defects=not args.no_defect_mask)
    candidates = maps = None
    if args.method == "streak":
        candidates, maps = streak_search(cube, med, sig, exposures, args.vmax,
                                         pixel_scale, args.t_streak)
        det, tracks = streak_tracks(candidates, exposures, args.vmax,
                                    pixel_scale)
        tracklets = []
        summaries = [describe(track, det, exposures, wcs, pixel_scale)
                     for track in tracks]       # already strongest first
    else:
        det = drop_spikes(detect_all(cube, med, sig, exposures,
                                     args.t_peak), exposures)
        det = flag_stationary(det, exposures)
        print(f"{len(det['x'])} detections, {(~det['stat']).sum()} of them "
              f"not stationary")
        linker = Linker(det, exposures, args.vmax, pixel_scale)
        tracklets = linker.tracklets()
        tracks = confirm_link_tracks(linker.tracks(tracklets), det, cube,
                                     med, sig, exposures)
        summaries = [describe(track, det, exposures, wcs, pixel_scale)
                     for track in tracks]
        # most detections first
        order = sorted(range(len(tracks)),
                       key=lambda k: (-summaries[k]["ndet"],
                                      summaries[k]["rms_quad"]))
        tracks = [tracks[k] for k in order]
        summaries = [summaries[k] for k in order]
        print(f"{len(tracklets)} tracklets, {len(tracks)} tracks")

    # everything is written before JPL is asked (known = "?"), so a slow or
    # missing answer costs only the names
    label_known(None, tracks, tracklets, summaries, det, exposures, wcs)
    os.makedirs(run_dir)
    print(f"output directory: {run_dir}")
    write_tables(prefix, tracks, tracklets, det, exposures, summaries,
                 pixel_scale)
    shade = stamps = None
    if args.method == "streak":
        write_streaks(prefix, summaries, candidates)
        shade = maxmap_shade(maps["MAX"], args.maxmap_dpi)
        plot_maxmap(prefix, shade, med.shape, tracks, det, len(exposures),
                    args.maxmap_dpi, summaries)
        if args.save_maps:
            fits.HDUList([fits.PrimaryHDU()] + [
                fits.ImageHDU(maps[name], name=name)
                for name in ("MAX", "IMAX", "SUM")]).writeto(
                    prefix + "_maps.fits")
            print(f"  wrote {prefix}_maps.fits")
    if tracks and not args.no_plots:
        stamps = cut_stamps(tracks, cube, med, sig, exposures)
        plot_tracks(prefix, tracks, summaries, det, stamps, exposures,
                    candidates)
    state = {
        "inputs": tuple(os.path.abspath(path) for path in
                        (args.input_list, args.mat_dir, args.data_dir)),
        "shape": med.shape, "vmax": args.vmax, "dpi": args.maxmap_dpi,
        "pixel_scale": pixel_scale, "tracks": tracks, "det": det,
        "tracklets": tracklets, "summaries": summaries,
        "candidates": candidates, "shade": shade, "stamps": stamps,
        "exposures": [{key: e[key] for key in ("num", "t", "ivisit")}
                      for e in exposures]}
    save_state(prefix, state)
    if args.no_known:
        return

    print("the search is saved; now the names of the known objects")
    known = known_objects(exposures, wcs, med.shape, args.vmax)
    if known is None:
        print(f"to try the JPL lookup again, without the search:\n"
              f"  rumbl --match-known {run_dir}")
        return
    label_known(known, tracks, tracklets, summaries, det, exposures, wcs)
    write_names(prefix, known, state)


if __name__ == "__main__":
    main()
