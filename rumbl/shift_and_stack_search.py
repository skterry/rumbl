#!/usr/bin/env python
"""
Shift-and-stack search for objects too faint for single exposures.

Adds the exposures up along trial motions: at the right one the object falls
on the same pixel every time, and its S/N grows with the square root of the
number of exposures.  Needs at least two visits; a "visit" is a time group
from the exposure times (find_movers.time_groups), not the file name.

  1. register   and subtract the median, as find_movers does
  2. weight     difference images in sigma, clipped at +-ZCLIP
  3. visits     stack each visit along a coarse grid of motions
  4. sequence   stack the visits along a fine grid; keep peaks > --threshold
  5. candidates keep the strongest of those that are the same object
  6. support    measure each one by exposure and visit.  "consistent" = still
                significant without its best visit
  7. null       the same search with reversed motions: what chance finds
  8. identify   match with the known objects JPL has in the field

The default motions are those of the main belt: --rate arcsec/hr, within
--angle of increasing ecliptic longitude.  Hot and cold pixels are masked
as in find_movers, but other slow artifacts fixed to the detector are not
rejected, so be careful with a search at low rates.

Usage (in WFInn/XYM, after the align step):
    python -m rumbl.shift_and_stack_search
        --rate 20 120 --angle 40                other motions
        --known ../MOVERS/movers_.../movers_known.txt   do not ask JPL again
        --no-null                               half the time

Outputs, in a new directory <out>_YYYYMMDD_HHMMSS:
    <out>_tracks.txt   the candidates, consistent ones first ("rumbl
                       --make-movies --run-dir" takes the directory)
    <out>_null.txt     the same for the reversed motions
    <out>_known.txt    the known objects and their signal
    <out>.reg          DS9 regions, in reference-frame pixels
    <out>.pdf, <out>_known.pdf   stacks of the candidates / known objects
"""

import argparse
import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from scipy import ndimage

from . import find_movers as fm
from .find_movers import tqdm


BIN = 2                   # pix; sampling of the search
ZCLIP = 3.0               # sigma; a pixel of one exposure counts no more
RATE = (30.0, 80.0)       # arcsec/hr; motions searched
ANGLE = 25.0              # deg; either side of the central direction
THRESHOLD = 7.0           # signal over noise of a candidate
TOL = 0.5                 # sampled pix; how far a motion of the grid may
#                           put an exposure from the object, across the
#                           motion (within a visit and over the sequence)
ALONG = 2.0               # the grid is this much coarser along the motion,
#                           where the trail is long
BLOCK = 8                 # sampled pix; one candidate motion per block
R_SAME = 16.0             # pix; candidates this close in an exposure are
#                           one
MAX_HITS = 50000          # strongest blocks looked at for candidates
REFINE = 5                # steps either way a hit's velocity is refined by
N_CONTROL = 5000          # places around a candidate its noise is from
#                           (fewer and a candidate near the threshold
#                           comes and goes with the draw)
CONTROL = (15.0, 250.0)   # pix; they are this far from its line
SUPPORT = 2.0             # signal over noise of a visit that supports it
POSITIVE = 1.0            # and of an exposure that is counted positive
MIN_POSITIVE = 3          # exposures a candidate must be positive in
REST = 4.5                # signal over noise a consistent candidate keeps
#                           without its best visit
MATCH_SEP = 10.0          # arcsec; candidate to known object
MATCH_RATE = 15.0         # arcsec/hr; loose, as in find_movers.py: the
#                           rate of an object seen in one visit is poor
STAMP = 20                # pix; half size of the stamps in the PDF
STAMP_RANGE = (-1.5, 6.0)   # their gray scale, in sigma
MAX_PLOTS = 80            # candidates in the PDF
ROWS = 8                  # per page
TINY = 1e-30


def weighted_images(cube, med, sig, nbin):
    """What the stacks are made of, for every exposure.

    Returns a and w, sampled every nbin pixels after a box sum: of the
    clipped difference over the scatter squared, and of one over the
    scatter squared.  The sum of a over any set of pixels and exposures,
    over the square root of the sum of w, is their signal over noise.
    The box is a pixel wider than the sampling, so an object anywhere
    between the samples is in one of them.

    The cube is turned into (exposure - median) / scatter in place, NaN
    where there is no good pixel.
    """
    box = nbin + 1 if nbin % 2 == 0 else nbin + 2
    off = (nbin - 1) // 2
    inv = np.where(np.isfinite(sig) & np.isfinite(med), 1.0 / sig, 0.0)
    inv = inv.astype(np.float32)
    shape = cube[0][off::nbin, off::nbin].shape
    a = np.empty((len(cube),) + shape, np.float32)
    w = np.empty_like(a)
    for i in tqdm(range(len(cube)), desc="weighting", unit="image"):
        cube[i] -= med
        cube[i] *= inv
        bad = ~np.isfinite(cube[i]) | (inv == 0)
        z = np.where(bad, 0.0, np.clip(cube[i], -ZCLIP, ZCLIP))
        a[i] = ndimage.uniform_filter(z * inv, box, mode="constant")[
            off::nbin, off::nbin] * box ** 2
        w[i] = ndimage.uniform_filter(np.where(bad, 0.0, inv ** 2), box,
                                      mode="constant")[
            off::nbin, off::nbin] * box ** 2
        cube[i][bad] = np.nan
    return a, w


def geometry(exposures, shape, nbin, pixel_scale):
    """The times and sizes every step needs.

    Times are in hours from the middle of the sequence (half way between
    the first and the last visit), positions in pixels of the reference
    frame from 0 and velocities in pix/hr, unless it says sampled.
    """
    mjd = np.array([e["mjd"] for e in exposures])
    ivisit = np.array([e["ivisit"] for e in exposures])
    visit_mjd = np.array([mjd[ivisit == v].mean()
                          for v in range(ivisit.max() + 1)])
    mjd0 = 0.5 * (visit_mjd[0] + visit_mjd[-1])
    t = (mjd - mjd0) * 24
    tvis = (visit_mjd - mjd0) * 24
    return {"mjd0": mjd0, "t": t, "tvis": tvis, "ivisit": ivisit,
            "texp": np.mean([e["exptime"] for e in exposures]) / 3600,
            "in_visit": np.abs(t - tvis[ivisit]).max(),
            "nbin": nbin, "off": (nbin - 1) // 2, "shape": shape,
            "pixel_scale": pixel_scale}


def pixel_direction(exposures, wcs, shape, east, north):
    """Unit vector in the reference frame of a direction on the sky, at
    the middle of the frame."""
    ny, nx = shape
    ra, dec = fm.sky_position(exposures[0], wcs, nx / 2, ny / 2)
    step = 10.0 / 3600                                        # deg
    xraw, yraw = wcs.all_world2pix(
        [ra[0], ra[0] + step * east / np.cos(np.radians(dec[0]))],
        [dec[0], dec[0] + step * north], 1)
    x, y = fm.apply_fit(exposures[0]["to_ref"], xraw, yraw)
    vector = np.array([x[1] - x[0], y[1] - y[0]])
    return vector / np.hypot(*vector)


def ecliptic_pa(exposures, wcs, shape):
    """Position angle (deg, east of north) the ecliptic longitude grows
    in at the middle of the frame: where the main belt goes when it is
    not near opposition."""
    ny, nx = shape
    ra, dec = fm.sky_position(exposures[0], wcs, nx / 2, ny / 2)
    here = SkyCoord(ra[0] * u.deg, dec[0] * u.deg)
    ecl = here.barycentricmeanecliptic
    there = SkyCoord(ecl.lon + 1 * u.arcmin, ecl.lat,
                     frame="barycentricmeanecliptic").icrs
    return here.position_angle(there).deg


def velocity_cells(rate, angle, direction, geo):
    """The motions searched, as coarse cells with their fine grids.

    A cell is the range of motions that one set of visit stacks is good
    for: over a visit they differ by less than TOL sampled pixels across
    the motion.  Its fine grid is as close as that over the whole
    sequence.  Both are ALONG times coarser along the motion.
    """
    nbin = geo["nbin"]
    across = np.array([-direction[1], direction[0]])
    half = np.abs(geo["tvis"]).max()
    fine = 2 * TOL * nbin / half                              # pix/hr
    coarse = 2 * TOL * nbin / geo["in_visit"]
    lo, hi = (r / geo["pixel_scale"] for r in rate)
    nring = max(1, int(np.ceil((hi - lo) / (ALONG * coarse))))
    ring = (hi - lo) / nring
    cells = []
    for r in range(nring):
        speed = lo + (r + 0.5) * ring
        arc = 2 * np.radians(angle) * speed
        ncell = max(1, int(np.ceil(arc / coarse)))
        for c in range(ncell):
            theta = np.radians(angle) * (2 * (c + 0.5) / ncell - 1)
            unit = np.cos(theta) * direction + np.sin(theta) * across
            perp = np.array([-unit[1], unit[0]])
            # one step over the edge, so that the cells overlap
            npar = int(np.ceil(ring / (ALONG * fine))) + 1
            nperp = int(np.ceil(arc / ncell / fine)) + 1
            par = (np.arange(npar) - (npar - 1) / 2) * ALONG * fine
            per = (np.arange(nperp) - (nperp - 1) / 2) * fine
            grid = (speed * unit + par[:, None, None] * unit
                    + per[None, :, None] * perp).reshape(-1, 2)
            cells.append({"v": speed * unit, "fine": grid})
    return cells, fine, coarse


def line_offsets(velocity, length):
    """Offsets (x, y) of the pixels of a line of the given length along
    a velocity, centered: one per pixel of its longer side."""
    speed = np.hypot(*velocity)
    if speed == 0 or length < 1:
        return np.zeros(1), np.zeros(1)
    unit = velocity / speed
    major = np.abs(unit).max()
    n = max(1, int(round(length * major)))
    steps = (np.arange(n) - (n - 1) / 2) / major
    return steps * unit[0], steps * unit[1]


def search_cell(cell, a, w, geo, threshold):
    """The best motion of every block of one cell's stacks.

    Returns the signal over noise, the place at the middle of the
    sequence and the velocity of every block above the threshold, and the
    scatter the cell's maps were scaled by.
    """
    nbin, t, ivisit, tvis = geo["nbin"], geo["t"], geo["ivisit"], geo["tvis"]
    nexp, ny, nx = a.shape
    nvis = len(tvis)

    # the visit stacks: canvas[p] += image[p + shift], for the motion in
    # the visit and every pixel of the trail
    vc = cell["v"] / nbin
    kx, ky = line_offsets(vc, np.hypot(*vc) * geo["texp"])
    shifts = []
    for i in range(nexp):
        dt = t[i] - tvis[ivisit[i]]
        shifts.append(set(zip(np.rint(vc[0] * dt + kx).astype(int).tolist(),
                              np.rint(vc[1] * dt + ky).astype(int).tolist())))
    m1 = max(max(abs(dx), abs(dy)) for s in shifts for dx, dy in s)
    h1, w1 = ny + 2 * m1, nx + 2 * m1
    vis_a = np.zeros((nvis, h1, w1), np.float32)
    vis_w = np.zeros_like(vis_a)
    for i in range(nexp):
        for dx, dy in shifts[i]:
            where = (ivisit[i], slice(m1 - dy, m1 - dy + ny),
                     slice(m1 - dx, m1 - dx + nx))
            vis_a[where] += a[i]
            vis_w[where] += w[i]

    fine = cell["fine"]
    shift = np.rint(fine[:, None, :] / nbin
                    * tvis[None, :, None]).astype(int)
    px, py = np.abs(shift[..., 0]).max(), np.abs(shift[..., 1]).max()
    big_a = np.empty((h1 + 2 * py, w1 + 2 * px), np.float32)
    big_w = np.empty_like(big_a)
    snr = np.empty_like(big_a)

    def stack(s):
        big_a.fill(0)
        big_w.fill(0)
        for k in range(nvis):
            where = (slice(py - s[k, 1], py - s[k, 1] + h1),
                     slice(px - s[k, 0], px - s[k, 0] + w1))
            big_a[where] += vis_a[k]
            big_w[where] += vis_w[k]
        np.add(big_w, TINY, out=snr)
        np.sqrt(snr, out=snr)
        np.divide(big_a, snr, out=snr)

    # neighboring samples share pixels, so the maps are put on the scale
    # of their own scatter: that of the cell's central motion
    stack(np.rint(vc[None, :] * tvis[:, None]).astype(int))
    sample = snr[::3, ::3][big_w[::3, ::3] > 0]
    scale = 1.4826 * np.median(np.abs(sample - np.median(sample)))
    limit = threshold * scale

    gpad, nbx = geo["gpad"], geo["nbx"]
    best = np.zeros(geo["nblock"], np.float32)
    best_x = np.zeros(geo["nblock"], np.int32)
    best_y = np.zeros(geo["nblock"], np.int32)
    best_f = np.zeros(geo["nblock"], np.int32)
    done = set()
    for f in range(len(fine)):
        key = shift[f].tobytes()
        if key in done:         # the same stack as an earlier motion
            continue
        done.add(key)
        stack(shift[f])
        if snr.max() <= limit:
            continue
        index = np.flatnonzero(snr > limit)
        value = snr.ravel()[index] / scale
        cy, cx = np.divmod(index, snr.shape[1])
        x0, y0 = cx - px - m1, cy - py - m1
        block = ((y0 + gpad) // BLOCK) * nbx + (x0 + gpad) // BLOCK
        order = np.argsort(value)[::-1]
        block, first = np.unique(block[order], return_index=True)
        pick = order[first]                     # the highest of each block
        better = value[pick] > best[block]
        block, pick = block[better], pick[better]
        best[block] = value[pick]
        best_x[block], best_y[block], best_f[block] = x0[pick], y0[pick], f
    found = np.flatnonzero(best > 0)
    off = geo["off"]
    return {"snr": best[found],
            "x": best_x[found] * nbin + off, "y": best_y[found] * nbin + off,
            "vx": fine[best_f[found], 0], "vy": fine[best_f[found], 1],
            "scale": scale}


def search(cells, a, w, geo, threshold, threads, label):
    """search_cell() of every cell, a few at a time.  Returns the hits of
    all of them as a dict of arrays."""
    with ThreadPoolExecutor(threads) as pool:
        jobs = [pool.submit(search_cell, cell, a, w, geo, threshold)
                for cell in cells]
        for _ in tqdm(as_completed(jobs), total=len(jobs), desc=label,
                      unit="cell"):
            pass
        results = [job.result() for job in jobs]      # in the cells' order
    hits = {name: np.concatenate([r[name] for r in results])
            for name in ("snr", "x", "y", "vx", "vy")}
    return hits, float(np.median([r["scale"] for r in results]))


def distinct(hits, geo):
    """The hits that are different objects, strongest first.

    A hit is dropped when a stronger one is within R_SAME of it in any
    exposure that both are on the frame in (or just off it): it is the
    same object at another motion, or a line that crosses it there.
    """
    order = np.argsort(-hits["snr"], kind="stable")[:MAX_HITS]
    ny, nx = geo["shape"]
    x = hits["x"][order, None] + hits["vx"][order, None] * geo["t"]
    y = hits["y"][order, None] + hits["vy"][order, None] * geo["t"]
    edge = 3 * R_SAME
    on = (x >= -edge) & (x < nx + edge) & (y >= -edge) & (y < ny + edge)
    kept = []
    for n in range(len(order)):
        if kept:
            near = (x[kept] - x[n]) ** 2 + (y[kept] - y[n]) ** 2 < R_SAME ** 2
            if (near & on[kept] & on[n]).any():
                continue
        kept.append(n)
    return {name: values[order[kept]] for name, values in hits.items()}


def track_signal(a, w, geo, x0, y0, vx, vy, offsets):
    """Sums of a and w along a track in every exposure, and the same with
    the whole track moved by each of the offsets (n, 2).  Returns two
    arrays (exposure, n)."""
    nbin, off, t = geo["nbin"], geo["off"], geo["t"]
    nexp, ny, nx = a.shape
    velocity = np.array([vx, vy]) / nbin
    kx, ky = line_offsets(velocity, np.hypot(*velocity) * geo["texp"])
    sum_a = np.zeros((nexp, len(offsets)))
    sum_w = np.zeros_like(sum_a)
    for i in range(nexp):
        cx = (x0 + vx * t[i] + offsets[:, 0] - off) / nbin
        cy = (y0 + vy * t[i] + offsets[:, 1] - off) / nbin
        ix = np.rint(cx[:, None] + kx).astype(int)
        iy = np.rint(cy[:, None] + ky).astype(int)
        ok = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
        ix, iy = np.clip(ix, 0, nx - 1), np.clip(iy, 0, ny - 1)
        sum_a[i] = np.where(ok, a[i][iy, ix], 0).sum(axis=1)
        sum_w[i] = np.where(ok, w[i][iy, ix], 0).sum(axis=1)
    return sum_a, sum_w


def refine(a, w, geo, x0, y0, vx, vy):
    """A better line for a hit that is on the frame in one visit only.

    The search moves the exposures of a visit with the motion of the
    cell, so for such an object every motion of the cell is as good as
    any other and the one that was kept is an accident.  The line
    decides: trial velocities over the size of a cell, through the place
    the hit has at the middle of its exposures and a sample either side
    of it, and the one with the highest signal is taken.  The rate of
    such an object is still poor (a step is about an arcsec/hr).

    A hit with more visits is left alone: the search has fixed its motion
    far better than this could.
    """
    ny, nx = geo["shape"]
    x, y = x0 + vx * geo["t"], y0 + vy * geo["t"]
    on = (x >= 0) & (x < nx) & (y >= 0) & (y < ny)
    if len(set(geo["ivisit"][on])) != 1:
        return x0, y0, vx, vy
    tc = geo["t"][on].mean()
    xc, yc = x0 + vx * tc, y0 + vy * tc
    step = 0.5 * TOL * geo["nbin"] / geo["in_visit"]
    velocity = np.arange(-REFINE, REFINE + 1) * step
    place = np.array([-1, 0, 1]) * geo["nbin"]
    here = np.zeros((1, 2))
    best = (-np.inf,)
    for dvx in velocity:
        for dvy in velocity:
            for dx in place:
                for dy in place:
                    line = (xc + dx - (vx + dvx) * tc,
                            yc + dy - (vy + dvy) * tc, vx + dvx, vy + dvy)
                    sum_a, sum_w = track_signal(a, w, geo, *line, here)
                    value = sum_a.sum() / np.sqrt(sum_w.sum() + TINY)
                    if value > best[0]:
                        best = (value,) + line
    return best[1:]


def measure(a, w, geo, x0, y0, vx, vy, scale, rng):
    """Signal over noise of one track: all of it, visit by visit and
    exposure by exposure.

    The noise is the scatter of the same sum at N_CONTROL places around
    the track, off its line; the map scale of the search if too few of
    them are on the frame.  Returns None if the track is not on the frame.
    """
    unit = np.array([vx, vy]) / np.hypot(vx, vy)
    perp = np.array([-unit[1], unit[0]])
    along = rng.uniform(-CONTROL[1], CONTROL[1], N_CONTROL)
    across = (rng.uniform(CONTROL[0], CONTROL[1], N_CONTROL)
              * rng.choice([-1, 1], N_CONTROL))
    offsets = np.vstack([np.zeros((1, 2)), along[:, None] * unit
                         + across[:, None] * perp])
    sum_a, sum_w = track_signal(a, w, geo, x0, y0, vx, vy, offsets)
    on = sum_w[:, 0] > 0
    if not on.any():
        return None
    total_w = sum_w.sum(axis=0)
    total = sum_a.sum(axis=0) / np.sqrt(total_w + TINY)
    # controls with about the coverage of the track
    control = total[1:][total_w[1:] > 0.5 * total_w[0]]
    zero = 0.0
    if len(control) >= 50:
        zero = np.median(control)
        scale = 1.4826 * np.median(np.abs(control - zero))
    ivisit = geo["ivisit"]
    visits = np.full(len(geo["tvis"]), np.nan)
    for v in range(len(visits)):
        sel = on & (ivisit == v)
        if sel.any():
            visits[v] = (sum_a[sel, 0].sum()
                         / np.sqrt(sum_w[sel, 0].sum()) / scale)
    single = np.full(len(on), np.nan)
    single[on] = sum_a[on, 0] / np.sqrt(sum_w[on, 0]) / scale
    nvis = int(np.isfinite(visits).sum())
    nsup = int((visits[np.isfinite(visits)] >= SUPPORT).sum())
    npos = int((single[on] >= POSITIVE).sum())
    # what is left without the best visit (the best exposure, if it is
    # on the frame in one visit only): a line that crosses something in
    # one visit has nothing left
    if nvis > 1:
        rest = on & (ivisit != np.nanargmax(visits))
    else:
        rest = on & (np.arange(len(on)) != np.nanargmax(single))
    rest = (sum_a[rest, 0].sum() / np.sqrt(sum_w[rest, 0].sum() + TINY)
            / scale)
    t_on = geo["t"][on].mean()
    return {"snr": (total[0] - zero) / scale, "non": int(on.sum()),
            "npos": npos, "nvis": nvis, "nsup": nsup, "visits": visits,
            "rest": rest, "ok": rest >= REST and npos >= MIN_POSITIVE,
            "t": t_on, "x": x0 + vx * t_on, "y": y0 + vy * t_on,
            "x0": x0, "y0": y0, "vx": vx, "vy": vy, "known": "-"}


def candidates(hits, a, w, geo, scale, threshold):
    """The distinct hits that hold up against the noise around them, the
    consistent ones first and then by signal."""
    rng = np.random.default_rng(1)
    hits = distinct(hits, geo)
    for n in range(len(hits["snr"])):
        (hits["x"][n], hits["y"][n], hits["vx"][n],
         hits["vy"][n]) = refine(a, w, geo, hits["x"][n], hits["y"][n],
                                 hits["vx"][n], hits["vy"][n])
    hits = distinct(hits, geo)      # two hits can end on the same object
    rows = []
    for n in range(len(hits["snr"])):
        row = measure(a, w, geo, hits["x"][n], hits["y"][n], hits["vx"][n],
                      hits["vy"][n], scale, rng)
        if (row is not None and row["snr"] >= threshold
                and row["npos"] >= MIN_POSITIVE):
            rows.append(row)
    return sorted(rows, key=lambda row: (not row["ok"], -row["snr"]))


def add_sky(rows, exposures, wcs, geo):
    """RA, Dec, rates and MJD of every row, at the middle of the
    exposures it is on the frame in."""
    for row in rows:
        ra, dec, rate_ra, rate_dec = fm.sky_motion(
            exposures[0], wcs, (row["x"] + 1, row["y"] + 1),
            (row["vx"] / 3600, row["vy"] / 3600))
        row.update(ra=ra, dec=dec, rate_ra=rate_ra, rate_dec=rate_dec,
                   mjd=geo["mjd0"] + row["t"] / 24,
                   rate=np.hypot(row["vx"], row["vy"]) * geo["pixel_scale"],
                   pa=np.degrees(np.arctan2(rate_ra, rate_dec)) % 360)


def read_known(filename):
    """The known objects of a find_movers.py <out>_known.txt."""
    known = []
    with open(filename) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split(None, 10)
            known.append({"ra": float(p[0]), "dec": float(p[1]),
                          "mjd": float(p[2]), "rate_ra": float(p[3]),
                          "rate_dec": float(p[4]), "vmag": p[5],
                          "name": p[10].strip()})
    return known


def known_tracks(known, exposures, wcs, a, w, geo, scale):
    """Line of every known object through the reference frame, from the
    JPL place and rates, and the signal along it.  Returns the objects
    that are on the frame in some exposure."""
    rng = np.random.default_rng(2)
    mjd = np.array([e["mjd"] for e in exposures])
    to_ref = exposures[0]["to_ref"]
    on_frame = []
    for obj in known:
        hours = (mjd - obj["mjd"]) * 24
        xraw, yraw = wcs.all_world2pix(
            obj["ra"] + obj["rate_ra"] * hours / 3600
            / np.cos(np.radians(obj["dec"])),
            obj["dec"] + obj["rate_dec"] * hours / 3600, 1, quiet=True)
        x, y = fm.apply_fit(to_ref, xraw, yraw)
        use = np.ones(len(x), bool)
        if len(to_ref) > 2:
            # off the detector the distortion is not defined (-9999): the
            # linear fit alone there, as in find_movers.py.  That is good
            # to the size of the correction only, so the line is fitted
            # to the exposures the object is on the detector in
            off = to_ref[2].forward(xraw, yraw)[0] == -9999
            x[off], y[off] = fm.apply_fit(to_ref[:2], xraw[off], yraw[off])
            if (~off).sum() >= 2:
                use = ~off
        vx, x0 = np.polyfit(geo["t"][use], x[use] - 1, 1)
        vy, y0 = np.polyfit(geo["t"][use], y[use] - 1, 1)
        row = measure(a, w, geo, x0, y0, vx, vy, scale, rng)
        if row is not None:
            obj.update(row=row, found="-")
            on_frame.append(obj)
    return on_frame


def identify(rows, known, geo):
    """Put the name of its known object in every candidate, and the
    candidate in the known object."""
    for k, row in enumerate(rows):
        best = None
        for obj in known:
            line = obj["row"]
            sep = np.hypot(line["x0"] + line["vx"] * row["t"] - row["x"],
                           line["y0"] + line["vy"] * row["t"] - row["y"])
            drate = np.hypot(line["vx"] - row["vx"], line["vy"] - row["vy"])
            if (sep * geo["pixel_scale"] <= MATCH_SEP
                    and drate * geo["pixel_scale"] <= MATCH_RATE
                    and (best is None or sep < best[1])):
                best = (obj, sep)
        if best:
            row["known"] = best[0]["name"]
            if best[0]["found"] == "-":
                best[0]["found"] = f"S{k + 1:03d}"


def visit_columns(row):
    return " ".join(f"{v:6.1f}" if np.isfinite(v) else "     -"
                    for v in row["visits"])


def write_tracks(filename, rows, nvisit):
    """Write a table of candidates."""
    with open(filename, "w") as f:
        f.write("# id   non nvis       x        y          mjd      vx      vy"
                "          ra         dec  rate_ra rate_dec    rate     pa"
                "     snr   rest npos nsup  ok  "
                + " ".join(f"   v{v + 1:02d}" for v in range(nvisit))
                + "  known\n"
                "#                   (pix, reference frame)     (pix/hr)   "
                "          (deg)        (arcsec/hr)      (deg)\n")
        for k, row in enumerate(rows):
            f.write(f"S{k + 1:03d}  {row['non']:4d} {row['nvis']:4d} "
                    f"{row['x'] + 1:8.2f} {row['y'] + 1:8.2f} "
                    f"{row['mjd']:12.6f} {row['vx']:7.2f} {row['vy']:7.2f} "
                    f"{row['ra']:11.7f} {row['dec']:11.7f} "
                    f"{row['rate_ra']:8.2f} {row['rate_dec']:8.2f} "
                    f"{row['rate']:7.2f} {row['pa']:6.1f} {row['snr']:7.1f} "
                    f"{row['rest']:6.1f} {row['npos']:4d} {row['nsup']:4d} "
                    f"{int(row['ok']):3d}  "
                    f"{visit_columns(row)}  {row['known']}\n")
    print(f"  wrote {filename}")


def write_known(filename, known, nvisit):
    """Write the table of known objects on the frame."""
    with open(filename, "w") as f:
        f.write("#     V  rate_ra rate_dec  non     snr   rest npos nsup  "
                + " ".join(f"   v{v + 1:02d}" for v in range(nvisit))
                + "  found  name\n"
                "#        (arcsec/hr)\n")
        for obj in known:
            row = obj["row"]
            f.write(f"{obj['vmag']:>7s} {obj['rate_ra']:8.2f} "
                    f"{obj['rate_dec']:8.2f} {row['non']:4d} "
                    f"{row['snr']:7.1f} {row['rest']:6.1f} {row['npos']:4d} "
                    f"{row['nsup']:4d}  "
                    f"{visit_columns(row)}  {obj['found']:5s}  "
                    f"{obj['name']}\n")
    print(f"  wrote {filename}")


def write_region(filename, rows, geo):
    """DS9 regions on the reference frame: the line of every candidate
    over the exposures it is on the frame in."""
    ny, nx = geo["shape"]
    with open(filename, "w") as f:
        f.write("# Region file format: DS9 version 4.1\nimage\n")
        for k, row in enumerate(rows):
            x = row["x0"] + row["vx"] * geo["t"] + 1
            y = row["y0"] + row["vy"] * geo["t"] + 1
            on = (x >= 1) & (x <= nx) & (y >= 1) & (y <= ny)
            if not on.any():
                continue
            color = ("green" if row["known"] != "-" else
                     "cyan" if row["ok"] else "yellow")
            f.write(f"line({x[on][0]:.2f},{y[on][0]:.2f},{x[on][-1]:.2f},"
                    f"{y[on][-1]:.2f}) # line=0 1 color={color} "
                    f"text={{S{k + 1:03d}}}\n")
    print(f"  wrote {filename}")


def stamps(row, cube, geo):
    """Stack of the exposures along a candidate's motion, around it: all
    of them and visit by visit, in sigma per pixel."""
    size = 2 * STAMP + 1
    ny, nx = geo["shape"]
    cut = np.full((len(cube), size, size), np.nan, np.float32)
    for i in range(len(cube)):
        x = int(round(row["x0"] + row["vx"] * geo["t"][i])) - STAMP
        y = int(round(row["y0"] + row["vy"] * geo["t"][i])) - STAMP
        xs, ys = max(x, 0), max(y, 0)
        xe, ye = min(x + size, nx), min(y + size, ny)
        if xe > xs and ye > ys:
            cut[i, ys - y:ye - y, xs - x:xe - x] = cube[i, ys:ye, xs:xe]

    def stack(sel):
        n = np.isfinite(cut[sel]).sum(axis=0)
        total = np.nansum(cut[sel], axis=0)
        return np.where(n > 0, total / np.sqrt(np.maximum(n, 1)), np.nan)

    everything = np.ones(len(cube), bool)
    return [stack(everything)] + [stack(geo["ivisit"] == v)
                                  for v in range(len(geo["tvis"]))]


def plot_stamps(filename, rows, titles, sides, cube, geo):
    """One row of stamps per track, with its title (two lines) over the
    first stamp and its side label left of it."""
    rows = rows[:MAX_PLOTS]
    nvis = len(geo["tvis"])
    with PdfPages(filename) as pdf:
        for start in range(0, len(rows), ROWS):
            page = rows[start:start + ROWS]
            fig, axes = plt.subplots(len(page), nvis + 1, squeeze=False,
                                     figsize=(1.9 * (nvis + 1),
                                              2.2 * len(page)))
            for r, row in enumerate(page):
                for c, image in enumerate(stamps(row, cube, geo)):
                    ax = axes[r, c]
                    ax.set_xticks([])
                    ax.set_yticks([])
                    # smoothed to the eye's benefit: the trail is faint
                    shown = ndimage.gaussian_filter(np.nan_to_num(image), 1.0)
                    ax.imshow(shown * 2.0, origin="lower", cmap="gray_r",
                              vmin=STAMP_RANGE[0], vmax=STAMP_RANGE[1],
                              extent=(-STAMP - 0.5, STAMP + 0.5,
                                      -STAMP - 0.5, STAMP + 0.5))
                    if c == 0:
                        ax.set_title(titles[start + r], fontsize=7,
                                     loc="left")
                        ax.set_ylabel(sides[start + r], fontsize=7)
                    else:
                        v = row["visits"][c - 1]
                        ax.set_title(f"visit {c}: {v:.1f}" if np.isfinite(v)
                                     else f"visit {c}: off", fontsize=7)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
    print(f"  wrote {filename}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--rate", type=float, nargs=2, default=RATE,
                        metavar=("MIN", "MAX"),
                        help=f"motions searched, arcsec/hr "
                             f"(default {RATE[0]:g} {RATE[1]:g})")
    parser.add_argument("--angle", type=float, default=ANGLE,
                        help=f"and within this of the central direction, "
                             f"deg (default {ANGLE:g})")
    parser.add_argument("--pa", type=float, default=None,
                        help="central direction, deg east of north "
                             "(default: growing ecliptic longitude)")
    parser.add_argument("--threshold", type=float, default=THRESHOLD,
                        help=f"signal over noise of a candidate "
                             f"(default {THRESHOLD:g})")
    parser.add_argument("--bin", type=int, default=BIN,
                        help=f"sampling of the search, pix (default {BIN}); "
                             f"1 is the most sensitive and 16 times slower")
    parser.add_argument("--threads", type=int,
                        default=max(1, (os.cpu_count() or 2) - 2),
                        help="cells searched at a time (default: the "
                             "processors but two)")
    parser.add_argument("--no-null", action="store_true",
                        help="do not search the reversed motions")
    parser.add_argument("--known", default=None, metavar="FILE",
                        help="known objects from this find_movers.py "
                             "<out>_known.txt instead of querying JPL")
    parser.add_argument("--no-known", action="store_true",
                        help="do not look for the known objects")
    parser.add_argument("--no-plots", action="store_true",
                        help="write the tables only, not the PDF of stamps")
    parser.add_argument("--mat-dir", default=".",
                        help="directory holding the MAT.nnn files")
    parser.add_argument("--input-list", default="IN.xym2mat",
                        help="xym2mat input file, for the image numbers")
    parser.add_argument("--data-dir", default="../DATA",
                        help="directory holding the images (any *.fits: "
                             "_cal, _ci2, _ci2_cut, ...); subdirectories "
                             "are searched too")
    parser.add_argument("--out", default="sas",
                        help="prefix of the output files; they go in a new "
                             "directory <out>_YYYYMMDD_HHMMSS")
    args = parser.parse_args()

    run_dir = f"{args.out}_{datetime.now():%Y%m%d_%H%M%S}"
    prefix = os.path.join(run_dir, os.path.basename(args.out))

    exposures = fm.read_exposures(args.input_list, args.mat_dir, args.data_dir)
    if len({e["ivisit"] for e in exposures}) < 2:
        raise SystemExit("all the exposures are in one time group: this "
                         "search needs at least two (use the streak search "
                         "of rumbl)")
    wcs = fm.image_wcs(exposures[0]["image"])
    pixel_scale = np.sqrt(np.abs(np.linalg.det(
        wcs.pixel_scale_matrix))) * 3600          # arcsec/pix
    cube, med, sig, _ = fm.registered_model(exposures)
    shape = cube.shape[1:]
    geo = geometry(exposures, shape, args.bin, pixel_scale)
    nvisit = len(geo["tvis"])
    print(f"{len(exposures)} exposures in {nvisit} visits over "
          f"{geo['t'][-1] - geo['t'][0]:.2f} h")
    a, w = weighted_images(cube, med, sig, args.bin)
    del med, sig

    pa = ecliptic_pa(exposures, wcs, shape) if args.pa is None else args.pa
    direction = pixel_direction(exposures, wcs, shape, np.sin(np.radians(pa)),
                                np.cos(np.radians(pa)))
    cells, fine, coarse = velocity_cells(args.rate, args.angle, direction, geo)
    nfine = sum(len(cell["fine"]) for cell in cells)
    print(f"motions: {args.rate[0]:g} to {args.rate[1]:g} arcsec/hr within "
          f"{args.angle:g} deg of PA {pa:.1f}"
          f"{' (the ecliptic)' if args.pa is None else ''}: {nfine} in "
          f"{len(cells)} cells, {fine * pixel_scale:.2f} arcsec/hr apart "
          f"across the motion")
    # blocks of the place at the middle of the sequence, which can be off
    # the frame by what the fastest motion covers in half of it
    fastest = max(np.hypot(*cell["fine"].T).max() for cell in cells)
    geo["gpad"] = int(fastest / args.bin * (np.abs(geo["tvis"]).max()
                                            + 2 * geo["in_visit"])) + 64
    geo["nbx"] = (a.shape[2] + 2 * geo["gpad"]) // BLOCK + 1
    geo["nblock"] = geo["nbx"] * ((a.shape[1] + 2 * geo["gpad"]) // BLOCK + 1)

    # before the search, which is long: a run that gets no answer says so
    # at once
    known = None
    if args.known:
        known = read_known(args.known)
    elif not args.no_known:
        known = fm.known_objects(exposures, wcs, shape, args.rate[1])

    hits, scale = search(cells, a, w, geo, args.threshold, args.threads,
                         "searching")
    rows = candidates(hits, a, w, geo, scale, args.threshold)
    add_sky(rows, exposures, wcs, geo)
    print(f"{len(hits['snr'])} blocks above {args.threshold:g}: {len(rows)} "
          f"candidates, {sum(row['ok'] for row in rows)} of them consistent "
          f"from visit to visit")

    null = None
    if not args.no_null:
        for cell in cells:
            cell["v"], cell["fine"] = -cell["v"], -cell["fine"]
        hits, null_scale = search(cells, a, w, geo, args.threshold,
                                  args.threads, "reversed")
        null = candidates(hits, a, w, geo, null_scale, args.threshold)
        add_sky(null, exposures, wcs, geo)
        consistent = [row["snr"] for row in null if row["ok"]]
        print(f"reversed motions: {len(null)} candidates, {len(consistent)} "
              f"of them consistent"
              + (f", the strongest at {max(consistent):.1f}"
                 if consistent else ""))

    if known is not None:
        known = known_tracks(known, exposures, wcs, a, w, geo, scale)
        identify(rows, known, geo)
        for obj in known:
            print(f"  {obj['name']}  V {obj['vmag']}  on the frame in "
                  f"{obj['row']['non']} exposures: signal over noise "
                  f"{obj['row']['snr']:.1f} at the JPL place, "
                  + ("not found" if obj["found"] == "-"
                     else f"found as {obj['found']}"))
    elif not args.no_known:
        for row in rows:
            row["known"] = "?"
    new = [k for k, row in enumerate(rows)
           if row["ok"] and row["known"] == "-"]
    if known is not None:
        print(f"{len(new)} consistent candidates are no known object"
              + (": " + " ".join(f"S{k + 1:03d}" for k in new[:20])
                 + (" ..." if len(new) > 20 else "") if new else ""))

    os.makedirs(run_dir)
    print(f"output directory: {run_dir}")
    write_tracks(prefix + "_tracks.txt", rows, nvisit)
    if null is not None:
        write_tracks(prefix + "_null.txt", null, nvisit)
    if known is not None:
        write_known(prefix + "_known.txt", known, nvisit)
    write_region(prefix + ".reg", rows, geo)
    if rows and not args.no_plots:
        plot_stamps(
            prefix + ".pdf", rows,
            [f"S{k + 1:03d}  S/N {row['snr']:.1f}  rest {row['rest']:.1f}\n"
             f"{row['rate']:.1f}\"/hr  PA {row['pa']:.0f}"
             for k, row in enumerate(rows)],
            ["" if row["known"] in "-?" else row["known"] for row in rows],
            cube, geo)
    if known and not args.no_plots:
        # what a real object looks like, and how faint: the same stamps
        # along the JPL lines
        plot_stamps(
            prefix + "_known.pdf", [obj["row"] for obj in known],
            [f"{obj['name']}\nV {obj['vmag']}  S/N {obj['row']['snr']:.1f}  "
             f"rest {obj['row']['rest']:.1f}" for obj in known],
            ["not found" if obj["found"] == "-" else obj["found"]
             for obj in known], cube, geo)


if __name__ == "__main__":
    main()
