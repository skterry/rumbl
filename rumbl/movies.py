"""
DS9 movies of the moving objects of a search (rumbl --make-movies).

    rumbl --make-movies                  every object in movers_tracks.txt
    rumbl --make-movies M001 M003        only these
    rumbl --make-movies M001 --half 300  larger cutouts
The search is --run-dir, else the newest one in or below the current
directory (--detector chooses between several detectors).

Outputs per object, in the search's directory:
    movers_M001_movie_withReg.fits        cube, one plane per exposure
    movers_M001_movie_diff_withReg.fits   the same, minus the median and over
                                          the scatter of all the exposures
                                          (in sigma; the stars cancel)
    movers_M001_frames_withReg.fits       the planes as image extensions
    movers_M001_frames_diff_withReg.fits
    movers_M001_frames_withReg.reg        circles the object in every frame
                                          (of both _frames files)
With more than MAX_FRAMES (90) exposures the _frames files come in parts,
movers_M001_frames_part1_withReg.fits, ..._part2_..., because DS9 quits on
more frames; the cubes are always whole.

The exposures are registered and their median level is taken out.  The
cutout stays in place, so the stars stand still and the object moves; it
jumps when the object would leave it and at a new visit (time group, see
find_movers.time_groups).  Exposures with the object off the detector are
left out.

Tracklets (T0001, link method) are made only if asked for, with the
exposures of their own visit.

To play (the region file only works with the frames):
    ds9 -multiframe $PWD/movers_M001_frames_withReg.fits \\
        -regions load all $PWD/movers_M001_frames_withReg.reg \\
        -scale limits -0.1 0.4 -lock scalelimits yes -lock frame image \\
        -single -zoom to fit -blink interval 0.4 -blink yes
    ds9 -multiframe $PWD/movers_M001_frames_diff_withReg.fits \\
        -regions load all $PWD/movers_M001_frames_withReg.reg \\
        -scale limits -3 12 -lock scalelimits yes -lock frame image \\
        -single -zoom to fit -blink interval 0.4 -blink yes
    ds9 $PWD/movers_M001_movie_diff_withReg.fits -scale limits -3 12 \\
        -cube interval 0.4 -cube play
Use full paths, and quit a DS9 that is already open: on a Mac it ignores
the options.

Cube header, for plane nnn (the frames have the same without nnn): EXPnnn
image number, MJDnnn mid-exposure, XLOnnn/YLOnnn reference pixel of the
cutout's first pixel, XOBnnn/YOBnnn the object in cutout pixels.  The WCS of
the frames is the offset from the object, in pixels.
"""
import fnmatch
import glob
import itertools
import os
import re
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.io import fits
from scipy import ndimage

from .find_movers import (apply_fit, load_state, read_exposures, read_image,
                          STAMP_RANGE, run_inputs, run_prefix, tqdm)

HALF = 150                # pix; the cutouts are 2*HALF+1 on a side
RADIUS = 8                # pix; the circle that marks the object
SUFFIX = "_withReg"       # on every output
WORKERS = 4               # images read and cut at the same time
MAX_BYTES = 3e9           # of cutouts in memory; more are done in batches
MAX_FRAMES = 90           # extensions per _frames file: DS9 8.5 quits
#                           silently on -multiframe with more than 90


def read_tracks(filename):
    """Name, reference position, MJD and velocity (pix/hr) of every track."""
    tracks = []
    with open(filename) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split()
            tracks.append({"name": parts[0], "visit": None,
                           "x": float(parts[3]), "y": float(parts[4]),
                           "mjd": float(parts[5]),
                           "vx": float(parts[6]), "vy": float(parts[7])})
    return tracks


def read_tracklets(filename):
    """Name, visit (from 0), N detections, reference position and velocity
    (pix/hr) of every tracklet.  The MJD is not in the table: see
    tracklet_epoch()."""
    tracklets = []
    with open(filename) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split()
            tracklets.append({"name": parts[0], "visit": int(parts[1]) - 1,
                              "ndet": int(parts[2]),
                              "x": float(parts[3]), "y": float(parts[4]),
                              "mjd": None,
                              "vx": float(parts[5]), "vy": float(parts[6])})
    return tracklets


def position_at(track, mjd):
    """Reference position of the object on its fitted line."""
    hours = (mjd - track["mjd"]) * 24.0
    return track["x"] + track["vx"] * hours, track["y"] + track["vy"] * hours


def tracklet_epoch(tracklet, exposures, detections):
    """MJD that the position of a tracklet is for.

    Only for a search without a _state.pkl.gz file, which has it.  It is
    the mean time of the tracklet's detections, and those are in ndet of
    the exposures of its visit: of all such sets of exposures, take the one
    whose moving detections are closest to the line.  (A tracklet that hardly moves
    fits several sets as well, but then the time does not matter.)

    detections has the image number, x, y and stat of every row of
    <out>_all_detections.txt.
    """
    num, x, y, stat = detections.T
    in_visit = [e for e in exposures if e["ivisit"] == tracklet["visit"]]
    best, best_miss = None, np.inf
    for chosen in itertools.combinations(in_visit, tracklet["ndet"]):
        trial = dict(tracklet, mjd=np.mean([e["mjd"] for e in chosen]))
        miss = 0.0
        for e in chosen:
            moving = (num == e["num"]) & (stat == 0)
            if not moving.any():
                miss = np.inf
                break
            xfit, yfit = position_at(trial, e["mjd"])
            miss += np.min((x[moving] - xfit) ** 2 + (y[moving] - yfit) ** 2)
        if miss < best_miss:
            best, best_miss = trial["mjd"], miss
    if best is None:
        raise SystemExit(f"cannot find the detections of {tracklet['name']}")
    return best


def write_cube(filename, cube, track, exposures, corners, kind):
    """Write one movie cube, with the header described above."""
    header = fits.Header()
    header["OBJECT"] = track["name"]
    header["CONTENT"] = kind
    header["HALF"] = ((cube.shape[1] - 1) // 2, "half size of the cutouts")
    header["COMMENT"] = ("one plane per exposure; the cutout stays in place "
                         "until XLO/YLO change")
    for k, (e, (xlo, ylo)) in enumerate(zip(exposures, corners)):
        xobj, yobj = position_at(track, e["mjd"])
        header[f"EXP{k + 1:03d}"] = (e["num"], "image number")
        header[f"MJD{k + 1:03d}"] = (round(e["mjd"], 7), "mid-exposure MJD")
        header[f"XLO{k + 1:03d}"] = (xlo, "reference x of cube pixel 1")
        header[f"YLO{k + 1:03d}"] = (ylo, "reference y of cube pixel 1")
        header[f"XOB{k + 1:03d}"] = (round(xobj - xlo + 1, 2), "object, cube x")
        header[f"YOB{k + 1:03d}"] = (round(yobj - ylo + 1, 2), "object, cube y")
    fits.writeto(filename, cube, header, overwrite=True)
    print(f"  wrote {filename}")


def write_frames(filename, cube, track, exposures, corners, kind):
    """The cube as one image extension per exposure, for ds9 -multiframe.

    The WCS of every extension is the offset in pixels from where the
    fitted line puts the object, so a region at (0,0) is on the object in
    all of them.
    """
    primary = fits.PrimaryHDU()
    primary.header["OBJECT"] = track["name"]
    primary.header["CONTENT"] = kind
    hdus = [primary]
    for plane, e, (xlo, ylo) in zip(cube, exposures, corners):
        xobj, yobj = position_at(track, e["mjd"])
        xobj, yobj = round(xobj - xlo + 1, 2), round(yobj - ylo + 1, 2)
        header = fits.Header()
        header["EXTNAME"] = f"EXP{e['num']:03d}"
        header["OBJECT"] = (f"{track['name']} image {e['num']} "
                            f"visit {e['ivisit'] + 1}")
        header["EXPNUM"] = (e["num"], "image number")
        header["MJD"] = (round(e["mjd"], 7), "mid-exposure MJD")
        header["VISIT"] = e["visit"]
        header["XLO"] = (xlo, "reference x of pixel 1")
        header["YLO"] = (ylo, "reference y of pixel 1")
        header["XOBJ"] = (xobj, "object, x")
        header["YOBJ"] = (yobj, "object, y")
        header["CTYPE1"] = ("DX", "offset from the object")
        header["CTYPE2"] = ("DY", "offset from the object")
        header["CUNIT1"] = "pixel"
        header["CUNIT2"] = "pixel"
        header["CRPIX1"] = xobj
        header["CRPIX2"] = yobj
        header["CRVAL1"] = 0.0
        header["CRVAL2"] = 0.0
        header["CDELT1"] = 1.0
        header["CDELT2"] = 1.0
        hdus.append(fits.ImageHDU(plane, header))
    fits.HDUList(hdus).writeto(filename, overwrite=True)
    print(f"  wrote {filename}")


def write_region(filename):
    """A circle on the object, in the WCS of the write_frames() files."""
    with open(filename, "w") as f:
        f.write("# Region file format: DS9 version 4.1\nlinear\n")
        f.write(f"circle(0,0,{RADIUS}) # color=cyan\n")
    print(f"  wrote {filename}")


def find_run(base=".", detectors=None):
    """The search output directory to use: base itself, else the newest
    search below it."""
    if glob.glob(os.path.join(base, "*_tracks.txt")):
        return base
    newest = {}                       # directory of the runs -> newest run
    for pattern in ("movers_*", "MOVERS/movers_*", "WFI*/MOVERS/movers_*"):
        for path in glob.glob(os.path.join(base, pattern)):
            if not glob.glob(os.path.join(path, "*_tracks.txt")):
                continue
            # .../WFInn/MOVERS/movers_* -> nn
            det = re.fullmatch(r"WFI(\d\d)",
                               os.path.abspath(path).split(os.sep)[-3])
            if detectors and (not det or int(det.group(1)) not in detectors):
                continue
            parent = os.path.dirname(path)
            newest[parent] = max(path, newest.get(parent, path))
    if not newest:
        raise SystemExit(f"no search output (movers_*/..._tracks.txt) in or "
                         f"below {os.path.abspath(base)}; give it with "
                         f"--run-dir")
    if len(newest) > 1:
        raise SystemExit(
            "there are searches of several detectors here; choose one with "
            "--detector or --run-dir:\n  "
            + "\n  ".join(sorted(newest.values())))
    return next(iter(newest.values()))


def choose(prefix, ids):
    """The tracks asked for (all of them without ids).  ids can be
    separated by commas and have wildcards ("M00*", in quotes)."""
    tracks = read_tracks(prefix + "_tracks.txt")
    ids = [i.upper() for text in ids for i in text.split(",") if i]
    if not ids:
        if not tracks:
            raise SystemExit(f"no tracks in {prefix}_tracks.txt")
        return tracks
    # a shift_and_stack_search.py directory has tracks only
    if os.path.exists(prefix + "_tracklets.txt"):
        tracks += read_tracklets(prefix + "_tracklets.txt")
    missing = [i for i in ids
               if not fnmatch.filter([t["name"] for t in tracks], i)]
    if missing:
        raise SystemExit(f"not in {prefix}_tracks.txt: {' '.join(missing)}")
    return [t for t in tracks
            if any(fnmatch.fnmatchcase(t["name"], i) for i in ids)]


def on_detector(track, exposure, shape):
    """True if the fitted line has the object on this exposure's image."""
    x, y = position_at(track, exposure["mjd"])
    xraw, yraw = apply_fit(exposure["to_raw"], np.atleast_1d(x),
                           np.atleast_1d(y))
    return bool(1 <= xraw[0] <= shape[1] and 1 <= yraw[0] <= shape[0])


def plan(track, exposures, shape, half):
    """Where the cutouts of a track are: a list of (exposure indices, first
    reference pixel x, y), one per place, in time order.

    The exposures are those with the object on the detector (a tracklet:
    of its own visit).  Each visit is cut into equal stretches of time
    short enough that the object stays 2 RADIUS inside the cutout."""
    places = []
    for v in sorted({e["ivisit"] for e in exposures}):
        if track["visit"] not in (None, v):
            continue
        shown = [i for i, e in enumerate(exposures)
                 if e["ivisit"] == v and on_detector(track, e, shape)]
        if not shown:
            continue
        mjd = np.array([exposures[i]["mjd"] for i in shown])
        span = np.ptp(mjd)
        travel = max(abs(track["vx"]), abs(track["vy"])) * span * 24
        n = max(1, int(np.ceil(travel / (2 * (half - 2 * RADIUS)))))
        part = np.minimum((mjd - mjd[0]) / max(span, 1e-9) * n,
                          n - 1).astype(int)
        for k in np.unique(part):
            t = mjd[part == k]
            x, y = position_at(track, 0.5 * (t.min() + t.max()))
            places.append(([i for i, p in zip(shown, part) if p == k],
                           int(round(x)) - half, int(round(y)) - half))
    return places


def cut(exposures, corners, size):
    """Every exposure at every corner (first reference pixel x, y): a list
    of cubes.  All the exposures, because the median needs them."""
    cubes = [np.empty((len(exposures), size, size), np.float32)
             for _ in corners]

    def one(i):
        e = exposures[i]
        # SCI as it is (no DQ mask) for _cal.fits with a DQ extension; in
        # asdf2fits images the -100 / 10001 placeholder pixels are NaN
        image = read_image(e["image"], use_dq=False)
        image -= np.nanmedian(image[::4, ::4])
        for cube, (xlo, ylo) in zip(cubes, corners):
            yref, xref = np.mgrid[ylo:ylo + size, xlo:xlo + size].astype(float)
            xraw, yraw = apply_fit(e["to_raw"], xref, yref)
            cube[i] = ndimage.map_coordinates(
                image, [yraw - 1, xraw - 1], order=1, mode="constant",
                cval=np.nan)

    with ThreadPoolExecutor(WORKERS) as pool:
        for _ in tqdm(pool.map(one, range(len(exposures))),
                      total=len(exposures), desc="cutting", unit="image"):
            pass
    return cubes


def write_movies(prefix, track, exposures, places, cubes, half):
    """The five files of one object; returns the pixel noise of the
    exposures (the robust scatter of the cutouts, sky taken out)."""
    name = track["name"]
    planes, where, movie, diff = [], [], [], []
    for (shown, xlo, ylo), cube in zip(places, cubes):
        with warnings.catch_warnings():    # pixels off the detector: all NaN
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(cube, axis=0)
            sig = 1.4826 * np.nanmedian(np.abs(cube - med), axis=0)
            # as in find_movers.py: do not trust very small scatters
            sig = np.maximum(sig, 0.5 * np.nanmedian(sig))
        planes += [exposures[i] for i in shown]
        where += [(xlo, ylo)] * len(shown)
        movie.append(cube[shown])
        diff.append((cube[shown] - med) / sig)
    movie, diff = np.concatenate(movie), np.concatenate(diff)
    sigma = "(exposure - median) / scatter, in sigma"
    note = ""
    if len(planes) < len(exposures) and track["visit"] is None:
        note += f", off the detector in {len(exposures) - len(planes)}"
    if len(places) > 1:
        reach = max(abs(b - a) for a, b in zip(
            position_at(track, planes[0]["mjd"]),
            position_at(track, planes[-1]["mjd"])))
        note += (f", the cutout jumps {len(places) - 1}x to follow it "
                 f"(--half {int(np.ceil(reach / 2)) + 2 * RADIUS}: no jumps)")
    print(f"{name}: {len(planes)} planes{note}")
    start = f"{prefix}_{name}"
    write_cube(f"{start}_movie{SUFFIX}.fits", movie, track, planes, where,
               "registered exposures")
    write_cube(f"{start}_movie_diff{SUFFIX}.fits", diff, track, planes, where,
               sigma)
    # frames files of an earlier run of this object (split differently)
    for kind in ("frames", "frames_diff"):
        for old in glob.glob(f"{start}_{kind}{SUFFIX}.fits") + glob.glob(
                f"{start}_{kind}_part[0-9]*{SUFFIX}.fits"):
            os.remove(old)
    parts = frame_parts(len(planes))
    for name_part, idx in zip(frame_names(len(parts)), parts):
        write_frames(f"{start}_frames{name_part}{SUFFIX}.fits", movie[idx],
                     track, [planes[i] for i in idx],
                     [where[i] for i in idx], "registered exposures")
        write_frames(f"{start}_frames_diff{name_part}{SUFFIX}.fits",
                     diff[idx], track, [planes[i] for i in idx],
                     [where[i] for i in idx], sigma)
    write_region(f"{start}_frames{SUFFIX}.reg")
    return (1.4826 * np.nanmedian(np.abs(movie - np.nanmedian(movie))),
            len(parts))


def frame_parts(n):
    """The planes of each _frames file: one file, or equal parts of at most
    MAX_FRAMES (DS9 cannot show more frames)."""
    return np.array_split(np.arange(n), max(1, -(-n // MAX_FRAMES)))


def frame_names(nparts):
    """The part of the _frames file names: "" for one file, else _part1,
    _part2, ..."""
    return [""] if nparts == 1 else [f"_part{p}" for p in range(1, nparts + 1)]


def make_movies(run_dir, ids=(), half=HALF):
    """Movies of the objects ids (all the tracks without any) of one search
    output directory."""
    if half < 3 * RADIUS:
        raise SystemExit(f"--half must be at least {3 * RADIUS} pix")
    run_dir = os.path.abspath(run_dir)
    prefix = run_prefix(run_dir)
    tracks = choose(prefix, ids)
    print(f"{run_dir}: movies of {' '.join(t['name'] for t in tracks)}")
    state = load_state(prefix)
    exposures = read_exposures(*run_inputs(run_dir, state))
    if state and state.get("exposures"):
        # the visits (time groups) the search used, also for searches made
        # before visits came from the exposure times
        used = {e["num"]: e["ivisit"] for e in state["exposures"]}
        for e in exposures:
            e["ivisit"] = used.get(e["num"], e["ivisit"])
    shape = read_image(exposures[0]["image"], use_dq=False).shape

    for track in tracks:
        if track["mjd"] is None and state:     # exact, from the search
            fit = state["tracklets"][int(track["name"][1:]) - 1]["fit"]
            track["mjd"] = exposures[0]["mjd"] + fit[1] / 86400.0
        elif track["mjd"] is None:
            detections = np.loadtxt(prefix + "_all_detections.txt",
                                    usecols=(1, 3, 4, 10))
            track["mjd"] = tracklet_epoch(track, exposures, detections)

    size = 2 * half + 1
    plans = [plan(track, exposures, shape, half) for track in tracks]
    # as many objects at a time as fit in MAX_BYTES (at least one)
    batches, room = [], 0
    for track, places in zip(tracks, plans):
        if not places:
            print(f"{track['name']}: never on the detector, no movie")
            continue
        need = len(places) * len(exposures) * size * size * 4
        if not batches or need > room:
            batches.append([])
            room = MAX_BYTES
        batches[-1].append((track, places))
        room -= need
    noise, nparts = {}, {}
    for batch in batches:
        cubes = iter(cut(exposures, [p[1:] for _, places in batch
                                     for p in places], size))
        for track, places in batch:
            noise[track["name"]], nparts[track["name"]] = write_movies(
                prefix, track, exposures, places,
                [next(cubes) for _ in places], half)
    if batches:
        first = batches[0][0][0]["name"]
        start = f"{prefix}_{first}_frames"
        names = frame_names(nparts[first])
        if len(names) > 1:
            print(f"{first} has more than {MAX_FRAMES} exposures, so its "
                  f"_frames files are in {len(names)} parts (DS9 shows at "
                  f"most {MAX_FRAMES} frames): play them one after the "
                  f"other, or the whole _movie cube")
        # the difference frames are in sigma; same object-offset WCS, so
        # the same region file
        lo, hi = STAMP_RANGE
        for label, kind, limits in (
                ("to play the first one, with the object circled (quit DS9 "
                 "first if it is open)", "", f"{-3 * noise[first]:.2g} "
                 f"{12 * noise[first]:.2g}"),
                ("the same as difference images (in sigma, the stars "
                 "cancel)", "_diff", f"{lo:g} {hi:g}")):
            print(f"{label}:")
            for part in names:
                print(f"  ds9 -multiframe {start}{kind}{part}{SUFFIX}.fits "
                      f"\\\n"
                      f"      -regions load all {start}{SUFFIX}.reg \\\n"
                      f"      -scale limits {limits} -lock scalelimits yes "
                      f"-lock frame image \\\n"
                      f"      -single -zoom to fit -blink interval 0.4 "
                      f"-blink yes")
