"""
Step 3: register the catalogs with xym2mat and xym2bar, in two passes.

    pass 1  reference = the first catalog  -> MATCHUP.XYM.01
    pass 2  reference = MATCHUP.XYM.01     -> MATCHUP.XYM.02, MAT.nnn, LNK.nnn
A star must be in xym2bar_min_frac of the catalogs to enter MATCHUP.

The catalogs hold raw detector positions.  The GDC file each was made with
(GDC_INP in its header) is passed on as "s<file>", so MATCHUP and the MAT
files are in the distortion-corrected frame of the first exposure.

xym2mat matches each catalog with the stars inside mat_mag_window ("m"
flag).  It is happiest with MAT_MIN or more; fewer can work (PID1083 WFI01
had about 22 in -13.5,-10), so only a failed match stops the step.
AUTO keeps AUTO_BRIGHT,AUTO_FAINT when the first catalog has AUTO_GOOD
well-measured stars (q < AUTO_Q) in it (crowded fields), else moves the
faint end out until it has (sparse fields).

It is run again, from scratch, when the exposures or their catalogs have
changed.  The search reads IN.xym2mat.2 and the MAT files.
"""
import glob
import logging
import math
import os
import shutil
import subprocess

import numpy as np

from . import layout
from .build import ensure_tool
from .sourcefind import catalog_ok
from .xymio import catalog_header_value, read_input_list

log = logging.getLogger(__name__)

MAX_LINE = 200            # characters xym2mat/xym2bar read of a line
MAT_MIN = 50              # stars xym2mat wants in the window of a catalog
AUTO_BRIGHT = -13.5       # mat_mag_window = AUTO: bright end (saturation)
AUTO_FAINT = -10.0        # faint end if that holds enough stars, else
AUTO_GOOD = 100           # out to this many well-measured stars
AUTO_Q = 0.5              # (PSF-fit quality q below this) of the first catalog


def old_outputs(xym):
    """The files an earlier align run left."""
    pats = ["MAT.[0-9][0-9][0-9]", "LNK.[0-9][0-9][0-9]", "MATCHUP.XYM*",
            "TRANS.xym2mat*", "TRANS.xym2bar*", "IN.xym2mat*", "IN.xym2bar*",
            "run_xym2mat_*.log", "run_xym2bar_*.log"]
    return sorted({p for pat in pats for p in glob.glob(os.path.join(xym,
                                                                     pat))})


def catalogs(params, det):
    """The rst1pass catalogs of this detector, in exposure order."""
    xym = layout.xym_dir(params, det)
    found = []
    for root in layout.exposure_names(params, det):
        name = layout.catalog_name(layout.fits_name(params, root))
        if catalog_ok(os.path.join(xym, name)):
            found.append(name)
    return found


def gdc_token(xym, catalog):
    """The '"s<file>"' qualifier for one catalog, '' if it has no GDC."""
    gdc = catalog_header_value(os.path.join(xym, catalog), "GDC_INP")
    if not gdc or gdc.upper() == "NONE":
        return ""
    if not os.path.isfile(gdc):
        raise SystemExit(f"the GDC file of {catalog} is not there: {gdc}")
    return gdc


def short_gdc(xym, gdc):
    """A link to gdc in xym, so the IN lines stay below MAX_LINE."""
    link = os.path.join(xym, os.path.basename(gdc))
    if not os.path.exists(link):
        os.symlink(gdc, link)
    elif os.path.realpath(link) != os.path.realpath(gdc):
        raise SystemExit(f"{link} is there and is not {gdc}")
    return os.path.basename(gdc)


def catalog_mags(xym, catalog):
    """Instrumental mags m and fit qualities q (columns 3 and 5 of the
    xympqrds catalog)."""
    data = np.loadtxt(os.path.join(xym, catalog), comments="#",
                      usecols=(2, 4), ndmin=2)
    return data[:, 0], data[:, 1]


def parse_window(window):
    """(bright, faint) of a mat_mag_window string, None for NONE."""
    if window.upper() == "NONE":
        return None
    try:
        bright, faint = (float(v) for v in window.split(","))
    except ValueError:
        raise SystemExit(f"mat_mag_window = {window}: give two mags "
                         f"(e.g. -13.5,-10), AUTO or NONE")
    return min(bright, faint), max(bright, faint)


def choose_window(params, xym, cats):
    """The mat_mag_window to use: as given, or for AUTO from the well-
    measured stars of the first catalog."""
    window = params["mat_mag_window"]
    if window.upper() != "AUTO":
        parse_window(window)                     # check the format
        return window
    m, q = catalog_mags(xym, cats[0])
    good = np.sort(m[(q < AUTO_Q) & (m > AUTO_BRIGHT)])
    if len(good) == 0:
        raise SystemExit(f"mat_mag_window = AUTO: {cats[0]} has no star "
                         f"with q < {AUTO_Q} fainter than {AUTO_BRIGHT:g}")
    if np.sum(good < AUTO_FAINT) >= AUTO_GOOD:
        faint = AUTO_FAINT
    else:
        # just past the AUTO_GOOD-th (or the faintest) well-measured star
        faint = max(AUTO_FAINT,
                    math.ceil(good[min(AUTO_GOOD, len(good)) - 1] * 10 + 1e-6)
                    / 10)
    return f"{AUTO_BRIGHT:g},{faint:g}"


def window_counts(xym, cats, window):
    """Stars inside the window, per catalog."""
    limits = parse_window(window)
    counts = []
    for cat in cats:
        m, _ = catalog_mags(xym, cat)
        counts.append(len(m) if limits is None else
                      int(np.sum((m > limits[0]) & (m < limits[1]))))
    return counts


def window_advice(window):
    """What to change when the window holds too few stars."""
    if window.upper() == "NONE":
        return ("the catalogs have too few stars for xym2mat; lower hmin/fmin "
                "in [sourcefind] to find fainter ones")
    return ("set mat_mag_window = AUTO, or move its faint end out (e.g. "
            f"{parse_window(window)[0]:g},-7)")


def check_window(xym, cats, window):
    """Stars per catalog in the window; a warning if a catalog has fewer
    than MAT_MIN (xym2mat may still manage)."""
    counts = window_counts(xym, cats, window)
    low = int(np.argmin(counts))
    log.info(f"  xym2mat mag window {window}: {min(counts)} to "
             f"{max(counts)} stars per catalog")
    if counts[low] < MAT_MIN:
        log.warning(f"  only {counts[low]} stars in the window of "
                    f"{cats[low]} (xym2mat wants {MAT_MIN}); if it finds no "
                    f"match: {window_advice(window)}")
    return counts


def write_input_files(params, xym, cats, window):
    """IN.xym2mat.1/.2 and IN.xym2bar.1/.2 (xym2mat matches with the stars
    in window); returns the number of catalogs with a GDC."""
    flags = " ".join(params["catalog_flags"])
    matpar = flags + ("" if window.upper() == "NONE" else f' "m{window}"')
    lines = {k: [] for k in ("mat1", "mat2", "bar1", "bar2")}
    ngdc = 0
    for i, cat in enumerate(cats, 1):
        gdc = gdc_token(xym, cat)
        gdcpar = ""
        if gdc:
            ngdc += 1
            gdcpar = f' "s{gdc}"'
            if len(f'{i:03d} "{cat}" {matpar}{gdcpar}') > MAX_LINE:
                gdcpar = f' "s{short_gdc(xym, gdc)}"'
        line = f'{i:03d} "{cat}" {matpar}{gdcpar}'
        if len(line) > MAX_LINE:
            raise SystemExit(f"IN.xym2mat line longer than {MAX_LINE} "
                             f"characters: {line}")
        if i == 1:
            lines["mat1"].append(f'000 "{cat}" {matpar}{gdcpar}')
            lines["mat2"].append('000 "MATCHUP.XYM.01" c0')
        lines["mat1"].append(line)
        lines["mat2"].append(line)
        lines["bar1"].append(f"{i:03d} {cat} {flags} z0{gdcpar}")
        lines["bar2"].append(f"{i:03d} {cat} {flags}{gdcpar}")
    for key, name in (("mat1", "IN.xym2mat.1"), ("mat2", "IN.xym2mat.2"),
                      ("bar1", "IN.xym2bar.1"), ("bar2", "IN.xym2bar.2")):
        with open(os.path.join(xym, name), "w") as fh:
            fh.write("\n".join(lines[key]) + "\n")
    return ngdc


def run_program(xym, exe, args, in_file, logname):
    """Copy in_file to the name the program reads, run it, log it."""
    target = "IN." + os.path.basename(exe)
    shutil.copy2(os.path.join(xym, in_file), os.path.join(xym, target))
    with open(os.path.join(xym, logname), "w") as fh:
        res = subprocess.run([exe, *args], cwd=xym, stdout=fh,
                             stderr=subprocess.STDOUT)
    if res.returncode != 0:
        raise SystemExit(f"{os.path.basename(exe)} {' '.join(args)} failed "
                         f"(exit {res.returncode}), see "
                         f"{os.path.join(xym, logname)}")


def keep_copy(xym, src, dst):
    """Copy an output that the next pass writes over."""
    path = os.path.join(xym, src)
    if not os.path.exists(path):
        raise SystemExit(f"{src} was not made in {xym}; see the logs there")
    shutil.copy2(path, os.path.join(xym, dst))


def check_mats(xym, n, step, logname, window, counts):
    """Stop if a catalog has no MAT file (xym2mat found no match), with the
    likely reason."""
    missing = [i for i in range(1, n + 1)
               if not os.path.exists(os.path.join(xym, f"MAT.{i:03d}"))]
    if not missing:
        return
    shown = f"{missing[:10]}{' ...' if len(missing) > 10 else ''}"
    fewest = min(counts[i - 1] for i in missing)
    if fewest < MAT_MIN or counts[0] < MAT_MIN:
        why = (f"they have as few as {fewest} stars in the mag window "
               f"{window} (the reference {counts[0]}; xym2mat wants "
               f"{MAT_MIN}); {window_advice(window)}")
    else:
        why = (f"each has at least {fewest} stars in the mag window {window}, "
               f"so the catalogs may not overlap the first one (another "
               f"field or pointing?) or the window may hold mostly faint, "
               f"poorly measured sources")
    raise SystemExit(f"{step}: xym2mat found no match for {len(missing)} of "
                     f"{n} catalogs {shown}: {why}.  Log: "
                     f"{os.path.join(xym, logname)}")


def up_to_date(xym, cats):
    """True if the last finished run used exactly these catalogs."""
    matchup = os.path.join(xym, "MATCHUP.XYM.02")
    if not os.path.exists(matchup):
        return False
    files = read_input_list(os.path.join(xym, "IN.xym2mat.2"))
    used = [files[i] for i in sorted(files) if i > 0]     # 000: reference
    made = os.path.getmtime(matchup)
    return used == cats and all(
        os.path.getmtime(os.path.join(xym, cat)) <= made for cat in cats)


def check_tools(params):
    """Build xym2mat and xym2bar if they are missing."""
    for key in ("xym2mat", "xym2bar"):
        exe = ensure_tool(params, key)
        if os.path.basename(exe) != key:
            # it reads IN.<its own name>; keep that name
            raise SystemExit(f"the {key} executable must be called {key}: "
                             f"{exe}")


def run(params, detectors, dry_run=False):
    """Both passes for every detector."""
    for det in detectors:
        xym = layout.xym_dir(params, det)
        cats = catalogs(params, det) if os.path.isdir(xym) else []
        n = len(cats)
        nimmin = max(2, math.ceil(params["xym2bar_min_frac"] * n))
        if up_to_date(xym, cats) and not params["overwrite"]:
            log.info(f"align WFI{det:02d}: already done (overwrite = yes to "
                     f"redo)")
            continue
        log.info(f"align WFI{det:02d}: {n} catalogs, xym2mat "
                 f"{params['xym2mat_iter']}, xym2bar {nimmin}")
        if dry_run:
            if n < 3:
                log.info("  (needs at least 3 catalogs; sourcefind has to "
                         "run first)")
            else:
                window = choose_window(params, xym, cats)
                counts = window_counts(xym, cats, window)
                log.info(f"  xym2mat mag window {window}: {min(counts)} to "
                         f"{max(counts)} stars per catalog")
            continue
        if n < 3:
            raise SystemExit(f"align WFI{det:02d}: needs at least 3 catalogs "
                             f"in {xym}, found {n}; run sourcefind first")
        check_tools(params)
        for path in old_outputs(xym):
            os.remove(path)
        window = choose_window(params, xym, cats)
        counts = check_window(xym, cats, window)
        ngdc = write_input_files(params, xym, cats, window)
        log.info(f"  {ngdc} of {n} catalogs with a distortion file (GDC)")

        mat, bar = params["xym2mat"], params["xym2bar"]
        it = str(params["xym2mat_iter"])
        run_program(xym, mat, [it], "IN.xym2mat.1", "run_xym2mat_1.log")
        check_mats(xym, n, "xym2mat pass 1", "run_xym2mat_1.log", window,
                   counts)
        keep_copy(xym, "TRANS.xym2mat", "TRANS.xym2mat.1")
        run_program(xym, bar, [str(nimmin)], "IN.xym2bar.1",
                    "run_xym2bar_1.log")
        keep_copy(xym, "MATCHUP.XYMEEE", "MATCHUP.XYM.01")
        keep_copy(xym, "TRANS.xym2bar", "TRANS.xym2bar.1")
        log.info("  pass 1 done (MATCHUP.XYM.01)")

        run_program(xym, mat, [it], "IN.xym2mat.2", "run_xym2mat_2.log")
        check_mats(xym, n, "xym2mat pass 2", "run_xym2mat_2.log", window,
                   counts)
        keep_copy(xym, "TRANS.xym2mat", "TRANS.xym2mat.2")
        run_program(xym, bar, [str(nimmin), "L"], "IN.xym2bar.2",
                    "run_xym2bar_2.log")
        keep_copy(xym, "MATCHUP.XYMEEE", "MATCHUP.XYM.02")
        keep_copy(xym, "TRANS.xym2bar", "TRANS.xym2bar.2")
        nstars = sum(1 for line in open(os.path.join(xym, "MATCHUP.XYM.02"))
                     if line.strip() and not line.startswith("#"))
        log.info(f"  pass 2 done: MATCHUP.XYM.02 has {nstars} stars")
