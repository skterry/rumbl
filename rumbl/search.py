"""
Step 4: run find_movers on each detector.

Every run writes a new WFInn/MOVERS/movers_YYYYMMDD_HHMMSS directory, so
this step is never skipped.
"""
import contextlib
import io
import logging
import os

from . import find_movers, layout

log = logging.getLogger(__name__)


class LogWriter(io.TextIOBase):
    """A stdout that puts every line in the pipeline log (and on screen)."""

    def __init__(self):
        self.rest = ""

    def write(self, text):
        *lines, self.rest = (self.rest + text).split("\n")
        for line in lines:
            log.info(line)
        return len(text)


def arguments(params, det):
    """The find_movers command line for one detector."""
    xym = layout.xym_dir(params, det)
    argv = ["--method", params["method"],
            "--vmax", f"{params['vmax']:g}",
            "--t-streak", f"{params['t_streak']:g}",
            "--t-peak", f"{params['t_peak']:g}",
            "--mat-dir", xym,
            "--input-list", os.path.join(xym, "IN.xym2mat.2"),
            "--data-dir", layout.data_dir(params, det),
            "--out", os.path.join(layout.movers_dir(params, det), "movers")]
    if not params["known_objects"]:
        argv.append("--no-known")
    if not params["plots"]:
        argv.append("--no-plots")
    if params["save_maps"]:
        argv.append("--save-maps")
    return argv + params["search_extra"]


def run(params, detectors, dry_run=False):
    """A find_movers search of every detector."""
    for det in detectors:
        argv = arguments(params, det)
        log.info(f"search WFI{det:02d}: find_movers {' '.join(argv)}")
        if dry_run:
            continue
        xym = layout.xym_dir(params, det)
        if not os.path.exists(os.path.join(xym, "IN.xym2mat.2")):
            raise SystemExit(f"search WFI{det:02d}: no IN.xym2mat.2 in {xym}; "
                             f"run the align step first")
        with contextlib.redirect_stdout(LogWriter()):
            find_movers.main(argv)
