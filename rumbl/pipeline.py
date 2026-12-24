"""
The rumbl command: run the pipeline from a params file.

    rumbl --template > params.in     a params file to edit
    rumbl params.in --dry-run        say what would be done
    rumbl params.in                  run the steps:
        fetch       MAST download + asdf2fits        -> WFInn/DATA
        sourcefind  rst1pass                         -> WFInn/XYM/*.xympqrds
        align       xym2mat + xym2bar, two passes    -> WFInn/XYM/MAT.nnn
        search      find_movers                      -> WFInn/MOVERS/movers_*
    rumbl --match-known RUN_DIR      repeat the JPL lookup of a search
    rumbl --make-movies [M001 ...]   DS9 movies of the movers of a search

Finished work is skipped unless overwrite = yes.  See --help for the rest.
"""
import argparse
import logging
import os
import shutil
import sys
from datetime import datetime

from . import (__version__, align, fetch, find_movers, movies, search,
               sourcefind)
from .params import PARAMETERS, STEPS, ParamError, parse_ints, read_params

STEP_MODULES = {"fetch": fetch, "sourcefind": sourcefind, "align": align,
                "search": search}
log = logging.getLogger("rumbl")


def setup_logging(logfile):
    """Log to the screen and, if given, to logfile."""
    log.setLevel(logging.INFO)
    log.handlers.clear()
    screen = logging.StreamHandler(sys.stdout)
    screen.setFormatter(logging.Formatter("%(message)s"))
    log.addHandler(screen)
    if logfile:
        to_file = logging.FileHandler(logfile)
        to_file.setFormatter(logging.Formatter(
            "%(asctime)s %(levelname)s %(message)s", "%Y-%m-%d %H:%M:%S"))
        log.addHandler(to_file)


def template():
    """The text of params.in.example (shipped with the repo)."""
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(here, "params.in.example")) as f:
        return f.read()


def main(argv=None):
    """The rumbl command."""
    parser = argparse.ArgumentParser(
        description="rumbl (using Roman to Uncover Moving Bodies "
                    "in Linked images): download, source "
                    "finding, registration and moving-object search.",
        epilog="steps: " + ", ".join(STEPS))
    parser.add_argument("params", nargs="?", help="the params file")
    parser.add_argument("--steps",
                        help="comma-separated steps to run (overrides "
                             "'steps' in the params file)")
    parser.add_argument("--detector",
                        help="detector(s) to run, e.g. 1 or 1,9 (overrides "
                             "'detectors' in the params file)")
    parser.add_argument("--exposures",
                        help="exposures to run, e.g. 1-3 (overrides "
                             "'exposures' in the params file; the "
                             "alignment is redone with only these)")
    parser.add_argument("--overwrite", action="store_true",
                        help="redo work whose output is already there")
    parser.add_argument("--dry-run", action="store_true",
                        help="check the params file and say what would be "
                             "done, without running anything")
    parser.add_argument("--match-known", metavar="RUN_DIR", nargs="+",
                        help="ask JPL again for the known objects of "
                             "finished searches (MOVERS/movers_* "
                             "directories) and add the names to their "
                             "files; needs no params file")
    parser.add_argument("--make-movies", metavar="ID", nargs="*",
                        help="make DS9 movie cubes of these objects (M001 "
                             "M003 ...) of a finished search, or of every "
                             "object in movers_tracks.txt if none is given; "
                             "uses the newest search in or below this "
                             "directory")
    parser.add_argument("--run-dir",
                        help="with --make-movies: the search output "
                             "directory (movers_*) to use")
    parser.add_argument("--half", type=int, default=movies.HALF,
                        help=f"with --make-movies: half size of the cutouts, "
                             f"pix (default {movies.HALF})")
    parser.add_argument("--template", action="store_true",
                        help="print a params file to start from and exit")
    parser.add_argument("--list-params", action="store_true",
                        help="list every parameter with its default and exit")
    args = parser.parse_args(argv)

    if args.template:
        sys.stdout.write(template())
        return
    if args.list_params:
        for key, p in PARAMETERS.items():
            default = "(required)" if p.default is None else p.default
            print(f"{key:20s} {p.kind:9s} {default!s:28s} {p.help}")
        return
    if args.match_known:
        answered = [find_movers.update_known(d) for d in args.match_known]
        if not all(answered):
            raise SystemExit(1)
        return
    if args.make_movies is not None:
        try:
            base = read_params(args.params)["work_dir"] if args.params else "."
            dets = parse_ints(args.detector) if args.detector else None
        except ParamError as err:
            raise SystemExit(f"params error: {err}")
        movies.make_movies(args.run_dir or movies.find_run(base, dets),
                           args.make_movies, args.half)
        return
    if not args.params:
        parser.error("give a params file (or --template to make one)")

    try:
        params = read_params(args.params)
        if args.steps:
            params["steps"] = [s for s in args.steps.replace(",", " ").split()]
            bad = [s for s in params["steps"] if s not in STEPS]
            if bad:
                raise ParamError(f"unknown steps {bad}")
        if args.detector:
            params["detectors"] = parse_ints(args.detector)
        if args.exposures:
            params["exposures"] = parse_ints(args.exposures)
    except ParamError as err:
        raise SystemExit(f"params error: {err}")
    if args.overwrite:
        params["overwrite"] = True
    steps = [s for s in STEPS if s in params["steps"]]   # always in order

    stamp = f"{datetime.now():%Y%m%d_%H%M%S}"
    logfile = None
    if not args.dry_run:
        os.makedirs(params["work_dir"], exist_ok=True)
        logfile = os.path.join(params["work_dir"], f"pipeline_{stamp}.log")
        shutil.copy2(args.params, os.path.join(params["work_dir"],
                                               f"params_used_{stamp}.in"))
    setup_logging(logfile)

    log.info(f"rumbl {__version__}")
    log.info(f"params:    {params['params_file']}")
    log.info(f"work_dir:  {params['work_dir']}")
    log.info(f"data:      {params['product_prefix']} visits "
             f"{compact(params['visits'])} exposures "
             f"{compact(params['exposures'])} {params['filter']}")
    log.info(f"detectors: {', '.join(f'WFI{d:02d}' for d in params['detectors'])}")
    log.info(f"steps:     {', '.join(steps)}"
             + ("   (dry run)" if args.dry_run else ""))
    for step in steps:
        log.info(f"===== {step} =====")
        STEP_MODULES[step].run(params, params["detectors"],
                               dry_run=args.dry_run)
    log.info("finished" + (f"; log in {logfile}" if logfile else ""))


def compact(values):
    """[1,2,3,5] -> '1-3,5'."""
    out, start = [], None
    for i, v in enumerate(values):
        if start is None:
            start = v
        if i + 1 == len(values) or values[i + 1] != v + 1:
            out.append(str(start) if start == v else f"{start}-{v}")
            start = None
    return ",".join(out)
