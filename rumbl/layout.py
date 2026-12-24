"""
Where everything goes, and what the files are called.

    <work_dir>/
        params_used_YYYYMMDD_HHMMSS.in   copy of the params file of each run
        pipeline_YYYYMMDD_HHMMSS.log     what the pipeline printed
        WFI01/
            DATA/      the FITS images (asdf2fits output)
                ASDF/  the downloaded .asdf files, if keep_asdf = yes
            XYM/       rst1pass catalogs + logs, IN.*, MAT.nnn, LNK.nnn,
                       MATCHUP.XYM.01/02, xym2mat/xym2bar logs
            MOVERS/    one movers_YYYYMMDD_HHMMSS/ directory per search
        WFI02/
            ...
"""
import os

# asdf2fits mode -> suffix that replaces "_cal.asdf", bytes per pixel
FITS_FORMATS = {"P": ("_cal.fits", 4), "S": ("_ci2.fits", 2)}
NPIX = 4088                       # a full WFI detector is NPIX x NPIX


def detector_dir(params, det):
    return os.path.join(params["work_dir"], f"WFI{det:02d}")


def data_dir(params, det):
    return os.path.join(detector_dir(params, det), "DATA")


def xym_dir(params, det):
    return os.path.join(detector_dir(params, det), "XYM")


def movers_dir(params, det):
    return os.path.join(detector_dir(params, det), "MOVERS")


def exposure_names(params, det):
    """The exposure roots of one detector, in visit/exposure order:
    r0108301002001001001_0001_wfi01_f106."""
    filt = params["filter"].lower()
    return [f"{params['product_prefix']}{v:03d}_{e:04d}_wfi{det:02d}_{filt}"
            for v in params["visits"] for e in params["exposures"]]


def asdf_name(root):
    return root + "_cal.asdf"


def fits_name(params, root):
    return root + FITS_FORMATS[params["asdf2fits_mode"]][0]


def catalog_name(fits):
    """rst1pass names its catalog after the image, in the directory it is
    run in."""
    return os.path.splitext(os.path.basename(fits))[0] + ".xympqrds"
