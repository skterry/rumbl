"""
The PSF and distortion (GDC) files rst1pass needs, one per detector.

AUTO (the default) downloads them from Jay Anderson's library (calib_url)
into calib_dir, once, and only for the filter and detectors being run:
    STDPSFs/F106/STDPSF_RST_F106_WFI01_5x5_101x101.fits    ~1 MB
    STDGDCs/V2/STDGDC_ROMAN_WFI01_v2.fits                ~290 MB
For F146 the PSF is the green-star model, STDPSFs/F146/STDPSF_RST_G146_...
Otherwise psf and gdc are path templates; gdc = NONE is no correction.
"""
import logging
import os

log = logging.getLogger(__name__)

TIMEOUT = 60              # s, per HTTP request
PSF_NAME = "STDPSFs/{filter}/STDPSF_RST_{model}_WFI{det:02d}_5x5_101x101.fits"
# The library has no F146 PSFs, only models for blue (B146) and green
# (G146) stars in STDPSFs/F146/; AUTO uses the green ones.
PSF_MODEL = {"F146": "G146"}
GDC_NAME = "STDGDCs/V2/STDGDC_ROMAN_WFI{det:02d}_v2.fits"
MAX_ARG = 200             # rst1pass keeps "PSF=..."/"GDC=..." in 200 characters


def _file(params, key, det):
    """Path of the psf or gdc file of one detector, None for NONE."""
    value = params[key]
    if value.upper() == "NONE":
        return None
    if value.upper() == "AUTO":
        filt = params["filter"]
        name = (PSF_NAME if key == "psf" else GDC_NAME).format(
            filter=filt, model=PSF_MODEL.get(filt.upper(), filt), det=det)
        return os.path.join(params["calib_dir"], name)
    return value.format(filter=params["filter"], det=det)


def psf_file(params, det):
    """The PSF file of a detector."""
    return _file(params, "psf", det)


def gdc_file(params, det):
    """The distortion file of a detector."""
    return _file(params, "gdc", det)


def _url(params, path):
    """Where a file of calib_dir is in the online library."""
    rel = os.path.relpath(path, params["calib_dir"])
    return params["calib_url"].rstrip("/") + "/" + rel.replace(os.sep, "/")


def _download(url, path):
    """Download url to path."""
    import requests
    tmp = path + ".part"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with requests.get(url, stream=True, timeout=TIMEOUT) as r:
        if r.status_code == 404:
            raise SystemExit(f"not in the library: {url}")
        r.raise_for_status()
        size = int(r.headers.get("Content-Length", 0))
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    if size and os.path.getsize(tmp) != size:
        os.remove(tmp)
        raise SystemExit(f"incomplete download of {url}")
    with open(tmp, "rb") as fh:
        if not fh.read(6) == b"SIMPLE":
            os.remove(tmp)
            raise SystemExit(f"{url} is not a FITS file")
    os.replace(tmp, path)


def _remote_size(url):
    """Size in bytes of an online file."""
    import requests
    r = requests.head(url, timeout=TIMEOUT, allow_redirects=True)
    r.raise_for_status()
    return int(r.headers.get("Content-Length", 0))


def ensure(params, detectors, check_remote=False):
    """Make sure the PSF and GDC files of these detectors are there.

    AUTO files that are missing are downloaded; with check_remote, one
    whose size differs from the library's is downloaded again.  A file
    given by path must exist.  Returns nothing; stops with a message on
    any problem.
    """
    for det in detectors:
        for key in ("psf", "gdc"):
            path = _file(params, key, det)
            if path is None:
                continue
            if len(f"{key.upper()}={path}") > MAX_ARG:
                raise SystemExit(
                    f"{key} path is longer than rst1pass reads "
                    f"({MAX_ARG - 4} characters): {path}"
                    + ("\n  give a shorter calib_dir"
                       if params[key].upper() == "AUTO" else ""))
            if params[key].upper() != "AUTO":
                if not os.path.isfile(path):
                    raise SystemExit(f"{key} file for WFI{det:02d} is not "
                                     f"there: {path}")
                continue
            url = _url(params, path)
            if os.path.isfile(path):
                if not check_remote:
                    continue
                if _remote_size(url) == os.path.getsize(path):
                    continue
                log.info(f"  {os.path.basename(path)} changed in the "
                         f"library; downloading it again")
            else:
                log.info(f"  downloading {os.path.basename(path)}"
                         + (" (~290 MB)" if key == "gdc" else ""))
            _download(url, path)


def describe(params, detectors):
    """One line per AUTO file: there or to be downloaded (for dry runs)."""
    lines = []
    for det in detectors:
        for key in ("psf", "gdc"):
            path = _file(params, key, det)
            if path is None:
                continue
            state = "there" if os.path.isfile(path) else (
                "to download" if params[key].upper() == "AUTO" else "MISSING")
            lines.append(f"  {key} WFI{det:02d}: {path} ({state})")
    return lines
