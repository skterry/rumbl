#!/usr/bin/env python
"""
The STDGDC distortion files (the GDC= of rst1pass, the "s" of xym2mat and
xym2bar) in numpy: the same bilinear look-ups as extract_stdgc in the
Fortran, so the positions agree with the MAT and LNK files.

    gdc = load("/path/to/GDCs/STDGDC_ROMAN_WFI08.fits")
    xcor, ycor = gdc.forward(xraw, yraw)     # raw detector -> corrected
    xraw, yraw = gdc.reverse(xcor, ycor)     # corrected -> raw detector
    dmag = gdc.pixel_area(xraw, yraw)        # added to the instrumental mag

Positions are 1-indexed pixels, as in the catalogs.  Where a look-up is not
defined the Fortran values are returned: (-9999, -9999) from forward() for
a position off the detector, (-1, -1) from reverse() for a corrected
position the detector does not reach.

The file has a primary header with the array sizes and then five images,
each behind a one-block header: forward x, forward y (1e-5 pix), pixel-area
correction (1e-4 mag), reverse x, reverse y (1e-5 pix).  The reverse arrays
start at corrected position (XGC_0, YGC_0).

Check a file against a catalog that has u, v, w next to x, y, m
(OUT=uvwxym...):
    python -m rumbl.roman_gdc STDGDC_ROMAN_WFI08.fits image.uvwxympqrds
"""
import functools
import sys

import numpy as np

BLOCK = 2880
UNSET = -2000000000       # reverse-array pixels the detector does not reach


class STDGDC:
    """A STDGDC file: raw <-> distortion-corrected pixels."""

    def __init__(self, filename):
        self.filename = filename
        with open(filename, "rb") as f:
            header = f.read(BLOCK).decode("ascii", "replace")
        cards = {header[i:i + 8].strip(): header[i + 10:i + 30]
                 for i in range(0, BLOCK, 80)}
        try:
            self.nxgc, self.nygc = int(cards["NDIM_XGC"]), int(cards["NDIM_YGC"])
            self.nxcg, self.nycg = int(cards["NDIM_XCG"]), int(cards["NDIM_YCG"])
            self.xgc0, self.ygc0 = int(cards["XGC_0"]), int(cards["YGC_0"])
        except (KeyError, ValueError):
            raise SystemExit(f"{filename} is not a STDGDC file")
        self._arrays = {}

    def _array(self, name):
        """One of the five images, read the first time it is asked for."""
        if name not in self._arrays:
            shapes = [("xgc", self.nxgc, self.nygc, ">i4"),
                      ("ygc", self.nxgc, self.nygc, ">i4"),
                      ("mgc", self.nxgc, self.nygc, ">i2"),
                      ("xcg", self.nxcg, self.nycg, ">i4"),
                      ("ycg", self.nxcg, self.nycg, ">i4")]
            offset = BLOCK                      # past the primary header
            for label, nx, ny, dtype in shapes:
                offset += BLOCK                 # the image's own header
                nbytes = nx * ny * np.dtype(dtype).itemsize
                if label == name:
                    data = np.fromfile(self.filename, dtype, nx * ny, "",
                                       offset)
                    self._arrays[name] = data.reshape(ny, nx).astype(
                        dtype[1:])
                    break
                offset += -(-nbytes // BLOCK) * BLOCK
        return self._arrays[name]

    @staticmethod
    def _bilinear(array, ipix, jpix, fx, fy):
        """array is indexed [j-1, i-1] for the 1-indexed pixel (i, j)."""
        return ((1 - fx) * (1 - fy) * array[jpix - 1, ipix - 1]
                + (1 - fx) * fy * array[jpix, ipix - 1]
                + fx * (1 - fy) * array[jpix - 1, ipix]
                + fx * fy * array[jpix, ipix])

    def forward(self, xr, yr):
        """Raw detector position -> distortion-corrected position."""
        xr, yr = np.broadcast_arrays(np.asarray(xr, float),
                                     np.asarray(yr, float))
        ok = np.isfinite(xr) & np.isfinite(yr)
        ipix = np.where(ok, xr, -9).astype(int)
        jpix = np.where(ok, yr, -9).astype(int)
        ok &= ((ipix >= 0) & (ipix <= self.nxgc + 1)
               & (jpix >= 0) & (jpix <= self.nygc + 1))
        # the edge pixels are extrapolated from the last two
        ipix = np.clip(ipix, 1, self.nxgc - 1)
        jpix = np.clip(jpix, 1, self.nygc - 1)
        fx, fy = xr - ipix, yr - jpix
        xc = self._bilinear(self._array("xgc"), ipix, jpix, fx, fy) / 1e5
        yc = self._bilinear(self._array("ygc"), ipix, jpix, fx, fy) / 1e5
        return np.where(ok, xc, -9999.0), np.where(ok, yc, -9999.0)

    def pixel_area(self, xr, yr):
        """Pixel-area correction (mag) at a raw detector position."""
        xr, yr = np.broadcast_arrays(np.asarray(xr, float),
                                     np.asarray(yr, float))
        ok = np.isfinite(xr) & np.isfinite(yr)
        ipix = np.where(ok, xr, -9).astype(int)
        jpix = np.where(ok, yr, -9).astype(int)
        ok &= ((ipix >= 1) & (ipix <= self.nxgc - 1)
               & (jpix >= 1) & (jpix <= self.nygc - 1))
        ipix = np.clip(ipix, 1, self.nxgc - 1)
        jpix = np.clip(jpix, 1, self.nygc - 1)
        mc = self._bilinear(self._array("mgc"), ipix, jpix, xr - ipix,
                            yr - jpix) / 1e4
        return np.where(ok, mc, 0.0)

    def reverse(self, xc, yc):
        """Distortion-corrected position -> raw detector position."""
        xc, yc = np.broadcast_arrays(np.asarray(xc, float),
                                     np.asarray(yc, float))
        ok = np.isfinite(xc) & np.isfinite(yc)
        xcu = 1 + (xc - self.xgc0)
        ycu = 1 + (yc - self.ygc0)
        ipix = np.where(ok, xcu, -9).astype(int)
        jpix = np.where(ok, ycu, -9).astype(int)
        ok &= ((ipix >= 1) & (ipix <= self.nxcg - 1)
               & (jpix >= 1) & (jpix <= self.nycg - 1))
        ipix = np.clip(ipix, 1, self.nxcg - 1)
        jpix = np.clip(jpix, 1, self.nycg - 1)
        xcg, ycg = self._array("xcg"), self._array("ycg")
        ok &= ((xcg[jpix - 1, ipix - 1] > UNSET) & (xcg[jpix, ipix - 1] > UNSET)
               & (xcg[jpix - 1, ipix] > UNSET) & (xcg[jpix, ipix] > UNSET))
        fx, fy = xcu - ipix, ycu - jpix
        xr = self._bilinear(xcg, ipix, jpix, fx, fy) / 1e5
        yr = self._bilinear(ycg, ipix, jpix, fx, fy) / 1e5
        return np.where(ok, xr, -1.0), np.where(ok, yr, -1.0)


@functools.lru_cache(maxsize=4)
def load(filename):
    """The STDGDC object of a file (kept, so a file is only read once)."""
    return STDGDC(filename)


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    gdc = load(sys.argv[1])
    u, v, w, x, y, m = np.loadtxt(sys.argv[2], usecols=range(6), unpack=True)
    xc, yc = gdc.forward(x, y)
    xr, yr = gdc.reverse(u, v)
    dm = m + gdc.pixel_area(x, y) - w
    print(f"{len(x)} stars of {sys.argv[2]}")
    for label, d in (("forward(x,y) - (u,v)", np.hypot(xc - u, yc - v)),
                     ("reverse(u,v) - (x,y)", np.hypot(xr - x, yr - y)),
                     ("m + pixel_area - w  ", np.abs(dm))):
        print(f"   {label}: median {np.median(d):.5f}  max {d.max():.5f}")


if __name__ == "__main__":
    main()
