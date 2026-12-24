"""
Readers for the text files of rst1pass, xym2mat and xym2bar.
"""
import os


def read_input_list(filename):
    """Map image number -> star list file name from an IN.xym2mat file."""
    files = {}
    with open(filename) as f:
        for line in f:
            parts = line.split()
            if not parts or not parts[0].isdigit():
                continue
            files[int(parts[0])] = parts[1].strip('"')
    return files


def read_gdc_files(filename):
    """Map image number -> the STDGDC distortion file of an IN.xym2mat file.

    That is the "s" qualifier of the line ("s/path/to/STDGDC_....fits");
    None for a star list that xym2mat used in the raw frame.  A relative
    path is taken relative to the directory of the input list (where
    xym2mat was run).
    """
    base = os.path.dirname(os.path.abspath(filename))
    gdc = {}
    with open(filename) as f:
        for line in f:
            parts = line.split()
            if not parts or not parts[0].isdigit():
                continue
            gdc[int(parts[0])] = None
            for part in parts[2:]:
                part = part.strip('"')
                if part[:1] in ("s", "S") and len(part) > 1:
                    gdc[int(parts[0])] = os.path.join(base, part[1:])
    return gdc


def catalog_header_value(catalog, key):
    """Value of a "#  KEY: value" line in the header of an rst1pass
    catalog (None if it is not there)."""
    with open(catalog) as f:
        for line in f:
            if not line.startswith("#"):
                break
            parts = line[1:].split(None, 2)
            if len(parts) >= 2 and parts[0] == key + ":":
                return parts[1]
    return None
