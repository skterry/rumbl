# Fortran programs

By Jay Anderson, Andrea Bellini (STScI), GNU license. Compiled by `rumbl` on first
use (see `rumbl/build.py`), or into `bin/` here by `make`.

| program     | does                          | source                                          |
|-------------|-------------------------------|-------------------------------------------------|
| `asdf2fits` | ASDF to FITS                  | `asdf2fits.F` (version 2026.11.30)              |
| `rst1pass`  | finds and measures stars      | `rst1pass.F` (2026.11.28A) + `readasdf_r4.f`    |
| `xym2mat`   | matches catalogs              | `xym2mat.F`                                     |
| `xym2bar`   | averages the matched catalogs | `xym2bar.F`                                     |

`asdf_uncompress_lz4_*` is used by the first two. Its C file contains LZ4 by
Yann Collet (BSD 2-clause, notice in the file).
