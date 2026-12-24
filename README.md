# rumbl

using **R**oman to **U**ncover **M**oving **B**odies in **L**inked images

`rumbl` finds moving solar system objects in Nancy Grace Roman WFI images. One file, `params.in`, defines which exposures to use; `rumbl` downloads them, aligns them, searches for anything that moves, and checks what it finds against JPL's known objects. It measures positions and on-sky rates;
it does not fit orbits (yet).

## Install

`rumbl` needs Python 3.9 or newer, `gfortran` and `make`.

```bash
pip install rumbl
```

The Fortran programs are compiled and kept in `~/.cache/rumbl/`.

### Install from source

If you want to edit the code or use the latest development versions:

```bash
git clone https://github.com/skterry/rumbl.git
pip install -e ./rumbl
```

## Run

```bash
rumbl --template > params.in     # most users only need to edit [data] section
rumbl params.in                  # will run all steps in order
```

| step         | what it does                               | output                           |
|--------------|--------------------------------------------|----------------------------------|
| `fetch`      | download ASDF from MAST, convert to FITS        | `WFInn/DATA/`                    |
| `sourcefind` | find stars (`rst1pass`)                    | `WFInn/XYM/*.xympqrds`           |
| `align`      | align the exposures (`xym2mat`, `xym2bar`) | `WFInn/XYM/MAT.*`, `MATCHUP.*`   |
| `search`     | find moving objects (`find_movers`)        | `WFInn/MOVERS/movers_<date>/`    |

`WFInn` is the detector number. If you change the exposures under [data], the alignment is performed again with the new list. To run only one module in the pipeline, type e.g.:

```bash
rumbl params.in --steps search --detector 1,2
```

Disk space: Large ASDF files are automatically removed with keep_asdf      = no, converted FITS images are approx. 67 MB (real*4 byte size). PSFs are less than 1 MB per file, Distortion Corrections (GDCs) are ~270 MB per file, these are downloaded once into `lib/` in the clone (`~/.cache/rumbl/lib/` if `rumbl` was not installed from a clone) and re-used in subsequent runs.

## Results

In `WFInn/MOVERS/movers_<date>/`, view the following:

- `movers_maxmap_labeled.png`: all the tracks on one image
- `movers.pdf`: every candidate in every exposure
- `movers_tracks.txt`: positions and rates (M001, M002, ...). The last column
  is the known object: `-` is none, `?` is not checked

The other files are described at the top of `rumbl/find_movers.py`.

If the JPL query (`known_objects = yes`) hangs, the possible known objects will be missing from results. To add them later:

```bash
rumbl --match-known WFI01/MOVERS/movers_<date>
```

## Movies

```bash
rumbl --make-movies M001 M003    # these movers of the newest search
rumbl --make-movies              # make movies for all of them
```

This writes FITS cubes for DS9 next to the results and prints a `ds9` command
that can be copy/pasted to display the processed moving object.

## Good to know

- The default search (`method = streak`) is optimized for high-cadence sequences.
  For sparsely sampled imaging across many visits use `method = link`.
- `python -m rumbl.shift_and_stack_search` (in `WFInn/XYM`, after the align
  step) can be used as a "stack-and-shift" method to look for fainter objects by stacking along trajectories. It needs
  at least two visits, it is run independently and is not part of `rumbl params.in`.
- A "visit" in the `rumbl` nomenclature is a 'time group' made from the exposure times, not the visit number in the file names: a new group starts after a gap several times the
  usual spacing, and groups longer than an hour are cut into equal parts.
- `rumbl --list-params` explains every parameter, `rumbl --help` lists every possible execution argument.

## Credits and license

If you find `rumbl` useful in your research, please cite Terry et al. (2027)

    @article{terry2027rumbl,
            title={rumbl: using Roman to Uncover Moving Bodies in Linked images},
            author={Terry, Sean K},
            journal={arXiv e-prints},
            pages = {arXiv:},
            year={2026},
            eprint = {},
            archivePrefix = {arXiv}
            }

GPL v3, see `LICENSE`.
