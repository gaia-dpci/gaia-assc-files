# gaia-assc-files

This package finds which files of the Gaia DR4 ASSC tables contain a given list of sky
positions. It works on a local folder or directly on the Zenodo records, so you
download only the files you need instead of the whole dataset.

Three photometric systems are supported:

| System | Label | Zenodo DOI |
|---|---|---|
| Pan-STARRS1 | `PS1` | [10.5281/zenodo.24836442](https://doi.org/10.5281/zenodo.24836442) |
| Johnson–Kron–Cousins | `JKC` | [10.5281/zenodo.24836498](https://doi.org/10.5281/zenodo.24836498) |
| Dark Energy Survey | `DES` | [10.5281/zenodo.24836577](https://doi.org/10.5281/zenodo.24836577) |

The files are named

```
GAIA_DR4_ASSC_<SYSTEM>_<first_source_id>_<last_source_id>.fits.zip
```

The file name alone is enough to tell which part of the sky a file covers. See
[docs/how_it_works.md](docs/how_it_works.md).

## Installation

```bash
pip install git+https://github.com/gaia-dpci/gaia-assc-files.git
```

or, from a clone:

```bash
pip install .            # add [test] to also install pytest
```

Requirements: Python ≥ 3.9, `numpy`, `astropy`, `astropy-healpix` and `requests`. All of
them install with pip on Linux, macOS and Windows.

## Usage

### Python

```python
import numpy as np
from gaia_assc_files import find_files, find_urls, download_files

ra  = np.array([243.30, 308.27, 10.68])   # degrees, ICRS
dec = np.array([ 16.75,   6.04, 41.27])

# 1. Files already on disk (folder searched recursively)
m = find_files(ra, dec, "PS1", "/data/gaia_assc/ps1")

# 2. Zenodo: list the download URLs only (nothing is downloaded)
m = find_urls(ra, dec, "JKC")

# 3. Zenodo: download only the files that are needed
m = download_files(ra, dec, "DES", outdir="assc_des")

for file, idx in m.files.items():
    print(file, "contains positions", idx)
print("not covered by any file:", m.not_covered)
```

Every function returns a `Match(files, not_covered)`:

- `files` is a dict `{file: indices}`. The keys are local paths or download URLs. The
  values are the indices of the input positions that the file may contain.
- `not_covered` holds the indices of positions that no file covers (for example, where
  a file is missing from the folder).

The photometric system label is case-insensitive. Any other value raises `ValueError`.

### Command line

```bash
# positions.csv has a header line with columns ra,dec (degrees)
gaia-assc-files positions.csv --system PS1                    # print Zenodo URLs
gaia-assc-files positions.csv --system PS1 --download assc/   # and download them
gaia-assc-files positions.csv --system DES --dir /data/des    # local folder
gaia-assc-files positions.csv --system JKC --ra-col RA_ICRS --dec-col DE_ICRS
```

Each output line gives a file (or URL) and the number of input positions it covers.

## Important: what a match means

A match means **the file may contain your source**, not that it definitely does:

- **Padding.** The HEALPix pixel stored in a source_id is where the source was when Gaia
  first catalogued it. That can be up to about one level-12 pixel (~0.86′) from its
  catalogue position. By default (`pad=True`) the 8 neighbouring pixels are also checked,
  so near a file boundary you may get one extra file. Use `pad=False` to disable this.
- **Final selection.** After opening the files, cross-match on the `ra`/`dec` columns
  (or on `source_id`, if you know it) to select your sources.
- **High proper-motion stars** can lie further than ~1′ from their original pixel. For
  those, it is safer to search with the position at the Gaia reference epoch.
- **Footprints.** A file usually covers one compact patch of sky, but it can cover two
  separate patches when its source_id range crosses a HEALPix base-pixel boundary.

## Other functions

| Function | Purpose |
|---|---|
| `match_positions(ra, dec, names, system=None, pad=True)` | Match against any list of file names, paths or URLs |
| `list_files(system)` | `{file_name: url}` for a Zenodo record (metadata only) |
| `download(urls, outdir)` | Download given URLs; skips existing files |
| `source_id_to_healpix(source_id, level=12)` | HEALPix index (nested) stored in a source_id |
| `parse_file_name(name)` | `(system, first_source_id, last_source_id)` or `None` |
| `positions_to_healpix(ra, dec, pad=True)` | Level-12 pixels (plus neighbours) for positions |

`list_files`, `find_urls`, `download` and `download_files` accept `token=` (a Zenodo
personal access token) for restricted records.

## Tests

```bash
pip install .[test]
pytest
```

The tests use generated file names and do not need network access.
