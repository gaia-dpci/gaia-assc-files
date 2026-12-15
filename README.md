# gaia-assc-files

This package finds which files of the Gaia DR4 ASSC tables contain a given list of sky
positions. It works on a local folder or directly on the Zenodo records, so you
download only the files you need instead of the whole dataset.

Three photometric systems are supported. Labels are case-insensitive, and `DES` is
accepted as an alias of `DES_Y6`:

| System | Label | Zenodo DOI |
|---|---|---|
| Pan-STARRS1 | `PS1` | [10.5281/zenodo.24836442](https://doi.org/10.5281/zenodo.24836442) |
| Johnson–Kron–Cousins | `JKC` | [10.5281/zenodo.24836498](https://doi.org/10.5281/zenodo.24836498) |
| Dark Energy Survey, Y6 | `DES_Y6` | [10.5281/zenodo.24836577](https://doi.org/10.5281/zenodo.24836577) |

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
pip install .            # or: pip install ".[test]" to also install the test tools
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
m = download_files(ra, dec, "DES_Y6", outdir="assc_des_y6")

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
gaia-assc-files positions.csv --system DES_Y6 --dir /data/des_y6   # local folder
gaia-assc-files positions.csv --system JKC --ra-col RA_ICRS --dec-col DE_ICRS
```

Each output line gives a file (or URL) and the number of input positions it covers.

## Records that are not public yet

Until the Zenodo records are published, pass credentials. Either of these works:

- **Personal access token** — create one on Zenodo under *Account → Applications →
  Personal access tokens* with the `deposit:read` scope. It works for your own draft
  uploads and for restricted records you have been given access to.
- **Share-link secret** — the value after `?token=` in a link made with *Share* on the
  record page. It works for anyone holding the link, with no Zenodo account needed.

The simplest way is to set an environment variable once:

```bash
export ZENODO_TOKEN=...            # personal access token
# or
export ZENODO_SHARE_TOKEN=...      # secret of a share link
```

Every Zenodo function and the command line then use it automatically. You can also pass
the credentials explicitly:

```python
m = find_urls(ra, dec, "PS1", token="...")            # or share_token="..."

from gaia_assc_files import Credentials
cred = Credentials(token="...")                        # reuse for several calls
m = download_files(ra, dec, "JKC", "assc_jkc", credentials=cred)
```

```bash
gaia-assc-files positions.csv --system PS1 --token ...   # or --share-token ...
```

Prefer the environment variables: a token typed on the command line stays in your shell
history. For a draft record, the package lists the files through the draft API, so a
personal access token from the record's owner (or a co-owner) is needed. A share link
only works once the record exists as a published, restricted record.

## Reading the photometry

```python
from gaia_assc_files import download_files, read_file, select_sources

m = download_files(ra, dec, "PS1", "assc_ps1")
phot = select_sources(m.files, source_ids)     # rows for your sources, from all files
t = read_file("assc_ps1/GAIA_DR4_ASSC_PS1_..._....fits.zip", columns=["source_id"])
```

`select_sources` needs Gaia DR4 `source_id`s. If you only have positions, read the files
with `read_file` and cross-match on `ra`/`dec`.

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
| `list_file_info(system)` | `{file_name: {"url", "size"}}` for a Zenodo record |
| `read_file(path, columns=None)` | Read one `.fits.zip` file as an astropy Table |
| `select_sources(paths, source_ids)` | Rows for the given source_ids from several files |
| `download(urls, outdir)` | Download given URLs; skips finished files, retries when the server is busy and resumes interrupted downloads |
| `source_id_to_healpix(source_id, level=12)` | HEALPix index (nested) stored in a source_id |
| `parse_file_name(name)` | `(system, first_source_id, last_source_id)` or `None` |
| `positions_to_healpix(ra, dec, pad=True)` | Level-12 pixels (plus neighbours) for positions |

All Zenodo functions accept `token=`, `share_token=` or `credentials=`; see above.

## Tests

```bash
pip install ".[test]"
python -m pytest        # "python -m" runs pytest from the active environment
```

The default tests use generated files and a faked Zenodo, so they need no network.

### End-to-end test against the real data

`tests/test_zenodo_gspc.py` runs the whole chain on real data. For each system it:

1. takes 100 random sources from the Gaia DR4 GSPC table;
2. writes their `ra`, `dec` to a CSV file;
3. uses the package to find and download the matching Zenodo files, and reads the
   photometry;
4. checks that the package chose the right files and that every source was found.

It is excluded by default because it needs network access:

```bash
export ZENODO_TOKEN=...                  # while the records are not public
export GAIA_ASSC_WORKDIR=~/assc_test     # keeps the CSV and the downloads between runs
python -m pytest -m integration -s                 # -s prints the progress
GAIA_ASSC_SYSTEMS=JKC GAIA_ASSC_SEED=42 python -m pytest -m integration -s   # one system, repeatable
```

The random sample comes from the ESA Gaia archive by default. When ESA is busy, use a
partner data centre instead:

```bash
GAIA_ARCHIVE=aip python -m pytest -m integration -s        # Gaia@AIP, Potsdam
GAIA_ARCHIVE=ari python -m pytest -m integration -s        # ARI, Heidelberg
export GAIA_TAP_TOKEN=...                        # Gaia@AIP: sign in, user name -> "API Token"
export GAIA_TAP_QUEUE=2h                         # Gaia@AIP job queue: 30s, 5m (default) or 2h
GAIA_TAP_URL=https://.../tap python -m pytest -m integration -s   # any other TAP service
```

The queries run through `pyvo`. When an archive is slow, the test retries
(asynchronously, then synchronously) with pauses of 30 s and 60 s. Each sample query reads
the GSPC sources of 40 random HEALPix level-8 pixels, so it stays light even on a busy
archive.

If the archives are down, take the random sample from the DR4 bulk-download repository
(`cdn.gea.esac.esa.int`) instead. That is a separate file server:

```bash
GAIA_ASSC_SAMPLER=cdn python -m pytest -m integration -s    # bulk download only
GAIA_ASSC_SAMPLER=auto python -m pytest -m integration -s   # archive first, then bulk download
```

It picks 10 random sky regions (`GAIA_CDN_REGIONS`), draws random GSPC sources in each,
and reads their `ra`/`dec` from `gaia_source`. Only the needed columns and row groups of
the Parquet files are fetched, using HTTP range requests, so a run transfers a few MB,
not whole files. The sample therefore covers 10 patches of sky rather than the whole
sky. `tests/cdn_sample.py` explains the details and its settings.

To test Zenodo while the archives are down, reuse a saved sample. If the file doesn't
exist yet, the first run writes the sample there:

```bash
GAIA_ASSC_SAMPLE_CSV=~/assc_test/sample.csv python -m pytest -m integration -s
```

The test prints the number and total size of the files before downloading them. It
skips a system rather than download more than `GAIA_ASSC_MAX_GB` (default 20). The
module docstring lists all the settings.

A source can be missing from the PS1 or DES_Y6 files even though the package chose the
right file: a source enters each catalogue only if it has a valid standardised magnitude
in that system. The failure message tells the two cases apart.
