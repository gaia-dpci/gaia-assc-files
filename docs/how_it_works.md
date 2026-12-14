# How it works

## HEALPix in a nutshell

[HEALPix](https://healpix.sourceforge.io/) splits the sphere into 12 equal-area *base
pixels*, curved diamonds. Each level splits every pixel into 4:

| Level | Pixels | Pixel size |
|---|---|---|
| 0 | 12 | ~58.6° |
| 8 | 786,432 | ~13.7′ (0.052 deg²) |
| 12 | 201,326,592 | ~0.86′ |

Gaia uses the **nested** numbering. The 4 children of pixel `p` are `4p … 4p+3`, so a
block of consecutive numbers aligned to a multiple of 4^k is exactly one coarser pixel.
Consecutive pixel numbers therefore mostly describe a compact area of sky.

![The 12 HEALPix base pixels](img/healpix_base_pixels.png)

*The 12 base pixels (level 0) in equatorial coordinates, with their nested index. White
lines show level 1. Pixels 0–3 cover the north, 4–7 sit on the equator and 8–11 cover
the south. Every pixel at every level has the same area.*

![Nested numbering inside a base pixel](img/healpix_nested_ordering.png)

*Nested numbering inside base pixel 4. Each pixel splits into 4 children numbered
south → east → west → north. The red line joins the pixels in index order. It walks a
Z-shaped curve that stays inside one parent before moving on to the next, which is why
consecutive numbers stay close together on the sky.*

## HEALPix in a Gaia source_id

Every Gaia source_id stores the level-12 nested HEALPix index of the source:

```
healpix_level12 = source_id >> 35          # = source_id // 2**35
healpix_level_N = source_id >> (35 + 2*(12 - N))
```

For example, `source_id >> 43` gives the level-8 index, and `source_id >> 59` the base pixel.

Gaia source_ids are therefore sorted by sky pixel. A file that holds every source between
`first_source_id` and `last_source_id` covers the level-12 pixels from
`first_source_id >> 35` to `last_source_id >> 35`.

## Finding the file for a position

1. Convert each (RA, Dec) to its level-12 nested pixel (with `astropy-healpix`).
2. With `pad=True`, add the 8 neighbouring pixels.
3. Read the pixel range of every file from its name, sort the ranges, and find the file
   that contains each pixel with a binary search.

Only file names are needed. This is why the Zenodo functions can pick the right files
from the record's file list without downloading anything.

## Shape of a file's footprint

A file covers a union of HEALPix diamonds:

- **Usually one compact patch** with a staircase-shaped edge. The edge is jagged because a
  file's range rarely starts or ends exactly on a pixel boundary.

  ![A pixel range seen on the sky](img/healpix_range_staircase.png)

  *An arbitrary range of consecutive pixel numbers breaks down into whole diamonds of
  different sizes. Together they form one patch with a staircase edge. Shown at level 5
  for readability; a Gaia file works the same way at level 12.*
- **Sometimes two separate patches.** Inside each base pixel the numbering runs from its
  southern corner to its northern corner. A range that continues from one base pixel into
  the next therefore jumps across the sky. Check with
  `(first_source_id >> 59) != (last_source_id >> 59)`.

Example: `GAIA_DR4_ASSC_PS1_1198654178936661376_1747776059948382848.fits.zip`

- covers level-12 pixels 34,885,428 – 50,866,978, which is 7.9% of the sky (~3,275 deg²);
- about 3,165 deg² is in base pixel 2 (RA 180–270°, from about Dec +17° up to the north pole);
- a separate ~110 deg² diamond is in base pixel 3, around RA 315°, Dec 0°.

![Footprint of the example file](img/example_file_footprint.png)

*The example file covers two separate patches of sky. Its range runs to the end of base
pixel 2, whose last pixels are at the north pole, then continues into base pixel 3, whose
first pixels are at its southern corner on the equator.*

## Caveat: the pixel is where the source was first catalogued

The pixel in a source_id is the position at which the source was first catalogued, not
the final catalogue position. The two can differ by up to about one level-12 pixel
(~0.86′), and by more for stars with high proper motion. Padding covers the normal case.
Always do the final selection on `ra`/`dec` or `source_id` inside the files.

## Regenerating the figures

The figures in `docs/img/` are made by `docs/make_figures.py`. It needs `healpy` and
`matplotlib`, which are not dependencies of the package:

```bash
pip install healpy matplotlib
python docs/make_figures.py
```
