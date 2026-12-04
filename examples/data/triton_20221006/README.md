# Light curves of the Triton occultation of 2022 October 6

Three light curves of the stellar occultation of Gaia DR3 2639239368824994944 by Triton, reduced
for the example `examples/triton_2022.jl` from the raw images submitted to the Lucky Star
Occultation Portal. The event was published by Sicardy et al. (2024), A&A 682, L24
(doi:10.1051/0004-6361/202348756), who also used a CHEOPS light curve (not included here).

| File | Station | Telescope, instrument, filter | Exposure / cycle | Observers |
|---|---|---|---|---|
| `yanqi.txt` | Yanqi Lake Observatory (UCAS), China | 0.7 m CDK700, Andor iKon-L DZ936-BV, Rc | 1 s / 1.70 s | F. D. Romanov, Y. M. Mao, R. H. Ye, Q. Y. Zou, Y. K. Sun, Y. Y. Shen, J. Y. Zhao |
| `hct.txt` | Himalayan Chandra Telescope, IAO Hanle, India | 2.0 m, TIRSPEC (HAWAII-1), J | 0.210 s reads, ramps of 32 s every 38.35 s | B. C. Bhatt, S. Pramod Kumar |
| `growth.txt` | GROWTH-India Telescope, IAO Hanle, India | 0.7 m, Andor iKon-XL, R | 3 s / 4.08 s (egress only) | V. Swain |

Columns: UTC at mid-exposure, flux of the star and Triton normalised to 1 outside the event, 1σ
(the scatter outside the event).

## Reduction

Aperture photometry with Lightcurves.jl (`centroid`, `aperture`, `robust_stats`). Neptune
(V ≈ 7.8) is 15–18″ from the target.

* **Yanqi Lake** (1.22″/px, 2×2 binning): Neptune's azimuthal median profile (target masked) is
  subtracted from every frame; target aperture r = 2.5 px, sky annulus 7–11 px; divided by
  Neptune measured with the same radius (this removes the flux lost from the small aperture in
  moments of poor seeing). Times: `DATE-OBS` (start of exposure, ms, NTP) + 0.5 s.
* **GROWTH** (one 150-frame cube, 2×2 binning): the same procedure, r = 2.5 px. Times: start of
  the cube from `FRAME` (14:41:46) and `MILLISECONDS` (599), cycle `KCT` = 4.0771 s, + 1.5 s to
  mid-exposure. The raw flux falls by a factor of four during the sequence (clouds); the ratio to
  Neptune stays flat. Seven frames where Neptune jumps (cosmic rays, glitches) are removed.
* **HCT**: TIRSPEC reads non-destructively up the ramp: 153 reads every 0.210367 s
  (`NDRRDTM`), then 6.2 s dead time. The flux per read is the difference of consecutive reads
  (the first two reads of a ramp are skipped). Target and a field star in an aperture of
  r = 8 px (2.4″), sky annulus 12–18 px; the target is divided by the median of the field star
  over the ramp. A trend common to target and star (+9 % from the start to the end of a ramp)
  is divided out. Neptune is faint in J and not subtracted.
* **HCT times**: the headers give only the time the files were written (whole seconds, after
  each ramp). A regular ramp cadence fitted to the first-file seconds of 38 ramps (14:23–14:48)
  gives the period (38.350–38.357 s) and the phase to ±0.04 s; read k of a ramp is at
  `W − (153 − k) × 0.210367 s`, with `W` the file-writing time. The delay between the last read
  and the writing is unknown and taken as zero: fit a clock offset for this light curve (the
  example finds −0.46 ± 0.20 s). The steep parts of ingress and egress fall into dead times.

Scatter per point outside the event: Yanqi Lake 3.2 %, GROWTH 4.9 %, HCT 6.2 % (Sicardy et al.
2024: 4 %, 5 %, 9 %).

The raw images (about 10 GB) are not public and not included.
