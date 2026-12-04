# Light curves of the 29P/Schwassmann–Wachmann 1 occultation of 2022 December 5

The SOAR light curves of C. L. Pereira et al., "Centaur 29P/Schwassmann–Wachmann 1 and its
near-nucleus environment from a stellar occultation", Phil. Trans. R. Soc. A 383 (2025),
preprint [arXiv:2411.16358](https://arxiv.org/abs/2411.16358). Published at the CDS as catalogue
`J/other/RSPTA/383.189`; the three tables were retrieved on 2026-12-04 through the VizieR mirror
at IDIA (the CDS file server was unreachable) with the ASU-TSV interface, e.g.

    https://vizier.idia.ac.za/viz-bin/asu-tsv?-source=J/other/RSPTA/383.189/soarn&-out.max=unlimited&-out.all

| File | Table | Content |
|---|---|---|
| `soarn.tsv` | `soarn` | the normalised SOAR light curve, 2997 points (0.5 s exposures, 08:01:15–08:26:13 UTC) |
| `preca.tsv` | `preca` | 200 points before the closest approach (08:09:10–08:10:50) |
| `postca.tsv` | `postca` | 200 points after the closest approach (08:12:40–08:14:20) |

Columns: `recno`, `JD` (Julian date of mid-exposure), `Time` (seconds after 2022-12-05 00:00:00
UTC, the same instants), `Fobs` (normalised observed flux), `Ffit` (the authors' best-fitting model:
an opaque box with diffraction, without the near-nucleus dust), `res` (O − C). `preca` and
`postca` are subsets of `soarn` with the same values.

Telescope: SOAR 4.1 m, Cerro Pachón, Raptor Merlin 247 camera, open filter, GPS timing. The
light curve was detrended with a Savitzky–Golay filter (135 s windows) by the authors, which
removes broad, slow variations, including any smooth coma dimming.

Note: the authors' model (`Ffit`) has its mid-time at 08:11:25.32 on this time axis, while the
contact times in the paper's text (08:11:23.00 and 08:11:26.64) give 08:11:24.82: the two differ by
0.50 s, one exposure. The example uses the times of the table.
