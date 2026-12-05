# Light curves and timing

## Reading light curves

```julia
lc = read_pymovie("pymovie.csv")                        # date from the header (or date="YYYY-MM-DD")
lc = read_tangra("tangra.csv"; date="2024-01-10")        # SignalMinusBackground (1)
lc = read_astroimagej("measurements.tbl"; target=1)      # JD_UTC, rel_flux_T1 ± rel_flux_err_T1
lc = read_lightcurve("lc.txt"; timescale=:jd, cols=(1, 2, 3))   # generic text file
```

`read_lightcurve` reads generic text files; the readers for PyMovie, Tangra and AstroImageJ
take the columns and the date from the files of these programs. `normalize`, `select`,
`detect_occultation` and `simulate_lightcurve` prepare, cut, search and simulate light
curves (see the [API reference](../api.md#Light-curves-and-photometry)).

## Fitting the contact times

`fit_timing(lc; vel, dist, star_diam)` fits the immersion and emersion times with a physical
model of the light curve: Fresnel diffraction integrated over the passband, the projected
stellar disc and the exposure time, with the flux levels profiled (fitted at each step by
linear least squares). The result has the covariance of the times; `sample` gives their
posterior. Short (grazing) events and partial transparency are part of the model.

### Meaning of immersion and emersion

The fitted times are **geometric contacts**: immersion is when the stellar centre crosses
into the body’s projected limb, and emersion is when it crosses out. The model places the
diffraction pattern relative to these contacts and then averages over the passband,
projected stellar disc and exposure. The times are inferred from the full model profile,
rather than from a fixed observed flux threshold.

For an ideal monochromatic point source at an isolated, opaque straight edge, with no
exposure averaging, the intensity at geometric contact is **25% of the unocculted stellar
intensity**. Finite stellar diameter, exposure integration, partial transparency and
interference between nearby edges can change the intensity at contact. Background or
body light also changes the corresponding fraction of the measured total flux. The 25%
value therefore should not be used as a general threshold for measured light curves.

`fit[:immersion]` and `fit[:emersion]` give the fitted offsets and their local covariance
standard errors in seconds, relative to `lc.tref`. Use `contact_times(fit)` to obtain the
contacts as absolute `Epoch`s and their errors in seconds.

The [diffraction timing example](../generated/diffraction_timing.md) shows the geometric
contacts, diffraction fringes and the effects of smoothing on a synthetic light curve.

## Reading the timing-fit plot

`plot(fit_timing(lc; ...))`:
* The light curve (points) with the model, which includes diffraction, the stellar diameter
  and the exposure.
* Dotted vertical lines mark the fitted immersion and emersion times.
* Residuals are shown below, offset; they should scatter without structure. Systematic
  wiggles at the contacts point to a wrong velocity, stellar diameter or exposure time.

![Timing fit](../assets/figures/timing_fit.png)

## Video time inserters and camera delays

Analogue video (PAL 25 frames = 50 fields per second, NTSC 29.97/59.94) is timed by a video time inserter (VTI)
that writes a GPS time into every field. Lightcurves.jl reads these stamps from the recording (`VideoFile`,
`vti_extract`, `vti_learn`, `vti_read`) and fits the time base (`vti_timebase`, `vti_field_times`). Two
corrections turn an inserted time into the time of the event:

1. **What the stamp marks** ([`vti_convention`](@ref)): IOTA-VTI, the Sven Andersson VTI and GPSBOXSPRITE3 (1/3
   lines) stamp the end of the field's exposure, Cuno and TIM-10 its start, KIWI-OSD and GPSBOXSPRITE3 (2/4 lines)
   both [Dangl2024](@cite). The offset to mid-exposure is ±½ field (±10 ms PAL, ±8.3 ms NTSC).
2. **The camera delay** ([`camera_correction`](@ref)): integrating cameras (WAT-120N/N+, WAT-910HX/BD, PC165DNR,
   SCB-2000N, Mallincam) output an image one or more fields after its exposure ended. The tables are G. Dangl's EXTA
   measurements, for evaluation in field or frame steps, with tolerances; the values of the IOTA report form
   [IOTAform2024](@cite) are available with `source = :iota` (they refer to PyOTE/Occular/R-OTE output and agree with
   Dangl's for non-integrating modes).

[`video_time_correction`](@ref) combines both:

```julia
c = video_time_correction(vti="TIM-10", camera="WAT-120N", mode="off", system=:pal)
c.total                       # −0.030 s: +10 ms (stamp = exposure start) − 40 ms (camera delay)
lc_utc = shift(lc, c.total)   # light curve timed by its raw field stamps → event time scale
```

Two checks belong to every video reduction: which field carries which stamp (Lightcurves.jl `vti_field_of` on the
E/O markers or the digits; a wrong assignment shifts all times by one field), and the field pairing of an integrating
camera (Dangl's sequence "A": the image content changes only between frames). Cameras with automatic integration
(Mintron, SCB-2000N, Mallincam) need the actual number of fields per integration counted in the recording.

## Double stars

When the occulted star is double, the stations see the occultation of either component, with
different depths, or of both. The light curves are then fitted directly with a model of two
point sources:

```julia
r = fit_limb(ev; photometry=true, double_star=true,
             init=Dict(:star_f1 => 0.75, :star_x1 => -300.0, :star_y1 => -200.0, …))
r[:star_f1], r[:star_sep_mas], r[:star_pa], r[:star_dmag]
post = sample(r)                                      # the uncertainties
```

The primary carries the fraction `star_f1` of the flux and lies at (`star_x1`, `star_y1`) [km,
in f and g at the body] from the photocentre, the secondary at −f₁/(1 − f₁)·(x₁, y₁). Each is
occulted by the same limb, with diffraction, the stellar disc and the exposure. Derived are the
separation (`star_sep_km`, `star_sep_mas`), the position angle of the secondary from the
primary and the magnitude difference. As every joint fit of light curves, it needs a start near
the solution (e.g. from the depths and times of the drops) and its uncertainties are best taken
from the posterior. See the [2007 OC10 example](../generated/2007oc10_2022.md).

### Predictions for a double star

For a known or suspected double star (a companion in a catalogue of doubles, a Gaia star with a
high RUWE, a previous occultation with two steps), the expected signature can be shown before the
event. [`companion_star`](@ref)`(star; sep, pa)` places the companion at the separation `sep` [mas]
and position angle `pa` [deg, from north through east] from the star, with the same proper motion
and parallax; [`companion_event`](@ref) is the same occultation for the companion, with its own
shadow path:

```julia
evB = companion_event(ev; sep=3.0, pa=120.0)
geomap(occ_map(ev); overlays=[occ_map(evB)], overlay_labels=["companion"], path_label="primary")
p = predict_lightcurve(ev, observer, -60:0.05:60; companion=(3.0, 120.0), flux_ratio=1/3,
                       center=(f0, g0), exptime=0.5)
plot(p.lightcurve); p.contacts_A, p.contacts_B
```

[`predict_lightcurve`](@ref) adds the occultations of both stars, each along its own track with
diffraction, the stellar disc and the exposure, weighted by the flux ratio `q` (companion/primary):
the flux drops to `1/(1 + q)` where only the companion is hidden and to `q/(1 + q)` where only the
primary is. `center` shifts the body from the ephemeris (e.g. by a fitted offset). The catalogue
position of an unresolved pair is its photocentre: with `photocentre = true` the primary is placed
`q/(1 + q) · sep` from it, opposite to the companion.

