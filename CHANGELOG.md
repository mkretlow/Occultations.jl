# Changelog

All notable changes to Occultations.jl are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the package uses
[semantic versioning](https://semver.org/).

## [Unreleased]

### Added

- **Video timing**: `vti_convention(device; stamp, system)` (what the stamp of IOTA-VTI, KIWI-OSD, TIM-10, Cuno,
  Sven Andersson and GPSBOXSPRITE3 marks, after G. Dangl's measurements), `camera_correction(camera, mode;
  system, evaluation, source)` (camera delays and tolerances of 11 analogue cameras: Dangl's EXTA tables, or the
  IOTA report form V5.6.12r with `source=:iota`), `video_time_correction(; vti, camera, mode, …)` (both
  combined), `camera_models`, `video_field_duration` and `shift(lc::LightCurve, dt)`. Reading the stamps from
  the video is in Lightcurves.jl (`VideoFile`, `vti_read`, `vti_timebase`).

- **Predictions for double stars**: `companion_star(star; sep, pa)` (the companion with the same proper
  motion and parallax), `companion_event(event; sep, pa)` (its own shadow path; maps with
  `geomap(…; overlays=[…])`) and `predict_lightcurve(event, observer, times; companion=(sep, pa),
  flux_ratio, center, exptime, …)`: the two-step light curve of an observer, both stars occulted along
  their own tracks with diffraction, stellar disc and exposure (also the single-star prediction without
  a companion).

- **Gaia DR4**: `query_gaia(…; release="dr4")` reads `gaiadr4.gaia_source` from the ESA archive (reference
  epoch 2017.5; DR4 is not on VizieR yet, so there is no VizieR fallback for it). Stars from Gaia now carry
  the catalogue designation as name ("Gaia DR4 …").
- **Full astrometric covariance of stars**: `Star` has `corr` (the ten Gaia correlation coefficients,
  filled by `query_gaia` from the archive and from VizieR) and `position_covariance(star, t)` propagates
  the five-parameter covariance (positions, parallax with its parallax factors, proper motions) to an epoch.
- **Quality flags of stars**: `Star.quality` (RUWE, double-peak fraction, harmonic amplitude, excess noise;
  duplicated and non-single-star flags in DR3; unreliable-astrometry and blend flags in DR4) and
  `star_quality_warnings(star)`; an `Event` warns once per star when the catalogue gives a reason to
  distrust its astrometry (RUWE > 1.4, double peaks > 10 %, …).

- **Example `29p_2022.jl`**: the occultation by 29P/Schwassmann–Wachmann 1 on 2022 December 5
  (Pereira et al. 2025, SOAR, light curve from the CDS): timings of the nucleus, the semi-transparent
  dust before the immersion (τ′/2 = 0.16 −0.04 +0.05 vs 0.18 ± 0.02) with its posterior, the two
  circular solutions and their astrometry, and the detection limits; the paper's quoted contact times
  are 0.50 s earlier than its published light curve and model.
- **Dust next to the body** in timing fits, modelled as a semi-transparent strip: `fit_timing(lc; …, dust=:immersion)`
  (or `:emersion`) adds a strip of fitted width and opacity adjacent to the body, computed together
  with it as adjacent strips with diffraction (dust or a jet close to the nucleus of a comet or
  active Centaur). Parameters `dust_width`, `dust_opacity`; derived `dust_km`, `dust_tau`
  (apparent optical depth). Long exposures (more than five Fresnel scales) use a new fine-grid
  evaluation of the strip amplitudes with a running exposure integral (agrees with the
  sub-sampled computation to < 10⁻³ and is about 70 times faster). A Monte Carlo test showed that
  the covariance error of the dust width can be several times too small; the docstring and the
  comet guide recommend the posterior.
- **`opacity_limits(lc; vel, exclude, nsigma=3, bin_km)`**: upper limits on the apparent opacity and
  the apparent equivalent width of further material along a chord, and the samples (or bins)
  above them, as used for rings, jets and dust around small bodies. On the 29P SOAR light curve it
  reproduces the published limits and single-point features (Pereira et al. 2025).

- **Example `triton_2022.jl`**: the stellar occultation by Triton on 2022 October 6
  (Sicardy et al. 2024; Yuan et al. 2024 as a second comparison). Three light curves (HCT J band,
  GROWTH-India, Yanqi Lake), reduced for the example from the raw images of the Occultation Portal
  with Lightcurves.jl (Neptune's radial profile removed; HCT read times reconstructed from the
  file-writing seconds of the detector ramps); stored with a description of the reduction in
  `examples/data/triton_20221006/`. Joint fit of the light curves with `triton_atmosphere()` and
  Triton's flux share per light curve: p₁₄₀₀ = 1.25 ± 0.13 µbar (paper 1.211 ± 0.039 µbar with
  CHEOPS), closest approach within 3 km of the paper, the central flash at Yanqi Lake, the
  pressure–cross-track degeneracy of two sites in the χ² profile.

- **Earth orientation (IERS EOP)**: `read_eop` reads the IERS `finals` series (UT1 − UTC, polar
  motion, measured/predicted flags) into an `EOPTable`; `set_eop!` sets it for all computations,
  `earth_orientation(t)` reports the values used and whether they are measured. All functions that
  took `dut1` (`gcrs_position`, `positionv`, `topocentric_vector`, `altaz`, `sidereal_time`,
  `shadow_path`, `substellar_point`, `occ_map`, `celestial_to_terrestrial`) also accept `xp`, `yp`
  (polar motion, arcsec) and `eop`. Explicit values take precedence, then `eop=`, then the table
  set with `set_eop!`, then 0 as before. Without UT1 − UTC an observer can be off by up to ~400 m,
  without polar motion by ~10 m. Checked against SPICE (NAIF ITRF93 high-precision kernel) for
  lunar occultations: contact times within 0.2 ms.
- **Differential gravitational light deflection** by the Sun, Jupiter and Saturn in the occultation
  geometry (`positionv`, `_fg_at` and everything built on it: tracks, fits, `closest_approach`,
  `predict`, `shadow_path`, `occ_map`), keyword `deflection=true`. Star and body were both taken
  without deflection, but the starlight is deflected more than the light of a body at a finite
  distance: e.g. 1.9 mas (2.1 km) for a main-belt asteroid at quadrature, 0.02–0.1 mas (0.5–3 km)
  for a TNO, 1.6 mas for a star 10 Jupiter radii from Jupiter, metres for the Moon. Not applied to
  `EphemPlane` (its elements define the geometry). `deflection=false` restores the previous results.

### Changed

- `position_error(star, t)` now includes the parallax error and the correlations (it is the square root of
  the diagonal of `position_covariance`); for stars without correlations and with a parallax error the
  values change slightly (e.g. −2 to −10 % for the 29P star of 2022 with DR3 correlations). Astrometry
  errors from `astrometry(fit)` change accordingly.

- Results of the occultation geometry change by the light deflection above (up to a few mas;
  shifts of the shadow, the chords and the astrometry, not of the fitted shapes). The `dut1`
  keywords default to `nothing` (meaning: from the EOP table if set, else 0).

### Fixed

- **Dates from 2027 on**: `Epoch` arithmetic (`t + s`, used by `positionv`, `closest_approach`,
  `shadow_path`, `predict`, …) failed with `AssertionError`, and UT1 (`ut1_jd`, observer positions)
  likewise. ERFA flags dates more than five years after its leap-second table (ERFA 2.0.0: from
  2027) as "dubious year"; ERFA.jl asserted on that status or printed a warning on every call. The
  package now calls these ERFA routines directly, accepts that status silently (UTC − TAI is held
  constant after the last tabulated leap second, 2017-01-01) and still rejects invalid dates.
- **Light curves of grazes** (photometric limb fits): for a body much larger than the Fresnel
  scale, a chord close to the tangency was modelled as an opaque strip of vanishing normal width,
  so the dip faded and vanished abruptly when the track no longer touched the outline; the
  contacts of events between two samples were taken on a straight track through the nearest
  sample and jumped with it. Joint light-curve fits stopped on the resulting steps of χ² (the
  "double star (photometry)" fit converged at χ² 2400–3600 instead of 2030). Grazes and near
  misses (chord depth < 3 F, misses < 30 F, plus the stellar diameter; bodies with R > 20 F) now
  use straight-edge diffraction at the normal distance of the star to the limb along the curved
  track, exposure-averaged exactly in linear pieces: continuous through the tangency, ≈ 25 %
  intensity at the limb, bright fringes for near misses. Blended smoothly into the contact model
  for chords 3–6 F deep; deep chords and small bodies are unchanged. Contacts of short events are
  bisected on the track around the refined closest approach.
- `EphemKeplerian`: the time since the epoch of the elements was formed from a single Float64
  Julian date (40 µs resolution), which made positions jump by ~0.2 m and finite-difference
  velocities noisy at the 1e-4 km/s level; it is now formed from the two-part date.

## [0.2.0] – 2026-12-02

### Added

- **Comets and active Centaurs**: a dust coma in joint light-curve fits (`fit_limb(...; coma=PowerLawComa(...))`).
  The model is τ ∝ ρ^(−k) with a core radius and a cosine asymmetry (e.g. sunward). Fit parameters
  `coma_tau`, `coma_k`, `coma_asym_e`, `coma_asym_n`; derived Afρ, asymmetry and its position angle.
  New functions: `optical_depth`, `transmission`, `coma_transmission` (for simulations),
  `afrho_to_tau` / `tau_to_afrho`, `column_density` (line-of-sight integral of a spherical coma),
  `sun_position_angle`. With a coma, the nucleus is seeded from the drops below half the baseline.
  Guide page "Comets and active Centaurs"; synthetic example `sim_comet` (a 29P-like nucleus in an
  active coma). Tests against the analytic column densities (with and without decay: the
  Bickley function).
- **Atmospheres**: any temperature profile `T(r)` (`Atmosphere(...; temperature=f)`), the
  template of Dias-Oliveira et al. (2015) (`DO15Temperature`), the pressure at a reference
  radius (`rref`, e.g. Triton's p₁₄₀₀), Triton's 2017 model of Marques Oliveira et al. (2022)
  (`triton_atmosphere`), the surface pressure of a profile (`surface_pressure`); the stellar
  disc is averaged in two dimensions near the central flash; `background=:free` in joint
  light-curve fits profiles the zero level of each light curve (the flux of the occulting body,
  e.g. Triton). Tests against the Baum & Code (1953) solution and the half-light pressure of
  Sicardy (2022).
- Manual page comparing the atmosphere model with Baum & Code, Sicardy and Arimatsu et al.
- Data of the Triton occultation of 2017 October 5 (stations, star, ephemeris; light curves
  pending).
- The 3-D guide page points to the interactive demo `examples/occview_demo.jl`.
- `contact_gaps(timing_fit)`: whether each fitted contact falls in a gap between exposures, and
  the gap bounds (the honest interval there; the covariance error is not meaningful).
- `pluto_atmosphere_do15()`: Pluto's DO15 template with the conic from the surface (1187 km) and the
  pressure at 1215 km (p₁₂₁₅), as used for Pluto's pressure monitoring; p₁₁₈₇/p₁₂₁₅ = 1.844
  (published 1.837). With DO15's r₁ = 1190.4 km the ratio would be 2.20.
- `flux_levels(fit, chord)`: the profiled unocculted and zero levels of a light curve in a joint
  photometric fit, and φ₀ = bottom/top (e.g. the flux of Pluto and Charon) with its uncertainty. With
  `background=:free`, φ₀ of every light curve is a derived quantity (`fit[Symbol("phi0_", chord)]`, shown in the
  fit summary); its σ combines the least-squares error of the levels with the propagated parameter covariance.
- `LightCurve(times::Vector{String}, flux)`: times as ISO 8601 UTC strings (any number of decimals).
- `query_gaia(...; service=:auto | :esa | :vizier, vizier=mirror)`: Gaia DR3/DR2 from VizieR
  (I/355/gaiadr3, I/345/gaia2) when the ESA archive fails (`:auto`, the default) or on request;
  mirrors in `Occultations.VIZIER_MIRRORS`.

### Fixed

- `profile` and `confidence_interval`: reproducible, independent of the global random state. Refits
  from an inadmissible start searched nearby with `Random.default_rng()`, so an interval could
  change in the 7th digit between two calls (and a test failed depending on the package load
  order). Each profile value is now refitted with its own `Xoshiro(seed)` (new keyword `seed=1`).
- Manual: the method docstrings of `geomap(::OccMap)`, `geomap(::OccMap, ::OccMap)`,
  `meshview(::AbstractShape)` and `meshview(::Body, t)` (the keywords) were missing from the API
  page, which showed only the summary docstrings.
- `query_gaia`: a clear error when the Gaia archive returns an HTML page (maintenance) instead of a
  table; before, a `KeyError "source_id"`.

### Changed

- **Breaking: Makie and GeoMakie are weak dependencies** (package extensions
  `OccultationsMakieExt` and `OccultationsGeoMakieExt`, like HTTP and SPICE). `using Occultations`
  no longer loads a graphics stack: about 7 s → well under 1 s, fewer packages to install
  and precompile, and no Makie/GeoMakie compat bounds unless they are used. `geomap` needs
  `using GeoMakie`; `meshview`, `occview` and `occanimate` need Makie, which any backend loads
  (`using CairoMakie` or `using GLMakie`). Calling them without it gives an error with that hint.
  The internal modules are now `Base.get_extension(Occultations, :OccultationsGeoMakieExt).GeoMaps`
  and `Base.get_extension(Occultations, :OccultationsMakieExt).{MeshViews,OccViews}` (was
  `Occultations.GeoMaps` etc.).
- `fit`: for problems with constraints (negative chords and visible segments of limb fits,
  not light-curve fits) every start is also solved by a staged search (`relax=true`, the
  default): the constraints as weak penalties first, tightened in steps, then the problem itself
  from the nearest admissible point; the better solution is kept. Since negative chords are
  checked exactly, hard constraints can split the admissible parameters of composite limbs into
  pieces that a local search from a random start cannot leave (the synthetic contact binary:
  χ²/dof 3316 → 1.8 in its first pass). `relax=false` restores the previous search.
- Example `sim_contact_binary`: soft negative chords, a two-step contact-binary fit (without,
  then with the visible segments), the second pass started from the first.
- 2002 GZ32 moved to the reproduced examples (one event); its comparison updated (radial
  residuals and residuals along the chords now give the same limb).
- `fit_timing` / `TimingProblem`: the starting values are also searched on a joint (t₁, t₂) grid
  (±4 exposure times), solutions whose event dims no exposure are excluded from the start, and a
  warning is issued if the fit ends in such a degenerate solution. Sparse light curves (one point
  in the event, long dead times) could end with both edges in one gap between exposures.
- `LimbProblem` with `photometry`: if an event has fewer than three timed contacts and `init`
  gives no centre, light curves without timed contacts give starting values from their main drop
  (`detect_occultations`, SNR ≥ 5; not with an atmosphere or a double star), also for `BinaryLimb`
  and `ContactBinaryLimb`; before, such fits started at (0, 0) with the body radius and could
  stop with every chord missing the limb. Fits with contacts or a given centre are unchanged.
- `LimbProblem`: a warning when a light-curve chord without contacts that is not fitted
  photometrically (hence a negative chord) shows a clear drop. `check_negative_chords(fit)`
  skips the light curves of the fit; `check_negative_chords(event, outline; exclude=…)`.
- Docstring of `LimbProblem`: `dt_<chord>` is the correction added to the recorded times (minus
  the clock error).

### Fixed

- Plots of photometric limb fits (`plot(fit)`, `plot(posterior)`): light curves without timed
  contacts were drawn as negative chords (dashed, "(−)") even where the fitted limb crosses them;
  they are now drawn as positive segments between the contacts predicted by the fitted limb
  ("(light curve)"), and as negative chords only where the limb misses them.

- `TimingProblem`: the bottom flux level is profiled only while the model has at least three deep
  points (as in `LimbProblem`), not merely because the start had them; a solution that barely
  dimmed any exposure could fit a drop with an absurd bottom level (e.g. −900) and a good χ².
- `confidence_interval`: profile values whose refit fails (an inadmissible start far from the
  best fit, e.g. an emersion fixed before the immersion) are treated as beyond the domain and the
  search backs off towards the best fit, instead of returning `NaN`; the result could depend on
  the state of the random number generator through the replacement of inadmissible starts.
- Atmospheres without a free-molecular-flow tail: the altitude grid could be far too coarse
  for thin layers above an extended atmosphere (2002 XV93-like bodies: flux at the surface
  edge 0.63 instead of ≈ 0.44); the step is now at most 1/50 of the smallest density scale
  height and the rays are spaced evenly in density e-folds. The bending integral resolves the
  deepest scale height also for a high model top.
- Dispersion of the N₂ refractivity: K = 1.091×10⁻²⁹ + 6.282×10⁻³²/λ² m³ (Washburn 1930, as
  used by Dias-Oliveira et al. 2015); the dispersion term was 9 % too large (0.1 % in K).
- Joint light-curve fits with an atmosphere: one ray tracing per event and passband, rescaled
  exactly to each observer's distance (previously one per chord, and the cache was cleared on
  every call with more than 16 light curves).

## [0.1.0] – 2026-11-07

First version.

### Added

- Synthetic diffraction timing example with passband, stellar-disc and exposure smoothing
  comparisons, fitted contacts and residuals; figures exported as PNG and vector PDF.

### Fixed

- Direct light-curve fits: an event shorter than the sampling, lying between two exposure
  midpoints, was missed (model flux 1); a light curve wholly inside the occultation gave NaN.
- `profile` of the only free parameter returned NaN, and `confidence_interval` then reported a
  vanishing interval; profiled values outside the parameter bounds got a finite χ². Now:
  `Inf` outside the bounds, `NaN` for a failed refit, intervals limited by the bounds, `±Inf`
  where Δχ² does not reach the threshold.
- Covariance from the singular value decomposition of the Jacobian instead of the
  pseudoinverse of JᵀJ: directions the data do not constrain get σ = `Inf` instead of 0.
- Negative chords (and the visible segments of positive chords) are checked exactly, not only
  at their 400 samples: a limb could cross a chord between two samples (up to 40 km apart).
  The intervals where a crossing is possible follow from a bound on the rate of change of the
  radial distance and are searched by golden section; also in `check_negative_chords`.

### Added

- `sample(…; init)`: the starting positions of the walkers, as a matrix or a function that
  draws one start (e.g. from broad ranges, to search for other modes).
- **Observation reports** in the CORA format: `read_cora_report`, `cora_chord`.
- **Light curves**: readers (text, PyMovie, Tangra, AstroImageJ), normalisation, event
  detection; a physical model with Fresnel diffraction over the passband, the stellar disc,
  the exposure time, finite opacity and several drops per light curve; fitted timings.
- **Double stars**: `double_star=true` in joint light-curve fits: two point sources with a free
  flux ratio and separation, each occulted by the limb; separation, position angle and
  magnitude difference derived. Example: 2007 OC10, 2022 (Gómez-Limón et al. 2025).
- **Atmospheres**: hydrostatic, spherically symmetric atmospheres (N₂, CH₄, CO) ray-traced to
  the refracted flux; the surface pressure as a fit parameter.
- **Limb fits** for one or several events: circle, ellipse, triaxial ellipsoid with pole and
  rotation, triangle meshes; binaries and satellites (`BinaryLimb`), contact binaries
  (`ContactBinaryLimb`, `ContactBinaryEllipsoids`), ring systems (`RingedLimb`, ring
  detections as contacts or mid-times); negative chords as hard or soft constraints, clock
  offsets, rotational amplitudes and phases, priors, limb and ring allowances (`σ_limb`,
  `σ_ring`); joint fits of the light curves with the limb.
- **Uncertainties**: covariance, propagation to derived quantities, χ² profiles and
  confidence intervals, Bayesian posterior sampling.
- **Astrometry** of the body from the fitted centre, including the star's position error.
- **Geometry and predictions**: ERFA-based reduction, ground and space observers, JPL
  Horizons, SPICE, Gaia, SBDB, Keplerian orbits, closest approach and shadow paths.
- **Plots and maps**: Plots.jl recipes (light curves, fits, chords, posterior limbs, corner
  plots), 3-D views (`meshview`, `occview`, `occanimate`), maps and globes with GeoMakie.
  Limb plots draw the occulted parts of the positive chords; their tracks beyond the limb
  only with `extend=true`. The fundamental-plane plots have a compass (E, N; east to the left, as
  on the sky); the dimensions of apparent ellipses are labelled a′, b′.
- **Examples**: re-reductions of 23 published studies (20 objects, 44 events), synthetic
  examples (binaries, contact binaries, rings; stations at random offsets, on land and in the
  dark, with their own equipment) and a tutorial, with their data and outputs;
  the comparison with the publications and with SORA in the manual. The published events are
  grouped by the kind of analysis (reproduced, with differences), as in the paper.
- **Quick-start Jupyter notebook** (`examples/quickstart.ipynb`): prediction, chords, limb fit,
  astrometry, posterior and maps for the Varda occultation of 2018, offline.
- **Comparison with SORA on the same data** (`examples/sora/`, outputs in
  `examples/output/sora/`): nine published events reduced with both packages (published –
  Occultations.jl – SORA), and the computing time of both.
