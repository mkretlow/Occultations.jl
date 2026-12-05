# API reference

All exported functions and types, grouped by topic. The package module:

```@docs
Occultations
```

```@contents
Pages = ["api.md"]
Depth = 2:2
```

## Time and angles

```@autodocs
Modules = [Occultations]
Pages = ["core/time.jl", "core/angles.jl", "core/constants.jl"]
Private = false
```

## Stars

```@autodocs
Modules = [Occultations]
Pages = ["astro/star.jl"]
Private = false
```

## Ephemerides and bodies

```@autodocs
Modules = [Occultations]
Pages = ["astro/ephemeris.jl"]
Private = false
```

## Observers

```@autodocs
Modules = [Occultations]
Pages = ["astro/observer.jl"]
Private = false
```

```@docs
AbstractObserver
```

## Earth orientation

UT1 − UTC and polar motion for ground-based observers. Without them an observer position can be
off by up to ~400 m (UT1 − UTC) and ~10 m (polar motion). Load the IERS series once:

```julia
set_eop!(read_eop("finals2000A.all"))   # https://datacenter.iers.org/data/9/finals2000A.all
```

All functions that take `dut1` also accept `xp`, `yp` and `eop`; explicit values take precedence.

```@autodocs
Modules = [Occultations]
Pages = ["astro/eop.jl"]
Private = false
```

```@docs
Occultations.celestial_to_terrestrial
```

## Geometry, shadow paths and predictions

```@autodocs
Modules = [Occultations]
Pages = ["astro/geometry.jl", "astro/prediction.jl"]
Private = false
```

## Orientation and shapes

```@autodocs
Modules = [Occultations]
Pages = ["body/rotation.jl", "body/shape.jl", "body/bilobed.jl"]
Private = false
```

```@docs
AbstractShape
```

## Outlines

```@autodocs
Modules = [Occultations]
Pages = ["body/outline.jl", "body/composite.jl"]
Private = false
```

## Light curves and photometry

```@autodocs
Modules = [Occultations]
Pages = ["photometry/lightcurve.jl", "photometry/diffraction.jl", "photometry/timing.jl", "photometry/limits.jl",
         "photometry/videotiming.jl"]
Private = false
```

## Atmospheres

```@autodocs
Modules = [Occultations]
Pages = ["photometry/atmosphere.jl"]
Private = false
```

## Comae

```@autodocs
Modules = [Occultations]
Pages = ["photometry/coma.jl"]
Private = false
```

## Events, chords and tracks

```@autodocs
Modules = [Occultations]
Pages = ["event/event.jl", "event/chord.jl", "event/track.jl", "event/cora_report.jl", "event/doublestar.jl"]
Private = false
```

## Limb models and limb fits

```@autodocs
Modules = [Occultations]
Pages = ["limb/models.jl", "limb/binary.jl", "limb/rings.jl", "limb/problem.jl", "limb/results.jl"]
Private = false
```

## Inference: parameters, fits and posteriors

```@autodocs
Modules = [Occultations]
Pages = ["fit/params.jl", "fit/solve.jl", "fit/bayes.jl"]
Private = false
```

## Plots and maps

Plots.jl recipes (`plot(fit)`, `plot(posterior)`, `plot(lightcurve)`, …), maps with GeoMakie
and 3-D views with Makie. `geomap` needs `using GeoMakie`; `meshview`, `occview` and
`occanimate` need a Makie backend (`using CairoMakie` or `using GLMakie`): their methods are in
package extensions.

```@autodocs
Modules = [Occultations]
Pages = ["plots/recipes.jl", "plots/maps.jl"]
Private = false
```

```@docs
geomap
geomap(::OccMap)
geomap(::OccMap, ::OccMap)
meshview
meshview(::AbstractShape)
meshview(::Body, ::Any)
occview
occanimate
```
