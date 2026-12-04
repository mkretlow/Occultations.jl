# # Triton, 2022 October 6
#
# The stellar occultation by Triton on 2022 October 6, reduced from the raw images of three of the
# four light curves of [Sicardy2024](@citet): the 2.0 m Himalayan Chandra Telescope (HCT, J band,
# 0.21 s reads) and the 0.7 m GROWTH-India Telescope (egress only) at Hanle, India, and the 0.7 m
# telescope of Yanqi Lake Observatory, China. Their fourth light curve, from CHEOPS, is not used.
# The star (G = 11.5) was occulted by Triton's N₂ atmosphere; the light curves show the refracted
# stellar flux and a faint central flash at Yanqi Lake. [Yuan2024](@citet) analysed 23 other light
# curves of the same event.
#
# The light curves were reduced for this example with the aperture photometry of Lightcurves.jl:
# Neptune, 16″ from the star and 3 mag brighter, is removed by subtracting its radial profile, and the
# target is divided by Neptune (Yanqi Lake, GROWTH) or by a field star (HCT, where Neptune is faint
# in J) measured with the same aperture. The times of the HCT reads were reconstructed from the file
# headers (whole seconds); the delay between the last read of a ramp and the writing of the files is
# not known. See [`examples/data/triton_20221006/README.md`](https://github.com/mkretlow/Occultations.jl/blob/main/examples/data/triton_20221006/README.md).
#
# The example covers:
# 1. the prediction and the stations;
# 2. the three light curves;
# 3. a circle fitted to the half-light times, as the start of the atmospheric fit;
# 4. a joint fit of the light curves with the atmosphere model of Triton (the temperature profile
#    of [MarquesOliveira2022](@citet), `triton_atmosphere()`): the pressure at 1400 km, the centre
#    of the shadow and Triton's share of the flux in every light curve, with one clock for all
#    stations (as the paper);
# 5. the same fit with clock offsets of the two Hanle light curves;
# 6. the χ² profile of the pressure.
#
# | | p₁₄₀₀ (µbar) | geocentric closest approach | χ²/dof |
# |---|---|---|---|
# | [Sicardy2024](@citet), 4 light curves (with CHEOPS) | 1.211 ± 0.039 | 14:39:46.26, 4067 ± 3 km | 0.84 |
# | [Yuan2024](@citet), 23 other light curves | 1.173 +0.018 −0.011 | 14:39:46.22, 4069.0 km | – |
# | this package, one clock | 1.218 ± 0.116 | 14:39:46.14, 4079.0 km | 0.93 |
# | this package, clock offsets at Hanle | 1.247 ± 0.128 (χ² profile 1.154–1.497) | 14:39:45.96, 4064.1 km | 0.93 |
#
# Without CHEOPS the pressure is three times less precise than in the paper, but the values agree.
#
# The data are in [`examples/data/triton_20221006.jl`](https://github.com/mkretlow/Occultations.jl/blob/main/examples/data/triton_20221006.jl);
# the script runs offline:
#
#     julia --project=. examples/triton_2022.jl [output_dir]      (default: examples/output/triton_2022)

using Occultations, Random, Printf, Statistics
using Plots
import CairoMakie                     # saves the GeoMakie maps (Makie figures)
include(joinpath(@__DIR__, "standard_figures.jl"))
ENV["GKSwstype"] = "100"   #src
include(joinpath(@__DIR__, "data", "triton_20221006.jl"))

out = length(ARGS) >= 1 ? ARGS[1] : mkpath(joinpath(@__DIR__, "output", "triton_2022"))
P = TRITON22_PAPER
section(s) = println("\n", "="^78, "\n", s, "\n", "="^78)   #src

section("1. Prediction and stations")
# The ephemeris (JPL Horizons) and the Gaia DR3 position of the star predict the closest approach
# of the shadow centre to the geocentre; the fit below moves the shadow by about 380 km along the
# track, mostly the error of Triton's ephemeris.
ev = triton22_event()
@printf("predicted geocentric closest approach: %s, %.1f km, shadow velocity %.2f km/s\n",
        ev.ca.epoch, ev.ca.ca_km, ev.ca.vel)
for s in TRITON22_STATIONS
    @printf("  %-10s %-26s exposure %.3f s, cycle %.3f s, λ %.2f µm, %d points\n", s[1], s[6], s[7], s[8], s[9],
            length(ev[s[1]].lightcurve.time))
end

section("2. The light curves")
# The flux of the star and Triton, normalised to 1 outside the event. Triton contributes about 18 %
# (the level the flux would reach if the atmosphere refracted no starlight into the shadow). The
# HCT light curve has a gap of 6.3 s every 38.4 s between the ramps of the detector; the steep
# parts of its ingress and egress fall into two of them.
pls = map(TRITON22_STATIONS) do s
    plot(ev[s[1]].lightcurve; title="$(s[1]): $(s[6])", titlefontsize=10, legend=false, markersize=2)
end
savefig(plot(pls...; layout=(3, 1), size=(950, 1000)), joinpath(out, "triton_lightcurves.png"))
#md # ![Light curves](../assets/figures/triton_lightcurves.png)

section("3. A starting geometry from the half-light times")
# The atmospheric fit needs a start near the solution. A circle with the radius of the half-light
# layer in the shadow plane (1420 km, [Sicardy2024](@citet)) is fitted to the times where the
# flux crosses the middle level (read from the light curves; for HCT the middle of the gaps). Two
# chords leave two solutions, north and south of the chords; the southern one fits much better.
evg = Event(triton22_star(), triton22_body(), TRITON22_CA; window=1200, name="Triton, 2022-10-06 (half-light times)")
push!(evg, Chord("Yanqi Lake", triton22_observer("Yanqi Lake"); immersion="2022-10-06T14:38:02.0",
                 emersion="2022-10-06T14:40:03.0", immersion_err=1.0, emersion_err=1.0))
push!(evg, Chord("HCT", triton22_observer("HCT"); immersion="2022-10-06T14:40:27.3",
                 emersion="2022-10-06T14:42:22.4", immersion_err=3.0, emersion_err=3.0))
starts = map((-1500.0, 1500.0)) do g0
    fit_limb(evg; model=CircleLimb(), fix=[:radius], init=Dict(:radius => P.half_light[2], :center_g => g0), starts=1)
end
for r in starts
    @printf("  centre f = %7.1f km, g = %7.1f km, χ² = %.2f\n", r[:center_f][1], r[:center_g][1], r.chi2)
end
rg = starts[argmin([r.chi2 for r in starts])]

section("4. Joint fit of the light curves, one clock for all stations")
# The light curves are fitted together with the ray-traced flux of Triton's N₂ atmosphere
# (`triton_atmosphere()`, the temperature profile of [MarquesOliveira2022](@citet); the pressure
# is p₁₄₀₀, at r = 1400 km). The radius of Triton is fixed (1353 km); the free parameters are
# p₁₄₀₀, the centre of the shadow (f, g) and, profiled, the flux levels of every light curve:
# the stellar flux and Triton's share φ₀ (`background = :free`).
kw = (model=CircleLimb(), photometry=true, atmosphere=triton_atmosphere(), background=:free, fix=[:radius])
init = Dict(:radius => P.radius, :pressure => 1200.0, :center_f => rg[:center_f][1], :center_g => rg[:center_g][1])
r1 = fit_limb(ev; kw..., init=init, starts=1, rng=MersenneTwister(1))
show(stdout, MIME"text/plain"(), r1); println()

"Geocentric closest approach of the shadow centre after the fitted offset of the ephemeris."
function fitted_ca(r)
    eph = triton22_ephemeris()
    add_offset!(eph, r[:offset_ra][1], r[:offset_dec][1])
    return Event(triton22_star(), triton22_body(eph), TRITON22_CA; window=600).ca
end
ca1 = fitted_ca(r1)
@printf("p1400 = %.3f ± %.3f µbar, closest approach %s, %.1f km\n", r1[:pressure][1] / 1000, r1[:pressure][2] / 1000,
        ca1.epoch, ca1.ca_km)

section("5. Clock offsets of the Hanle light curves")
# The HCT times rest on the reconstructed cadence of the detector ramps; the delay between the
# last read and the file time is unknown, and the GROWTH time stamps come from the camera
# computer. A clock offset for each of the two Hanle light curves (`fit_dt`; the correction added
# to the recorded times) is fitted against Yanqi Lake.
r2 = fit_limb(ev; kw..., init=init, fit_dt=["HCT", "GROWTH"], starts=1, rng=MersenneTwister(1))
show(stdout, MIME"text/plain"(), r2); println()
ca2 = fitted_ca(r2)
@printf("p1400 = %.3f ± %.3f µbar, closest approach %s, %.1f km\n", r2[:pressure][1] / 1000, r2[:pressure][2] / 1000,
        ca2.epoch, ca2.ca_km)
pl = map(TRITON22_STATIONS) do s
    lc = ev[s[1]].lightcurve
    p = plot(lc; title=s[1], titlefontsize=10, legend=s[1] == "Yanqi Lake" ? :bottomright : s[1] == "GROWTH" ? :right : :bottomleft, markersize=2)
    plot!(p, model_lightcurve(r2, s[1])...; label="N₂ atmosphere, p₁₄₀₀ = $(round(r2[:pressure][1] / 1000; digits=2)) µbar",
          linewidth=2, color=:red)
end
savefig(plot(pl...; layout=(3, 1), size=(950, 1050)), joinpath(out, "triton_lightcurve_fit.png"))
#md # ![Light-curve fit](../assets/figures/triton_lightcurve_fit.png)

section("6. χ² profile of the pressure")
# Each point of the profile refits the centre, the clock offsets and the flux levels at a fixed
# p₁₄₀₀. The pressure is correlated with the distance of the chords from the shadow centre: a
# second, shallower minimum near 2.2 µbar (Δχ² ≈ 5.5) has the centre about 40 km further south.
# With only two sites (Yanqi Lake, Hanle) this degeneracy is weakly constrained; the paper's fourth
# light curve (CHEOPS) adds a third track. The surface pressure follows from the temperature profile (p_surf/p₁₄₀₀ = 12.0).
ps = 900.0:100.0:2600.0
_, pr = profile(r2, :pressure; values=ps)
ci = confidence_interval(r2, :pressure)
@printf("p1400 68.3 %% interval (χ² profile): %.3f – %.3f µbar\n", ci[1] / 1000, ci[2] / 1000)
prof = atmosphere_profile(triton_atmosphere(), r2[:pressure][1], P.radius, P.GM, P.distance; λ=0.65)
@printf("surface pressure: %.2f µbar (p_surf/p1400 = %.2f)\n", prof.surface_pressure / 1000,
        prof.surface_pressure / r2[:pressure][1])
pp = plot(ps ./ 1000, pr .- r2.chi2; marker=:circle, label="χ² profile", xlabel="p₁₄₀₀ [µbar]", ylabel="Δχ²", size=(800, 500))
hline!(pp, [1.0]; linestyle=:dash, color=:gray, label="Δχ² = 1")
vspan!(pp, [P.p1400[1] - P.p1400[2], P.p1400[1] + P.p1400[2]]; alpha=0.2, label="Sicardy et al. 2024 (±1σ)")
savefig(pp, joinpath(out, "triton_pressure_profile.png"))
#md # ![Pressure profile](../assets/figures/triton_pressure_profile.png)

section("7. Comparison with the publications")
@printf("%-34s %-18s %-26s %s\n", "", "p1400 [µbar]", "C/A (geocentric)", "χ²/dof")
@printf("%-34s %-18s %-26s %.2f\n", "Sicardy et al. 2024 (4 lc)", @sprintf("%.3f ± %.3f", P.p1400...),
        @sprintf("%s, %.0f ± %.0f km", P.ca_time[12:end], P.ca_km...), 0.84)
@printf("%-34s %-18s %-26s %s\n", "Yuan et al. 2024 (23 lc)", @sprintf("%.3f +%.3f −%.3f", P.yuan_p1400...),
        @sprintf("%s, %.1f km", P.yuan_ca_time[12:end], P.yuan_ca_km[1]), "")
for (lab, r, c) in (("this example, one clock", r1, ca1), ("this example, Hanle clock offsets", r2, ca2))
    @printf("%-34s %-18s %-26s %.2f\n", lab, @sprintf("%.3f ± %.3f", r[:pressure][1] / 1000, r[:pressure][2] / 1000),
            @sprintf("%s, %.1f km", string(c.epoch)[12:end], c.ca_km), r.chi2 / r.dof)
end

# The standard figures (limb, maps of the shadow path)
standard_figures("triton", r2; out=out, projection="+proj=laea +lon_0=100 +lat_0=30", limits=(60, 140, 5, 60))
println("figures written to ", out)
