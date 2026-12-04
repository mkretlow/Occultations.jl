# # 29P/Schwassmann–Wachmann 1, 2022 December 5
#
# The first observed stellar occultation by the active Centaur 29P/Schwassmann–Wachmann 1,
# recorded with the 4.1 m SOAR telescope at Cerro Pachón, Chile [Pereira2025](@citep). The star
# (G = 16.9) was occulted by the nucleus for 3.65 s, one chord of about 54 km. The flux drops
# gradually before the immersion but not after the emersion: dust or a jet close to the nucleus,
# about six days after an outburst. The light curve is the authors' dataset at the CDS
# (J/other/RSPTA/383.189), copied to [`examples/data/29p_cds/`](https://github.com/mkretlow/Occultations.jl/blob/main/examples/data/29p_cds/README.md);
# it was detrended by the authors, so any broad, smooth dimming by the coma is removed and only
# localised structures remain.
#
# The example covers:
# 1. the prediction and the station;
# 2. the light curve;
# 3. the timings of the nucleus with the diffraction model;
# 4. dust next to the nucleus: a semi-transparent strip before the immersion (`fit_timing(…;
#    dust=:immersion)`), its posterior, and the test for dust after the emersion;
# 5. the two circular solutions through the chord (equivalent radius 32.3 km) and the astrometry;
# 6. upper limits on further material along the chord (`opacity_limits`).
#
# | | [Pereira2025](@citet) | this package |
# |---|---|---|
# | nucleus, opaque box | 3.65 ± 0.09 s, 54.2 ± 1.3 km | 3.655 ± 0.069 s, 55.5 km |
# | contacts (UTC) | 08:11:23.00, 08:11:26.64 | 08:11:23.50, 08:11:27.15 (0.50 s later: the published time axis) |
# | dust before the immersion | τ = 0.18 ± 0.02, at least 23.4 km | τ′/2 = 0.16 −0.04 +0.05, 26 −7 +6 km (Δχ² = 20.4) |
# | nucleus chord with the dust | 51.7 km | 52.7 ± 1.6 km |
# | offset from JPL, south / north solution | (2.3, −2.5) / (1.0, 6.3) mas | (2.0, −2.6) / (2.7, 6.2) mas |
# | 3σ limits, full resolution | E′ 2.3 km, p′ 0.3 | E′ 2.35 km, p′ 0.31 |
# | features above 3σ | 1715, 1730 km (points); 1352, 1797 km (25-km bins) | 1716, 1733 km; 1355, 1793 km (bins shifted by 8 km) |
#
# The data are in [`examples/data/29p_20221205.jl`](https://github.com/mkretlow/Occultations.jl/blob/main/examples/data/29p_20221205.jl);
# the script runs offline:
#
#     julia --project=. examples/29p_2022.jl [output_dir]      (default: examples/output/29p_2022)

using Occultations, Random, Printf, Statistics, Logging
using Plots
ENV["GKSwstype"] = "100"   #src
include(joinpath(@__DIR__, "data", "29p_20221205.jl"))

out = length(ARGS) >= 1 ? ARGS[1] : mkpath(joinpath(@__DIR__, "output", "29p_2022"))
P = P29_PAPER
section(s) = println("\n", "="^78, "\n", s, "\n", "="^78)   #src
hms(e::Epoch) = string(e)[12:end]

section("1. Prediction and station")
# The JPL ephemeris predicts the geocentric closest approach three minutes after the event at
# SOAR: the shadow passed about 380 km from the Horizons prediction (the paper used the Lucky
# Star NIMAv2 orbit, which placed the path over SOAR).
lc = p29_lightcurve()
ev = p29_event(lc)
v = shadow_velocity(ev.star, ev.body, ev.tref; observer=p29_soar())
@printf("predicted geocentric closest approach (Horizons): %s, %.0f km; geocentric velocity %.2f km/s\n",
        ev.ca.epoch, ev.ca.ca_km, ev.ca.vel)
@printf("distance %.3f au, shadow velocity at SOAR %.2f km/s, Fresnel scale %.2f km at 0.65 µm\n",
        ev.ca.dist_km / Occultations.AU_KM, v, fresnel_scale(0.65, ev.ca.dist_km))
@printf("light curve: %d points, 0.5 s exposures (%.1f km), %s – %s UTC\n", length(lc.time), 0.5v,
        hms(lc.tref + lc.time[1]), hms(lc.tref + lc.time[end]))

section("2. The light curve")
# The scatter outside the event is 0.10 per 0.5-s point. The low points in the 8 s before the
# immersion are the dimming discussed below.
tca = Epoch("2022-12-05T08:11:25.3") - lc.tref
p1 = scatter(lc.time .- tca, lc.flux; ms=1.2, msw=0, label="SOAR", xlabel="s from 08:11:25.3 UTC",
             ylabel="normalised flux", title="29P, 2022-12-05: SOAR light curve", legend=:bottomright)
p2 = scatter(lc.time .- tca, lc.flux; ms=3, msw=0, label="SOAR", xlims=(-15, 15), xlabel="s from 08:11:25.3 UTC",
             ylabel="normalised flux", legend=:bottomright)
savefig(plot(p1, p2; layout=(2, 1), size=(950, 750)), joinpath(out, "29p_lightcurve.png"))
#md # ![SOAR light curve](../assets/figures/29p_lightcurve.png)

section("3. Timings of the nucleus")
# The diffraction model (Fresnel scale 0.5 km, exposure 7.6 km, stellar disc 0.01 km) fitted
# within ±60 s of the event. The duration agrees with the paper. Both contacts are 0.50 s later
# than the times quoted in the paper; the paper's own model, stored with the light curve, sits
# at the same place as this fit, so the quoted times and the published time axis differ by one
# exposure (see the README of the data).
lcw = p29_lightcurve(; t1="2022-12-05T08:10:25", t2="2022-12-05T08:12:25")
kw = (vel=v, dist=ev.ca.dist_km, star_diam=apparent_diameter(ev.star, ev.ca.dist_km))
rb = fit_timing(lcw; kw..., rng=MersenneTwister(1))
cb = contact_times(rb)
@printf("immersion %s ± %.3f s, emersion %s ± %.3f s (paper %s ± %.2f, %s ± %.2f)\n",
        hms(cb.immersion), cb.immersion_err, hms(cb.emersion), cb.emersion_err,
        P.immersion[12:end], P.immersion_err, P.emersion[12:end], P.emersion_err)
@printf("duration %.3f ± %.3f s = %.1f km (paper %.2f ± %.2f s, %.1f ± %.1f km); χ²/dof = %.3f\n",
        rb[:duration]..., rb[:duration][1] * v, P.duration..., P.chord_km..., rb.chi2 / rb.dof)
ffit = p29_lightcurve(; t1="2022-12-05T08:10:25", t2="2022-12-05T08:12:25", model=true)
mid_paper = sum((1 .- ffit.flux) .* ffit.time) / sum(1 .- ffit.flux)
@printf("mid-time: this fit %s, the paper's model %s, the paper's text 08:11:24.820\n",
        hms(lc.tref + (rb[:immersion][1] + rb[:emersion][1]) / 2), hms(lc.tref + mid_paper))

section("4. Dust next to the nucleus")
# A strip of free width and opacity adjacent to the nucleus, before the immersion: dust lifted
# from the surface or a jet; the paper calls it a semi-transparent screen [Pereira2025](@citep).
# Dust layer and nucleus are computed together with diffraction. The same strip after the emersion
# does not improve the fit.
rs = fit_timing(lcw; kw..., dust=:immersion, rng=MersenneTwister(1))
re = fit_timing(lcw; kw..., dust=:emersion, rng=MersenneTwister(1))
@printf("dust before the immersion: Δχ² = %.1f (2 parameters); after the emersion: Δχ² = %.1f\n",
        rb.chi2 - rs.chi2, rb.chi2 - re.chi2)
@printf("fit: width %.1f km, opacity %.3f ± %.3f, τ′ = %.3f ± %.3f; nucleus %.1f km\n", rs[:dust_km][1],
        rs[:dust_opacity]..., rs[:dust_tau]..., rs[:duration][1] * v)
# The covariance error of the width is far too small here (a Monte Carlo of this case gives four
# times the reported value): the outer edge of a faint dust layer falls within a single 7.6-km
# exposure. The posterior gives honest intervals.
post = sample(rs; nsteps=1500, burn=500, rng=MersenneTwister(2))
s = summarize(post); ds = derived_summary(post)
q(x) = @sprintf("%.3f −%.3f +%.3f", x.median, x.minus, x.plus)
println("posterior (median, 68 % interval):")
println("  dust width [km]    ", q(ds[:dust_km]), "   (paper: at least $(P.dust_height_km) km)")
println("  dust opacity       ", q(s[:dust_opacity]))
println("  τ′ = −ln(1 − p)    ", q(ds[:dust_tau]))
@printf("  τ′/2               %.3f −%.3f +%.3f   (paper τ = %.2f ± %.2f, Airy diffraction included)\n",
        ds[:dust_tau].median / 2, ds[:dust_tau].minus / 2, ds[:dust_tau].plus / 2, P.dust_tau...)
@printf("  nucleus chord [km] %.1f −%.1f +%.1f   (paper %.1f)\n", ds[:duration].median * v, ds[:duration].minus * v,
        ds[:duration].plus * v, P.chord_with_dust_km)
pl = scatter(lcw.time .- tca, lcw.flux; ms=3, msw=0, label="SOAR", xlims=(-12, 12), xlabel="s from 08:11:25.3 UTC",
             ylabel="normalised flux", title="29P: nucleus and near-nucleus dust", legend=:bottomright, size=(950, 550))
plot!(pl, lcw.time .- tca, model_flux(rb.problem, rb.values); lw=2, ls=:dash, color=:gray, label="opaque nucleus")
tt = range(lcw.time[1], lcw.time[end]; step=0.05)
lcf = with_logger(NullLogger()) do
    LightCurve(collect(tt), ones(length(tt)); tref=lcw.tref, exptime=0.5, λ=0.65, Δλ=0.4)
end
pf = with_logger(NullLogger()) do                     # (the dense time grid is shorter than the exposure)
    TimingProblem(lcf; kw..., dust=:immersion, immersion=rs[:immersion][1], emersion=rs[:emersion][1],
                  flux_top=rs[:flux_top][1], flux_bottom=rs[:flux_bottom][1])       # the fitted levels, on a fine time grid
end
plot!(pl, collect(tt) .- tca, model_flux(pf, rs.values); lw=2, color=:red,
      label=@sprintf("nucleus + dust (%.0f km, opacity %.2f)", rs[:dust_km][1], rs[:dust_opacity][1]))
savefig(pl, joinpath(out, "29p_dust_fit.png"))
#md # ![Dust fit](../assets/figures/29p_dust_fit.png)
savefig(cornerplot(post; vars=[:dust_width, :dust_opacity, :immersion],
                   axislabels=Dict(:dust_width => "dust width [s]", :dust_opacity => "dust opacity",
                                   :immersion => "immersion [s after 0 h UTC]")), joinpath(out, "29p_dust_corner.png"))
#md # ![Dust posterior](../assets/figures/29p_dust_corner.png)

section("5. Circular solutions and astrometry")
# With a single chord the centre is fixed only with an assumed size: a circle of the equivalent
# radius 32.3 km through the chord ends has two solutions, north and south of the chord. The
# chord is the box fit of section 3. The paper's offsets refer to the NIMAv2 ephemeris; compared
# here are the offsets from the JPL ephemeris, the paper's from its Table 1 positions.
push!(empty!(ev.chords), Chord("SOAR", p29_soar(), rb))
# The starts lie 20 km south and north of the chord (a start far from the chord can end at a point
# that is not a solution, with a large χ²: check that χ² ≈ 0 for two contacts and two free parameters).
sols = map((-20.0, 20.0)) do g0
    fit_limb(ev; model=CircleLimb(), fix=[:radius], init=Dict(:radius => P.radius, :center_g => g0), starts=1)
end
jpl = ephem_radec(p29_ephemeris(), Epoch(P.ca_time))
for (lab, r, ptab) in (("south", sols[1], P.astrometry_south), ("north", sols[2], P.astrometry_north))
    ra_p, dec_p = parse_ra(ptab[1]), parse_dec(ptab[2])
    dra = (ra_p - jpl[1]) * cosd(jpl[2]) * 3.6e6; ddec = (dec_p - jpl[2]) * 3.6e6
    @printf("%s: centre f = %6.1f ± %.1f km, g = %6.1f ± %.1f km (χ² = %.1e); offset from JPL %6.1f ± %.1f, %6.1f ± %.1f mas (paper %6.1f, %6.1f mas)\n",
            lab, r[:center_f]..., r[:center_g]..., r.chi2, r[:offset_ra]..., r[:offset_dec]..., dra, ddec)
end
@printf("separation of the two solutions: %.1f mas (the paper's Table 1: 8.9 mas; its text: 6 mas)\n",
        hypot(sols[1][:offset_ra][1] - sols[2][:offset_ra][1], sols[1][:offset_dec][1] - sols[2][:offset_dec][1]))
savefig(plot(sols[1]; title="29P, 2022-12-05: the two circular solutions (R = 32.3 km)", size=(900, 700)),
        joinpath(out, "29p_circles.png"))

section("6. Upper limits on further material")
# The apparent equivalent width E′ = (1 − φ) Δr of every point, and its 3σ scatter outside the
# nucleus; with 25-km bins for wider, fainter structures. The distance r is measured along the
# chord from its middle (the closest approach to the centre for a central chord).
mid = (rb[:immersion][1] + rb[:emersion][1]) / 2
ex = (rb[:immersion][1] - 0.6, rb[:emersion][1] + 0.6)
lims = map(((nothing, "full resolution"), (25.0, "25-km bins"))) do (b, lab)
    o = opacity_limits(lc; vel=v, exclude=ex, ref=mid, bin_km=b)
    @printf("%-16s n = %4d: E′ < %.2f km, p′ < %.3f (3σ)\n", lab, o.n, o.E_limit, o.p_limit)
    for i in o.features
        @printf("    r = %8.1f km: E′ = %.2f km (%.1fσ), flux %.2f\n", o.r[i], o.E[i], (o.E[i] - o.E_mean) / o.E_sigma, o.flux[i])
    end
    o
end
println("paper: E′ < $(P.E_limit) km, p′ < $(P.p_limit); single points at 1715 km (2.8 km, 3.6σ) and 1730 km (2.4 km, 3σ); ",
        "25-km features at 1352 km (τ 0.11) and 1797 km (τ 0.13)")
# The 25-km bins here are fixed blocks along the chord; a structure about 29 km wide can be split
# between two bins, so the result depends on where the bins start:
for shift in (0.0, 8.0, 16.0)
    o = opacity_limits(lc; vel=v, exclude=ex, ref=mid + shift / v, bin_km=25.0)
    @printf("  bins shifted by %4.1f km: features at r = %s km\n", shift,
            join((@sprintf("%.0f", o.r[i] + shift) for i in o.features), ", "))
end
pe = plot(; layout=(2, 1), size=(950, 750), legend=:topright)
o = lims[1]
for (k, (lo, hi, lab)) in enumerate(((-3500, 0, "before the closest approach"), (0, 3500, "after the closest approach")))
    m = (o.r .>= lo) .& (o.r .<= hi)
    plot!(pe[k], abs.(o.r[m]), o.E[m]; lw=0.6, color=:black, label="E′ (full resolution)", xlabel="distance from the centre along the chord [km]",
          ylabel="E′ [km]", title=lab)
    hline!(pe[k], [o.E_mean + o.E_limit]; color=:red, ls=:dashdot, label="3σ")
end
savefig(pe, joinpath(out, "29p_equivalent_width.png"))
#md # ![Equivalent width](../assets/figures/29p_equivalent_width.png)
println("figures written to ", out)
