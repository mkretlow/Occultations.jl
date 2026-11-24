# # Synthetic: a comet nucleus with a dust coma
#
# A simulated occultation by an active Centaur at 4.8 au, similar to 29P/Schwassmann–Wachmann 1
# ([Pereira et al. 2024](https://doi.org/10.48550/arXiv.2411.16358) observed its 60-km nucleus
# and dimming by dust close to it): a nucleus of 68 × 54 km inside a dust coma whose optical
# depth falls off as 1/ρ with the projected distance ρ from the nucleus (a steady outflow),
# denser on the sunward side. The coma is that of an active phase: τ = 0.03 at 100 km, an Afρ of
# about 5 × 10⁴ cm; a quiescent coma (Afρ of a few 10³ cm) would dim the star by less than 1 %
# at the nucleus and be lost in the noise of these light curves.
#
# The coma is a transparent screen of smoothly varying optical depth: the star is dimmed by
# exp(−τ), without refraction (the gas bends the light by ~10⁻¹³ rad) and, where τ varies slowly
# on the Fresnel scale (0.5 km here), without diffraction. Steps:
#
# 1. nine stations at random offsets, on land, in the dark, with their own equipment: four
#    close to the centre line (they see the nucleus), five out to 400 km (they see only the coma);
#    the light curves show the nucleus with diffraction and the coma's dimming;
# 2. the drops of the nucleus are timed and fitted with an ellipse (the coma ignored);
# 3. the joint fit of all light curves with the nucleus and a power-law coma
#    ([`PowerLawComa`](@ref)): optical depth, exponent and sunward asymmetry, Afρ;
# 4. the same fit without a coma, for comparison.
#
# The truth is known and printed next to the fitted values. Run it with:
#
#     julia --project=. examples/sim_comet.jl [output_dir]      (default: examples/output/sim_comet)

using Occultations, Random, Printf, Statistics
using Plots
import CairoMakie                     # saves the GeoMakie maps (Makie figures)
include(joinpath(@__DIR__, "standard_figures.jl"))
include(joinpath(@__DIR__, "sim_stations.jl"))       # stations on land, in the dark, with their equipment
ENV["GKSwstype"] = "100"   #src

out = length(ARGS) >= 1 ? ARGS[1] : mkpath(joinpath(@__DIR__, "output", "sim_comet"))
rng = MersenneTwister(2022)
section(s) = println("\n", "="^78, "\n", s, "\n", "="^78)   #src

section("1. the simulated event")
eph = EphemKeplerian(a=6.0, e=0.04, i=9.4, Ω=312.0, ω=50.0, M=359.0, epoch=Epoch("2025-01-01"), name="SimComet")
body = Body("SimComet", eph; radius=30.0)
t0 = Epoch("2025-10-15T06:00:00")
ra, dec, _ = ephem_radec(body, t0)
star = Star(ra + 0.0005 / 3600 / cosd(dec), dec; name="SimStar C", ra_err=0.1, dec_err=0.1)
ev = Event(star, body, t0; name="SimComet")             # simulated: no date in the plots
D = ev.ca.dist_km
sd = apparent_diameter(star, D)
pa_sun, phase = sun_position_angle(ev)
@printf("distance %.2f au, shadow velocity %.2f km/s, Fresnel scale %.2f km at 0.6 µm\n", D / 1.495978707e8, ev.ca.vel,
        fresnel_scale(0.6, D))
@printf("Sun at the position angle %.1f° (phase angle %.2f°)\n", pa_sun, phase)
# The truth: the nucleus an ellipse of 68 × 54 km at the position angle 40°, 9 km east and 5 km
# south of the ephemeris; the coma τ = 0.03 (100 km/ρ) with a core of 1 km and 60 % more dust
# towards the Sun than on average (1 + 0.6 cos(θ − PA⊙)).
center = (9.0, -5.0)
truth_body = EllipseOutline(34.0, 27.0, 40.0)
truth_coma = PowerLawComa(; tau=0.03, rho0=100.0, k=1.0, core=1.0, asym=0.6, pa=pa_sun)
println("coma: ", truth_coma)
@printf("Afρ = %.0f cm (A = %.2f, Q_ext = %.0f); τ at 40 km: %.3f sunward, %.3f anti-sunward\n",
        tau_to_afrho(0.03; rho=100.0), truth_coma.A, truth_coma.Qext,
        optical_depth(truth_coma, 40sind(pa_sun), 40cosd(pa_sun)), optical_depth(truth_coma, -40sind(pa_sun), -40cosd(pa_sun)))

section("2. light curves")
## four stations across the nucleus, five farther out (offsets from the true centre line)
offsets = vcat(random_offsets(MersenneTwister(3), 4, -28.0, 28.0; mingap=6.0),
               random_offsets(MersenneTwister(4), 5, -400.0, 400.0; mingap=60.0))
offsets = filter(x -> abs(x) > 45 || abs(x) < 30, offsets)
pv = positionv(star, eph, GEOCENTER, ev.tref)
n̂ = (-pv.vg, pv.vf) ./ hypot(pv.vf, pv.vg)
sites = stations(star, body, ev.tref, offsets .+ (center[1] * n̂[1] + center[2] * n̂[2]); rng=rng)
## the velocity of the shadow normal to the outline at the instant τ of a track
function vnormal(tr, o, τ)
    f, g = tr(τ)
    nx, ny = limb_normal(o, f - center[1], g - center[2])
    vf, vg = velocity(tr, τ)
    return max(abs(vf * nx + vg * ny), 0.05)
end
# Each light curve covers ±40 s (±700 km) around the station's passage: the nucleus with
# diffraction, the stellar disc and the exposure, multiplied by the transmission of the coma
# along the station's track, averaged over each exposure ([`coma_transmission`](@ref)).
for st in sites
    obs = st.observer
    _, _, texp, noise = st.equipment
    tr = Track(star, body, obs, ev.tref, st.τ - 120, st.τ + 120)
    pc = predicted_contacts(ev, obs, truth_body; center=center, window=abs(st.τ) + 200, step=0.01)
    t = collect(range(round(st.τ) - 40, round(st.τ) + 40; step=texp))
    I = if isempty(pc)
        ones(length(t))
    else
        a, b = pc[1][1] - ev.tref, pc[1][2] - ev.tref
        occultation_flux(t, a, b; vel=vnormal(tr, truth_body, a), vel_emersion=vnormal(tr, truth_body, b), dist=D,
                         star_diam=sd, λ=0.6, Δλ=0.3, exptime=texp)
    end
    T = coma_transmission(ev, obs, truth_coma, t; center=center, exptime=texp)
    lc = LightCurve(t, I .* T .+ noise .* randn(rng, length(t)); tref=ev.tref, σ=noise, exptime=texp, λ=0.6, Δλ=0.3,
                    name=obs.name)
    push!(ev, Chord(obs.name, obs, lc))
    @printf("%-4s %8.2f° %7.2f°  %-22s %.2f s, σ %.2f  nucleus: %-3s  least transmission %.3f\n", obs.name, obs.lon,
            obs.lat, st.equipment[1], texp, noise, isempty(pc) ? "–" : "yes", minimum(T))
end

section("3. timings of the nucleus and the ellipse fit")
# The drops of the nucleus are timed with the diffraction model in a window of ±5 s around
# them; the coma is ignored here (its slow dimming is absorbed by the fitted unocculted level).
# Light curves without a drop are negative chords.
evt = Event(star, body, ev.tref; name="SimComet")
for c in ev.chords
    lc = c.lightcurve
    d = detect_occultations(lc; n=1, snr_limit=5, method=:threshold, level=0.5)
    if isempty(d)
        push!(evt, Chord(c.name, c.observer, lc))
        continue
    end
    tf = fit_timing(lc; vel=ev.ca.vel, dist=D, star_diam=sd, tmin=d[1].immersion - 5, tmax=d[1].emersion + 5,
                    immersion=d[1].immersion, emersion=d[1].emersion, rng=rng)
    push!(evt, Chord(c.name, c.observer, tf))
end
r1 = fit_limb(evt; rng=rng)
display(r1)
row(r, n, tv) = @printf("  %-22s %10.4f ± %8.4f   (truth %9.4f)\n", n, r[n]..., tv)
println("fitted vs true:")
for (n, tv) in ((:center_f, center[1]), (:center_g, center[2]), (:equatorial_radius, 34.0), (:semi_minor_axis, 27.0),
                (:position_angle, 40.0))
    row(r1, n, tv)
end

section("4. joint fit of the light curves: nucleus and coma")
# All light curves against the nucleus (from the ellipse fit) and the coma, which starts from a
# guess far from the truth (τ = 0.01, symmetric). Free: the optical depth at 100 km, the
# exponent k and the asymmetry (as its east and north components). The unocculted level of
# each light curve is profiled, so only the variation of τ along a track counts: a constant
# optical depth would be absorbed by it.
init = Dict(n => v for (n, v) in zip(r1.names, r1.values))
coma0 = PowerLawComa(; tau=0.01, rho0=100.0, core=1.0, fit=(:tau, :k, :asym))
r2 = fit_limb(ev; photometry=true, coma=coma0, init=init, starts=1, rng=rng)
display(r2)
println("fitted vs true:")
for (n, tv) in ((:center_f, center[1]), (:center_g, center[2]), (:equatorial_radius, 34.0), (:semi_minor_axis, 27.0),
                (:position_angle, 40.0), (:coma_tau, 0.03), (:coma_k, 1.0), (:coma_asym, 0.6), (:coma_pa, pa_sun),
                (:coma_afrho, tau_to_afrho(0.03; rho=100.0)))
    row(r2, n, tv)
end
C = correlation(r2)
i, j = findfirst(==(:coma_tau), freenames(r2)), findfirst(==(:coma_k), freenames(r2))
@printf("correlation of coma_tau and coma_k: %.2f\n", C[i, j])
# The optical depth at 100 km and the exponent k are strongly correlated: the light curves
# constrain τ best where most of the signal is, close to the nucleus, and a steeper fall-off
# with a lower τ at 100 km describes them nearly as well. Afρ (in an aperture of 100 km radius,
# Afρ ∝ (2 − k) τ) is better determined than either. With k fixed at 1 (a steady outflow) τ
# comes out more precisely, at the price of the assumption:
r2k = fit_limb(ev; photometry=true, coma=PowerLawComa(; tau=0.01, rho0=100.0, core=1.0, fit=(:tau, :asym)), init=init,
               starts=1, rng=rng)
println("k fixed at 1:")
for (n, tv) in ((:coma_tau, 0.03), (:coma_asym, 0.6), (:coma_pa, pa_sun), (:coma_afrho, tau_to_afrho(0.03; rho=100.0)))
    row(r2k, n, tv)
end
# **Results.** The nucleus agrees with the truth and with the fit of the timings within 1σ.
# With k free, the asymmetry (0.66 ± 0.13 towards PA 344 ± 7°; truth 0.6 towards 335°) and Afρ
# (5.2 ± 1.1 × 10⁴ cm; truth 4.8 × 10⁴ cm) are recovered. τ at 100 km comes out low,
# 0.018 ± 0.004 against 0.03 (3σ), and k high, 1.43 ± 0.21: this is the correlation of the two.
# With k fixed at 1, τ = 0.026 ± 0.002 (1.8σ). This is a single simulation, and the errors are
# covariance errors, not checked by a posterior or a coverage test.

section("5. the same light curves without a coma")
r3 = fit_limb(ev; photometry=true, init=init, starts=1, rng=rng)
@printf("χ² without coma %.1f (dof %d), with coma %.1f (dof %d): Δχ² = %.1f for 4 parameters\n", r3.chi2, r3.dof,
        r2.chi2, r2.dof, r3.chi2 - r2.chi2)
for (n, tv) in ((:equatorial_radius, 34.0), (:semi_minor_axis, 27.0), (:center_f, center[1]), (:center_g, center[2]))
    row(r3, n, tv)
end
# Without the coma, χ² is higher by 156 for four parameters: the coma is clearly detected, mostly
# in the light curves close to the nucleus. The nucleus changes by about 1σ (0.15 km). The
# dimming by the coma is slow compared with the drop, so it hardly biases the edges, and the
# profiled unocculted levels absorb most of it.

section("Figures")
savefig(plot(r2; title="SimComet: nucleus (joint fit with the coma)", size=(1000, 900)), joinpath(out, "comet_limb_fit.png"))
## light curves: the best-sampled chord across the nucleus and the two chords that miss it with
## the deepest dimming by the coma
cf, cg = r2[:center_f][1], r2[:center_g][1]
crossing = [c for c in ev.chords if !isnegative(evt[c.name])]
missing_ = [c for c in ev.chords if isnegative(evt[c.name])]
depth(c) = (m = model_lightcurve(r2, c.name)[2]; minimum(m) / maximum(m))
picks = [crossing[argmin([c.lightcurve.optics.exptime for c in crossing])]; missing_[sortperm(depth.(missing_))[1:2]]]
panels = map(picks) do c
    lc = c.lightcurve
    plot(lc; model=model_lightcurve(r2, c.name)[2], title="$(c.name): $(isnegative(evt[c.name]) ? "coma only" : "nucleus and coma")",
         xguide="time [s]")
end
savefig(plot(panels...; layout=(3, 1), size=(900, 1000)), joinpath(out, "comet_lightcurves.png"))
## the fitted optical depth in the fundamental plane, with the tracks of the stations
fitted = PowerLawComa(; tau=r2[:coma_tau][1], rho0=100.0, k=r2[:coma_k][1], core=1.0, asym=r2[:coma_asym][1],
                      pa=r2[:coma_pa][1])
xs = range(-450, 450; length=301)
pm = heatmap(xs, xs, [log10(optical_depth(fitted, x, y)) for y in xs, x in xs]; aspect_ratio=1, c=:viridis,
             xlims=(-450, 450), ylims=(-450, 450), colorbar_title="log₁₀ τ", xguide="f − f₀ [km] (east)",
             yguide="g − g₀ [km] (north)", title="SimComet: fitted optical depth of the coma")
for c in ev.chords
    tr = track(ev, c); lc = c.lightcurve
    fg = [tr(lc.tref - ev.tref + t) for t in lc.time]
    plot!(pm, first.(fg) .- cf, last.(fg) .- cg; color=:white, lw=1, label="")
end
(_, O), = outlines(r2)
plot!(pm, outline_points(O)...; color=:red, lw=2, label="nucleus")
plot!(pm, [0, 300sind(pa_sun)], [0, 300cosd(pa_sun)]; color=:orange, lw=2, arrow=true, label="towards the Sun")
savefig(pm, joinpath(out, "comet_optical_depth.png"))
lon0, lat0 = mean(st.observer.lon for st in sites), mean(st.observer.lat for st in sites)
standard_figures("comet", r1; out=out, projection="+proj=laea +lon_0=$(round(lon0)) +lat_0=$(round(lat0))",
                 limits=(lon0 - 20, lon0 + 20, lat0 - 14, lat0 + 14), window=300, marks=0)
println("figures written to ", out)

# The nucleus from the joint fit with the coma, with the chords:
#
#md # ![fit](../assets/figures/comet_limb_fit.png)
#
# Light curves with the model of the joint fit: a chord across the nucleus, and the two chords
# that miss it with the deepest dimming by the coma:
#
#md # ![light curves](../assets/figures/comet_lightcurves.png)
#
# The fitted optical depth of the coma, with the tracks of the stations:
#
#md # ![optical depth](../assets/figures/comet_optical_depth.png)
