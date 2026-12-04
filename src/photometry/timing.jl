# ---------------------------------------------------------------------------
# Timing of a single light curve (the classical first step of a reduction):
# immersion/emersion instants from a diffraction model fit
# ---------------------------------------------------------------------------

"""
    TimingProblem(lc; vel, dist, star_diam=0, vel_emersion=vel, edges=:both,
                  immersion=nothing, emersion=nothing, fit_opacity=false, opacity=1,
                  fit_flux=true, flux_top=nothing, flux_bottom=nothing,
                  window=nothing, tmin=-Inf, tmax=Inf, sigma_model=0,
                  dust=:none, dust_width=nothing, dust_opacity=0.2)

Fit of the contact times of one light curve with the diffraction model
([`occultation_flux`](@ref)): Fresnel diffraction, stellar disc (`star_diam`, km at the
body), passband and exposure of `lc`, shadow velocities normal to the limb `vel`,
`vel_emersion` [km/s] and distance `dist` [km].

The fitted immersion and emersion are geometric contacts: the stellar centre crosses
into and out of the projected limb. They locate the diffraction pattern before stellar-disc
and exposure averaging; they are not defined by a fixed observed flux threshold. For an
isolated opaque straight edge, a monochromatic point source and zero exposure averaging,
the intensity at contact is 0.25 of the unocculted stellar intensity. Use
[`contact_times`](@ref) to convert the fitted offsets to absolute Epochs.

Parameters (seconds from `lc.tref`): `immersion`, `emersion` (`edges = :both`,
`:immersion` or `:emersion` for a single edge) and optionally `opacity`. The flux levels
outside/inside the event are solved for linearly at every evaluation (profiled) when
`fit_flux` (levels given explicitly are fixed); the bottom level is held at
`flux_bottom` (default 0) for events too short to reach it or when the opacity is fitted, and
at every evaluation where fewer than three samples are deep (model intensity < 0.1).
Initial times come from [`detect_occultation`](@ref) unless given. Solve with
[`fit_timing`](@ref) / [`fit`](@ref), sample with [`sample`](@ref).

**Dust next to the body** (lifted from the surface, or a jet, close to the limb of a comet or an
active Centaur) is added with `dust = :immersion` (just before the immersion) or `:emersion` (just
after the emersion; needs `edges = :both`). It is modelled as a semi-transparent strip (a screen in
the sky plane) adjacent to the limb, with two more parameters: `dust_width` [s] and `dust_opacity`
(the fraction of the stellar flux it blocks), with start values from the keywords of the same
names (width default two exposures). Dust and body are computed together as adjacent strips with
diffraction ([`occultation_flux`](@ref) with two drops). Derived: `dust_km` (width along the
chord, `dust_width × vel`) and `dust_tau`, the apparent optical depth `−ln(1 − dust_opacity)`.
For particles much larger than the wavelength the light they diffract leaves the beam, so their
optical depth is `dust_tau / 2`. The outer edge of a faint dust layer is poorly located when the
exposures span many Fresnel scales: the covariance error of `dust_width` (and of the immersion
next to it) can be several times too small. Use [`sample`](@ref) or [`profile`](@ref) for these.
"""
struct TimingProblem <: AbstractProblem
    lc::LightCurve
    ps::Vector{Param}
    t::Vector{Float64}
    f::Vector{Float64}
    w::Vector{Float64}
    σ::Vector{Float64}
    vel::Float64
    vel_emersion::Float64
    dist::Float64
    star_diam::Float64
    edges::Symbol
    fit_top::Bool
    fit_bot::Bool
    flux_top::Float64
    flux_bottom::Float64
    profile::EdgeProfile
    dust::Symbol
end

parameters(p::TimingProblem) = p.ps

function TimingProblem(lc::LightCurve; vel::Real, dist::Real, star_diam::Real=0.0, vel_emersion::Real=vel,
                       edges::Symbol=:both, immersion=nothing, emersion=nothing, fit_opacity::Bool=false,
                       opacity::Real=1.0, fit_flux::Bool=true, flux_top=nothing, flux_bottom=nothing,
                       window=nothing, tmin::Real=-Inf, tmax::Real=Inf, sigma_model::Real=0.0,
                       dust::Symbol=:none, dust_width=nothing, dust_opacity::Real=0.2)
    edges in (:both, :immersion, :emersion) || throw(ArgumentError("edges must be :both, :immersion or :emersion"))
    dust in (:none, :immersion, :emersion) || throw(ArgumentError("dust must be :none, :immersion or :emersion"))
    dust == :none || edges == :both || throw(ArgumentError("dust needs edges = :both"))
    if immersion === nothing || emersion === nothing
        d = detect_occultation(lc; tmin=tmin, tmax=tmax)
        immersion = something(immersion, d.immersion)
        emersion = something(emersion, d.emersion)
    end
    immersion isa Epoch && (immersion = immersion - lc.tref)
    emersion isa Epoch && (emersion = emersion - lc.tref)
    sel = (lc.time .>= tmin) .& (lc.time .<= tmax)
    if window !== nothing
        w = falses(length(lc))
        edges != :emersion && (w .|= abs.(lc.time .- immersion) .<= window)
        edges != :immersion && (w .|= abs.(lc.time .- emersion) .<= window)
        sel .&= w
    end
    t, f = lc.time[sel], lc.flux[sel]
    σ = sqrt.(lc.σ[sel] .^ 2 .+ sigma_model^2)
    sc = max(exptime(lc), 1e-3)
    ps = Param[]
    edges != :emersion && push!(ps, Param(:immersion, immersion; scale=sc, lower=t[1] - 10sc, upper=t[end] + 10sc))
    edges != :immersion && push!(ps, Param(:emersion, emersion; scale=sc, lower=t[1] - 10sc, upper=t[end] + 10sc))
    push!(ps, Param(:opacity, opacity; free=fit_opacity, lower=0.0, upper=1.0, scale=0.05))
    if dust != :none
        push!(ps, Param(:dust_width, Float64(something(dust_width, 2sc)); lower=0.0, upper=t[end] - t[1], scale=sc))
        push!(ps, Param(:dust_opacity, dust_opacity; lower=0.0, upper=1.0, scale=0.05))
    end
    prof = _cached_profile(dist, star_diam, lc.optics.λ, lc.optics.Δλ)
    fit_top = fit_flux && flux_top === nothing
    fit_bot = fit_flux && flux_bottom === nothing && !fit_opacity
    ti = edges == :emersion ? -Inf : immersion
    te = edges == :immersion ? Inf : emersion
    if fit_bot
        I0 = _model_intensity(t, ti, te, vel, vel_emersion, exptime(lc), prof, dist, star_diam,
                              lc.optics.λ, lc.optics.Δλ, opacity)
        count(<(0.1), I0) >= 3 || (fit_bot = false)
    end
    p = TimingProblem(lc, ps, t, f, 1 ./ σ .^ 2, σ, abs(vel), abs(vel_emersion), dist, star_diam, edges,
                      fit_top, fit_bot, Float64(something(flux_top, 1.0)), Float64(something(flux_bottom, 0.0)), prof,
                      dust)
    _scan_edges!(p)
    return p
end

function _timing_model(p::TimingProblem, v)
    k = 1
    ti = p.edges == :emersion ? -Inf : v[(k += 1) - 1]
    te = p.edges == :immersion ? Inf : v[(k += 1) - 1]
    op = v[k]
    te > ti || return nothing
    I = if p.dust == :none
        _model_intensity(p.t, ti, te, p.vel, p.vel_emersion, exptime(p.lc), p.profile, p.dist, p.star_diam,
                         p.lc.optics.λ, p.lc.optics.Δλ, op)
    else
        w, so = v[k+1], v[k+2]
        if w > 0 && so > 0
            _dust_intensity(p, ti, te, w, so, op)
        else
            _model_intensity(p.t, ti, te, p.vel, p.vel_emersion, exptime(p.lc), p.profile, p.dist, p.star_diam,
                             p.lc.optics.λ, p.lc.optics.Δλ, op)
        end
    end
    # the bottom level is profiled only while the model has at least 3 deep points (as in LimbProblem):
    # otherwise a solution that barely dims any exposure would fit a drop with an absurd bottom level
    # (e.g. -900 for a model intensity 0.999) and pass for a good fit
    ft, fb = _flux_levels(I, p.f, p.w, p.flux_top, p.flux_bottom, p.fit_top, p.fit_bot && count(<(0.1), I) >= 3)
    return I, ft, fb
end

# body and dust as adjacent strips (amplitudes added): on a fine time grid for exposures longer than
# five Fresnel scales (much faster, agrees to < 1e-3), otherwise by sub-sampling each exposure
function _dust_intensity(p::TimingProblem, ti, te, w, so, op)
    tims, tems, ops = p.dust == :immersion ? ([ti - w, ti], [ti, te], [so, op]) : ([ti, te], [te, te + w], [op, so])
    λ, Δλ, texp = p.lc.optics.λ, p.lc.optics.Δλ, exptime(p.lc)
    vs = [(p.vel + p.vel_emersion) / 2, (p.vel + p.vel_emersion) / 2]
    if min(p.vel, p.vel_emersion) * texp > 5fresnel_scale(λ - Δλ / 2, p.dist)
        return _multistrip_flux_grid(p.t, texp, tims, tems, vs, p.dist, p.star_diam, λ, Δλ, _transmission.(ops))
    end
    return _multi_intensity(p.t, tims, tems, [p.vel, p.vel], [p.vel_emersion, p.vel_emersion], texp, p.profile,
                            p.dist, p.star_diam, λ, Δλ, ops)
end

function residuals(p::TimingProblem, v)
    m = _timing_model(p, v)
    m === nothing && return nothing
    I, ft, fb = m
    return @. (p.f - fb - (ft - fb) * I) / p.σ
end
nobs(p::TimingProblem) = length(p.t) - p.fit_top - p.fit_bot

function derived(p::TimingProblem, v)
    m = _timing_model(p, v)
    _, ft, fb = m === nothing ? (nothing, NaN, NaN) : m
    p.edges == :both || return (flux_top=ft, flux_bottom=fb)
    p.dust == :none && return (duration=v[2] - v[1], flux_top=ft, flux_bottom=fb)
    vs = p.dust == :immersion ? p.vel : p.vel_emersion
    return (duration=v[2] - v[1], flux_top=ft, flux_bottom=fb, dust_km=v[4] * vs, dust_tau=-log1p(-v[5]))
end

"Model flux of a timing problem for the parameter values `v` (at the light-curve times)."
function model_flux(p::TimingProblem, v)
    I, ft, fb = _timing_model(p, v)
    return fb .+ (ft - fb) .* I
end

# minimum model intensity of the light-curve samples for the parameter values v (1 = unocculted):
# a solution whose event lies in a gap between exposures leaves every sample unocculted
function _min_intensity(p::TimingProblem, v)
    m = _timing_model(p, v)
    return m === nothing ? NaN : minimum(m[1])
end
# a solution is degenerate if the event dims no exposure by more than 5 %: its χ² is that of
# a constant flux (e.g. both edges in the same dead-time gap of a sparse light curve)
_degenerate(p::TimingProblem, v) = p.edges == :both && !(_min_intensity(p, v) < 0.95)

# robust starting values: coarse independent scans of each edge, and for two edges also a joint
# (t1, t2) grid (a light curve with one or two points in the event can lead the edge-wise scan
# into a degenerate event between two exposures); the lower non-degenerate χ² is kept
function _scan_edges!(p::TimingProblem)
    sc = max(exptime(p.lc), 1e-3)
    v0 = [q.value for q in p.ps]
    p.dust == :none || (v0[end] = 0.0)      # the edges are scanned without the dust (fast model)
    χ(v) = (r = residuals(p, v); r === nothing ? Inf : sum(abs2, r))
    function edgewise(v)
        v = copy(v)
        for _ in 1:2, k in 1:(p.edges == :both ? 2 : 1)
            grid = v[k] .+ sc .* range(-4, 4; length=161)
            c = [χ((u = copy(v); u[k] = g; u)) for g in grid]
            v[k] = grid[argmin(c)]
        end
        return v
    end
    v = edgewise(v0)
    if p.edges == :both
        cost(u) = _degenerate(p, u) ? Inf : χ(u)
        best, cb = v, cost(v)
        g1 = v0[1] .+ sc .* range(-4, 4; length=33)
        g2 = v0[2] .+ sc .* range(-4, 4; length=33)
        for a in g1, b in g2
            b > a || continue
            u = copy(v0); u[1] = a; u[2] = b
            c = cost(u)
            c < cb && ((best, cb) = (u, c))
        end
        if best !== v
            w = edgewise(best)
            cost(w) <= cb && (best = w)
        end
        isfinite(cb) && (v = best)
    end
    for (k, q) in enumerate(p.ps)
        (p.dust != :none && q.name in (:dust_width, :dust_opacity)) && continue
        q.value = v[k]
    end
    return p
end

"""
    fit_timing(lc; kwargs...) -> FitResult

Fit the contact times of a light curve ([`TimingProblem`](@ref); keywords as there plus
those of [`fit`](@ref)). Use [`contact_times`](@ref) for the instants as Epochs,
[`sample`](@ref) for the posterior (asymmetric, non-Gaussian timing errors),
[`profile`](@ref) / [`confidence_interval`](@ref) for χ² profiles, [`contact_gaps`](@ref) for
contacts that fall between exposures.

The starting values are refined by a scan of each edge and, for two edges, by a joint grid of
both (±4 exposure times); solutions whose event dims no exposure are excluded from the start and
reported with a warning if the fit ends there.
"""
function fit_timing(lc::LightCurve; starts::Integer=3, rng=Random.default_rng(), scale_errors::Bool=false, kw...)
    r = fit(TimingProblem(lc; kw...); starts=starts, rng=rng, scale_errors=scale_errors)
    _degenerate(r.problem, r.values) &&
        @warn "fit_timing$(isempty(lc.name) ? "" : " ($(lc.name))"): the fitted event dims no exposure by more than 5 % " *
              "(minimum model intensity $(round(_min_intensity(r.problem, r.values); digits=3))); the solution is " *
              "degenerate (e.g. both edges in one gap between exposures). Check the light curve and the start values."
    return r
end

"""
    contact_times(timing_fit) -> NamedTuple

`(immersion, immersion_err, emersion, emersion_err)` as Epochs and seconds (`nothing` for
a missing edge).
"""
function contact_times(r::FitResult{TimingProblem})
    p = r.problem
    get(n) = n in r.names ? (p.lc.tref + r[n][1], r[n][2]) : (nothing, NaN)
    (ti, σi), (te, σe) = get(:immersion), get(:emersion)
    return (immersion=ti, immersion_err=σi, emersion=te, emersion_err=σe)
end

"""
    contact_times(posterior) -> NamedTuple

Contact instants (posterior medians) with asymmetric errors `(-σ, +σ)`.
"""
function contact_times(post::Posterior{TimingProblem})
    s = summarize(post)
    p = post.problem
    get(n) = haskey(s, n) ? (p.lc.tref + s[n].median, (s[n].minus, s[n].plus)) : (nothing, (NaN, NaN))
    (ti, σi), (te, σe) = get(:immersion), get(:emersion)
    return (immersion=ti, immersion_err=σi, emersion=te, emersion_err=σe)
end

"""
    contact_gaps(timing_fit) -> NamedTuple

For each fitted edge, whether the contact falls in a gap between exposures of the light curve,
and the gap: `(immersion=(in_gap, lo, hi), emersion=(in_gap, lo, hi))` [s from `lc.tref`],
`lo` being the end of the last exposure before the contact and `hi` the start of the first one
after it (`-Inf`/`Inf` beyond the ends of the light curve; `nothing` for an edge that is not
fitted; `lo = hi =` the contact time if it falls within an exposure). Within a gap the χ²
does not depend on the contact time: the gap bounds are then the
honest interval, and the covariance error (`r[:immersion][2]`) is not meaningful.
"""
function contact_gaps(r::FitResult{TimingProblem})
    p = r.problem
    e = exptime(p.lc)
    a, b = p.t .- e / 2, p.t .+ e / 2
    function gap(n)
        n in r.names || return nothing
        τ = r[n][1]
        inside = any((a .<= τ) .& (τ .<= b))
        lo = maximum(b[b .<= τ]; init=-Inf)
        hi = minimum(a[a .>= τ]; init=Inf)
        return (in_gap=!inside, lo=inside ? τ : lo, hi=inside ? τ : hi)
    end
    return (immersion=gap(:immersion), emersion=gap(:emersion))
end
