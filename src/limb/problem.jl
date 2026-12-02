# ---------------------------------------------------------------------------
# The limb-fitting problem: one or several events, any limb model, timed contacts,
# negative chords, light curves (joint photometric fit, with or without an atmosphere),
# clock offsets, rotational-amplitude constraints and priors
# ---------------------------------------------------------------------------

"""
    RotationalAmplitude(epoch, amplitude, σ)

Peak-to-peak amplitude [mag] (± σ) of the rotational light curve observed at `epoch`, a
constraint on the shape and pole of 3-D limb models (geometric scattering: brightness ∝
projected area). For an ellipsoid this is the classical
`Δm = 2.5 log(a/b) - 1.25 log[(a² cos²θ + c² sin²θ)/(b² cos²θ + c² sin²θ)]`
with the aspect angle θ following from the pole and the viewing direction at `epoch`.
"""
struct RotationalAmplitude
    epoch::Epoch
    amplitude::Float64
    σ::Float64
end
RotationalAmplitude(epoch, amplitude::Real, σ::Real) = RotationalAmplitude(_epoch(epoch), Float64(amplitude), Float64(σ))

"""
    RotationalPhase(epoch, phase, σ)

Rotational phase at `epoch` measured from the preceding **maximum of light**, in rotations
(e.g. 0.63 = 0.63 rotations after the maximum), ± σ, from a rotational light curve; a
constraint on the rotation phase (`W0`) of 3-D limb models. Brightness is taken ∝ projected
area (geometric scattering): the model phase is the time since the last maximum of the
projected area. For an ellipsoid the two maxima per rotation are equal, so the phase is
compared modulo ½ rotation.
"""
struct RotationalPhase
    epoch::Epoch
    phase::Float64
    σ::Float64
end
RotationalPhase(epoch, phase::Real, σ::Real) = RotationalPhase(_epoch(epoch), Float64(phase), Float64(σ))

struct _PhaseData
    u::Vector{Float64}
    jd_emit::Float64
    a::RotationalPhase
end

struct _ContactData
    k::Int
    tr::Track
    τ::Float64
    entry::Bool
    σt::Float64
    dt::Int
    chord::String
    kind::Symbol
    body::Int                      # component of a composite outline (0: nearest crossing)
end

struct _NegativeData
    k::Int
    tr::Track
    τ::Vector{Float64}
    xy::Matrix{Float64}            # precomputed track positions (2 × n) when no clock offset is fitted
    σ::Float64
    dt::Int
    chord::String
    Δs::Float64                    # largest distance between consecutive samples [km]
end
_NegativeData(k, tr, τ, xy, σ, dt, chord) =
    _NegativeData(k, tr, τ, xy, σ, dt, chord,
                  maximum((hypot(xy[1, j+1] - xy[1, j], xy[2, j+1] - xy[2, j]) for j in 1:size(xy, 2)-1); init=0.0))

struct _PhotData
    k::Int
    tr::Track
    chord::String
    lc::LightCurve
    off::Float64                   # τ = off + t_lc (+ dt)
    dt::Int
    star_diam::Float64
    profile::EdgeProfile
end

struct _AmpData
    u::Vector{Float64}
    a::RotationalAmplitude
end

"""
    LimbProblem(events; model=EllipseLimb(), residual=:chord, negative=:hard, visible=:auto,
                σ_limb=0, σ_ring=σ_limb, fit_dt=(), photometry=false, atmosphere=nothing, double_star=false,
                background=:auto, coma=nothing, amplitudes=(), phases=(), fix=(), init=Dict(), priors=Dict(),
                bounds=Dict())

Fit of the apparent limb to one event or a vector of events (multi-event fit).

**Parameters**: the centre of each event (`center_f`, `center_g` [km] in the fundamental
plane relative to the ephemeris; suffix `_k` for event `k` in multi-event fits), the
parameters of the `model` ([`LimbModel`](@ref)), a clock offset `dt_<chord>` [s] for every
chord in `fit_dt` (the correction added to the recorded times, i.e. minus the clock error), and `pressure` [nbar] with an `atmosphere`. Change their settings with
`fix`, `init`, `priors` (`name => Gaussian(μ, σ)` or `(μ, σ)`), `bounds` (`name => (lo, hi)`)
or [`setparam!`](@ref).

**Data**:
* timed contacts of the chords (`residual = :chord`: distance along the chord between the
  observed and the predicted contact, i.e. timing residual × speed, which is the
  measurement model and well behaved for grazing chords; a chord that misses the limb is
  penalised by the distance by which it misses. `:radial`: radial distance of the contact
  point from the limb, as in SORA). Uncertainty per contact: `√((σ_t |v|)² + σ_limb²)`,
  `σ_limb` [km] being an allowance for topography; ring contacts take `σ_ring` instead (default:
  `σ_limb`), an allowance for the ring's eccentricity or width variations;
* negative chords (`negative = :hard`, the default: limbs crossing the track of a negative
  chord are excluded; `:soft`: a penalty proportional to the depth by which the limb crosses
  the track, in units of `sensitivity × speed`, for chords whose detection limit is
  uncertain, e.g. long exposures or low signal-to-noise; `:none`);
* the **visible segments** of the positive chords: where the star was seen before, between
  and after the drops (shortened at each contact by 3σ of its timing, at least the chord's
  `sensitivity`). They are treated as negative chords: `visible = :soft` (penalty as for
  negative chords), `:hard` or `:none`. The default `:auto` is `:soft` for binary and
  contact-binary models ([`BinaryLimb`](@ref), [`ContactBinaryLimb`](@ref),
  [`ContactBinaryEllipsoids`](@ref)), whose outline can produce a drop where none was seen,
  and `:none` otherwise (a convex limb cannot);
* light curves (`photometry = true`, or a list of chord names): the light curve itself is
  fitted with the model flux predicted by the limb — diffraction, stellar diameter,
  passband, exposure (contacts of these chords are not used separately), or the
  refractive flux of the `atmosphere` ([`Atmosphere`](@ref)) whose surface pressure is
  then fitted; the flux levels are profiled per light curve: the unocculted level always, the
  zero level (`background`) with `:free` — the flux of the body itself or of a nearby planet,
  e.g. Triton's contribution φ₀ in Marques Oliveira et al. 2022 — fixed at zero with `:zero`;
  `:auto` (default) profiles it for airless fits whose model reaches zero flux and fixes it
  with an `atmosphere`. Without timed contacts (fewer than three) and without a centre in
  `init`, starting values come from the main drop of the light curves ([`detect_occultations`](@ref),
  signal-to-noise ratio ≥ 5; not with an `atmosphere` or a `double_star`). A light-curve
  chord that is not fitted photometrically and has no contacts is a negative chord (a warning
  is issued if its light curve shows a clear drop). With `double_star = true` the
  star is a pair of point sources: the primary with the fraction `star_f1` of the flux at
  (`star_x1`, `star_y1`) [km, f and g at the body] from the photocentre, the secondary at
  −f₁/(1 − f₁)·(x₁, y₁), each occulted by the limb (as Gómez-Limón et al. 2025); derived are
  the separation (`star_sep_km`, `star_sep_mas`), the position angle of the secondary from the
  primary (`star_pa`, north towards east) and the magnitude difference (`star_dmag`);
* a dust `coma` ([`ComaModel`](@ref), e.g. [`PowerLawComa`](@ref)) of a comet or active centaur in
  front of the body: the model flux of every light curve is multiplied by the transmission
  exp(−τ) of the coma along its track, averaged over the exposure, with the coma centred on the
  body; fit parameters `coma_tau` (τ at the coma's `rho0`), `coma_k`, `coma_asym_e`,
  `coma_asym_n` (free as set by the coma's `fit`), derived `coma_afrho` (Afρ [cm] in an aperture
  of radius `rho0`), `coma_asym` and `coma_pa`. The body may be missed by all chords (then the negative chords bound its size);
* rotational light-curve `amplitudes` ([`RotationalAmplitude`](@ref)) and `phases`
  ([`RotationalPhase`](@ref)) for 3-D models.

Solve with [`fit`](@ref), sample the posterior with [`sample`](@ref).
"""
struct LimbProblem{M<:LimbModel} <: AbstractProblem
    setup::_Setup
    model::M
    ps::Vector{Param}
    contacts::Vector{_ContactData}
    negatives::Vector{_NegativeData}
    visibles::Vector{_NegativeData}
    photometry::Vector{_PhotData}
    amplitudes::Vector{_AmpData}
    phases::Vector{_PhaseData}
    residual::Symbol
    negative::Symbol
    visible::Symbol
    σ_limb::Float64
    σ_ring::Float64
    atmosphere::Union{Nothing,Atmosphere}
    centers::Vector{Tuple{Int,Int}}
    pressure::Int
    atm_cache::Dict{NTuple{5,Float64},AtmosphereProfile}
    double_star::NTuple{3,Int}         # indices of star_f1, star_x1, star_y1 (zeros: a single star)
    background::Symbol                 # zero level of the light curves: :auto, :free or :zero
    coma::Union{Nothing,ComaModel}     # dust coma in front of the body (comets, active centaurs)
    coma_idx::NTuple{4,Int}            # indices of coma_tau, coma_k, coma_asym_e, coma_asym_n
end

# is the zero level (the flux of the body, or of light from other sources) of a light curve profiled?
_fit_bottom(p::LimbProblem, I) = p.background === :free ||
                                 (p.background === :auto && p.atmosphere === nothing && count(<(0.1), I) >= 3)

parameters(p::LimbProblem) = p.ps
events(p::LimbProblem) = p.setup.events

# The negative chords and visible segments as penalties of strength w, for the staged search of
# `fit`: hard constraints become soft with σ = max(σ, 1 km)/w, soft ones are weakened by min(w, 1).
# With hard constraints the admissible region of a limb can fall apart into pieces (a lobe cannot
# pass through a negative chord), and steep soft penalties trap a search from far away; weak
# penalties let the limb pass first. Not for light-curve fits (each pass costs a full model).
function relaxed(p::LimbProblem, w)
    isempty(p.negatives) && isempty(p.visibles) && return nothing
    isempty(p.photometry) || return nothing
    sc(ds, mode) = mode === :hard ?
        [_NegativeData(d.k, d.tr, d.τ, d.xy, max(d.σ, 1.0) / w, d.dt, d.chord, d.Δs) for d in ds] :
        [_NegativeData(d.k, d.tr, d.τ, d.xy, d.σ / min(w, 1.0), d.dt, d.chord, d.Δs) for d in ds]
    soft(mode) = mode === :hard ? :soft : mode
    return LimbProblem(p.setup, p.model, p.ps, p.contacts, sc(p.negatives, p.negative), sc(p.visibles, p.visible),
                       p.photometry, p.amplitudes, p.phases, p.residual, soft(p.negative), soft(p.visible), p.σ_limb,
                       p.σ_ring, p.atmosphere, p.centers, p.pressure, p.atm_cache, p.double_star, p.background, p.coma,
                       p.coma_idx)
end

LimbProblem(ev::Event; kw...) = LimbProblem([ev]; kw...)

# signal-to-noise ratio of a light-curve drop above which it seeds the starting estimates of a
# photometric limb fit, and above which a light-curve chord used as negative chord is reported
const _PHOT_SEED_SNR = 5.0

# points (f, g) for the starting estimates of an event: its timed contacts (the body, not ring
# dips) and, if there are fewer than three, for light curves fitted photometrically without timed
# contacts the edges of the main drop found by `detect_occultations` (box search) if its SNR
# exceeds _PHOT_SEED_SNR; with a coma (`threshold = true`) the drops below half the baseline
# (`method = :threshold`): the box search would take the broad dimming by the coma for the drop
function _estimate_points(ev::Event, photchords; threshold::Bool=false)
    pts = NamedTuple[q for q in contact_points(ev) if !_isring(q.body)]
    length(pts) >= 3 && return pts                     # the timed contacts suffice
    for c in ev.chords
        (c.name in photchords && isnegative(c) && c.lightcurve !== nothing) || continue
        lc = c.lightcurve
        d = try
            threshold ? detect_occultations(lc; n=1, snr_limit=_PHOT_SEED_SNR, method=:threshold, level=0.5) :
                        detect_occultations(lc; n=1, snr_limit=_PHOT_SEED_SNR)
        catch
            NamedTuple[]
        end
        isempty(d) && continue
        tr = track(ev, c; margin=120.0)
        for (kind, τ) in ((:immersion, d[1].immersion), (:emersion, d[1].emersion))
            t = (lc.tref + τ) - ev.tref
            f, g = tr(t)
            vf, vg = velocity(tr, t)
            push!(pts, (chord=c.name, kind=kind, epoch=lc.tref + τ, f=f, g=g, vf=vf, vg=vg, σ_t=d[1].time_err,
                        σ=d[1].time_err * hypot(vf, vg), body=:auto))
        end
    end
    return pts
end
# the points of event k for the starting estimates (stored by LimbProblem; contacts otherwise)
_points(s::_Setup, k) = haskey(s.aux, :points) ? s.aux[:points][k] :
                        NamedTuple[q for q in contact_points(s.events[k]) if !_isring(q.body)]

function LimbProblem(evs::AbstractVector{Event}; model::LimbModel=EllipseLimb(), residual::Symbol=:chord,
                     negative::Symbol=:hard, visible::Symbol=:auto, σ_limb::Real=0.0, σ_ring::Real=NaN, fit_dt=(), photometry=false,
                     atmosphere::Union{Nothing,Atmosphere}=nothing, double_star::Bool=false, background::Symbol=:auto,
                     coma::Union{Nothing,ComaModel}=nothing, amplitudes=(), phases=(), fix=(), init=Dict(),
                     priors=Dict(), bounds=Dict(), epoch=nothing)
    residual in (:chord, :radial) || throw(ArgumentError("residual must be :chord or :radial"))
    negative in (:soft, :hard, :none) || throw(ArgumentError("negative must be :soft, :hard or :none"))
    visible in (:auto, :soft, :hard, :none) || throw(ArgumentError("visible must be :auto, :soft, :hard or :none"))
    background in (:auto, :free, :zero) || throw(ArgumentError("background must be :auto, :free or :zero"))
    visible === :auto && (visible = _composite(model) ? :soft : :none)
    evs = collect(Event, evs)
    nev = length(evs)
    nev >= 1 || throw(ArgumentError("no events"))
    ctxs = [EventContext(e) for e in evs]
    photchords = photometry === true ? Set(c.name for e in evs for c in e.chords if c.lightcurve !== nothing) :
                 photometry === false ? Set{String}() : Set(String.(collect(photometry)))
    # starting estimates of each event from its contact points (the body only, not its rings) and
    # from the main drop of each light curve fitted photometrically without timed contacts
    # (only where needed and reliable: no atmosphere or double star, whose drops are gradual or
    # stepped, no centre given in `init`, and fewer than three timed contacts in the event)
    seed = atmosphere === nothing && !double_star && !any(k -> startswith(string(k), "center_"), keys(init))
    allpts = [_estimate_points(ev, seed ? photchords : Set{String}(); threshold=coma !== nothing) for ev in evs]
    ests = map(zip(evs, allpts)) do (ev, pts)
        f = [p.f for p in pts]; g = [p.g for p in pts]
        R0 = isfinite(ev.body.radius) ? ev.body.radius : 100.0
        if length(f) >= 3
            c = algebraic_circle(f, g)
            ae = algebraic_ellipse(f, g)
            ae !== nothing && !(0 <= ae.oblateness < 0.9) && (ae = nothing)
            (center_f=c.center_f, center_g=c.center_g, radius=c.radius, ellipse=ae)
        elseif !isempty(f)
            (center_f=mean(f), center_g=mean(g), radius=R0, ellipse=nothing)
        else
            (center_f=0.0, center_g=0.0, radius=R0, ellipse=nothing)
        end
    end
    ref = epoch !== nothing ? _epoch(epoch) :
          (hasproperty(model, :epoch) && model.epoch !== nothing) ? model.epoch : evs[1].tref
    setup = _Setup(evs, ctxs, ests, Dict{Symbol,Int}(), ref)
    setup.aux[:points] = allpts
    _prepare!(model, setup)
    ests = setup.estimates                  # possibly updated by the model (e.g. a binary: the primary)
    ps = Param[]
    for k in 1:nev
        sc = max(ests[k].radius / 10, 1.0)
        push!(ps, Param(_pn(:center_f, k, nev), ests[k].center_f; scale=sc),
              Param(_pn(:center_g, k, nev), ests[k].center_g; scale=sc))
    end
    append!(ps, _model_params(model, setup))
    # clock offsets
    dtnames = String.(collect(fit_dt))
    dtidx = Dict{Tuple{Int,String},Symbol}()
    for n in dtnames
        found = false
        for (k, e) in enumerate(evs), c in e.chords
            c.name == n || continue
            pname = Symbol("dt_", n, nev > 1 && count(x -> any(c -> c.name == n, x.chords), evs) > 1 ? "_$k" : "")
            push!(ps, Param(pname, 0.0; scale=0.2))
            dtidx[(k, n)] = pname
            found = true
        end
        found || throw(ArgumentError("fit_dt: no chord named $n"))
    end
    if atmosphere !== nothing
        _composite(model) && throw(ArgumentError("atmospheres are not available for binary or contact-binary models"))
        isempty(photchords) && throw(ArgumentError("an atmosphere needs light curves: set `photometry`"))
        push!(ps, Param(:pressure, 100.0; lower=0.0, scale=20.0))
    end
    if double_star
        isempty(photchords) && throw(ArgumentError("a double star needs light curves: set `photometry`"))
        push!(ps, Param(:star_f1, 0.75; lower=0.5, upper=0.999, scale=0.05), Param(:star_x1, 0.0; scale=50.0),
              Param(:star_y1, 0.0; scale=50.0))
    end
    if coma !== nothing
        isempty(photchords) && throw(ArgumentError("a coma needs light curves: set `photometry`"))
        push!(ps, Param(:coma_tau, coma.tau; lower=0.0, scale=max(coma.tau / 2, 1e-3), free=:tau in coma.fit),
              Param(:coma_k, coma.k; lower=0.1, upper=4.0, scale=0.1, free=:k in coma.fit),
              Param(:coma_asym_e, _asym_en(coma)[1]; lower=-1.0, upper=1.0, scale=0.1, free=:asym in coma.fit),
              Param(:coma_asym_n, _asym_en(coma)[2]; lower=-1.0, upper=1.0, scale=0.1, free=:asym in coma.fit))
    end
    _configure!(ps; fix=fix, init=init, priors=priors, bounds=bounds)
    for (i, p) in enumerate(ps)
        setup.index[p.name] = i
    end
    _finalize!(model, setup)
    # data
    contacts = _ContactData[]; negs = _NegativeData[]; vis = _NegativeData[]; phots = _PhotData[]
    for (k, ev) in enumerate(evs), c in ev.chords
        tr = track(ev, c)
        di = haskey(dtidx, (k, c.name)) ? setup.index[dtidx[(k, c.name)]] : 0
        if c.name in photchords
            c.lightcurve === nothing && throw(ArgumentError("chord $(c.name) has no light curve"))
            lc = c.lightcurve
            off = lc.tref - ev.tref
            tr = track(ev, c; margin=120.0)
            sd = apparent_diameter(ev.star, tr.dist)
            push!(phots, _PhotData(k, tr, c.name, lc, off, di, sd, _cached_profile(tr.dist, sd, lc.optics.λ, lc.optics.Δλ)))
            continue
        end
        # a chord that saw only ring dips missed the body: a negative chord for the body
        if !isnegative(c) && negative !== :none && all(x -> _isring(x.body), c.contacts)
            τs = collect(range(c.span[1] - ev.tref, c.span[2] - ev.tref; length=400))
            xy = reduce(hcat, [collect(tr(τ)) for τ in τs])
            v = hypot(velocity(tr, τs[200])...)
            push!(negs, _NegativeData(k, tr, τs, xy, c.sensitivity * v, di, c.name))
        end
        if isnegative(c)
            negative === :none && continue
            # a light-curve chord that is not fitted photometrically is a negative chord; warn if its
            # light curve shows a clear drop (it was probably meant for `photometry` or for timing)
            if c.lightcurve !== nothing
                d = try detect_occultations(c.lightcurve; n=1, snr_limit=_PHOT_SEED_SNR) catch; NamedTuple[] end
                isempty(d) || @warn "LimbProblem: chord $(c.name) has no timed contacts and is not fitted photometrically, " *
                                    "so it is used as a negative chord, but its light curve shows a drop (SNR " *
                                    "$(round(d[1].snr; digits=1)) at $(round(d[1].immersion; digits=1))–" *
                                    "$(round(d[1].emersion; digits=1)) s). Add it to `photometry` or give its contacts."
            end
            τs = collect(range(c.span[1] - ev.tref, c.span[2] - ev.tref; length=400))
            xy = reduce(hcat, [collect(tr(τ)) for τ in τs])
            v = hypot(velocity(tr, τs[200])...)
            push!(negs, _NegativeData(k, tr, τs, xy, c.sensitivity * v, di, c.name))
        else
            for x in c.contacts
                x.use || continue
                push!(contacts, _ContactData(k, tr, x.time - ev.tref, x.kind === :immersion, x.σ, di, c.name, x.kind,
                                             _body_index(model, x.body)))
            end
            visible === :none || append!(vis, _visible_segments(ev, c, tr, k, di))
        end
    end
    # the ephemeris of the event closest in time (each event may carry its own short table)
    eph(t) = evs[argmin([abs(t - e.tref) for e in evs])].body.ephem
    amps = _AmpData[_AmpData(normalize(geocentric_vector(eph(a.epoch), a.epoch)), a) for a in amplitudes]
    phs = map(collect(phases)) do a
        B = geocentric_vector(eph(a.epoch), a.epoch)
        t1, t2 = tdb_jd(a.epoch - norm(B) / C_KMS)
        _PhaseData(normalize(B), t1 + t2, a)
    end
    phs = convert(Vector{_PhaseData}, phs)
    (isempty(amps) && isempty(phs)) || hasmethod(_shape, Tuple{typeof(model),Vector{Float64},_Setup}) ||
        throw(ArgumentError("rotational amplitudes and phases need a 3-D limb model (EllipsoidLimb or MeshLimb)"))
    centers = [(setup.index[_pn(:center_f, k, nev)], setup.index[_pn(:center_g, k, nev)]) for k in 1:nev]
    isempty(contacts) && isempty(phots) && throw(ArgumentError("no timed contacts or light curves to fit"))
    return LimbProblem(setup, model, ps, contacts, negs, vis, phots, amps, phs, residual, negative, visible, Float64(σ_limb),
                       Float64(isnan(σ_ring) ? σ_limb : σ_ring),
                       atmosphere, centers, atmosphere === nothing ? 0 : setup.index[:pressure],
                       Dict{NTuple{5,Float64},AtmosphereProfile}(),
                       double_star ? (setup.index[:star_f1], setup.index[:star_x1], setup.index[:star_y1]) : (0, 0, 0),
                       background, coma,
                       coma === nothing ? (0, 0, 0, 0) :
                       (setup.index[:coma_tau], setup.index[:coma_k], setup.index[:coma_asym_e], setup.index[:coma_asym_n]))
end

# outlines of all events for the values v
_outlines(p::LimbProblem, v) = [_outline(p.model, v, k, p.setup) for k in 1:length(p.setup.events)]

function residuals(p::LimbProblem, v)
    _admissible(p.model, v, p.setup) || return nothing
    O = _outlines(p, v)
    R = [_rings(p.model, v, k, p.setup) for k in 1:length(p.setup.events)]
    r = eltype(v)[]
    sizehint!(r, 2length(p.contacts) + length(p.negatives) + sum(d -> length(d.lc), p.photometry; init=0))
    # contacts
    for d in p.contacts
        O_ = O[d.k]
        cf, cg = v[p.centers[d.k][1]], v[p.centers[d.k][2]]
        τ = d.τ + (d.dt == 0 ? 0.0 : v[d.dt])
        f, g = d.tr(τ)
        vf, vg = velocity(d.tr, τ)
        x, y = f - cf, g - cg
        sp = hypot(vf, vg)
        σ = sqrt((d.σt * sp)^2 + (d.body < 0 ? p.σ_ring : p.σ_limb)^2)
        σ > 0 || throw(ArgumentError("contact of chord $(d.chord) has zero uncertainty: set its σ or σ_limb"))
        if d.body < 0                          # a ring: along the chord, nearest crossing of its annulus
            s, miss = d.kind === :mid ? _ring_mid(R[d.k][-d.body], x, y, vf, vg) :
                      _ring_crossing(R[d.k][-d.body], x, y, vf, vg, d.entry)
            push!(r, -s * sp / σ, miss / σ)
        elseif p.residual === :radial
            push!(r, _part_distance(O_, x, y, d.body) / σ)
        else
            s, miss = _contact_crossing(O_, x, y, vf, vg, d.entry, d.body)
            push!(r, -s * sp / σ, miss / σ)
        end
    end
    # negative chords, and the visible segments of the positive chords
    for (mode, ds) in ((p.negative, p.negatives), (p.visible, p.visibles))
        for d in ds
            dmin = _negative_depth(p, d, O, v)
            if mode === :hard
                dmin < 0 && return nothing
            else
                push!(r, max(-dmin, 0.0) / max(d.σ, 1e-6))
            end
        end
    end
    # light curves
    for d in p.photometry
        m = _phot_model(p, d, O[d.k], v, R[d.k])
        m === nothing && return nothing
        I, w = m
        lc = d.lc
        ft, fb = _flux_levels(I, lc.flux, w, 1.0, 0.0, true, _fit_bottom(p, I))
        append!(r, @. (lc.flux - fb - (ft - fb) * I) / lc.σ)
    end
    # rotational amplitudes and phases
    if !isempty(p.amplitudes) || !isempty(p.phases)
        sh = _shape(p.model, v, p.setup)
        α, δ = v[p.setup.index[:pole_ra]], v[p.setup.index[:pole_dec]]
        for d in p.amplitudes
            push!(r, (_amplitude(sh, α, δ, d.u) - d.a.amplitude) / d.a.σ)
        end
        for d in p.phases
            per = sh isa Union{Ellipsoid,BilobedEllipsoid} ? 0.5 : 1.0
            f = _phase_since_maximum(sh, α, δ, _meridian_at(v, p.setup, d.jd_emit), v[p.setup.index[:period]], d.u)
            Δ = mod(f - d.a.phase + per / 2, per) - per / 2
            push!(r, Δ / d.a.σ)
        end
    end
    return r
end

# smallest signed distance of a negative chord's track from the limb (< 0: the limb crosses it),
# exact between the samples (see `_track_min`)
function _negative_depth(p::LimbProblem, d, O, v)
    O_ = O[d.k]
    cf, cg = v[p.centers[d.k][1]], v[p.centers[d.k][2]]
    dt = d.dt == 0 ? 0.0 : v[d.dt]
    h(τ) = ((f, g) = d.tr(τ + dt); signed_distance(O_, f - cf, g - cg))
    hs = d.dt == 0 ? [signed_distance(O_, d.xy[1, j] - cf, d.xy[2, j] - cg) for j in axes(d.xy, 2)] : h.(d.τ)
    return _track_min(h, d.τ, hs, d.Δs, _lipschitz(O_))[2]
end

# the visible segments of a positive chord (before, between and after its drops), shortened
# at every contact by 3σ of its timing (at least the chord's sensitivity), as negative-chord
# data; σ of the soft penalty: sensitivity × speed
function _visible_segments(ev::Event, c::Chord, tr::Track, k::Integer, di::Integer; n::Integer=200)
    out = _NegativeData[]
    cs = [x for x in c.contacts if x.kind !== :mid]
    isempty(cs) && return out
    margin(x) = max(3x.σ, c.sensitivity)
    pieces = Tuple{Float64,Float64}[]
    t0 = c.span[1] - ev.tref
    first(cs).kind === :immersion && push!(pieces, (t0, cs[1].time - ev.tref - margin(cs[1])))
    for i in 1:length(cs)-1
        cs[i].kind === :emersion && cs[i+1].kind === :immersion || continue
        push!(pieces, (cs[i].time - ev.tref + margin(cs[i]), cs[i+1].time - ev.tref - margin(cs[i+1])))
    end
    last(cs).kind === :emersion && push!(pieces, (cs[end].time - ev.tref + margin(cs[end]), c.span[2] - ev.tref))
    for (j, (a, b)) in enumerate(pieces)
        b > a || continue
        τs = collect(range(a, b; length=n))
        xy = reduce(hcat, [collect(tr(τ)) for τ in τs])
        v = hypot(velocity(tr, (a + b) / 2)...)
        push!(out, _NegativeData(k, tr, τs, xy, c.sensitivity * v, di, "$(c.name) (visible $j)"))
    end
    return out
end

# the parts of the interval [a, b] outside the intervals `cut` (sorted, disjoint)
function _subtract(a, b, cut)
    out = Tuple{typeof(a),typeof(a)}[]
    lo = a
    for (c, d) in cut
        d <= lo && continue
        c >= b && break
        c > lo && push!(out, (lo, min(c, b)))
        lo = max(lo, d)
    end
    lo < b && push!(out, (lo, b))
    return out
end

# whether the parameters `v` satisfy the hard constraints (model admissibility and, with
# `negative = :hard`, no limb crossing a negative chord) – cheap, without the light curves
function _satisfies_constraints(p::LimbProblem, v)
    _admissible(p.model, v, p.setup) || return false
    (p.negative === :hard || p.visible === :hard) || return true
    O = _outlines(p, v)
    return (p.negative !== :hard || all(d -> _negative_depth(p, d, O, v) >= 0, p.negatives)) &&
           (p.visible !== :hard || all(d -> _negative_depth(p, d, O, v) >= 0, p.visibles))
end

# prime meridian [deg] at the TDB Julian date of light emission `jd`
function _meridian_at(v, s::_Setup, jd)
    t1, t2 = tdb_jd(s.epoch)
    return _v(v, s, :W0) + 360 * 24 / _v(v, s, :period) * (jd - (t1 + t2))
end

"""
    rotational_phase(shape, pole_ra, pole_dec, W, period, u; n=120) -> rotations

Time since the last maximum of the projected area (geometric-scattering light curve) of a
shape with pole (`pole_ra`, `pole_dec`) and prime meridian `W` [deg] at the epoch, seen
along `u`, in rotations (`period` [h] only sets the sense of rotation).
"""
rotational_phase(sh::AbstractShape, α, δ, W, P, u::AbstractVector; n::Integer=120) =
    _phase_since_maximum(sh, α, δ, W, P, u; n=n)

function _phase_since_maximum(sh, α, δ, W, P, u; n::Integer=120)
    sgn = P < 0 ? -1.0 : 1.0
    A(x) = area(project(sh, _body_matrix(α, δ, W - sgn * 360 * x), u; n=180))     # x rotations ago
    xs = [(k - 1) / n for k in 1:n]
    as = A.(xs)
    k = argmax(as)
    a0, am, ap = as[k], as[mod1(k - 1, n)], as[mod1(k + 1, n)]
    den = am - 2a0 + ap
    δx = den < 0 ? 0.5 * (am - ap) / den : 0.0
    return mod(xs[k] + δx / n, 1.0)
end

function _amplitude(e::Ellipsoid, α, δ, u)
    a, b = max(e.a, e.b), min(e.a, e.b)
    return rotational_amplitude(a, b, e.c, aspect_angle(α, δ, u))
end
_amplitude(s::AbstractShape, α, δ, u) = rotational_amplitude(s, α, δ, u)

nobs(p::LimbProblem) = length(p.contacts) + sum(d -> length(d.lc) - 2, p.photometry; init=0) + length(p.amplitudes) +
                       length(p.phases)

# model intensity of a light curve for the outline O; returns (I, weights)
# the model light curve: one star, or the sum of the two components of a double star, each seeing
# the body shifted by minus its offset from the photocentre
function _phot_model(p::LimbProblem, d::_PhotData, O::Outline, v, rings=_rings(p.model, v, d.k, p.setup))
    p.double_star[1] == 0 && return _phot_model1(p, d, O, v, rings)
    f1, x1, y1 = v[p.double_star[1]], v[p.double_star[2]], v[p.double_star[3]]
    q = f1 / (1 - f1)                             # the secondary lies at −q·(x₁, y₁)
    m1 = _phot_model1(p, d, O, v, rings; shift=(x1, y1))
    m2 = _phot_model1(p, d, O, v, rings; shift=(-q * x1, -q * y1))
    (m1 === nothing || m2 === nothing) && return nothing
    return f1 .* m1[1] .+ (1 - f1) .* m2[1], m1[2]
end

# the model light curve of one star: the body (opaque outline, rings, atmosphere) times the
# transmission of the coma, both averaged over the exposure separately (exact where either is
# constant over an exposure; the coma's diffraction is neglected: τ must vary smoothly on the
# Fresnel scale) and the coma's transmission taken at the centre of the stellar disc
function _phot_model1(p::LimbProblem, d::_PhotData, O::Outline, v, rings; shift=(0.0, 0.0))
    m = _phot_body(p, d, O, v, rings; shift=shift)
    (m === nothing || p.coma === nothing) && return m
    I, w = m
    lc = d.lc
    cf, cg = v[p.centers[d.k][1]] - shift[1], v[p.centers[d.k][2]] - shift[2]
    dt = d.dt == 0 ? 0.0 : v[d.dt]
    texp = exptime(lc)
    sp = hypot(velocity(d.tr, d.off + lc.time[(end + 1) ÷ 2])...)
    ns = _coma_nsub(sp * texp, _coma_scale(p.coma, p.setup.estimates[d.k].radius))
    i = p.coma_idx
    T = _coma_mean(p.coma, d.tr, d.off .+ lc.time .+ dt, texp, ns, cf, cg, v[i[1]], v[i[2]], v[i[3]], v[i[4]])
    return I .* T, w
end

function _phot_body(p::LimbProblem, d::_PhotData, O::Outline, v, rings; shift=(0.0, 0.0))
    lc = d.lc
    cf, cg = v[p.centers[d.k][1]] - shift[1], v[p.centers[d.k][2]] - shift[2]
    dt = d.dt == 0 ? 0.0 : v[d.dt]
    w = 1 ./ lc.σ .^ 2
    if p.atmosphere !== nothing
        R = equivalent_radius(O)
        v[p.pressure] >= 0 || return nothing
        # one ray tracing per event, pressure and passband (at the geocentric distance), rescaled
        # exactly to the distance of each observer
        D0 = p.setup.contexts[d.k].dist
        key = (Float64(v[p.pressure]), Float64(R), D0, lc.optics.λ, lc.optics.Δλ)
        prof0 = get(p.atm_cache, key, nothing)
        if prof0 === nothing
            length(p.atm_cache) > 16 + 4length(p.photometry) && empty!(p.atm_cache)
            prof0 = atmosphere_profile(p.atmosphere, key[1], R, body_gm(p.setup.events[d.k].body), D0;
                                       λ=lc.optics.λ, Δλ=lc.optics.Δλ, star_diam=d.star_diam)
            p.atm_cache[key] = prof0
        end
        prof = _rescale(prof0, d.tr.dist, d.profile)
        texp = exptime(lc)
        speed = hypot(velocity(d.tr, d.off + lc.time[end ÷ 2 + 1])...)
        F = fresnel_scale(lc.optics.λ, d.tr.dist)
        L = speed * texp                                          # length of an exposure in the shadow [km]
        ρell(τ) = ((f, g) = d.tr(τ); x = f - cf; y = g - cg; hypot(x, y) * R / limb_radius(O, x, y))
        # sub-sample the exposure finely enough to resolve the diffraction at the surface edge; if the
        # rays from the surface are bent past the shadow centre (no surface edge), finely only near the
        # central flash (steps of half the stellar radius) and coarsely elsewhere (a tenth of the scale height)
        ns_edge = texp > 0 ? clamp(ceil(Int, L / (F / 3)), 3, 128) : 1
        ns_flash = texp > 0 ? clamp(ceil(Int, L / max(prof.star_radius / 2, 0.02)), 3, 512) : 1
        ns_smooth = texp > 0 ? clamp(ceil(Int, L / (prof.scale_height / 10)), 3, 128) : 1
        flash_zone = 20 * max(prof.star_radius, F)
        I = map(lc.time) do t
            τ0 = d.off + t + dt
            ns = prof.y_surface > 0 ? ns_edge : ρell(τ0) - L / 2 < flash_zone ? ns_flash : ns_smooth
            acc = 0.0
            for j in 1:ns
                τ = τ0 + (ns == 1 ? 0.0 : texp * ((j - 0.5) / ns - 0.5))
                acc += atmosphere_flux(prof, ρell(τ))             # elliptical distance scaled to R
            end
            acc / ns
        end
        return I, w
    end
    # several bodies or lobes, or rings: the occulted intervals along the (locally straight) track,
    # each an opaque (body) or partly transparent (ring) strip
    if O isa CompositeOutline || !isempty(rings)
        tm = d.off + lc.time[(end + 1) ÷ 2] + dt
        f0, g0 = d.tr(tm)
        vf, vg = velocity(d.tr, tm)
        x0, y0 = f0 - cf, g0 - cg
        vnorm(o, s) = ((nx, ny) = limb_normal(o, x0 + s * vf, y0 + s * vg); max(abs(vf * nx + vg * ny), 1e-3))
        T = promote_type(eltype(v), Float64)
        strips = Tuple{T,T,T,T,T}[]                        # start, end, normal velocities, opacity
        body = intervals(O, x0, y0, vf, vg)
        for (a, b) in body
            push!(strips, (a, b, vnorm(O, a), vnorm(O, b), one(T)))
        end
        for rg in rings
            edge, _ = _ring_edges(rg)
            for (a, b) in intervals(rg, x0, y0, vf, vg), (a2, b2) in _subtract(a, b, body)
                push!(strips, (a2, b2, vnorm(edge, a2), vnorm(edge, b2), rg.opacity))
            end
        end
        isempty(strips) && return ones(length(lc.time)), w
        sort!(strips; by=first)
        t0 = tm - d.off - dt
        I = _multi_intensity(lc.time, [t0 + q[1] for q in strips], [t0 + q[2] for q in strips], [q[3] for q in strips],
                             [q[4] for q in strips], exptime(lc), d.profile, d.tr.dist, d.star_diam, lc.optics.λ,
                             lc.optics.Δλ, [q[5] for q in strips])
        return I, w
    end
    # contacts predicted by the limb along the light curve, searched from one exposure before
    # the first to one after the last sample (the exposures cover that interval)
    texp = exptime(lc)
    τ0 = d.off .+ lc.time .+ dt
    n = length(τ0)
    τs = texp > 0 ? vcat(τ0[1] - texp, τ0, τ0[end] + texp) : τ0
    h(τ) = ((f, g) = d.tr(τ); signed_distance(O, f - cf, g - cg))
    hs = h.(τs)
    # closest approach to the limb along the track: golden section between the neighbours of the
    # nearest sample (continuous in the parameters, also when no sample lies inside the limb)
    j = argmin(hs)
    a, b = τs[max(j - 1, 1)], τs[min(j + 1, length(τs))]
    lo, hi = a, b
    for _ in 1:60
        m1, m2 = lo + 0.381966 * (hi - lo), lo + 0.618034 * (hi - lo)
        h(m1) < h(m2) ? (hi = m2) : (lo = m1)
    end
    τm = (lo + hi) / 2
    hm = h(τm)
    # Grazes and near misses of a body much larger than the Fresnel scale: the limb is a straight
    # edge across the Fresnel zone, and the intensity follows from the normal distance of the star
    # to the limb along the (curved) track. Near the limb the star is at ~25 % intensity whether it
    # passes just inside or just outside, so this model is continuous through the tangency, where
    # the contact model below (a chord of normal width → 0) lets the dip vanish abruptly. Blended
    # smoothly into the contact model for deeper chords, tapered to 1 for wider misses.
    F = fresnel_scale(lc.optics.λ + lc.optics.Δλ / 2, d.tr.dist)
    if equivalent_radius(O) > _GRAZE_RADIUS_F * F
        Dg = _GRAZE_DEPTH_F * F + d.star_diam
        Dm = _GRAZE_MISS_F * F + d.star_diam
        if -2Dg < hm < Dm
            G = _graze_flux(d, O, cf, cg, τ0, texp, F, τm)
            wm = hm <= Dm / 2 ? 1.0 : _smoothstep((Dm - hm) / (Dm / 2))
            G = 1 .- wm .* (1 .- G)
            hm >= -Dg && return G, w
            wg = _smoothstep((hm + 2Dg) / Dg)
            return wg .* G .+ (1 - wg) .* _contact_flux(d, O, cf, cg, dt, τs, hs, h, τm, hm, n, texp), w
        end
    end
    return _contact_flux(d, O, cf, cg, dt, τs, hs, h, τm, hm, n, texp), w
end

const _GRAZE_RADIUS_F = 20.0    # graze model for bodies with an equivalent radius above 20 Fresnel scales
const _GRAZE_DEPTH_F = 3.0      # … chords up to 3 F (+ stellar diameter) deep, blended into the contact model to 6 F
const _GRAZE_MISS_F = 30.0      # … misses up to 30 F (tapered from 15 F): beyond, the diffraction is negligible

# smooth step: 0 for x ≤ 0, 1 for x ≥ 1, with zero slope at both ends
_smoothstep(x) = (y = clamp(x, zero(x), one(x)); y * y * (3 - 2y))

# light curve of a graze or near miss: straight-edge diffraction at the normal distance of the star
# from the limb, averaged over each exposure along the track in linear pieces (exact Fresnel
# averages within each piece, `_Pmean`; the number of pieces depends only on the speed and the
# exposure, not on the parameters)
function _graze_flux(d::_PhotData, O::Outline, cf, cg, τ0, texp, F, τm)
    function dn(τ)
        f, g = d.tr(τ)
        x, y = f - cf, g - cg
        r = hypot(x, y)
        nx, ny = limb_normal(O, x, y)
        return signed_distance(O, x, y) * (nx * x + ny * y) / r     # radial → normal distance
    end
    T = _transmission(1.0)
    speed = hypot(velocity(d.tr, τm)...)
    ns = texp > 0 ? clamp(ceil(Int, speed * texp / (F / 2)), 1, 64) : 0
    return map(τ0) do τk
        ns == 0 && return _Pmean(d.profile, T, dn(τk), dn(τk))
        acc = 0.0
        x0 = dn(τk - texp / 2)
        for s in 1:ns
            x1 = dn(τk + texp * (s / ns - 0.5))
            acc += _Pmean(d.profile, T, x0, x1)
            x0 = x1
        end
        acc / ns
    end
end

# light curve from the contacts with the limb (immersion and emersion on the track, diffraction at
# straight edges crossed at the normal velocities, or an opaque strip for short events)
function _contact_flux(d::_PhotData, O::Outline, cf, cg, dt, τs, hs, h, τm, hm, n, texp)
    lc = d.lc
    ie = findfirst(i -> hs[i] >= 0 && hs[i+1] < 0, 1:length(τs)-1)
    ix = findlast(i -> hs[i] < 0 && hs[i+1] >= 0, 1:length(τs)-1)
    function bisect(x0, x1)                           # h(x0) and h(x1) on different sides of the limb
        s0 = h(x0) >= 0
        for _ in 1:50
            m = (x0 + x1) / 2
            (h(m) >= 0) == s0 ? (x0 = m) : (x1 = m)
        end
        return (x0 + x1) / 2
    end
    function vn(τ)
        f, g = d.tr(τ)
        nx, ny = limb_normal(O, f - cf, g - cg)
        vf, vg = velocity(d.tr, τ)
        return max(abs(vf * nx + vg * ny), 1e-3)
    end
    τi = ie === nothing ? (hs[1] < 0 ? -Inf : NaN) : bisect(τs[ie], τs[ie+1])
    τe = ix === nothing ? (hs[end] < 0 ? Inf : NaN) : bisect(τs[ix], τs[ix+1])
    if isnan(τi) || isnan(τe)
        # no sample inside the limb (all hs ≥ 0): an event shorter than the sampling can still lie
        # between two samples. Its contacts are found on both sides of the refined closest approach
        # by bisection on the track, so that they change continuously with the parameters (a straight
        # track through the nearest sample made them jump when that sample changed).
        hm >= 0 && return ones(n)
        j = argmin(hs)
        τi, τe = bisect(τs[max(j - 1, 1)], τm), bisect(τs[min(j + 1, length(τs))], τm)
        (τe < τs[1] || τi > τs[end]) && return ones(n)
    end
    isinf(τi) && isinf(τe) && return zeros(n)         # the whole window inside the limb
    vi = isfinite(τi) ? vn(τi) : vn(τe)
    ve = isfinite(τe) ? vn(τe) : vi
    ti, te = τi - d.off - dt, τe - d.off - dt
    return _model_intensity(lc.time, ti, te, vi, ve, texp, d.profile, d.tr.dist, d.star_diam,
                            lc.optics.λ, lc.optics.Δλ, 1.0)
end

function derived(p::LimbProblem, v)
    s = p.setup
    nev = length(s.events)
    d = Pair{Symbol,Float64}[]
    for k in 1:nev
        D = s.contexts[k].dist
        push!(d, _pn(:offset_ra, k, nev) => v[p.centers[k][1]] / D * RAD2MAS,
              _pn(:offset_dec, k, nev) => v[p.centers[k][2]] / D * RAD2MAS)
    end
    if p.double_star[1] != 0
        f1, x1, y1 = v[p.double_star[1]], v[p.double_star[2]], v[p.double_star[3]]
        sep = hypot(x1, y1) / (1 - f1)                # |s₂ − s₁| = |s₁| (1 + q)
        push!(d, :star_sep_km => sep, :star_sep_mas => sep / s.contexts[1].dist * RAD2MAS,
              :star_pa => mod(atand(-x1, -y1), 360.0), :star_dmag => 2.5 * log10(f1 / (1 - f1)))
    end
    for (name, φ0, _) in _phi0_levels(p, v)
        push!(d, name => φ0)
    end
    if p.coma isa PowerLawComa
        c, i = p.coma, p.coma_idx
        push!(d, :coma_afrho => tau_to_afrho(v[i[1]]; rho=c.rho0, A=c.A, Qext=c.Qext, k=v[i[2]]),
              :coma_asym => hypot(v[i[3]], v[i[4]]), :coma_pa => mod(atand(v[i[3]], v[i[4]]), 360.0))
    end
    return merge(NamedTuple(d), _model_derived(p.model, v, s))
end

# zero level φ0 = bottom/top of every light curve whose zero level is profiled (background = :free):
# (name, φ0, conditional variance of φ0 from the 2×2 weighted least squares of the levels)
function _phi0_levels(p::LimbProblem, v)
    out = Tuple{Symbol,Float64,Float64}[]
    p.background === :free || return out
    outs = _outlines(p, v)
    for d in p.photometry
        name = Symbol("phi0_", d.chord)
        m = _phot_model(p, d, outs[d.k], v)
        if m === nothing
            push!(out, (name, NaN, NaN)); continue
        end
        I, w = m
        I = Float64.(I)
        ft, fb = _flux_levels(I, d.lc.flux, w, 1.0, 0.0, true, true)
        J = 1 .- I
        A = [sum(w .* I .^ 2) sum(w .* I .* J); sum(w .* I .* J) sum(w .* J .^ 2)]
        g = [-fb / ft^2, 1 / ft]
        var = abs(det(A)) > 1e-12 * A[1, 1] * A[2, 2] ? dot(g, A \ g) : Inf
        push!(out, (name, fb / ft, var))
    end
    return out
end

_derived_variance(p::LimbProblem, v) = NamedTuple(n => var for (n, _, var) in _phi0_levels(p, v))

canonical(p::LimbProblem, v) = _canonical!(p.model, copy(v), p.setup)
