# ---------------------------------------------------------------------------
# Detection limits for additional material (rings, jets, dust) in a light curve:
# upper limits on the apparent opacity and the apparent equivalent width
# ---------------------------------------------------------------------------

"""
    opacity_limits(lc; vel, exclude=nothing, nsigma=3, bin_km=nothing, ref=nothing) -> NamedTuple

Upper limits on additional material along the chord of a normalised light curve (flux of the
star 1 outside the event, as from [`normalize`](@ref)), and the points that exceed them.

For every sample (or bin) `i` the apparent opacity is `p′(i) = 1 − φ(i)` and the apparent
equivalent width `E′(i) = (1 − φ(i)) Δr(i)` [km], with `Δr = vel × Δt` the distance covered in the
sky plane between consecutive samples (the bin width with `bin_km`). The equivalent width is the
width of an opaque strip that blocks the same light; it does not depend on diffraction or the
stellar disc. The limits are `nsigma` times the standard deviation of `p′` and `E′` over the
samples outside `exclude` (as in the literature, e.g. Pereira et al. 2025 for 29P); `features` lists the samples (bins) whose `E′`
exceeds the mean by more than `nsigma` σ. "Apparent": measured along the chord in the sky
plane, not corrected for the unknown orientation of the material.

Keywords: `vel` [km/s] shadow velocity; `exclude` the main event `(t1, t2)` [s from `lc.tref`, or
Epochs], left out of the statistics and the features; `bin_km` mean flux in bins of this width
along the chord (searching for wider, fainter structures); `ref` the time (s from `lc.tref` or an
Epoch) where the distance `r` along the chord is zero, e.g. the closest approach to the body
centre (default: the middle of `exclude`, else the first sample).

Returns `(p_limit, E_limit, p_sigma, E_sigma, E_mean, n, t, r, flux, E, features)`: the limits and
scatters, the number of samples used, and per sample (bin) the time, signed distance `r` [km],
flux and `E′`, `features` the indices into these vectors.
"""
function opacity_limits(lc::LightCurve; vel::Real, exclude=nothing, nsigma::Real=3, bin_km=nothing, ref=nothing)
    tsec(x) = x isa Epoch ? x - lc.tref : Float64(x)
    ex = exclude === nothing ? nothing : (tsec(exclude[1]), tsec(exclude[2]))
    t0 = ref !== nothing ? tsec(ref) : ex !== nothing ? (ex[1] + ex[2]) / 2 : lc.time[1]
    v = abs(Float64(vel))
    t, f = collect(lc.time), collect(lc.flux)
    if bin_km === nothing
        dt = similar(t)
        dt[2:end] .= diff(t); dt[1] = length(t) > 1 ? t[2] - t[1] : exptime(lc)
        dt .= min.(dt, 2median(diff(t)))           # gaps in the light curve are not widths
        Δr = v .* dt
    else
        bw = Float64(bin_km) / v                   # bin width [s], bins anchored at t0
        k = floor.(Int, (t .- t0) ./ bw)
        keys_ = sort(unique(k))
        tb, fb = Float64[], Float64[]
        for q in keys_
            m = k .== q
            ex !== nothing && any(ex[1] .<= t[m] .<= ex[2]) && continue   # bins touching the event are dropped
            push!(tb, mean(t[m])); push!(fb, mean(f[m]))
        end
        t, f = tb, fb
        Δr = fill(Float64(bin_km), length(t))
    end
    E = (1 .- f) .* Δr
    use = ex === nothing ? trues(length(t)) : .!((t .>= ex[1]) .& (t .<= ex[2]))
    Em, Es = mean(E[use]), std(E[use])
    ps = std(1 .- f[use])
    feats = findall(i -> use[i] && E[i] > Em + nsigma * Es, eachindex(E))
    return (p_limit=nsigma * ps, E_limit=nsigma * Es, p_sigma=ps, E_sigma=Es, E_mean=Em, n=count(use),
            t=t, r=v .* (t .- t0), flux=f, E=E, features=feats)
end
