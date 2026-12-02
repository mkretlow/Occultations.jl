# ---------------------------------------------------------------------------
# Earth orientation parameters (EOP): UT1 − UTC and polar motion
#
# The rotation of the Earth enters every ground-based observer position. UT1 − UTC (|dut1| ≤ 0.9 s)
# moves an observer by up to ~400 m, polar motion (~0.3″) by ~10 m. Values come from explicit
# keywords, an `EOPTable` passed as `eop=`, or a table set once with `set_eop!`; otherwise 0.
# ---------------------------------------------------------------------------

"""
    EOPTable

Daily Earth orientation parameters read by [`read_eop`](@ref): MJD (UTC), UT1 − UTC [s], polar
motion x, y [arcsec] and whether each day's values are measured (IERS flag `I`) or predicted
(`P`). Values are interpolated linearly in time (the daily UT1 variations of a few tens of µs
are below 1 ms in the interpolation error); the 1-s step of UT1 − UTC at a leap second is
handled.
"""
struct EOPTable
    mjd::Vector{Float64}
    dut1::Vector{Float64}
    xp::Vector{Float64}
    yp::Vector{Float64}
    measured::Vector{Bool}
    source::String
end

Base.show(io::IO, t::EOPTable) = isempty(t.mjd) ? print(io, "EOPTable(empty)") :
    print(io, "EOPTable(", t.source, ": MJD ", t.mjd[1], "–", t.mjd[end], ", measured to MJD ",
          (k = findlast(t.measured); k === nothing ? "–" : t.mjd[k]), ")")

"""
    read_eop(path; source=basename(path)) -> EOPTable

Read IERS Rapid Service/Prediction Center EOP data in the `finals` format (`finals2000A.all`,
`finals2000A.daily`, `finals.all`, …): https://datacenter.iers.org/data/9/finals2000A.all or
https://maia.usno.navy.mil/ser7/finals2000A.all. Days without UT1 − UTC are skipped. Use with
`eop=` or [`set_eop!`](@ref).
"""
function read_eop(path::AbstractString; source::AbstractString=basename(path))
    mjd, dut1, xp, yp, meas = Float64[], Float64[], Float64[], Float64[], Bool[]
    for l in eachline(path)
        length(l) < 68 && continue
        su, sx, sy = strip(l[59:68]), strip(l[19:27]), strip(l[38:46])
        (isempty(su) || isempty(sx) || isempty(sy)) && continue
        push!(mjd, parse(Float64, l[8:15]))
        push!(dut1, parse(Float64, su)); push!(xp, parse(Float64, sx)); push!(yp, parse(Float64, sy))
        push!(meas, l[17] == 'I' && l[58] == 'I')
    end
    isempty(mjd) && throw(ArgumentError("read_eop: no EOP values found in $path (finals format expected)"))
    issorted(mjd) || throw(ArgumentError("read_eop: dates in $path are not in order"))
    return EOPTable(mjd, dut1, xp, yp, meas, String(source))
end

const _DEFAULT_EOP = Ref{Union{Nothing,EOPTable}}(nothing)

"""
    set_eop!(table::EOPTable)
    set_eop!(nothing)

Set (or clear) the EOP table used by all computations that are not given `dut1`, `xp`, `yp` or
`eop` explicitly. Returns the previous table.

```julia
set_eop!(read_eop("finals2000A.all"))
```
"""
function set_eop!(t::Union{Nothing,EOPTable})
    old = _DEFAULT_EOP[]
    _DEFAULT_EOP[] = t
    return old
end

"The EOP table set with [`set_eop!`](@ref), or `nothing`."
default_eop() = _DEFAULT_EOP[]

"""
    eop_at(table, t) -> (dut1, xp, yp, measured)

UT1 − UTC [s] and polar motion [arcsec] at UTC epoch `t`, interpolated linearly; `measured` is
false if a day that enters the interpolation is a prediction. After the last day of the table the last values
are kept (with a warning, once): UT1 − UTC cannot be predicted far ahead. Before the first day
an error is thrown.
"""
function eop_at(tab::EOPTable, t)
    j1, j2 = utc_jd(_epoch(t))
    m = (j1 - 2400000.5) + j2
    m < tab.mjd[1] && throw(ArgumentError("EOP table $(tab.source) starts at MJD $(tab.mjd[1]); epoch is MJD $m"))
    i = searchsortedlast(tab.mjd, m)
    if i >= length(tab.mjd)
        @warn "EOP table $(tab.source) ends at MJD $(tab.mjd[end]): its last (predicted) values are used for later epochs" maxlog=1
        k = length(tab.mjd)
        return (dut1=tab.dut1[k], xp=tab.xp[k], yp=tab.yp[k], measured=false)
    end
    w = (m - tab.mjd[i]) / (tab.mjd[i+1] - tab.mjd[i])
    # a leap second takes effect at 0h UTC of day i+1 (the end of this interval): UT1 − UTC continues
    # smoothly from day i, without the 1-s step of the tabulated value of day i+1
    dd = tab.dut1[i+1] - tab.dut1[i]
    dd -= round(dd)
    return (dut1=tab.dut1[i] + w * dd,xp=tab.xp[i] + w * (tab.xp[i+1] - tab.xp[i]), yp=tab.yp[i] + w * (tab.yp[i+1] - tab.yp[i]),
            measured=tab.measured[i] && (w == 0 || tab.measured[i+1]))
end

"""
    earth_orientation(t; dut1=nothing, xp=nothing, yp=nothing, eop=nothing)
        -> (dut1, xp, yp, measured, source)

The Earth orientation parameters used at UTC epoch `t`: UT1 − UTC [s] and polar motion x, y
[arcsec]. Explicit values take precedence, then the table `eop`, then the table set with
[`set_eop!`](@ref); without any, 0 (`source = "none"`). `measured` is `true` only for values
measured by the IERS (not predictions, not explicit or zero values). All functions that take
`dut1` accept these four keywords.
"""
function earth_orientation(t; dut1=nothing, xp=nothing, yp=nothing, eop=nothing)
    tab = eop === nothing ? _DEFAULT_EOP[] : eop
    if tab === nothing
        return (dut1=Float64(something(dut1, 0.0)), xp=Float64(something(xp, 0.0)), yp=Float64(something(yp, 0.0)),
                measured=false, source=(dut1 === xp === yp === nothing) ? "none" : "explicit")
    end
    if dut1 !== nothing && xp !== nothing && yp !== nothing
        return (dut1=Float64(dut1), xp=Float64(xp), yp=Float64(yp), measured=false, source="explicit")
    end
    v = eop_at(tab, t)
    explicit = dut1 !== nothing || xp !== nothing || yp !== nothing
    return (dut1=Float64(something(dut1, v.dut1)), xp=Float64(something(xp, v.xp)), yp=Float64(something(yp, v.yp)),
            measured=v.measured && !explicit, source=explicit ? "explicit + " * tab.source : tab.source)
end
