# Timing of analogue video recordings with a video time inserter (VTI): what an inserted time stamp means relative to
# the exposure (inserter convention), and the delay of the camera (integration, internal storage).
#
# Sources (read 2026-12-05):
#   G. Dangl, "Video exposure time analysis from recordings with video time insertion",
#     http://www.dangl.at/ausruest/vid_tim/vid_tim1.htm (page dated 2024-03-27): EXTA measurements, tables of
#     correction and tolerance times, diagram 2 (time stamping of six VTIs).
#   IOTA asteroid occultation report form, North America version 5.6.12r (asteroidoccultation.com, 2024-10-09),
#     sheets "Corrections Tables" and "Corrections Calculations".
# Lightcurves.jl reads the stamps (vti_read, vti_timebase); this file turns them into exposure times.

const _FIELD_PAL = 0.020
const _FIELD_NTSC = 1001 / 60000

"""
    video_field_duration(system) -> Float64

Duration of one video field [s]: `:pal` (also `:ccir`) 0.020 s, `:ntsc` (also `:eia`) 1001/60000 s ≈ 0.016683 s.
"""
function video_field_duration(system::Symbol)
    system in (:pal, :ccir) && return _FIELD_PAL
    system in (:ntsc, :eia) && return _FIELD_NTSC
    throw(ArgumentError("video system must be :pal/:ccir or :ntsc/:eia"))
end
_vsys(system::Symbol) = video_field_duration(system) == _FIELD_PAL ? :pal : :ntsc

# --- G. Dangl's tables: (mode, integration [s], correction field step, correction frame step, tolerance field,
#     tolerance frame) [s]. "Correction" Ct is added to the mid-time Vt of the event field/frame as inserted by a VTI
#     that stamps each field with the time of the previous field's output start (see vti_convention).
const _W120_PAL = [("Off", 0.020, -0.040, -0.040, 0.010, 0.020), ("Frame 1", 0.040, -0.050, -0.050, 0.020, 0.030),
    ("Frame 2", 0.080, -0.070, -0.070, 0.040, 0.050), ("Frame 4", 0.160, -0.110, -0.110, 0.080, 0.090),
    ("Frame 8", 0.320, -0.190, -0.190, 0.160, 0.170), ("Frame 16", 0.640, -0.350, -0.350, 0.320, 0.330),
    ("Frame 32", 1.280, -0.670, -0.670, 0.640, 0.650), ("Frame 64", 2.560, -1.310, -1.310, 1.280, 1.290),
    ("Frame 128", 5.120, -2.590, -2.590, 2.560, 2.570), ("Frame 256", 10.240, -5.150, -5.150, 5.120, 5.130)]
const _W120_NTSC = [("Off", 0.017, -0.033, -0.033, 0.008, 0.017), ("Frame 1", 0.033, -0.042, -0.042, 0.017, 0.025),
    ("Frame 2", 0.067, -0.058, -0.058, 0.033, 0.042), ("Frame 4", 0.134, -0.092, -0.092, 0.067, 0.075),
    ("Frame 8", 0.267, -0.159, -0.159, 0.134, 0.142), ("Frame 16", 0.534, -0.292, -0.292, 0.267, 0.275),
    ("Frame 32", 1.068, -0.559, -0.559, 0.534, 0.542), ("Frame 64", 2.136, -1.093, -1.093, 1.068, 1.076),
    ("Frame 128", 4.271, -2.161, -2.161, 2.136, 2.144), ("Frame 256", 8.542, -4.296, -4.296, 4.271, 4.279)]
# WAT-120N+: High 1–6 behave like Off, Slow n like Frame 2^(n-1) (Dangl: identical timing to the WAT-120N)
_w120plus(tab) = vcat([("High $i", tab[1][2:end]...) for i in 1:6], [("Slow $i", r[2:end]...) for (i, r) in enumerate(tab[2:end])])
const _W910_PAL = [("1/50s", 0.020, -0.020, -0.020, 0.010, 0.020), ("x2", 0.040, -0.030, -0.040, 0.020, 0.020),
    ("x4", 0.080, -0.050, -0.060, 0.040, 0.040), ("x8", 0.160, -0.090, -0.100, 0.080, 0.080),
    ("x16", 0.320, -0.170, -0.180, 0.160, 0.160), ("x32", 0.640, -0.330, -0.340, 0.320, 0.320),
    ("x64", 1.280, -0.650, -0.660, 0.640, 0.640), ("x128", 2.560, -1.290, -1.300, 1.280, 1.280),
    ("x256", 5.080, -2.550, -2.560, 2.540, 2.540)]
const _W910_NTSC = [("1/60s", 0.017, -0.017, -0.017, 0.008, 0.017), ("x2", 0.033, -0.025, -0.033, 0.017, 0.017),
    ("x4", 0.067, -0.042, -0.050, 0.033, 0.033), ("x8", 0.134, -0.075, -0.083, 0.067, 0.067),
    ("x16", 0.267, -0.142, -0.150, 0.134, 0.134), ("x32", 0.534, -0.275, -0.284, 0.267, 0.267),
    ("x64", 1.068, -0.542, -0.551, 0.534, 0.534), ("x128", 2.136, -1.076, -1.084, 1.068, 1.068),
    ("x256", 4.238, -2.127, -2.135, 2.119, 2.119)]
const _MINTRON_PAL = [("Off", 0.020, 0.0, 0.0, 0.010, 0.020), ("x2", 0.040, -0.010, -0.020, 0.020, 0.020),
    ("x4", 0.080, -0.030, -0.040, 0.040, 0.040), ("x6", 0.120, -0.050, -0.060, 0.060, 0.060),
    ("x8", 0.160, -0.070, -0.080, 0.080, 0.080), ("x12", 0.200, -0.090, -0.100, 0.100, 0.100),
    ("x16", 0.320, -0.150, -0.160, 0.160, 0.160), ("x24", 0.480, -0.230, -0.240, 0.240, 0.240),
    ("x32", 0.640, -0.310, -0.320, 0.320, 0.320), ("x48", 0.960, -0.470, -0.480, 0.480, 0.480),
    ("x64", 1.280, -0.630, -0.640, 0.640, 0.640), ("x96", 1.880, -0.930, -0.940, 0.940, 0.940),
    ("x128", 2.560, -1.270, -1.280, 1.280, 1.280)]
const _MINTRON_NTSC = [("Off", 0.017, 0.0, 0.0, 0.008, 0.017), ("x2", 0.033, -0.008, -0.017, 0.017, 0.017),
    ("x4", 0.067, -0.025, -0.033, 0.033, 0.033), ("x6", 0.100, -0.042, -0.050, 0.050, 0.050),
    ("x8", 0.134, -0.058, -0.067, 0.067, 0.067), ("x12", 0.167, -0.075, -0.083, 0.083, 0.083),
    ("x16", 0.267, -0.125, -0.134, 0.134, 0.134), ("x24", 0.400, -0.192, -0.200, 0.200, 0.200),
    ("x32", 0.534, -0.259, -0.267, 0.267, 0.267), ("x48", 0.801, -0.392, -0.400, 0.400, 0.400),
    ("x64", 1.068, -0.526, -0.534, 0.534, 0.534), ("x96", 1.568, -0.776, -0.784, 0.784, 0.784),
    ("x128", 2.135, -1.059, -1.068, 1.068, 1.068)]
const _PC165_NTSC = [("1/60s", 0.017, -0.017, -0.017, 0.008, 0.017), ("x2", 0.033, -0.025, -0.033, 0.017, 0.017),
    ("x4", 0.067, -0.042, -0.050, 0.033, 0.033), ("x8", 0.134, -0.075, -0.083, 0.067, 0.067),
    ("x16", 0.267, -0.142, -0.150, 0.134, 0.134), ("x32", 0.534, -0.275, -0.284, 0.267, 0.267),
    ("x64", 1.068, -0.542, -0.551, 0.534, 0.534), ("x128", 2.136, -1.076, -1.084, 1.068, 1.068),
    ("x256", 4.271, -2.144, -2.152, 2.136, 2.136)]
const _SCB2000_NTSC = [("1/60s", 0.017, -0.033, -0.033, 0.008, 0.017), ("x2", 0.033, -0.042, -0.050, 0.017, 0.017),
    ("x4", 0.067, -0.058, -0.067, 0.033, 0.033), ("x6", 0.100, -0.075, -0.083, 0.050, 0.050),
    ("x8", 0.134, -0.092, -0.100, 0.067, 0.067), ("x10", 0.167, -0.108, -0.117, 0.083, 0.083),
    ("x12", 0.200, -0.125, -0.134, 0.100, 0.100), ("x14", 0.234, -0.142, -0.150, 0.117, 0.117),
    ("x16", 0.267, -0.159, -0.167, 0.134, 0.134), ("x24", 0.400, -0.225, -0.234, 0.200, 0.200),
    ("x32", 0.534, -0.292, -0.300, 0.267, 0.267), ("x64", 1.068, -0.559, -0.567, 0.534, 0.534),
    ("x128", 2.136, -1.093, -1.101, 1.068, 1.068), ("x256", 4.271, -2.161, -2.169, 2.136, 2.136),
    ("x512", 8.542, -4.296, -4.304, 4.271, 4.271)]
const _MALLIN_PAL = [("Off", 0.020, -0.020, -0.020, 0.010, 0.020), ("x2", 0.040, -0.030, -0.040, 0.020, 0.020),
    ("x4", 0.080, -0.050, -0.060, 0.040, 0.040), ("x6", 0.120, -0.070, -0.080, 0.060, 0.060),
    ("x8", 0.160, -0.090, -0.100, 0.080, 0.080), ("x12", 0.200, -0.110, -0.120, 0.100, 0.100),
    ("x16", 0.320, -0.170, -0.180, 0.160, 0.160), ("x24", 0.480, -0.250, -0.260, 0.240, 0.240),
    ("x32", 0.640, -0.330, -0.340, 0.320, 0.320), ("x48", 0.960, -0.490, -0.500, 0.480, 0.480),
    ("x64", 1.280, -0.650, -0.660, 0.640, 0.640), ("x96", 1.880, -0.950, -0.960, 0.940, 0.940),
    ("x128", 2.560, -1.290, -1.300, 1.280, 1.280)]
const _MALLIN_NTSC = [("Off", 0.017, -0.017, -0.017, 0.008, 0.017), ("x2", 0.033, -0.025, -0.033, 0.017, 0.017),
    ("x4", 0.067, -0.042, -0.050, 0.033, 0.033), ("x6", 0.100, -0.058, -0.067, 0.050, 0.050),
    ("x8", 0.134, -0.075, -0.083, 0.067, 0.067), ("x12", 0.167, -0.092, -0.100, 0.083, 0.083),
    ("x16", 0.267, -0.142, -0.150, 0.134, 0.134), ("x24", 0.400, -0.209, -0.217, 0.200, 0.200),
    ("x32", 0.534, -0.275, -0.284, 0.267, 0.267), ("x48", 0.801, -0.409, -0.417, 0.400, 0.400),
    ("x64", 1.068, -0.542, -0.551, 0.534, 0.534), ("x96", 1.568, -0.793, -0.801, 0.784, 0.784),
    ("x128", 2.135, -1.076, -1.084, 1.068, 1.068)]
const _W902_PAL = [("Off", 0.020, 0.0, 0.0, 0.010, 0.020); [("ON/$i", 0.020, 0.0, 0.0, 0.010, 0.020) for i in 0:9]]
const _W902_NTSC = [("Off", 0.017, 0.0, 0.0, 0.008, 0.017); [("ON/$i", 0.017, 0.0, 0.0, 0.008, 0.017) for i in 0:9]]

const _DANGL = Dict{Tuple{String,Symbol},Any}(
    ("WAT-120N", :pal) => (_W120_PAL, "internal delay; exposure ends one field before output"),
    ("WAT-120N", :ntsc) => (_W120_NTSC, "internal delay"),
    ("WAT-120N+", :pal) => (_w120plus(_W120_PAL), "as WAT-120N (Sposetti 2010); High 2–6 shorten the exposure at the field end"),
    ("WAT-120N+", :ntsc) => (_w120plus(_W120_NTSC), "as WAT-120N"),
    ("WAT-910HX", :pal) => (_W910_PAL, "internal delay; x256 integrates 254 fields"),
    ("WAT-910HX", :ntsc) => (_W910_NTSC, "internal delay; x256 integrates 254 fields"),
    ("WAT-910BD", :pal) => (_W910_PAL, "as WAT-910HX"),
    ("WAT-910BD", :ntsc) => (_W910_NTSC, "as WAT-910HX"),
    ("Mintron 12V1C-EX", :pal) => (_MINTRON_PAL, "no internal delay; automatic integration: count the frames per integration in the video; x6, x12, x16, x24, x48, x96 not for timing"),
    ("Mintron 12V1C-EX", :ntsc) => (_MINTRON_NTSC, "no internal delay; automatic integration: count the frames per integration; x6, x12, x16, x24, x48, x96 not for timing"),
    ("PC165DNR", :ntsc) => (_PC165_NTSC, "internal delay"),
    ("SCB-2000N", :ntsc) => (_SCB2000_NTSC, "internal delay; automatic integration (SENSE UP is a maximum)"),
    ("Mallincam MCH Plus Color", :pal) => (_MALLIN_PAL, "one field more delay than the Mintron; x6, x12, x24, x48, x96 not for timing"),
    ("Mallincam MCH Plus Color", :ntsc) => (_MALLIN_NTSC, "one field more delay than the Mintron; x6, x12, x24, x48, x96 not for timing"),
    ("WAT-902H2 Ultimate", :pal) => (_W902_PAL, "no internal delay (0.84 ms exposure/V-sync shift)"),
    ("WAT-902H2 Ultimate", :ntsc) => (_W902_NTSC, "no internal delay (0.84 ms exposure/V-sync shift)"),
    ("PC164C-EX2", :ntsc) => ([("Automatic", 0.0167, 0.0, 0.0, 0.008, 0.017)], "no internal delay; automatic exposure 10 µs–16.7 ms"),
    ("SK-1004XC", :pal) => ([("Automatic", 0.020, 0.0, 0.0, 0.010, 0.020)], "no internal delay (0.76 ms); runs slow for 3 s after power-on"))

# --- IOTA report form V5.6.12r, "Corrections Tables": camera delay [s] by integration ("1x", "2x", …), added to the
#     times found by the light-curve analysis (PyOTE/Occular); the form adds a further VTI offset depending on the
#     OTE (−1 field for IOTA-VTI or KIWI-OSD with R-OTE). Values verbatim (PAL, NTSC).
_iota_rows(ns, pal, ntsc) = [("$(n)x", p, q) for (n, p, q) in zip(ns, pal, ntsc)]
const _IOTA = Dict{String,Any}(
    "WAT-120N" => _iota_rows((1, 2, 4, 8, 16, 32, 64, 128, 256, 512),
        (-0.04, -0.06, -0.1, -0.18, -0.34, -0.66, -1.3, -2.58, -5.14, -10.26),
        (-0.0334, -0.0501, -0.0834, -0.1502, -0.2836, -0.5506, -1.0844, -2.1522, -4.2876, -8.5586)),
    "WAT-910HX" => _iota_rows((1, 2, 4, 8, 16, 32, 64, 128, 256),
        (-0.02, -0.04, -0.08, -0.16, -0.32, -0.64, -1.28, -2.56, -5.08),
        (-0.0167, -0.0334, -0.0667, -0.1335, -0.2669, -0.5339, -1.0677, -2.1355, -4.2376)),
    "PC165DNR" => _iota_rows((1, 2, 4, 8, 16, 32, 64, 128, 256), fill(NaN, 9),
        (-0.0167, -0.0334, -0.0667, -0.1335, -0.2669, -0.5339, -1.0677, -2.1355, -4.2709)),
    "Mintron 12V1C-EX" => _iota_rows((1, 2, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128),
        (0.0, -0.02, -0.06, -0.1, -0.14, -0.18, -0.3, -0.46, -0.62, -0.94, -1.26, -1.86, -2.54),
        (0.0, -0.0167, -0.0501, -0.0834, -0.1168, -0.1502, -0.2503, -0.3837, -0.5172, -0.7841, -1.0511, -1.5516, -2.1188)),
    "Mallincam MCH Plus Color" => _iota_rows((1, 2, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128),
        (-0.02, -0.04, -0.08, -0.12, -0.16, -0.2, -0.32, -0.48, -0.64, -0.96, -1.28, -1.88, -2.56),
        (-0.0167, -0.0334, -0.0667, -0.1001, -0.1335, -0.1668, -0.2669, -0.4004, -0.5339, -0.8008, -1.0677, -1.5682, -2.1355)),
    "SCB-2000N" => _iota_rows((1, 2, 4, 6, 8, 10, 12, 14, 16, 24, 32, 64, 128, 256, 512), fill(NaN, 15),
        (-0.0334, -0.0501, -0.0834, -0.1168, -0.1502, -0.1835, -0.2169, -0.2503, -0.2836, -0.4171, -0.5506, -1.0844,
         -2.1522, -4.2876, -8.5586)),
    "RunCam Night Eagle" => _iota_rows((1,), (-0.02,), (-0.0167,)),
    "WAT-902H2 Ultimate" => _iota_rows((1,), (0.0,), (0.0,)),
    "PC164C-EX2" => _iota_rows((1,), (0.0,), (0.0,)),
    "SK-1004XC" => _iota_rows((1,), (0.0,), (0.0,)))
_IOTA["WAT-120N+"] = _IOTA["WAT-120N"]
_IOTA["WAT-910BD"] = _IOTA["WAT-910HX"]

const _CAMERA_ALIASES = Dict("wat120n" => "WAT-120N", "120n" => "WAT-120N", "wat120nplus" => "WAT-120N+",
    "wat120n+" => "WAT-120N+", "120n+" => "WAT-120N+", "120nplus" => "WAT-120N+", "wat910hx" => "WAT-910HX",
    "910hx" => "WAT-910HX", "wat910hxrc" => "WAT-910HX", "wat910bd" => "WAT-910BD", "910bd" => "WAT-910BD",
    "mintron" => "Mintron 12V1C-EX", "mintron12v1cex" => "Mintron 12V1C-EX", "12v1cex" => "Mintron 12V1C-EX",
    "pc165dnr" => "PC165DNR", "165dnr" => "PC165DNR", "scb2000n" => "SCB-2000N", "scb2000" => "SCB-2000N",
    "sbc2000" => "SCB-2000N", "samsungscb2000" => "SCB-2000N", "samsungsbc2000" => "SCB-2000N",
    "mallincam" => "Mallincam MCH Plus Color", "mallincammchpluscolor" => "Mallincam MCH Plus Color",
    "wat902h2ultimate" => "WAT-902H2 Ultimate", "wat902h2" => "WAT-902H2 Ultimate", "902h2" => "WAT-902H2 Ultimate",
    "wat902h" => "WAT-902H2 Ultimate", "pc164cex2" => "PC164C-EX2", "pc164cex" => "PC164C-EX2", "pc164c" => "PC164C-EX2",
    "sk1004xc" => "SK-1004XC", "sk1004xcso" => "SK-1004XC", "sk1004x" => "SK-1004XC",
    "runcamnighteagle" => "RunCam Night Eagle", "nighteagle" => "RunCam Night Eagle")

_ckey(s) = replace(lowercase(s), r"[^a-z0-9+]" => "")
function _camera_name(camera::AbstractString)
    k = _ckey(camera)
    haskey(_CAMERA_ALIASES, k) && return _CAMERA_ALIASES[k]
    k2 = replace(k, "+" => "plus")
    haskey(_CAMERA_ALIASES, k2) && return _CAMERA_ALIASES[k2]
    throw(ArgumentError("unknown camera \"$camera\"; known: $(join(camera_models(), ", "))"))
end

# "x4", "4x", "X4" → "4x"; "Frame 1" → "frame1"; "OFF" → "off"
function _mkey(s::AbstractString)
    k = replace(lowercase(s), r"[^a-z0-9/]" => "")
    m = match(r"^x(\d+)$", k)
    return m === nothing ? k : m.captures[1] * "x"
end

"""
    camera_models(; source=:dangl) -> Vector{String}

Cameras with tabulated delays: `source = :dangl` (G. Dangl's EXTA measurements) or `:iota` (IOTA report form
V5.6.12r).
"""
camera_models(; source::Symbol=:dangl) =
    source === :iota ? sort!(collect(keys(_IOTA))) : sort!(unique(first.(collect(keys(_DANGL)))))

"""
    camera_correction(camera, mode="off"; system=:pal, evaluation=:field, source=:dangl) -> NamedTuple

Time correction [s] for the delay of an analogue video camera, to be *added* to the inserted (VTI) mid-time of the
field or frame in which an event is seen: `t_event = t_mid + correction`. Returns `(correction, tolerance,
integration, camera, mode, system, source, note)`; `tolerance` is the ± timing uncertainty from the integration
(Dangl), `integration` the exposure per image [s].

`camera`: model name, case and punctuation free (`"WAT-120N"`, `"wat120n+"`, `"WAT-910HX"`, `"Mintron"`,
`"PC165DNR"`, `"SCB-2000N"`, `"Mallincam"`, `"WAT-902H2 Ultimate"`, `"PC164C-EX2"`, `"SK-1004XC"`, `"Night Eagle"`
(IOTA only)); see [`camera_models`](@ref). `mode`: the camera's integration setting as labelled on the camera
(`"Off"`, `"Frame 4"`, `"High 1"`, `"Slow 3"`, `"x4"`, `"1/50s"`, `"ON/3"`) or as integrated fields `"1x"`, `"2x"`,
`"4x"`, … `system`: `:pal` (CCIR) or `:ntsc` (EIA).

- `source = :dangl` (default): G. Dangl's measurements with his exposure time analyser EXTA [Dangl2024](@cite).
  The correction refers to the mid-time `Vt` of the event *field* (`evaluation = :field`, time resolution one field)
  or *frame* (`:frame`) computed from the VTI times under the convention that a stamp gives the start of the field's
  exposure for an undelayed camera; convert other inserters with [`vti_convention`](@ref), or use
  [`video_time_correction`](@ref), which combines both. Integrating cameras need the frame sequence "A" (fields
  paired correctly into frames).
- `source = :iota`: the values of the IOTA asteroid occultation report form (V5.6.12r, "Corrections Tables"), meant
  for event times from PyOTE/Occular/R-OTE (the form adds an OTE-dependent VTI offset, −1 field for IOTA-VTI or
  KIWI-OSD timed with R-OTE). For a non-integrating mode (1x) both sources agree; for integration they differ by up
  to a field because they refer to different times (Dangl: event field/frame; IOTA: start of the integration block
  as reported by the light-curve software).

Example: WAT-120N, PAL, integration off: −0.040 s (two fields: the camera outputs a field one field after its
exposure ended, and stamps are one field later still).
"""
function camera_correction(camera::AbstractString, mode::AbstractString="off"; system::Symbol=:pal,
                           evaluation::Symbol=:field, source::Symbol=:dangl)
    evaluation in (:field, :frame) || throw(ArgumentError("evaluation must be :field or :frame"))
    sys = _vsys(system); name = _camera_name(camera); fd = video_field_duration(sys)
    mk = _mkey(mode)
    if source === :dangl
        haskey(_DANGL, (name, sys)) || throw(ArgumentError("no $(uppercase(string(sys))) table for $name (Dangl)"))
        tab, note = _DANGL[(name, sys)]
        for (md, it, cf, cfr, tf, tfr) in tab
            nf = max(1, round(Int, it / fd))
            if mk == _mkey(md) || mk == "$(nf)x" || (mk in ("off", "1x") && nf == 1 && it >= 0.9fd)
                return (correction=evaluation === :field ? cf : cfr, tolerance=evaluation === :field ? tf : tfr,
                        integration=it, camera=name, mode=md, system=sys, source=:dangl, note=note)
            end
        end
        throw(ArgumentError("mode \"$mode\" not in Dangl's $name table: $(join(first.(tab), ", "))"))
    elseif source === :iota
        haskey(_IOTA, name) || throw(ArgumentError("$name not in the IOTA report form"))
        rows = _IOTA[name]
        mk == "off" && (mk = "1x")
        if !any(r -> r[1] == mk, rows) && haskey(_DANGL, (name, sys))      # camera label → integrated fields
            for r in _DANGL[(name, sys)][1]
                _mkey(r[1]) == mk && (mk = "$(max(1, round(Int, r[2] / fd)))x"; break)
            end
        end
        for (md, p, q) in rows
            if mk == md
                v = sys === :pal ? p : q
                isnan(v) && throw(ArgumentError("no $(uppercase(string(sys))) value for $name in the IOTA form"))
                n = parse(Int, chop(md))
                return (correction=v, tolerance=n * fd / 2, integration=n * fd, camera=name, mode=md, system=sys,
                        source=:iota, note="IOTA report form V5.6.12r; add the OTE-dependent VTI offset of the form")
            end
        end
        throw(ArgumentError("mode \"$mode\" not in the IOTA table for $name: $(join(first.(rows), ", "))"))
    end
    throw(ArgumentError("source must be :dangl or :iota"))
end

# --- VTI conventions (Dangl 2024, diagram 2), for an undelayed camera: what a stamp marks, in fields from the start
#     of the exposure of the field it is drawn into (0 = exposure start, 1 = exposure end).
const _VTI = Dict(
    "KIWI-OSD" => ((first=0.0, second=1.0), "two stamps: start of the previous field's output (= exposure start) and start of the current field's output (= exposure end)"),
    "IOTA-VTI" => ((first=1.0,), "one stamp: start of the current field's output (= exposure end); confirmed with EXTA to < 1 ms (Dangl 2012, http://www.dangl.at/exta/exta6_e.htm)"),
    "Sven Andersson" => ((first=1.0,), "one stamp: start of the current field's output (= exposure end)"),
    "Cuno" => ((first=0.0,), "one stamp: start of the previous field's output (= exposure start); the stamp of the field before stays visible beside it: use the later one"),
    "TIM-10" => ((first=0.0,), "stamp beside the letter E/O: exposure start of the current field; a second stamp gives the start of the previous field's output"),
    "GPSBOXSPRITE3" => ((first=1.0,), "1- or 3-line display: start of the current field's output (= exposure end)"),
    "GPSBOXSPRITE3 2-line" => ((first=0.0, second=1.0), "2- or 4-line display: start of the previous and of the current field's output"))
const _VTI_ALIASES = Dict("kiwi" => "KIWI-OSD", "kiwiosd" => "KIWI-OSD", "iotavti" => "IOTA-VTI", "iota" => "IOTA-VTI",
    "svenandersson" => "Sven Andersson", "andersson" => "Sven Andersson", "cuno" => "Cuno", "cunovti" => "Cuno",
    "tim10" => "TIM-10", "gpsboxsprite" => "GPSBOXSPRITE3", "gpsboxsprite3" => "GPSBOXSPRITE3",
    "gpsboxsprite31line" => "GPSBOXSPRITE3", "gpsboxsprite33line" => "GPSBOXSPRITE3",
    "gpsboxsprite32line" => "GPSBOXSPRITE3 2-line", "gpsboxsprite34line" => "GPSBOXSPRITE3 2-line")

"""
    vti_convention(device; stamp=:first, system=:pal) -> NamedTuple

What the time stamp of a video time inserter marks, after G. Dangl's measurements [Dangl2024](@cite) (diagram 2):
returns `(offset, marks, device, note)`, where `offset` [s] is added to the stamp to get the *mid-exposure* of the
field it is drawn into for a camera without internal delay, and `marks` the stamp's position in that field's exposure
(0 = start, 1 = end, in fields).

| device | stamp | marks | offset (PAL) |
|:--|:--|:--|:--|
| `"IOTA-VTI"`, `"Sven Andersson"`, `"GPSBOXSPRITE3"` (1/3 lines) | the one | exposure end | −10 ms |
| `"KIWI-OSD"`, `"GPSBOXSPRITE3 2-line"` (2/4 lines) | `:first` (earlier) / `:second` | start / end | +10 / −10 ms |
| `"Cuno"` | the later of the two shown | exposure start | +10 ms |
| `"TIM-10"` | the one beside E/O | exposure start | +10 ms |

Camera delays come on top ([`camera_correction`](@ref)); [`video_time_correction`](@ref) combines both. The
convention of an inserter not listed must be measured (EXTA/SEXTA-type LED timers) or taken from its manual.
"""
function vti_convention(device::AbstractString; stamp::Symbol=:first, system::Symbol=:pal)
    k = _ckey(device); k = replace(k, "+" => "")
    name = haskey(_VTI_ALIASES, k) ? _VTI_ALIASES[k] :
           haskey(_VTI, device) ? device :
           throw(ArgumentError("unknown VTI \"$device\"; known: $(join(sort!(collect(keys(_VTI))), ", "))"))
    marks, note = _VTI[name]
    haskey(marks, stamp) || throw(ArgumentError("$name has the stamps $(keys(marks))"))
    fd = video_field_duration(system)
    m = getfield(marks, stamp)
    return (offset=(0.5 - m) * fd, marks=m, device=name, note=note)
end

"""
    video_time_correction(; vti, camera, mode="off", system=:pal, evaluation=:field, stamp=:first) -> NamedTuple

Total correction [s] from an inserted field time stamp to the time of the event, `t_event = stamp + total`, for a
field-by-field evaluation (`evaluation = :field`, each field timed by its own stamp, as from
Lightcurves.jl `vti_timebase` / `vti_field_times`) or a frame-by-frame one (`:frame`, the stamp of the frame's first
field). Combines the inserter convention ([`vti_convention`](@ref): stamp → mid-exposure of an undelayed camera, i.e.
Dangl's mid-time `Vt`) with Dangl's camera correction ([`camera_correction`](@ref)). Returns `(total, vti_offset,
camera_correction, tolerance, vti, camera, mode, system)`.

For frame evaluation the mid-time of a frame is one field after the stamp of its first field when that stamp marks
the exposure start, so `vti_offset` becomes `(1 − marks)·field`.

Example (430P/Scotti, 2022-04-27, Zeddam: TIM-10 + WAT-120N, integration off, PAL): `+0.010 − 0.040 = −0.030` s.
"""
function video_time_correction(; vti::AbstractString, camera::AbstractString, mode::AbstractString="off",
                               system::Symbol=:pal, evaluation::Symbol=:field, stamp::Symbol=:first)
    c = vti_convention(vti; stamp=stamp, system=system)
    fd = video_field_duration(system)
    off = evaluation === :field ? c.offset : (1 - c.marks) * fd
    cc = camera_correction(camera, mode; system=system, evaluation=evaluation, source=:dangl)
    return (total=off + cc.correction, vti_offset=off, camera_correction=cc.correction, tolerance=cc.tolerance,
            vti=c.device, camera=cc.camera, mode=cc.mode, system=cc.system)
end

"""
    shift(lc::LightCurve, dt) -> LightCurve

Copy of the light curve with its reference epoch shifted by `dt` [s], e.g. to apply a camera/VTI correction from
[`video_time_correction`](@ref): `shift(lc, video_time_correction(vti="IOTA-VTI", camera="WAT-910HX").total)`.
"""
shift(lc::LightCurve, dt::Real) = LightCurve(lc.name, lc.tref + dt, lc.time, lc.flux, lc.σ, lc.optics)
