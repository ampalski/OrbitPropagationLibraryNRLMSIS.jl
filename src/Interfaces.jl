#=
OUTPUT VARIABLES:
   D(1) - HE NUMBER DENSITY(CM-3)
   D(2) - O NUMBER DENSITY(CM-3)
   D(3) - N2 NUMBER DENSITY(CM-3)
   D(4) - O2 NUMBER DENSITY(CM-3)
   D(5) - AR NUMBER DENSITY(CM-3)                       
   D(6) - TOTAL MASS DENSITY(GM/CM3) [includes anomalous oxygen]
   D(7) - H NUMBER DENSITY(CM-3)
   D(8) - N NUMBER DENSITY(CM-3)
   D(9) - Anomalous oxygen NUMBER DENSITY(CM-3)
   T(1) - EXOSPHERIC TEMPERATURE
   T(2) - TEMPERATURE AT ALT
=#
mutable struct OplMsis_Output{T<:Real}
    D::MVector{9, T}
    T::MVector{2, T}
end

"""
    output = getMsisOutput(T = Float64)

Allocate an `OplMsis_Output{T}` buffer for `gtd7!` and `gtd7d!`.
"""
function getMsisOutput(::Type{T} = Float64) where {T<:Real}
    return OplMsis_Output{T}(MVector{9, T}(undef), MVector{2, T}(undef))
end

"""
    OplMsis_Workspace{T<:Real}

Reusable, thread-local workspace holding internal NRLMSISE-00 scratch buffers.
Construct with [`getMsisWorkspace`](@ref) and pass to `gtd7!`, `gtd7d!`, or
`getDensity` to avoid per-call heap allocations in tight propagation loops.
"""
struct OplMsis_Workspace{T<:Real}
    gts3c::GTS3C{T}
    meso7::MESO7{T}
    dmix::DMIX{T}
    lpoly::LPOLY{T}
    parmb::PARMB{T}
    ds::MVector{9, T}
    ts::MVector{2, T}
    xs::MVector{10, T}
    ys::MVector{10, T}
    y2::MVector{10, T}
    u::MVector{10, T}
    output::OplMsis_Output{T}
end

"""
    ws = getMsisWorkspace(T = Float64)

Allocate a reusable [`OplMsis_Workspace{T}`](@ref) for zero-allocation calls
to `gtd7!`, `gtd7d!`, and `getDensity`.
"""
function getMsisWorkspace(::Type{T} = Float64) where {T<:Real}
    zT = zero(T)
    gts3c = GTS3C{T}(
        zT, zT, zT, zT, zT, zT, zT, zT, zT, zT,
        zT, zT, zT, zT, zT, zT, zT,
    )
    meso7 = MESO7{T}(
        zeros(MVector{5, T}), zeros(MVector{4, T}),
        zeros(MVector{5, T}), zeros(MVector{2, T}),
        zeros(MVector{2, T}), zeros(MVector{2, T}),
    )
    dmix = DMIX{T}(zT, zT, zT, zT, zT, zT, zT)
    lpoly = LPOLY{T}(
        zeros(MMatrix{9, 4, T}),
        zT, zT, zT, zT, zT, zT, zT, zT,
        zT, zT, zT, zT, zT,
        zeros(MVector{4, T}), zT,
    )
    parmb = PARMB{T}(zT, zT)
    return OplMsis_Workspace{T}(
        gts3c, meso7, dmix, lpoly, parmb,
        zeros(MVector{9, T}), zeros(MVector{2, T}),
        zeros(MVector{10, T}), zeros(MVector{10, T}),
        zeros(MVector{10, T}), zeros(MVector{10, T}),
        getMsisOutput(T),
    )
end

"""
    density = getDensity(jd, lat, lon, alt)
    density = getDensity(jd, lat, lon, alt, ws)

Determine the total atmospheric density at a given epoch and location.

Follows the NRLMSISE-00 Model, specifically running `GTD7D` to determine total
density with anomalous oxygen. Optionally accepts a preallocated
[`OplMsis_Workspace`](@ref) `ws` to avoid heap allocations in tight loops.

# Inputs
- `jd::JulianDate`: Epoch, in OPLSOFA's JulianDate format.
- `lat::Real`: Geodetic latitude, in degrees
- `lon::Real`: Longitude, in degrees
- `alt::Real`: Altitude, in km
- `ws::OplMsis_Workspace`: Optional reusable workspace from `getMsisWorkspace`

# Output
- `ρ`: Total, local atmospheric density, in kg/m^3
"""
function getDensity(jd::JulianDate, lat::Real, lon::Real, alt::Real)
    T = promote_type(Float64, eltype(jd), typeof(lat), typeof(lon), typeof(alt))
    return getDensity(jd, lat, lon, alt, getMsisWorkspace(T))
end

function getDensity(
        jd::JulianDate,
        lat::Real,
        lon::Real,
        alt::Real,
        ws::OplMsis_Workspace{TW},
    ) where {TW<:Real}
    if ceil(lat) > 90 || floor(lat) < -90
        error("Invalid latitude value, must be between -90 and 90 degrees")
    end
    lon = lon - 360.0 * round(lon / 360, RoundNearest)
    if floor(alt) < 0
        error("Positive altitudes are required")
    end
    T = promote_type(Float64, eltype(jd), typeof(lat), typeof(lon), typeof(alt))
    if ceil(alt) > 1000
        # TODO: determine if there's a better cutoff
        return zero(T)
    end

    ws_use = T === TW ? ws : getMsisWorkspace(T)
    input = getMsisInput(jd, alt, lat, lon; switches = _DEFAULT_SWITCHES)
    gtd7d!(ws_use.output, input, ws_use)

    return ws_use.output.D[6]
end
