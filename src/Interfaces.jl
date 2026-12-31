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

function getMsisOutput(::Type{T} = Float64) where {T<:Real}
    return OplMsis_Output{T}(MVector{9, T}(undef), MVector{2, T}(undef))
end

"""
    density = getDensity(jd, lat, lon, alt)

Determine the total atmospheric density at a given epoch and location.

Follows the NRLMSISE-00 Model, specifically running `GTD7D` to determine total 
density with anomalous oxygen.

# Inputs
- `jd::JulianDate`: Epoch, in OPLSOFA's JulianDate format.
- `lat::Real`: Geodetic latitude, in degrees
- `lon::Real`: Longitude, in degrees
- `alt::Real`: Altitude, in km

# Output
- `ρ`: Total, local atmospheric density, in kg/m^3
"""
function getDensity(jd::JulianDate, lat::Real, lon::Real, alt::Real)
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

    switches = getMsisSwitches()
    # switches.SW[9] = -1

    input = getMsisInput(jd, alt, lat, lon, switches = switches)
    #
    # input.f107 = 72.2
    # input.f107a = 71.1
    # input.ap = 4.2
    #
    output = getMsisOutput(T)

    gtd7d!(output, input)

    return output.D[6]
end
