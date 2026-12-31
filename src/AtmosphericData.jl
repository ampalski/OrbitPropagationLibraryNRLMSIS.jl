function getF107(jd::JulianDate)
    mjd = _get_base_mjd(jd)
    if mjd < MIN_SW
        error("Invalid date, no data prior to 1957")
    end
    if mjd in SW_KEYS
        return SW[mjd].f107
    end
    #TODO implement predictive data
    if mjd > MAX_SW
        return SW[MAX_SW].f107
    end
    return 0.0
end

function getF107a(jd::JulianDate)
    mjd = _get_base_mjd(jd)
    if mjd < MIN_SW
        error("Invalid date, no data prior to 1957")
    end
    if mjd in SW_KEYS
        return SW[mjd].f107a
    end
    #TODO implement predictive data
    if mjd > MAX_SW
        return SW[MAX_SW].f107a
    end
    return 0.0
end

function getApAvg(jd::JulianDate)
    mjd = _get_base_mjd(jd)
    if mjd < MIN_SW
        error("Invalid date, no data prior to 1957")
    end
    if mjd in SW_KEYS
        return SW[mjd].ap_avg
    end
    #TODO implement predictive data
    if mjd > MAX_SW
        return SW[MAX_SW].ap_avg
    end
    return 0.0
end
# getAp

function getAp(jd::JulianDate)
    usejd = sum(_to_mjdate(jd).epoch)

    basemjd = floor(Int, usejd)
    frac = usejd - basemjd
    rfrac = floor(Int, frac * 8) + 1

    if basemjd < MIN_SW
        error("Invalid date, no data prior to 1957")
    end
    if basemjd in SW_KEYS
        return SW[basemjd].ap[rfrac]
    end
    #TODO implement predictive data
    if basemjd > MAX_SW
        return SW[MAX_SW].ap[rfrac]
    end
    return 0.0
end
# getApInput

function getApInput(jd::JulianDate)
    #=
    From the original Fortran, returns:
    C           - ARRAY CONTAINING:
    C             (1) DAILY AP
    C             (2) 3 HR AP INDEX FOR CURRENT TIME
    C             (3) 3 HR AP INDEX FOR 3 HRS BEFORE CURRENT TIME
    C             (4) 3 HR AP INDEX FOR 6 HRS BEFORE CURRENT TIME
    C             (5) 3 HR AP INDEX FOR 9 HRS BEFORE CURRENT TIME
    C             (6) AVERAGE OF EIGHT 3 HR AP INDICIES FROM 12 TO 33 HRS PRIOR
    C                    TO CURRENT TIME
    C             (7) AVERAGE OF EIGHT 3 HR AP INDICIES FROM 36 TO 57 HRS PRIOR
    C                    TO CURRENT TIME
    =#

    usejd = sum(_to_mjdate(jd).epoch)

    basemjd = floor(Int, usejd)
    frac = usejd - basemjd

    if basemjd < MIN_SW + 3
        error("Invalid date, no data prior to 1957")
    end
    #TODO implement predictive data
    if basemjd > MAX_SW
        basemjd = MAX_SW
    end

    rfrac = floor(Int, frac * 8) + 1
    rfrac += 24

    ap0 = SW[basemjd].ap
    ap1 = SW[basemjd - 1].ap
    ap2 = SW[basemjd - 2].ap
    ap3 = SW[basemjd - 3].ap

    @inline function _ap_at(idx::Int)
        if idx > 24
            return ap0[idx - 24]
        elseif idx > 16
            return ap1[idx - 16]
        elseif idx > 8
            return ap2[idx - 8]
        else
            return ap3[idx]
        end
    end

    avg12_33 = (
        _ap_at(rfrac - 4) + _ap_at(rfrac - 5) + _ap_at(rfrac - 6) + _ap_at(rfrac - 7) +
            _ap_at(rfrac - 8) + _ap_at(rfrac - 9) + _ap_at(rfrac - 10) + _ap_at(rfrac - 11)
    ) / 8.0
    avg36_57 = (
        _ap_at(rfrac - 12) + _ap_at(rfrac - 13) + _ap_at(rfrac - 14) + _ap_at(rfrac - 15) +
            _ap_at(rfrac - 16) + _ap_at(rfrac - 17) + _ap_at(rfrac - 18) + _ap_at(rfrac - 19)
    ) / 8.0

    apVec = @SVector [
        SW[basemjd].ap_avg,
        _ap_at(rfrac),
        _ap_at(rfrac - 1),
        _ap_at(rfrac - 2),
        _ap_at(rfrac - 3),
        avg12_33,
        avg36_57,
    ]

    return apVec
end
