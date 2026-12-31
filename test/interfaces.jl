@testset "JDate and MJDate parity" begin
    jd, mjd = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    lat = 55.0
    lon = 45.0
    alt = 300.0

    @test getF107(jd) == getF107(mjd)
    @test getF107a(jd) == getF107a(mjd)
    @test getApAvg(jd) == getApAvg(mjd)
    @test getAp(jd) == getAp(mjd)
    @test getApInput(jd) == getApInput(mjd)

    in_jd = getMsisInput(jd, alt, lat, lon)
    in_mjd = getMsisInput(mjd, alt, lat, lon)
    @test in_jd.iyd == in_mjd.iyd
    @test in_jd.sec ≈ in_mjd.sec atol = 1.0e-7
    @test in_jd.stl ≈ in_mjd.stl atol = 1.0e-10
    @test in_jd.f107 == in_mjd.f107
    @test in_jd.f107a == in_mjd.f107a
    @test in_jd.ap == in_mjd.ap

    @test getDensity(jd, lat, lon, alt) ≈ getDensity(mjd, lat, lon, alt) rtol = 1.0e-12
end

@testset "Return-type stability" begin
    jd, mjd = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    for epoch in (jd, mjd)
        @test (@inferred getF107(epoch)) isa Float64
        @test (@inferred getF107a(epoch)) isa Float64
        @test (@inferred getApAvg(epoch)) isa Float64
        @test (@inferred getAp(epoch)) isa Float64
        @test (@inferred getApInput(epoch)) isa AbstractVector{Float64}
        @test (@inferred getDensity(epoch, 55.0, 45.0, 300.0)) isa Float64
    end
end

@testset "Space weather clamping past MAX_SW" begin
    jd_future, _ = datevec2jdate([2040.0, 6, 15, 12, 0, 0])
    @test (@inferred getF107(jd_future)) > 0.0
    @test (@inferred getF107a(jd_future)) > 0.0
    @test (@inferred getApAvg(jd_future)) >= 0.0
    @test (@inferred getAp(jd_future)) >= 0.0
    ap_vec = @inferred getApInput(jd_future)
    @test length(ap_vec) == 7
    @test all(>=(0.0), ap_vec)
end

@testset "Lower atmosphere (<= 72.5 km)" begin
    jd, _ = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    lat, lon = 55.0, 45.0

    alts = (0.0, 10.0, 20.0, 32.5, 50.0, 62.5, 65.0, 72.5)
    rhos = [getDensity(jd, lat, lon, a) for a in alts]
    @test all(isfinite, rhos)
    @test all(>(0.0), rhos)
    # Monotonically decreasing with altitude and realistic sea-level density
    @test issorted(rhos; rev = true)
    @test 1.0 < rhos[1] < 1.5

    # Continuity across the 72.5 km mesosphere boundary
    rho_below = getDensity(jd, lat, lon, 72.499)
    rho_at = getDensity(jd, lat, lon, 72.5)
    rho_above = getDensity(jd, lat, lon, 72.501)
    @test isapprox(rho_below, rho_at; rtol = 1.0e-3)
    @test isapprox(rho_at, rho_above; rtol = 5.0e-3)

    # Temperature output populated for both mass = 48 and mass = 0
    for m in (48, 0)
        inp = getMsisInput(jd, 50.0, lat, lon; mass = m)
        out = getMsisOutput()
        gtd7!(out, inp)
        @test isfinite(out.T[2]) && 200.0 < out.T[2] < 320.0
    end
end

@testset "SW[9] = 0 (geomagnetic main term off)" begin
    jd, _ = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    sw = getMsisSwitches()
    sw.SW[9] = 0

    inp = getMsisInput(jd, 260.0, 55.0, 45.0; switches = sw)
    out = getMsisOutput()
    gtd7d!(out, inp)
    @test isfinite(out.D[6]) && out.D[6] > 0.0

    # Also verify with a 7-element Ap vector and SW[9] = 0
    inp_vec = OplMsis_Input(
        inp.iyd, inp.sec, inp.alt, inp.lat, inp.long, inp.stl,
        inp.f107a, inp.f107, getApInput(jd), inp.mass, sw,
    )
    out_vec = getMsisOutput()
    gtd7d!(out_vec, inp_vec)
    @test isfinite(out_vec.D[6]) && out_vec.D[6] > 0.0
end

@testset "Lower-thermosphere geomagnetic term (_glob7s, alt < 300 km)" begin
    jd, _ = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    # At 100 km (< 123.4 km), Tinf is fixed so Ap dependence enters via TLB and _glob7s (TN1)
    base = getMsisInput(jd, 100.0, 55.0, 45.0)
    inp_quiet = OplMsis_Input(
        base.iyd, base.sec, base.alt, base.lat, base.long, base.stl,
        base.f107a, base.f107, 4.0, base.mass, base.switches,
    )
    inp_storm = OplMsis_Input(
        base.iyd, base.sec, base.alt, base.lat, base.long, base.stl,
        base.f107a, base.f107, 100.0, base.mass, base.switches,
    )
    out_quiet = getMsisOutput()
    out_storm = getMsisOutput()
    gtd7d!(out_quiet, inp_quiet)
    gtd7d!(out_storm, inp_storm)
    @test out_quiet.T[2] != out_storm.T[2]
    @test out_quiet.D[6] != out_storm.D[6]
end

@testset "Temperature-only mode (mass = 0) above 72.5 km" begin
    jd, _ = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    lat, lon = 55.0, 45.0
    for alt in (100.0, 260.0)
        out_all = getMsisOutput()
        out_temp = getMsisOutput()
        gtd7!(out_all, getMsisInput(jd, alt, lat, lon; mass = 48))
        gtd7!(out_temp, getMsisInput(jd, alt, lat, lon; mass = 0))
        @test out_temp.T[1] ≈ out_all.T[1] rtol = 1.0e-12
        @test out_temp.T[2] ≈ out_all.T[2] rtol = 1.0e-12
        @test all(==(0.0), out_temp.D)
    end
end

@testset "No mutation of global constant parameter tables" begin
    jd, _ = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    pt_orig = copy(OrbitPropagationLibraryNRLMSIS.PT)
    pd_orig = copy(OrbitPropagationLibraryNRLMSIS.PD)
    ps_orig = copy(OrbitPropagationLibraryNRLMSIS.PS)
    ptl_orig = copy(OrbitPropagationLibraryNRLMSIS.PTL)
    pma_orig = copy(OrbitPropagationLibraryNRLMSIS.PMA)

    sw = getMsisSwitches()
    sw.SW[9] = -1
    for alt in (50.0, 150.0, 260.0)
        out = getMsisOutput()
        gtd7d!(out, getMsisInput(jd, alt, 55.0, 45.0; switches = sw))
    end

    @test OrbitPropagationLibraryNRLMSIS.PT == pt_orig
    @test OrbitPropagationLibraryNRLMSIS.PD == pd_orig
    @test OrbitPropagationLibraryNRLMSIS.PS == ps_orig
    @test OrbitPropagationLibraryNRLMSIS.PTL == ptl_orig
    @test OrbitPropagationLibraryNRLMSIS.PMA == pma_orig

    # Verify _globe7! and _glob7s do not mutate caller-supplied parameter vectors even on edge entries
    inp = getMsisInput(jd, 260.0, 55.0, 45.0; switches = sw)
    lpoly = getMsisWorkspace().lpoly
    OrbitPropagationLibraryNRLMSIS._setLpoly!(lpoly, inp)

    p_edge = copy(OrbitPropagationLibraryNRLMSIS.PT)
    p_edge[25] = 0.0
    @test isfinite(OrbitPropagationLibraryNRLMSIS._globe7!(inp, p_edge, lpoly))
    @test p_edge[25] == 0.0

    ps_edge = copy(OrbitPropagationLibraryNRLMSIS.PTL[:, 1])
    ps_edge[100] = 0.0
    @test isfinite(OrbitPropagationLibraryNRLMSIS._glob7s(ps_edge, inp, lpoly))
    @test ps_edge[100] == 0.0
end

@testset "Workspace reuse and zero-allocation hot paths" begin
    jd, _ = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    ws = getMsisWorkspace()
    out = getMsisOutput()

    # Exact parity between fresh workspace and reused workspace across regimes
    for (lat, lon, alt) in ((55.0, 45.0, 50.0), (55.0, 45.0, 100.0), (-25.0, 120.0, 260.0), (10.0, -70.0, 550.0))
        @test getDensity(jd, lat, lon, alt, ws) == getDensity(jd, lat, lon, alt)
        inp = getMsisInput(jd, alt, lat, lon)
        out_fresh = getMsisOutput()
        gtd7d!(out_fresh, inp)
        gtd7d!(out, inp, ws)
        @test out.D == out_fresh.D
        @test out.T == out_fresh.T
    end

    # Zero heap allocations on preallocated hot paths
    function _check_zero_alloc(jd, ws, out)
        sw_m1 = getMsisSwitches()
        sw_m1.SW[9] = -1
        inp50 = getMsisInput(jd, 50.0, 55.0, 45.0)
        inp100 = getMsisInput(jd, 100.0, 55.0, 45.0)
        inp260 = getMsisInput(jd, 260.0, 55.0, 45.0)
        inp260_m1 = getMsisInput(jd, 260.0, 55.0, 45.0; switches = sw_m1)
        inp550 = getMsisInput(jd, 550.0, 55.0, 45.0)

        # Warmup
        getF107(jd); getF107a(jd); getApAvg(jd); getAp(jd); getApInput(jd)
        gtd7d!(out, inp50, ws)
        gtd7d!(out, inp100, ws)
        gtd7d!(out, inp260, ws)
        gtd7d!(out, inp260_m1, ws)
        gtd7d!(out, inp550, ws)

        return (
            f107 = @allocated(getF107(jd)),
            f107a = @allocated(getF107a(jd)),
            ap_avg = @allocated(getApAvg(jd)),
            ap = @allocated(getAp(jd)),
            ap_in = @allocated(getApInput(jd)),
            gtd50 = @allocated(gtd7d!(out, inp50, ws)),
            gtd100 = @allocated(gtd7d!(out, inp100, ws)),
            gtd260 = @allocated(gtd7d!(out, inp260, ws)),
            gtd260_m1 = @allocated(gtd7d!(out, inp260_m1, ws)),
            gtd550 = @allocated(gtd7d!(out, inp550, ws)),
        )
    end

    allocs = _check_zero_alloc(jd, ws, out)
    @test allocs.f107 == 0
    @test allocs.f107a == 0
    @test allocs.ap_avg == 0
    @test allocs.ap == 0
    @test allocs.ap_in == 0
    @test allocs.gtd50 == 0
    @test allocs.gtd100 == 0
    @test allocs.gtd260 == 0
    @test allocs.gtd260_m1 == 0
    @test allocs.gtd550 == 0
end
