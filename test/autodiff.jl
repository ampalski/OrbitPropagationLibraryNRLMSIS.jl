using ForwardDiff

@testset "ForwardDiff AD" begin
    jd, mjd = datevec2jdate([2020.0, 2, 23, 6, 30, 0])
    lat0 = 55.0
    lon0 = 45.0
    # Avoid exact NRLMSISE-00 species mixing cutoffs ALTL = [200, 300, 160, 250, 240, 450, 320, 450]
    alt0 = 260.0

    fd_deriv(f, x, h) = (f(x + h) - f(x - h)) / (2 * h)

    @testset "Altitude derivatives (lower atm, spline, thermosphere, exosphere, boundaries)" begin
        for (alt, h) in ((20.0, 1.0e-5), (50.0, 1.0e-5), (65.0, 1.0e-5), (100.0, 1.0e-5), (260.0, 1.0e-5), (550.0, 1.0e-5))
            f = a -> getDensity(jd, lat0, lon0, a)
            ad = ForwardDiff.derivative(f, alt)
            fd = fd_deriv(f, alt, h)
            @test isapprox(ad, fd; rtol = 1.0e-6)
        end

        # Exact upper boundary (1000 km) should evaluate the model, not jump to 0
        f_alt = a -> getDensity(jd, lat0, lon0, a)
        ad_1000 = ForwardDiff.derivative(f_alt, 1000.0)
        fd_1000 = (f_alt(1000.0) - f_alt(1000.0 - 1.0e-5)) / 1.0e-5
        @test isapprox(ad_1000, fd_1000; rtol = 1.0e-5)

        # Above 1000 km cutoff returns zero with zero derivative
        @test ForwardDiff.derivative(f_alt, 1050.0) == 0.0
    end

    @testset "Latitude and longitude derivatives (including poles)" begin
        for lat in (55.0, -25.0, 0.0)
            f_lat = x -> getDensity(jd, x, lon0, alt0)
            @test isapprox(
                ForwardDiff.derivative(f_lat, lat),
                fd_deriv(f_lat, lat, 1.0e-5);
                rtol = 1.0e-6,
            )
        end

        # Exact pole boundaries must not error on Dual perturbation
        f_lat = x -> getDensity(jd, x, lon0, alt0)
        @test isfinite(ForwardDiff.derivative(f_lat, 90.0))
        @test isfinite(ForwardDiff.derivative(f_lat, -90.0))

        f_lon = x -> getDensity(jd, lat0, x, alt0)
        @test isapprox(
            ForwardDiff.derivative(f_lon, lon0),
            fd_deriv(f_lon, lon0, 1.0e-5);
            rtol = 1.0e-6,
        )
    end

    @testset "Epoch (JulianDate{Dual}) derivatives" begin
        f_jd = dt -> getDensity(
            JDate([jd.epoch[1], jd.epoch[2] + dt], jd.system),
            lat0, lon0, alt0,
        )
        @test isapprox(
            ForwardDiff.derivative(f_jd, 0.0),
            fd_deriv(f_jd, 0.0, 1.0e-6);
            rtol = 1.0e-6,
        )

        f_mjd = dt -> getDensity(
            MJDate([mjd.epoch[1], mjd.epoch[2] + dt], mjd.system),
            lat0, lon0, alt0,
        )
        @test isapprox(
            ForwardDiff.derivative(f_mjd, 0.0),
            fd_deriv(f_mjd, 0.0, 1.0e-6);
            rtol = 1.0e-6,
        )

        # Nested Dual (2nd derivative w.r.t. epoch)
        d2 = ForwardDiff.derivative(t -> ForwardDiff.derivative(f_jd, t), 0.0)
        @test isfinite(d2)
    end

    @testset "Joint gradient and Hessian w.r.t. [lat, lon, alt]" begin
        x0 = [lat0, lon0, alt0]
        f = x -> getDensity(jd, x[1], x[2], x[3])
        g_ad = ForwardDiff.gradient(f, x0)
        g_fd = [
            fd_deriv(v -> getDensity(jd, v, lon0, alt0), lat0, 1.0e-5),
            fd_deriv(v -> getDensity(jd, lat0, v, alt0), lon0, 1.0e-5),
            fd_deriv(v -> getDensity(jd, lat0, lon0, v), alt0, 1.0e-5),
        ]
        @test isapprox(g_ad, g_fd; rtol = 1.0e-6)

        H = ForwardDiff.hessian(f, x0)
        @test size(H) == (3, 3)
        @test all(isfinite, H)
        @test isapprox(H, H'; rtol = 1.0e-12)
    end

    @testset "Space-weather parameter derivatives (f107a, f107, ap)" begin
        base = getMsisInput(jd, alt0, lat0, lon0)
        f_sw = p -> begin
            input = OplMsis_Input(
                base.iyd, base.sec, base.alt, base.lat, base.long, base.stl,
                p[1], p[2], p[3], base.mass, base.switches,
            )
            output = getMsisOutput(eltype(p))
            gtd7d!(output, input)
            return output.D[6]
        end
        p0 = [base.f107a, base.f107, base.ap]
        g_ad = ForwardDiff.gradient(f_sw, p0)
        g_fd = [
            fd_deriv(v -> f_sw([v, p0[2], p0[3]]), p0[1], 1.0e-4),
            fd_deriv(v -> f_sw([p0[1], v, p0[3]]), p0[2], 1.0e-4),
            fd_deriv(v -> f_sw([p0[1], p0[2], v]), p0[3], 1.0e-4),
        ]
        @test isapprox(g_ad, g_fd; rtol = 1.0e-6)

        # Below 300 km (_glob7s active): verify ∂ρ/∂ap at 100 km
        base100 = getMsisInput(jd, 100.0, lat0, lon0)
        f_ap100 = ap -> begin
            input = OplMsis_Input(
                base100.iyd, base100.sec, base100.alt, base100.lat, base100.long,
                base100.stl, base100.f107a, base100.f107, ap, base100.mass, base100.switches,
            )
            output = getMsisOutput(typeof(ap))
            gtd7d!(output, input)
            return output.D[6]
        end
        @test isapprox(
            ForwardDiff.derivative(f_ap100, 20.0),
            fd_deriv(f_ap100, 20.0, 1.0e-4);
            rtol = 1.0e-6,
        )
    end

    @testset "SW[9] = -1 (7-element Ap history) AD" begin
        function density_ap7(x)
            switches = getMsisSwitches()
            switches.SW[9] = -1
            input = getMsisInput(jd, x[3], x[1], x[2]; switches = switches)
            output = getMsisOutput(eltype(x))
            gtd7d!(output, input)
            return output.D[6]
        end

        x0 = [lat0, lon0, alt0]
        g_ad = ForwardDiff.gradient(density_ap7, x0)
        g_fd = [
            fd_deriv(v -> density_ap7([v, lon0, alt0]), lat0, 1.0e-5),
            fd_deriv(v -> density_ap7([lat0, v, alt0]), lon0, 1.0e-5),
            fd_deriv(v -> density_ap7([lat0, lon0, v]), alt0, 1.0e-5),
        ]
        @test isapprox(g_ad, g_fd; rtol = 1.0e-6)

        # Direct gradient w.r.t. 7-element Vector Ap
        switches = getMsisSwitches()
        switches.SW[9] = -1
        base = getMsisInput(jd, alt0, lat0, lon0; switches = switches)
        f_ap7 = ap7 -> begin
            input = OplMsis_Input(
                base.iyd, base.sec, base.alt, base.lat, base.long, base.stl,
                base.f107a, base.f107, ap7, base.mass, base.switches,
            )
            output = getMsisOutput(eltype(ap7))
            gtd7d!(output, input)
            return output.D[6]
        end
        ap0 = collect(base.ap)
        g_ap_ad = ForwardDiff.gradient(f_ap7, ap0)
        g_ap_fd = [
            fd_deriv(
                v -> begin
                    a = copy(ap0)
                    a[i] = v
                    f_ap7(a)
                end,
                ap0[i],
                1.0e-4,
            ) for i in 1:7
        ]
        @test isapprox(g_ap_ad, g_ap_fd; rtol = 1.0e-6)
    end

    @testset "SW[9] = 0 AD" begin
        f_sw9_0 = a -> begin
            sw = getMsisSwitches()
            sw.SW[9] = 0
            inp = getMsisInput(jd, a, lat0, lon0; switches = sw)
            out = getMsisOutput(typeof(a))
            gtd7d!(out, inp)
            return out.D[6]
        end
        @test isapprox(
            ForwardDiff.derivative(f_sw9_0, alt0),
            fd_deriv(f_sw9_0, alt0, 1.0e-5);
            rtol = 1.0e-6,
        )
    end

    @testset "Temperature-only (mass = 0) AD" begin
        f_temp = a -> begin
            inp = getMsisInput(jd, a, lat0, lon0; mass = 0)
            out = getMsisOutput(typeof(a))
            gtd7!(out, inp)
            return out.T[2]
        end
        for alt in (50.0, 100.0, 260.0)
            @test isapprox(
                ForwardDiff.derivative(f_temp, alt),
                fd_deriv(f_temp, alt, 1.0e-5);
                rtol = 1.0e-6,
            )
        end
    end

    @testset "Workspace API with ForwardDiff" begin
        ws_f64 = getMsisWorkspace(Float64)
        # Passing a Float64 workspace into a Dual getDensity call promotes cleanly
        f_ws = a -> getDensity(jd, lat0, lon0, a, ws_f64)
        @test isapprox(
            ForwardDiff.derivative(f_ws, alt0),
            ForwardDiff.derivative(a -> getDensity(jd, lat0, lon0, a), alt0);
            rtol = 1.0e-12,
        )

        # Typed Dual workspace directly with gtd7d!
        f_ws_typed = a -> begin
            ws_d = getMsisWorkspace(typeof(a))
            inp = getMsisInput(jd, a, lat0, lon0)
            gtd7d!(ws_d.output, inp, ws_d)
            return ws_d.output.D[6]
        end
        @test isapprox(
            ForwardDiff.derivative(f_ws_typed, alt0),
            ForwardDiff.derivative(a -> getDensity(jd, lat0, lon0, a), alt0);
            rtol = 1.0e-12,
        )
    end
end
