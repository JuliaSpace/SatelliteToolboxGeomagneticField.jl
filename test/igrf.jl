## Description #############################################################################
#
# Tests related to the IGRF model.
#
############################################################################################

# Load test files.
#
# The test values were created using the original `igrf14syn` function. The source code of
# the program that generated those files can be seen at:
#
#   https://github.com/JuliaSpace/IGRF_Test

const igrf14_geocentric_test = readdlm("./IGRF14_test_geocentric.txt")
const igrf14_geodetic_test   = readdlm("./IGRF14_test_geodetic.txt")

# == File: ./src/igrf/igrf.jl ==============================================================

# -- Function: igrf ------------------------------------------------------------------------

@testset "Function: igrf" begin
    # Testing the geocentric part of the algorithm.
    for i in 1:size(igrf14_geocentric_test, 1)
        date  = igrf14_geocentric_test[i, 1]
        r     = igrf14_geocentric_test[i, 2]
        colat = igrf14_geocentric_test[i, 3]
        elong = igrf14_geocentric_test[i, 4]
        xt    = igrf14_geocentric_test[i, 5]
        yt    = igrf14_geocentric_test[i, 6]
        zt    = igrf14_geocentric_test[i, 7]
        ft    = igrf14_geocentric_test[i, 8]

        # Call IGRF with the same inputs as those in the test.
        if elong > 180
            elong = elong - 360
        end

        if date <= 2030
            Ba = igrf(date, 1000r, deg2rad(90 - colat), deg2rad(elong))
        else
            Ba = @test_logs (
                :warn,
                "The magnetic field computed with this IGRF version may be of reduced accuracy for years greater than 2030.",
            ) igrf(date, 1000r, deg2rad(90 - colat), deg2rad(elong))
        end

        x, y, z = Ba[:]
        f       = norm(Ba)

        # Test the values.
        @test x ≈ xt atol = 3e-1
        @test y ≈ yt atol = 3e-1
        @test z ≈ zt atol = 3e-1
        @test f ≈ ft atol = 3e-1
    end

    # Testing the geodetic part of the algorithm.
    for i in 1:size(igrf14_geodetic_test, 1)
        date  = igrf14_geodetic_test[i, 1]
        h     = igrf14_geodetic_test[i, 2]
        colat = igrf14_geodetic_test[i, 3]
        elong = igrf14_geodetic_test[i, 4]
        xt    = igrf14_geodetic_test[i, 5]
        yt    = igrf14_geodetic_test[i, 6]
        zt    = igrf14_geodetic_test[i, 7]
        ft    = igrf14_geodetic_test[i, 8]

        # Call IGRF with the same inputs as those in the test.
        if elong > 180
            elong = elong - 360
        end

        if date <= 2030
            Ba = igrf(date, 1000h, deg2rad(90 - colat), deg2rad(elong), Val(:geodetic))
        else
            Ba = @test_logs (
                :warn,
                "The magnetic field computed with this IGRF version may be of reduced accuracy for years greater than 2030.",
            ) igrf(date, 1000h, deg2rad(90 - colat), deg2rad(elong), Val(:geodetic))
        end

        x, y, z = Ba[:]
        f       = norm(Ba)

        # Test the values.
        @test x ≈ xt atol = 3e-1
        @test y ≈ yt atol = 3e-1
        @test z ≈ zt atol = 3e-1
        @test f ≈ ft atol = 3e-1
    end

    # == Reduced Degree ====================================================================

    # -- Geocentric ------------------------------------------------------------------------

    # If `max_degree` is equal to or lower than 0, the results must be the same as if
    # `max_degree` is 1.
    Bref = igrf(2020.4452, 6515e3, 0.45, -1.34; max_degree = 1)
    B1   = igrf(2020.4452, 6515e3, 0.45, -1.34; max_degree = 0)
    B2   = igrf(2020.4452, 6515e3, 0.45, -1.34; max_degree = -1)

    @test Bref == B1
    @test Bref == B2

    # If `max_degree` is higher than the number of available coefficients, it must be
    # clamped.
    Bref = igrf(2020.4452, 6515e3, 0.45, -1.34)
    B1   = igrf(2020.4452, 6515e3, 0.45, -1.34; max_degree = 13)
    B2   = igrf(2020.4452, 6515e3, 0.45, -1.34; max_degree = 22)

    @test Bref == B1
    @test Bref == B2

    # The difference between the field computed using 13 or 12 coefficients must be small.
    B1 = igrf(2020.4452, 6515e3, 0.45, -1.34)
    B2 = igrf(2020.4452, 6515e3, 0.45, -1.34; max_degree = 12)

    @test acosd(dot(B1 / norm(B1), B2 / norm(B2))) < 0.01

    # -- Geodetic --------------------------------------------------------------------------

    # If `max_degree` is equal or lower than 0, the results must be the same as if
    # `max_degree` is 1.
    Bref = igrf(2020.4452, 752e3, 0.45, -1.34, Val(:geodetic); max_degree = 1)
    B1   = igrf(2020.4452, 752e3, 0.45, -1.34, Val(:geodetic); max_degree = 0)
    B2   = igrf(2020.4452, 752e3, 0.45, -1.34, Val(:geodetic); max_degree = -1)

    @test Bref == B1
    @test Bref == B2

    # If `max_degree` is higher than the number of available coefficients, it must be
    # clamped.
    Bref = igrf(2020.4452, 752e3, 0.45, -1.34, Val(:geodetic))
    B1   = igrf(2020.4452, 752e3, 0.45, -1.34, Val(:geodetic); max_degree = 13)
    B2   = igrf(2020.4452, 752e3, 0.45, -1.34, Val(:geodetic); max_degree = 22)

    @test Bref == B1
    @test Bref == B2

    # The difference between the field computed using 13 or 12 coefficients must be small.
    B1 = igrf(2020.4452, 752e3, 0.45, -1.34, Val(:geodetic))
    B2 = igrf(2020.4452, 752e3, 0.45, -1.34, Val(:geodetic); max_degree = 12)

    @test acosd(dot(B1 / norm(B1), B2 / norm(B2))) < 0.01

    # == Float32 ===========================================================================

    Bf32 = igrf(2020.4452, 6515.0f3, 0.45f0, -1.34f0)
    @test eltype(Bf32) === Float32

    Bf32 = igrf(2020.4452, 6515.0f3, 0, -1)
    @test eltype(Bf32) === Float32

    Bf32 = igrf(2020.4452, 752.0f3, 0.45f0, -1.34f0, Val(:geodetic))
    @test eltype(Bf32) === Float32

    Bf32 = igrf(2020.4452, 752.0f3, 0, -1, Val(:geodetic))
    @test eltype(Bf32) === Float32
end

@testset "Function: igrf [Issues]" begin
    # Calculation close to the geographic pole.
    B = igrf(2019, 7150e3, π / 2 - 1e-15, 0.55)
    @test B[1] ≈ 908.1899663358307
    @test B[2] ≈ 173.01468080386584
    @test B[3] ≈ 41139.84620809845

    B = igrf(2019, 7150e3, π / 2, 0.55)
    @test B[1] ≈ 908.1899663358307
    @test B[2] ≈ 173.01468080386584
    @test B[3] ≈ 41139.84620809845

    # Calculation close to the geographic south pole.
    B = igrf(2019, 7150e3, -π / 2 + 1e-15, 0.55)
    @test B[1] ≈ 4128.0809123518175
    @test B[2] ≈ -9489.711888461976
    @test B[3] ≈ -36733.71036914592

    B = igrf(2019, 7150e3, -π / 2, 0.55)
    @test B[1] ≈ 4128.0809123518175
    @test B[2] ≈ -9489.711888461976
    @test B[3] ≈ -36733.71036914592

    # The geodetic and degree-based methods must also be continuous at both poles.
    for R in (Val(:geocentric), Val(:geodetic)), λ in (-90, +90)
        Bp = igrfd(2019, 7150e3, λ, 31.5, R)
        Bn = igrfd(2019, 7150e3, λ - sign(λ) * 1e-13, 31.5, R)
        @test Bp ≈ Bn
    end
end

@testset "Ignored Keywords" begin
    P = zeros(1, 1)

    for f in (igrf, igrfd), R in (Val(:geocentric), Val(:geodetic))
        @test f(2020, 7000e3, 0.5, 0.5, R; P = P, dP = P) == f(2020, 7000e3, 0.5, 0.5, R)
    end
end

@testset "Function: igrf [Warnings]" begin
    msg = "The magnetic field computed with this IGRF version may be of reduced accuracy for years greater than 2030."

    for R in (Val(:geocentric), Val(:geodetic))
        # The warning must be printed by default for dates after the reliable year.
        @test_logs (:warn, msg) igrf(2031, 7000e3, 0.5, 0.5, R)
        @test_logs (:warn, msg) igrf(2031, 7000e3, 0.5, 0.5, R; show_warnings = Val(true))
        @test_logs (:warn, msg) igrfd(2031, 7000e3, 30, 30, R)

        # The warning must be suppressed with `Val(false)`.
        @test_nowarn igrf(2031, 7000e3, 0.5, 0.5, R; show_warnings = Val(false))
        @test_nowarn igrfd(2031, 7000e3, 30, 30, R; show_warnings = Val(false))

        # No warning must be printed for dates up to the reliable year.
        @test_nowarn igrf(2030, 7000e3, 0.5, 0.5, R)
        @test_nowarn igrfd(2030, 7000e3, 30, 30, R)
    end
end

@testset "Function: igrf [ERRORS]" begin
    R0 = 6378.137e3

    @test_nowarn igrf(2020, 140e3, π / 4, π / 2, Val(:geodetic))

    @test_nowarn igrf(2020, R0 + 140e3, π / 4, π / 2, Val(:geocentric))

    @test_throws ArgumentError igrf(1899.9, R0 + 140e3, π / 4, π / 2, Val(:geocentric))
    @test_throws ArgumentError igrf(2035.1, R0 + 140e3, π / 4, π / 2, Val(:geocentric))

    @test_throws ArgumentError igrf(
        2020, R0 + 140e3, -π / 2 - 0.01, π / 2, Val(:geocentric)
    )
    @test_throws ArgumentError igrf(
        2020, R0 + 140e3, +π / 2 + 0.01, π / 2, Val(:geocentric)
    )
    @test_throws ArgumentError igrf(2020, R0 + 140e3, π / 4, -π - 0.01, Val(:geocentric))
    @test_throws ArgumentError igrf(2020, R0 + 140e3, π / 4, +π + 0.01, Val(:geocentric))

    @test_throws ArgumentError igrf(2020, 140e3, -π / 2 - 0.01, π / 2, Val(:geodetic))
    @test_throws ArgumentError igrf(2020, 140e3, +π / 2 + 0.01, π / 2, Val(:geodetic))
    @test_throws ArgumentError igrf(2020, 140e3, π / 4, -π - 0.01, Val(:geodetic))
    @test_throws ArgumentError igrf(2020, 140e3, π / 4, +π + 0.01, Val(:geodetic))
end

# -- Function: igrfd -----------------------------------------------------------------------

@testset "Function: igrfd" begin
    # Testing the geocentric part of the algorithm.
    for i in 1:size(igrf14_geocentric_test, 1)
        date  = igrf14_geocentric_test[i, 1]
        r     = igrf14_geocentric_test[i, 2]
        colat = igrf14_geocentric_test[i, 3]
        elong = igrf14_geocentric_test[i, 4]
        xt    = igrf14_geocentric_test[i, 5]
        yt    = igrf14_geocentric_test[i, 6]
        zt    = igrf14_geocentric_test[i, 7]
        ft    = igrf14_geocentric_test[i, 8]

        # Call IGRF with the same inputs as those in the test.
        if elong > 180
            elong = elong - 360
        end

        if date <= 2030
            Ba = igrfd(date, 1000r, 90 - colat, elong)
        else
            Ba = @test_logs (
                :warn,
                "The magnetic field computed with this IGRF version may be of reduced accuracy for years greater than 2030.",
            ) igrfd(date, 1000r, 90 - colat, elong)
        end

        x, y, z = Ba[:]
        f       = norm(Ba)

        # Test the values.
        @test x ≈ xt atol = 3e-1
        @test y ≈ yt atol = 3e-1
        @test z ≈ zt atol = 3e-1
        @test f ≈ ft atol = 3e-1
    end

    # Testing the geodetic part of the algorithm.
    for i in 1:size(igrf14_geodetic_test, 1)
        date  = igrf14_geodetic_test[i, 1]
        h     = igrf14_geodetic_test[i, 2]
        colat = igrf14_geodetic_test[i, 3]
        elong = igrf14_geodetic_test[i, 4]
        xt    = igrf14_geodetic_test[i, 5]
        yt    = igrf14_geodetic_test[i, 6]
        zt    = igrf14_geodetic_test[i, 7]
        ft    = igrf14_geodetic_test[i, 8]

        # Call IGRF with the same inputs as those in the test.
        if elong > 180
            elong = elong - 360
        end

        if date <= 2030
            Ba = igrfd(date, 1000h, 90 - colat, elong, Val(:geodetic))
        else
            Ba = @test_logs (
                :warn,
                "The magnetic field computed with this IGRF version may be of reduced accuracy for years greater than 2030.",
            ) igrfd(date, 1000h, 90 - colat, elong, Val(:geodetic))
        end

        x, y, z = Ba[:]
        f       = norm(Ba)

        # Test the values.
        @test x ≈ xt atol = 3e-1
        @test y ≈ yt atol = 3e-1
        @test z ≈ zt atol = 3e-1
        @test f ≈ ft atol = 3e-1
    end

    # == Reduced Degree ====================================================================

    # -- Geocentric ------------------------------------------------------------------------

    # If `max_degree` is equal to or lower than 0, the results must be the same as if
    # `max_degree` is 1.
    Bref = igrfd(2020.4452, 6515e3, -19, 106; max_degree = 1)
    B1   = igrfd(2020.4452, 6515e3, -19, 106; max_degree = 0)
    B2   = igrfd(2020.4452, 6515e3, -19, 106; max_degree = -1)

    @test Bref == B1
    @test Bref == B2

    # If `max_degree` is higher than the number of available coefficients, it must be
    # clamped.
    Bref = igrfd(2020.4452, 6515e3, -19, 106)
    B1   = igrfd(2020.4452, 6515e3, -19, 106; max_degree = 13)
    B2   = igrfd(2020.4452, 6515e3, -19, 106; max_degree = 22)

    @test Bref == B1
    @test Bref == B2

    # The difference between the field computed using 13 or 12 coefficients must be small.
    B1 = igrfd(2020.4452, 6515e3, -19, 106)
    B2 = igrfd(2020.4452, 6515e3, -19, 106; max_degree = 12)

    @test acosd(dot(B1 / norm(B1), B2 / norm(B2))) < 0.01

    # -- Geodetic --------------------------------------------------------------------------

    # If `max_degree` is equal or lower than 0, the results must be the same as if
    # `max_degree` is 1.
    Bref = igrfd(2020.4452, 752e3, -19, 106, Val(:geodetic); max_degree = 1)
    B1   = igrfd(2020.4452, 752e3, -19, 106, Val(:geodetic); max_degree = 0)
    B2   = igrfd(2020.4452, 752e3, -19, 106, Val(:geodetic); max_degree = -1)

    @test Bref == B1
    @test Bref == B2

    # If `max_degree` is higher than the number of available coefficients, it must be
    # clamped.
    Bref = igrfd(2020.4452, 752e3, -19, 106, Val(:geodetic))
    B1   = igrfd(2020.4452, 752e3, -19, 106, Val(:geodetic); max_degree = 13)
    B2   = igrfd(2020.4452, 752e3, -19, 106, Val(:geodetic); max_degree = 22)

    @test Bref == B1
    @test Bref == B2

    # The difference between the field computed using 13 or 12 coefficients must be small.
    B1 = igrfd(2020.4452, 752e3, -19, 106, Val(:geodetic))
    B2 = igrfd(2020.4452, 752e3, -19, 106, Val(:geodetic); max_degree = 12)

    @test acosd(dot(B1 / norm(B1), B2 / norm(B2))) < 0.01

    # == Float32 ===========================================================================

    Bf32 = igrfd(2020.4452, 6515.0f3, -25.0f0, -45.0f0)
    @test eltype(Bf32) === Float32

    Bf32 = igrfd(2020.4452, 6515.0f3, -25, -45)
    @test eltype(Bf32) === Float32

    Bf32 = igrfd(2020.4452, 752.0f3, -25.0f0, -45.0f0, Val(:geodetic))
    @test eltype(Bf32) === Float32

    Bf32 = igrfd(2020.4452, 752.0f3, -25, -45, Val(:geodetic))
    @test eltype(Bf32) === Float32
end

@testset "Function: igrfd [ERRORS]" begin
    R0 = 6378.137e3

    @test_nowarn igrfd(2020, 140e3, 45, 90, Val(:geodetic))

    @test_nowarn igrfd(2020, R0 + 140e3, 45, 90, Val(:geocentric))

    @test_throws ArgumentError igrfd(2020, R0 + 140e3, -91, 90, Val(:geocentric))
    @test_throws ArgumentError igrfd(2020, R0 + 140e3, +91, 90, Val(:geocentric))
    @test_throws ArgumentError igrfd(2020, R0 + 140e3, +45, 181, Val(:geocentric))
    @test_throws ArgumentError igrfd(2020, R0 + 140e3, +45, -181, Val(:geocentric))

    @test_throws ArgumentError igrfd(2020, 140e3, -91, 90, Val(:geodetic))
    @test_throws ArgumentError igrfd(2020, 140e3, +91, 90, Val(:geodetic))
    @test_throws ArgumentError igrfd(2020, 140e3, +45, 181, Val(:geodetic))
    @test_throws ArgumentError igrfd(2020, 140e3, +45, -181, Val(:geodetic))
end
