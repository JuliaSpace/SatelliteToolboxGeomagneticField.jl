## Description #############################################################################
#
# Tests related to performance and memory allocations.
#
############################################################################################

@testset "Aqua.jl" begin
    Aqua.test_all(SatelliteToolboxGeomagneticField; ambiguities = (recursive = false))
end

@testset "JET Testing" begin
    JET.test_package(
        SatelliteToolboxGeomagneticField;
        toplevel_logger = nothing,
        target_modules = (SatelliteToolboxGeomagneticField,),
    )
end

# The degree is always inside the range of the recursion table that SolidHarmonicExpansions.jl
# precomputes. Since the compiler cannot prove it, a static analysis reports the allocations
# of the code that extends the table. Hence, the allocations are measured at run time.
#
# `f` must not have arguments because Julia 1.10 boxes the splatted ones.
_allocations(f::F) where {F} = @allocated f()

@testset "Allocation Check" begin
    for f in (igrf, igrfd),
        R in (Val(:geocentric), Val(:geodetic)), date in (1950.0, 2020.0, 2031.0),
        max_degree in (1, 13)

        g = () -> f(date, 7000.0e3, 0.5, 0.5, R; max_degree, show_warnings = Val(false))
        _allocations(g)
        @test _allocations(g) == 0
    end

    r_e = SVector{3, Float64}(7000.0e3, 0, 0)
    g = () -> geomagnetic_dipole_field(r_e, 2020.0)
    _allocations(g)
    @test _allocations(g) == 0
end
