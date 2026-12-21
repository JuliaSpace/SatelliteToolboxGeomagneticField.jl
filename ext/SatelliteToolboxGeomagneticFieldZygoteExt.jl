## Description #############################################################################
#
# Zygote extension for the SatelliteToolboxGeomagneticField.jl package. It is needed
# because `igrf` evaluates scalar loops, which Zygote does not handle efficiently. Since the
# function has only four inputs, we use ForwardDiff to compute its derivatives.
#
############################################################################################

module SatelliteToolboxGeomagneticFieldZygoteExt

using SatelliteToolboxGeomagneticField
using SatelliteToolboxGeomagneticField: _IGRF_MAX_DEGREE

using Zygote: NoTangent
using Zygote.ChainRulesCore: ChainRulesCore

using ForwardDiff

function ChainRulesCore.rrule(
    ::typeof(igrf),
    date::Number,
    r::Number,
    λ_gc::Number,
    Ω::Number,
    ::Val{:geocentric};
    max_degree::Int = _IGRF_MAX_DEGREE,
    show_warnings::Val{S} = Val(true),
    P::Union{Nothing, AbstractMatrix} = nothing,
    dP::Union{Nothing, AbstractMatrix} = nothing,
) where {S}
    y = igrf(
        date,
        r,
        λ_gc,
        Ω,
        Val(:geocentric);
        max_degree = max_degree,
        show_warnings = show_warnings,
    )

    function _igrf_pullback(Δ)
        jac = ForwardDiff.jacobian(
            (x) -> igrf(
                x[1],
                x[2],
                x[3],
                x[4],
                Val(:geocentric);
                max_degree = max_degree,
                show_warnings = show_warnings,
            ),
            [date; r; λ_gc; Ω],
        )

        vjp = Δ' * jac

        return (NoTangent(), vjp[1], vjp[2], vjp[3], vjp[4], NoTangent())
    end

    return y, _igrf_pullback
end

end
