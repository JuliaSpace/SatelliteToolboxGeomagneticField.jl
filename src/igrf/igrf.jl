## Description #############################################################################
#
# International Geomagnetic Field Model.
#
## References ##############################################################################
#
# [1] https://www.ngdc.noaa.gov/IAGA/vmod/igrf.html
# [2] https://www.ngdc.noaa.gov/IAGA/vmod/igrf14.f
# [3] https://www.mathworks.com/matlabcentral/fileexchange/34388-international-geomagnetic-reference-field--igrf--model
# [4] Beggan, C. D.; Kloss, C.; Amblard, P. et al. (2026). International Geomagnetic
#     Reference Field: The Fourteenth Generation. Earth, Planets and Space, v. 78, n. 127.
#
############################################################################################

export igrf, igrfd

############################################################################################
#                                        Functions                                         #
############################################################################################

"""
    igrfd(date::Number, <r, h>::T1, λ::T2, Ω::T3[, R]; kwargs...) where {T1<:Number, T2<:Number, T3<:Number} -> SVector{3, T}

**IGRF Model**

*Current version: v14*

Compute the geomagnetic field vector [nT] at the date `date` [Year A.D.] and position (`r`
or `h`, `λ`, `Ω`).

The position representation is defined by `R`. If `R` is `Val(:geocentric)`, the input must
be **geocentric** coordinates:

1. Distance from the Earth center `r` [m];
2. Geocentric latitude `λ` ∈ [-90°, +90°]; and
3. Geocentric longitude `Ω` ∈ [-180°, +180°].

If `R` is `Val(:geodetic)`, the input must be **geodetic** coordinates:

1. Altitude above the reference ellipsoid `h` (WGS-84) [m];
2. Geodetic latitude `λ` ∈ [-90°, +90°]; and
3. Geodetic longitude `Ω` ∈ [-180°, +180°].

If `R` is omitted, it defaults to `Val(:geocentric)`.

!!! warning

    We must have `1900 <= date <= 2035`. A warning message is printed for dates greater than
    2030 since the output is not reliable anymore. This message can be suppressed by setting
    the keyword `show_warnings` to `Val(false)`.

!!! info

    The output vector will be represented in the North-East-Down (NED) reference system
    associated with the representation selected by the parameter `R` (geocentric or
    geodetic). The Y-axis always points East. In case of **geocentric coordinates**, the
    Z-axis points toward the center of Earth and the X-axis completes a right-handed
    coordinate system. In case of **geodetic coordinates**, the X-axis is tangent to the
    ellipsoid at the selected location and points toward North, whereas the Z-axis
    completes a right-handed coordinate system.

# Keywords

- `max_degree::Int`: Maximum degree used in the spherical harmonics when computing the
    geomagnetic field. If it is higher than the available number of coefficients in the IGRF
    matrices, it will be clamped. If it is equal to or lower than 0, it will be set to 1.
    (**Default** = 13)
- `show_warnings::Val`: If it is `Val(true)`, a warning is printed using `@warn` for dates
    greater than 2030, when the accuracy of the model is reduced. If it is `Val(false)`, the
    code related to the warning is removed at compile time, enabling allocation-free calls.
    (**Default** = `Val(true)`)
- `P`, `dP`: Ignored. They were used to reduce the allocations, which is not necessary
    anymore, and will be removed in the next breaking release.

# Returns

- `SVector{3, T}`: Geomagnetic field vector [nT] at the desired location represented in the
    NED reference system associated with the input representation (geocentric or geodetic).

!!! info

    The output type `T` is obtained by promoting `T1`, `T2`, and `T3` to a float.
"""
function igrfd(
    date::Number,
    r::T1,
    λ::T2,
    Ω::T3,
    R::Union{Val{:geocentric}, Val{:geodetic}} = Val(:geocentric);
    kwargs...,
) where {T1 <: Number, T2 <: Number, T3 <: Number}
    T = promote_type(T1, T2, T3) |> float

    _check_latitude_and_longitude(λ, Ω, Val(:deg))

    return igrf(date, T(r), deg2rad(T(λ)), deg2rad(T(Ω)), R; kwargs...)
end

"""
    igrf(date::Number, <r, h>::T1, λ::T2, Ω::T3[, R]; kwargs...) where {T1<:Number, T2<:Number, T3<:Number} -> SVector{3, T}

**IGRF Model**

*Current version: v14*

Compute the geomagnetic field vector [nT] at the date `date` [Year A.D.] and position (`r`
or `h`, `λ`, `Ω`).

The position representation is defined by `R`. If `R` is `Val(:geocentric)`, the input must
be **geocentric** coordinates:

1. Distance from the Earth center `r` [m];
2. Geocentric latitude `λ` ∈ [-π / 2, +π / 2] [rad]; and
3. Geocentric longitude `Ω` ∈ [-π, +π] [rad].

If `R` is `Val(:geodetic)`, the input must be **geodetic** coordinates:

1. Altitude above the reference ellipsoid `h` (WGS-84) [m];
2. Geodetic latitude `λ` ∈ [-π / 2, +π / 2] [rad]; and
3. Geodetic longitude `Ω` ∈ [-π, +π] [rad].

If `R` is omitted, it defaults to `Val(:geocentric)`.

!!! warning

    We must have `1900 <= date <= 2035`. A warning message is printed for dates greater than
    2030 since the output is not reliable anymore. This message can be suppressed by setting
    the keyword `show_warnings` to `Val(false)`.

!!! info

    The output vector will be represented in the North-East-Down (NED) reference system
    associated with the representation selected by the parameter `R` (geocentric or
    geodetic). The Y-axis always points East. In case of **geocentric coordinates**, the
    Z-axis points toward the center of Earth and the X-axis completes a right-handed
    coordinate system. In case of **geodetic coordinates**, the X-axis is tangent to the
    ellipsoid at the selected location and points toward North, whereas the Z-axis
    completes a right-handed coordinate system.

# Keywords

- `max_degree::Int`: Maximum degree used in the spherical harmonics when computing the
    geomagnetic field. If it is higher than the available number of coefficients in the IGRF
    matrices, it will be clamped. If it is equal to or lower than 0, it will be set to 1.
    (**Default** = 13)
- `show_warnings::Val`: If it is `Val(true)`, a warning is printed using `@warn` for dates
    greater than 2030, when the accuracy of the model is reduced. If it is `Val(false)`, the
    code related to the warning is removed at compile time, enabling allocation-free calls.
    (**Default** = `Val(true)`)
- `P`, `dP`: Ignored. They were used to reduce the allocations, which is not necessary
    anymore, and will be removed in the next breaking release.

# Returns

- `SVector{3, T}`: Geomagnetic field vector [nT] at the desired location represented in the
    NED reference system associated with the input representation (geocentric or geodetic).

!!! info

    The output type `T` is obtained by promoting `T1`, `T2`, and `T3` to a float.
"""
function igrf(date::Number, r::Number, λ::Number, Ω::Number; kwargs...)
    return igrf(date, r, λ, Ω, Val(:geocentric); kwargs...)
end

function igrf(
    date::Number,
    r::T1,
    λ::T2,
    Ω::T3,
    ::Val{:geocentric};
    max_degree::Int = _IGRF_MAX_DEGREE,
    show_warnings::Val{S} = Val(true),
    P::Union{Nothing, AbstractMatrix} = nothing,
    dP::Union{Nothing, AbstractMatrix} = nothing,
) where {T1 <: Number, T2 <: Number, T3 <: Number, S}
    T = promote_type(T1, T2, T3) |> float

    # == Input Verification ================================================================

    # Check the date, since this model is valid for years between 1900 and
    # `_IGRF_LAST_YEAR`.
    if (date < 1900) || (date > _IGRF_LAST_YEAR)
        throw(
            ArgumentError(
                "This IGRF version will not work for years outside the interval [1900, $_IGRF_LAST_YEAR].",
            ),
        )
    end

    _check_latitude_and_longitude(λ, Ω, Val(:rad))

    # Warn the user that for dates after the year `_IGRF_RELIABLE_YEAR` the accuracy may be
    # reduced.
    # Since `S` is a compile-time constant, the code inside this branch is removed when
    # `show_warnings` is `Val(false)`, allowing allocation-free calls.
    if S && (date > _IGRF_RELIABLE_YEAR)
        @warn "The magnetic field computed with this IGRF version may be of reduced accuracy for years greater than $_IGRF_RELIABLE_YEAR."
    end

    # == Input Variables Conversion ========================================================

    # Convert latitude / longitude to co-latitude and east-longitude.
    θ = T(π / 2) - T(λ)
    ϕ = T(Ω)

    # == Preliminary Setup =================================================================

    # Compute the index of the epoch used to obtain the coefficients, which are provided
    # every `_IGRF_EPOCH_INTERVAL` years. Between two epochs, the coefficients are
    # interpolated. After the last epoch, they are extrapolated using the secular variation.
    idx   = clamp(floor(Int, (date - 1900) / _IGRF_EPOCH_INTERVAL) + 1, 1, _IGRF_NUM_EPOCHS)
    epoch = 1900 + (idx - 1) * _IGRF_EPOCH_INTERVAL

    # Elapsed time from the epoch of the coefficient selected by `idx`.
    Δt = T(date - epoch)

    # Compute the maximum spherical harmonic degree for the selected date, which is 10 for
    # the epochs before 1995, and clamp it with the one requested by the user.
    n_max = clamp(max_degree, 1, (epoch < 1995) ? 10 : _IGRF_MAX_DEGREE)

    # == Linear Model of the Coefficients ==================================================
    #
    # If the date lies between two epochs, the coefficients are interpolated. If the date is
    # after the last epoch with measurements, they are extrapolated linearly using the
    # secular variation, as in the reference implementation.
    idx₁, w₀, w₁ = if date >= _IGRF_LAST_YEAR_WITH_MEASUREMENTS
        _IGRF_NUM_EPOCHS + 1, one(T), Δt
    else
        w = Δt / _IGRF_EPOCH_INTERVAL
        idx + 1, 1 - w, w
    end

    G = _IgrfCoefficients(_IGRF_G_DENSE, idx, idx₁, w₀, w₁)
    H = _IgrfCoefficients(_IGRF_H_DENSE, idx, idx₁, w₀, w₁)

    # == Geomagnetic Field =================================================================

    # The reference radius must have the same unit as the input `r`, which is [m].
    a = T(1000 * _IGRF_A)
    V = Irregular(Schmidt, G, H; radius = a, scale = a, degree = n_max, order = n_max)

    # The field is `B = -∇V`. The gradient is represented in the local basis (outward,
    # south, east), which is also well-defined at the poles.
    ∂r, ∂θ, ∂ϕ = gradient(V, SphericalPoint(T(r), θ, ϕ))

    return SVector{3, T}(∂θ, -∂ϕ, ∂r)
end

function igrf(
    date::Number,
    h::Number,
    λ::Number,
    Ω::Number,
    ::Val{:geodetic};
    max_degree::Int = _IGRF_MAX_DEGREE,
    show_warnings::Val{S} = Val(true),
    P::Union{Nothing, AbstractMatrix} = nothing,
    dP::Union{Nothing, AbstractMatrix} = nothing,
) where {S}

    # TODO: This method has a small error (≈ 0.01 nT) compared with the `igrf14syn`.
    # However, the result is exactly the same as the MATLAB function in [3]. Hence, this
    # does not seem to be an error in the conversion from geodetic to geocentric
    # coordinates. This is probably caused by a numerical error. Further verification is
    # necessary.

    T = promote_type(typeof(h), typeof(λ), typeof(Ω)) |> float

    _check_latitude_and_longitude(λ, Ω, Val(:rad))

    # Convert the geodetic coordinates to geocentric coordinates. The conversion can promote
    # the values to the type of the ellipsoid parameters. Hence, we must convert the result
    # back to `T` to keep the documented output type.
    λ_gc, r = geodetic_to_geocentric(T(λ), T(h))

    # Compute the geomagnetic field in geocentric coordinates.
    B_gc = igrf(
        date,
        T(r),
        T(λ_gc),
        T(Ω),
        Val(:geocentric);
        max_degree = max_degree,
        show_warnings = show_warnings,
    )

    # Convert to geodetic coordinates.
    D_gd_gc = angle_to_dcm(T(λ_gc) - T(λ), :Y)
    B_gd    = D_gd_gc * B_gc

    return B_gd
end

############################################################################################
#                                    Private Functions                                     #
############################################################################################

"""
    _check_latitude_and_longitude(λ::Number, Ω::Number, ::Val{:rad}) -> Nothing
    _check_latitude_and_longitude(λ::Number, Ω::Number, ::Val{:deg}) -> Nothing

Throw an `ArgumentError` if the latitude `λ` is outside the interval [-π / 2, +π / 2] rad or
if the longitude `Ω` is outside the interval [-π, +π] rad. If the last argument is
`Val(:deg)`, the same verification is performed considering that the inputs are in degrees.

The limits are converted to the floating-point type of the inputs before the comparison so
that, e.g., `Float32(π) / 2` is accepted as a valid Float32 latitude.
"""
function _check_latitude_and_longitude(λ::Number, Ω::Number, ::Val{:rad})
    if abs(λ) > oftype(float(λ), π) / 2
        throw(ArgumentError("The latitude must be between -π / 2 and +π / 2 rad."))
    end

    if abs(Ω) > oftype(float(Ω), π)
        throw(ArgumentError("The longitude must be between -π and +π rad."))
    end

    return nothing
end

function _check_latitude_and_longitude(λ::Number, Ω::Number, ::Val{:deg})
    if abs(λ) > 90
        throw(ArgumentError("The latitude must be between -90° and +90°."))
    end

    if abs(Ω) > 180
        throw(ArgumentError("The longitude must be between -180° and +180°."))
    end

    return nothing
end

"""
    struct _IgrfCoefficients{T} <: AbstractMatrix{T}

Lazy matrix with the IGRF coefficients at a given date, in which the element
`[n + 1, m + 1]` has degree `n` and order `m`. It is the linear combination
`w₀ * table[:, :, k₀] + w₁ * table[:, :, k₁]`.

Computing the elements on demand keeps `igrf` free of allocations.
"""
struct _IgrfCoefficients{T} <: AbstractMatrix{T}
    table::Array{Float64, 3}
    k₀::Int
    k₁::Int
    w₀::T
    w₁::T
end

Base.size(C::_IgrfCoefficients) = (size(C.table, 1), size(C.table, 2))

Base.@propagate_inbounds function Base.getindex(
    C::_IgrfCoefficients{T}, i::Int, j::Int
) where {T}
    return C.w₀ * T(C.table[i, j, C.k₀]) + C.w₁ * T(C.table[i, j, C.k₁])
end
