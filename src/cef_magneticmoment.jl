"""
    mag_units(units::Symbol) -> Float64

Conversion factor from ``\\mu_B`` per ion to the requested unit system:
`:ATOMIC` (``\\mu_B``/ion), `:SI` (J T⁻¹ mol⁻¹) or `:CGS` (emu mol⁻¹).
"""
function mag_units(units::Symbol)::Float64
    if isequal(units,:SI)
        return 5.5849397            # NA * muB  ( J/T/mol )
    elseif isequal(units,:CGS)
        return 5.5849397*1000.0     # NA * muB  ( emu/mol )
    elseif isequal(units,:ATOMIC)
        return 1.0                  # units of Bohr magneton per mol
    else
        throw(ArgumentError("Units $units not understood. Use one of either :SI, :CGS or :ATOMIC"))
    end
end


"""
    cef_magneticmoment_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; T=nothing, NJ=0.0, units=:ATOMIC, method=:O, mode=real)
    cef_magneticmoment_crystal!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Single-crystal magnetization ``\\mathbf{M} = g_J\\langle \\mathbf{J}\\rangle_T`` for each
row of `dfcalc`. New columns:

- `M_CALC`: the longitudinal moment ``\\mathbf{M}\\cdot\\hat{\\mathbf{n}}``, i.e. the
  component along the field, as measured by a magnetometer;
- `Mx_CALC`, `My_CALC`, `Mz_CALC`: the Cartesian components of ``\\mathbf{M}``.

The direction ``\\hat{\\mathbf{n}}`` is ``(B_x, B_y, B_z)/B`` when the table has a
`B` column (as built by [`cef_table`](@ref)), so a field sweep from negative to
positive `B` along a fixed `direction` gives an odd curve ``M(B)``. Without a `B`
column, ``\\hat{\\mathbf{n}} = \\mathbf{B}/|\\mathbf{B}|``. Rows with zero field get
`M_CALC = 0`.

# Inputs
- Columns `Bx`, `By`, `Bz`: applied field (Tesla), required.
- `T`: temperature (K), as a column or as the keyword `T=…` (same for all rows).

Build a suitable table with [`cef_table`](@ref), e.g.
`cef_table(B=range(0, 12, 100), direction=[0, 0, 1], T=2.0)`.

# Keywords
- `NJ`: molecular-field exchange constant (meV); when non-zero the moment is
  recomputed once in the effective field
  ``\\mathbf{B}_\\mathrm{eff} = \\mathbf{B} + N_J\\langle\\mathbf{J}\\rangle/(g_J\\mu_B)^2``.
- `units`: `:ATOMIC` (``\\mu_B``/ion), `:SI` or `:CGS`, see [`CEF.mag_units`](@ref).
- `method`: Stevens-operator convention, see [`cef_hamiltonian`](@ref).
- `mode`: function applied to complex expectation values (default `real`).

# Examples
```julia
yb  = single_ion("Yb3+")
blm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5))
df  = cef_table(B = range(0, 12, 100), direction = [0, 0, 1], T = 2.0)
cef_magneticmoment_crystal!(yb, blm, df)
```
"""
function cef_magneticmoment_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                                     T::Union{Real,Nothing}=nothing, NJ::Real=0.0, units::Symbol=:ATOMIC,
                                     method::Symbol=:O, mode::Function=real)::Nothing
    fname = "cef_magneticmoment_crystal!"
    example = "cef_table(B=range(0, 12, 100), direction=[0, 0, 1], T=2.0)"
    unit_factor = mag_units(units)
    require_columns(dfcalc, (:Bx, :By, :Bz), fname; example=example)
    Ts = colvar(dfcalc, :T, T, fname; example=example)
    hasB = hasproperty(dfcalc, :B)
    n = nrow(dfcalc)
    M = Vector{Float64}(undef, n)
    Mxyz = Matrix{Float64}(undef, n, 3)
    for (i, r) in enumerate(eachrow(dfcalc))
        extfield = Float64[r.Bx, r.By, r.Bz]
        mu = thermal_moment(ion, cefparams, extfield, Ts[i]; method=method, mode=mode)
        if !iszero(NJ)
            beff = extfield .+ (NJ/(ion.gj*muB)^2) .* mu      # molecular field
            mu = thermal_moment(ion, cefparams, beff, Ts[i]; method=method, mode=mode)
        end
        Mxyz[i, :] = mu
        M[i] = dot(mu, field_direction(extfield, hasB ? r.B : nothing, fname))
    end
    s = ion.gj*unit_factor
    dfcalc[!, :M_CALC] = M .* s
    dfcalc[!, :Mx_CALC] = Mxyz[:, 1] .* s
    dfcalc[!, :My_CALC] = Mxyz[:, 2] .* s
    dfcalc[!, :Mz_CALC] = Mxyz[:, 3] .* s
    return nothing
end


# Unit vector onto which the moment is projected: (Bx, By, Bz)/B with the signed
# magnitude B from the table if available, else the field direction; zero at zero field.
function field_direction(Bvec::AbstractVector{<:Real}, B, fname::AbstractString)
    nB = norm(Bvec)
    if nB < CUTOFF
        return zeros(3)
    end
    if isnothing(B)
        return Bvec ./ nB
    end
    if !isapprox(abs(B), nB; rtol=PREC, atol=CUTOFF)
        throw(ArgumentError(
            "$fname: column `B` ($B) is not the magnitude of the field (Bx, By, Bz) = $(Tuple(Bvec)) " *
            "(norm $nB). Build the table with `cef_table(B=…, direction=…)`, or drop the `B` column."))
    end
    return Bvec ./ B
end


function cef_magneticmoment_crystal!(lfield::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_magneticmoment_crystal!(lfield.ion, lfield.cefparams, dfcalc; kwargs...)
    return nothing
end


"""
    cef_magneticmoment_powder!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; T=nothing, NJ=0.0, units=:ATOMIC, method=:O, mode=real)
    cef_magneticmoment_powder!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Powder-averaged magnetization, approximated as the mean of the longitudinal
moments for a field of magnitude `B` applied along ``x``, ``y`` and ``z``. The
result is written to a new column `M_CALC`.

# Inputs
- Column `B`: field magnitude (Tesla), required.
- `T`: temperature (K), as a column or as the keyword `T=…`.

Build a suitable table with [`cef_table`](@ref), e.g.
`cef_table(B=range(0, 12, 100), T=[2.0, 10.0])`. Other keywords as in
[`cef_magneticmoment_crystal!`](@ref); with `NJ ≠ 0` each longitudinal moment is
recomputed in the field ``B + N_J\\langle J_\\alpha\\rangle/(g_J\\mu_B)^2``.
"""
function cef_magneticmoment_powder!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                                    T::Union{Real,Nothing}=nothing, NJ::Real=0.0, units::Symbol=:ATOMIC,
                                    method::Symbol=:O, mode::Function=real)::Nothing
    fname = "cef_magneticmoment_powder!"
    example = "cef_table(B=range(0, 12, 100), T=2.0)"
    unit_factor = mag_units(units)
    require_columns(dfcalc, (:B,), fname; example=example)
    Ts = colvar(dfcalc, :T, T, fname; example=example)
    axes3 = (Float64[1, 0, 0], Float64[0, 1, 0], Float64[0, 0, 1])
    M = Vector{Float64}(undef, nrow(dfcalc))
    for (i, r) in enumerate(eachrow(dfcalc))
        mtot = 0.0
        for (a, n) in enumerate(axes3)
            mu = thermal_moment(ion, cefparams, r.B .* n, Ts[i]; method=method, mode=mode)[a]
            if !iszero(NJ)
                beff = (r.B + (NJ/(ion.gj*muB)^2) * mu) .* n    # molecular field along n
                mu = thermal_moment(ion, cefparams, beff, Ts[i]; method=method, mode=mode)[a]
            end
            mtot += mu
        end
        M[i] = mtot / 3
    end
    dfcalc[!, :M_CALC] = M .* (ion.gj*unit_factor)
    return nothing
end


function cef_magneticmoment_powder!(lfield::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_magneticmoment_powder!(lfield.ion, lfield.cefparams, dfcalc; kwargs...)
    return nothing
end


"""
    thermal_moment(ion, cefparams, B, T; method=:O, mode=real) -> Vector{Float64}

Thermal average ``[\\langle J_x\\rangle, \\langle J_y\\rangle, \\langle J_z\\rangle]_T``
in the field `B` (Tesla) at temperature `T` (K).
"""
function thermal_moment(ion::mag_ion, cefparams::DataFrame, B::AbstractVector{<:Real}, T::Real;
                        method::Symbol=:O, mode::Function=real)::Vector{Float64}
    E, V = eigen(cef_hamiltonian(ion, cefparams; B=collect(Float64, B), method=method))
    E .-= minimum(E)
    return [thermal_average(Ep=E, Vp=V, op=op, T=T, mode=mode) for op in (ion.Jx, ion.Jy, ion.Jz)]
end
