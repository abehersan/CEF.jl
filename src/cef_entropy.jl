function hc_units(units::Symbol)
    if isequal(units, :SI)
        return Rg
    else
        throw(ArgumentError("Units $units not supported in heat capacity calculations. Use :SI (J/K/mol)"))
    end
end


"""
    mag_heatcap(E::Vector{Float64}, T::Real) -> Float64

Schottky heat capacity per ion in units of ``k_B``,
``C/k_B = \\langle (E/k_BT)^2\\rangle - \\langle E/k_BT\\rangle^2``.
"""
function mag_heatcap(Ep::Vector{Float64}, T::Real)::Float64
    isapprox(T, 0.0, atol=PREC) && return 0.0
    np = population_factor(Ep, T)
    heatcap = sum( ( Ep ./ (kB*T) ) .^2 .* np) - sum( Ep ./ (kB*T) .* np )^2
    return heatcap
end


"""
    mag_entropy(C::Vector{Float64}, T::Vector{Float64}) -> Vector{Float64}

Entropy ``S(T) = \\int_{T_0}^{T} C/T'\\,dT'`` by trapezoidal integration, starting
from the first temperature in `T` (so ``S(T_0) = 0``).
"""
function mag_entropy(HC::Vector{Float64}, T::Vector{Float64})::Vector{Float64}
    S = similar(HC)
    @views @inbounds for i in eachindex(T)
        S[i] = trapz(T[1:i], HC[1:i] ./ T[1:i])
    end
    return S
end


"""
    cef_entropy!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; B=nothing, units=:SI, method=:O)
    cef_entropy!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Compute the crystal-field (Schottky) heat capacity and magnetic entropy at the
temperatures in column `dfcalc.T` (K) and store them in new columns
`HC_CALC` and `SM_CALC` (J K⁻¹ mol⁻¹ for `units=:SI`, the only option).

`T` must be sorted ascending and should start close to zero, since the entropy
is integrated from the first temperature. The result is therefore
``S(T) - S(T_0)``: the ``R\\ln g_0`` entropy of a ``g_0``-fold degenerate ground
state (e.g. ``R\\ln 2`` for a Kramers doublet) is not included.

# Inputs
- Column `T` (K), required; build it with e.g. `cef_table(T=range(0.1, 300, 3000))`.
- Field (optional, default zero): keyword `B=[Bx, By, Bz]` or columns `Bx`,
  `By`, `Bz` holding the same value in every row.

See [`cef_hamiltonian`](@ref) for `method`.

# Examples
```julia
yb  = single_ion("Yb3+")
blm = blm_dframe(Dict("B20" => 0.5, "B40" => 1e-3))
df  = cef_table(T = range(0.5, 300, 600))
cef_entropy!(yb, blm, df)
df.SM_CALC[end]         # → R ln 4: R ln 8 minus the R ln 2 of the ground doublet
```
"""
function cef_entropy!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                      B::Union{AbstractVector{<:Real},Nothing}=nothing, units::Symbol=:SI, method::Symbol=:O)::Nothing
    fname = "cef_entropy!"
    E = _entropy_levels(ion, cefparams, dfcalc, B, method, fname)
    _write_entropy!(dfcalc, E, hc_units(units))
    return nothing
end


function cef_entropy!(lfield::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    isempty(lfield.cefparams) && calc_cefparams!(lfield)
    cef_entropy!(lfield.ion, lfield.cefparams, dfcalc; kwargs...)
    return nothing
end


# Energy levels (meV, ground state at 0) at the single field of the table
function _entropy_levels(ion, cefparams, dfcalc, B, method, fname)
    example = "cef_table(T=range(0.1, 300, 3000))"
    require_columns(dfcalc, (:T,), fname; example=example)
    field = nrow(dfcalc) == 0 ? zeros(3) :
            first(fieldvec(dfcalc, B, fname; constant=true, default=zeros(3), example=example))
    E = eigvals(cef_hamiltonian(ion, cefparams; B=field, method=method))
    return E .- minimum(E)
end

function _write_entropy!(dfcalc, E, unit_factor)
    Ts = Float64.(dfcalc[!, :T])
    issorted(Ts) || throw(ArgumentError("The `T` column must be sorted in ascending order (the entropy is integrated over T)."))
    HC = [mag_heatcap(E, t)*unit_factor for t in Ts]
    dfcalc[!, :HC_CALC] = HC
    dfcalc[!, :SM_CALC] = mag_entropy(HC, Ts)
    return nothing
end


"""
    cef_entropy_speclevels!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; B=nothing, levels=1:4, units=:SI, method=:O)
    cef_entropy_speclevels!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Like [`cef_entropy!`](@ref) but only the crystal-field levels with indices
`levels` (counted from the ground state, `1` being the ground state) contribute
to the partition function. With `levels = 1:Int(2J+1)` the result equals that of
[`cef_entropy!`](@ref). Useful e.g. to isolate the Schottky anomaly of the
lowest doublets, or to model a ground multiplet that is truncated in the
experimental temperature range.
"""
function cef_entropy_speclevels!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                                 B::Union{AbstractVector{<:Real},Nothing}=nothing, levels::AbstractVector{<:Integer}=1:4,
                                 units::Symbol=:SI, method::Symbol=:O)::Nothing
    fname = "cef_entropy_speclevels!"
    E = _entropy_levels(ion, cefparams, dfcalc, B, method, fname)
    all(in(eachindex(E)), levels) || throw(ArgumentError("$fname: levels=$levels outside 1:$(length(E))"))
    E = E[levels]
    _write_entropy!(dfcalc, E .- minimum(E), hc_units(units))
    return nothing
end


function cef_entropy_speclevels!(lfield::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    isempty(lfield.cefparams) && calc_cefparams!(lfield)
    cef_entropy_speclevels!(lfield.ion, lfield.cefparams, dfcalc; kwargs...)
    return nothing
end
