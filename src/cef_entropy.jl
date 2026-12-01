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
    cef_entropy!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; B=[0,0,0], units=:SI, method=:O)
    cef_entropy!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Compute the crystal-field (Schottky) heat capacity and magnetic entropy at the
temperatures in column `dfcalc.T` (K) and store them in new columns
`HC_CALC` and `SM_CALC` (J K⁻¹ mol⁻¹ for `units=:SI`, the only option).

`T` should be sorted ascending and start close to zero, since the entropy is
integrated from the first temperature. The result is therefore
``S(T) - S(T_0)``: the ``R\\ln g_0`` entropy of a ``g_0``-fold degenerate ground
state (e.g. ``R\\ln 2`` for a Kramers doublet) is not included. See [`cef_hamiltonian`](@ref) for `B`
and `method`.

# Examples
```julia
yb  = single_ion("Yb3+")
blm = blm_dframe(Dict("B20" => 0.5, "B40" => 1e-3))
df  = DataFrame(T = range(0.5, 300, 600))
cef_entropy!(yb, blm, df)
df.SM_CALC[end]         # → R ln 4: R ln 8 minus the R ln 2 of the ground doublet
```
"""
function cef_entropy!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; B::Vector{<:Real}=[0.0,0.0,0.0], units::Symbol=:SI, method::Symbol=:O)::Nothing
    unit_factor=hc_units(units)
    E=eigvals(cef_hamiltonian(ion,cefparams;B=B,method=method))
    E .-= minimum(E)
    dfcalc[!,:HC_CALC]=[mag_heatcap(E,tt)*unit_factor for tt in dfcalc[:,:T]]
    dfcalc[!,:SM_CALC]=mag_entropy(dfcalc[:,:HC_CALC],Float64.(dfcalc[:,:T]))
    return nothing
end


function cef_entropy!(lfield::local_env, dfcalc::DataFrame; B::Vector{<:Real}=[0.0,0.0,0.0], units::Symbol=:SI, method::Symbol=:O)::Nothing
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_entropy!(lfield.ion,lfield.cefparams,dfcalc;B,units,method)
    return nothing
end


"""
    cef_entropy_speclevels!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; B=[0,0,0], levels=1:4, units=:SI, method=:O)
    cef_entropy_speclevels!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Like [`cef_entropy!`](@ref) but only the crystal-field levels with indices
`levels` (counted from the ground state, `1` being the ground state) contribute
to the partition function. With `levels = 1:Int(2J+1)` the result equals that of
[`cef_entropy!`](@ref). Useful e.g. to isolate the Schottky anomaly of the
lowest doublets, or to model a ground multiplet that is truncated in the
experimental temperature range.
"""
function cef_entropy_speclevels!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; B::Vector{<:Real}=[0.0,0.0,0.0], levels::AbstractVector{<:Integer}=1:4, units::Symbol=:SI, method::Symbol=:O)::Nothing
    # only levels specified contribute (2J+1 levels total)
    unit_factor=hc_units(units)
    E=eigvals(cef_hamiltonian(ion,cefparams;B=B,method=method))
    all(in(eachindex(E)), levels) || throw(ArgumentError("levels=$levels outside 1:$(length(E))"))
    E=E[levels]
    E.-=minimum(E)
    dfcalc[!,:HC_CALC]=[mag_heatcap(E,tt)*unit_factor for tt in dfcalc[:,:T]]
    dfcalc[!,:SM_CALC]=mag_entropy(dfcalc[:,:HC_CALC],Float64.(dfcalc[:,:T]))
    return nothing
end


function cef_entropy_speclevels!(lfield::local_env, dfcalc::DataFrame; B::Vector{<:Real}=[0.0,0.0,0.0], levels::AbstractVector{<:Integer}=1:4, units::Symbol=:SI, method::Symbol=:O)::Nothing
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_entropy_speclevels!(lfield.ion,lfield.cefparams,dfcalc;B,levels,units,method)
    return nothing
end