"""
    chi_units(units::Symbol) -> Float64

Conversion factor for the susceptibility from ``\\mu_B^2``/meV per ion to the
requested unit system: `:ATOMIC`, `:SI` (m³ mol⁻¹) or `:CGS` (emu mol⁻¹).
"""
function chi_units(units::Symbol)::Float64
    if isequal(units, :SI)
        return 4.062426*1e-7    # N_A * muB(erg/G) * muB(meV/G)
    elseif isequal(units, :CGS)
        return 0.03232776       # N_A * muB(J/T) * muB(meV/T) * mu0
    elseif isequal(units, :ATOMIC)
        return 1.0              # muB / magnetic ion
    else
        throw(ArgumentError("Units $units not understood. Use one of either :SI, :CGS or :ATOMIC"))
    end
end


"""
    calc_chialphaalpha(; op_alpha, Ep, Vp, T, mode=real) -> Float64

Diagonal component ``\\chi_{\\alpha\\alpha}`` (per ion, without the ``g_J^2``
prefactor) of the static single-ion susceptibility from linear-response
(Van Vleck) theory:
```math
\\chi_{\\alpha\\alpha} = \\sum_{p\\ne p'} |\\langle p|J_\\alpha|p'\\rangle|^2
  \\frac{n_p - n_{p'}}{E_{p'} - E_p}
  + \\frac{1}{k_BT}\\sum_{E_p=E_{p'}} |\\langle p|J_\\alpha|p'\\rangle|^2 n_p
  - \\frac{\\langle J_\\alpha\\rangle_T^2}{k_BT}.
```
"""
function calc_chialphaalpha(; op_alpha::Matrix{ComplexF64}, Ep::Vector{Float64}, Vp::Matrix{ComplexF64}, T::Real, mode::Function=real)::Float64
    chi_alphaalpha::Float64 = 0.0
    np = population_factor(Ep, T)
    @views @inbounds for p in eachindex(Ep)
        ep = Ep[p]
        @views @inbounds for pp in eachindex(Ep)
            epp = Ep[pp]
            if isapprox(ep, epp; atol=PREC)
                if isapprox(np[p], 0.0, atol=PREC)
                    continue
                else
                    m_element_alpha = dot(Vp[:,p], op_alpha, Vp[:,pp]) # p == pp - "elastic" equal-energy term
                    m_element = m_element_alpha*conj(m_element_alpha)
                    chi_alphaalpha += m_element*np[p]/(kB*T)
                end
            else
                if isapprox(np[p], 0.0, atol=PREC) && isapprox(np[pp], 0.0, atol=PREC)
                    continue
                else
                    m_element_alpha = dot(Vp[:,p], op_alpha, Vp[:,pp])
                    m_element = m_element_alpha*conj(m_element_alpha)
                    pop_diff = np[p] - np[pp]
                    chi_alphaalpha += (m_element*pop_diff)/(epp-ep)
                end
            end
        end
    end
    t_avg_alpha = thermal_average(Ep=Ep,Vp=Vp,op=op_alpha,T=T,mode=mode)
    chi_alphaalpha -= (t_avg_alpha^2)/(kB*T)
    return chi_alphaalpha
end


"""
    cef_susceptibility_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; B=nothing, T=nothing, lmbda=0.0, units=:CGS, method=:O, mode=real)
    cef_susceptibility_crystal!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Single-crystal static susceptibility along the direction of the applied field,
written to a new column `CHI_CALC`.

# Inputs
- `T`: temperature (K), as a column (usually) or as the keyword `T=…`.
- Field: columns `Bx`, `By`, `Bz` or the keyword `B=[Bx, By, Bz]` (Tesla). Its
  direction selects the susceptibility component and its magnitude enters the
  Hamiltonian; it must be non-zero.

Build a suitable table with [`cef_table`](@ref), e.g.
`cef_table(T=1:300, B=0.1, direction=[0, 0, 1])`.

# Keywords
- `lmbda`: molecular-field constant ``\\lambda``; the result is
  ``\\chi = \\chi_0/(1 - \\lambda\\chi_0)``.
- `units`: `:CGS` (emu mol⁻¹), `:SI` or `:ATOMIC`.
- `method`, `mode`: see [`cef_hamiltonian`](@ref) and [`thermal_average`](@ref).

# Examples
```julia
yb  = single_ion("Yb3+")
blm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5))
df  = cef_table(T = range(1, 300, 300), B = 0.1, direction = [0, 0, 1])
cef_susceptibility_crystal!(yb, blm, df)
df.INV_CHI = 1 ./ df.CHI_CALC
```
"""
function cef_susceptibility_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                                     B::Union{AbstractVector{<:Real},Nothing}=nothing, T::Union{Real,Nothing}=nothing,
                                     lmbda::Real=0.0, units::Symbol=:CGS, method::Symbol=:O, mode::Function=real)::Nothing
    fname = "cef_susceptibility_crystal!"
    example = "cef_table(T=1:300, B=0.1, direction=[0, 0, 1])"
    unit_factor = chi_units(units)
    Ts = colvar(dfcalc, :T, T, fname; example=example)
    fields = fieldvec(dfcalc, B, fname; example=example)
    if any(f -> norm(f) < CUTOFF, fields)
        throw(ArgumentError(
            "$fname: the field defines the susceptibility direction and must be non-zero in every row."))
    end
    chi = Vector{Float64}(undef, nrow(dfcalc))
    lastfield = Float64[]; E = Float64[]; V = zeros(ComplexF64, 0, 0); proj = Matrix{ComplexF64}[]
    for i in eachindex(chi)
        if fields[i] != lastfield               # diagonalize only when the field changes
            lastfield = fields[i]
            E, V = eigen(cef_hamiltonian(ion, cefparams; B=lastfield, method=method))
            E .-= minimum(E)
            proj = [ion.Jx, ion.Jy, ion.Jz] .* normalize(lastfield)
        end
        chi0 = sum(calc_chialphaalpha(Ep=E, Vp=V, op_alpha=op, T=Ts[i], mode=mode) for op in proj)
        chi[i] = iszero(lmbda) ? chi0 : chi0/(1.0 - chi0*lmbda)
    end
    dfcalc[!, :CHI_CALC] = chi .* (ion.gj^2*unit_factor)
    return nothing
end


function cef_susceptibility_crystal!(lfield::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_susceptibility_crystal!(lfield.ion, lfield.cefparams, dfcalc; kwargs...)
    return nothing
end


"""
    cef_susceptibility_powder!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; T=nothing, lmbda=0.0, units=:CGS, method=:O, mode=real)
    cef_susceptibility_powder!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Zero-field powder-averaged susceptibility
``\\chi = (\\chi_{xx}+\\chi_{yy}+\\chi_{zz})/3``, written to a new column
`CHI_CALC`. The temperature `T` (K) is read from a column or from the keyword
`T=…`; build the table with e.g. `cef_table(T=1:300)`. Other keywords as in
[`cef_susceptibility_crystal!`](@ref).
"""
function cef_susceptibility_powder!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                                    T::Union{Real,Nothing}=nothing, lmbda::Real=0.0, units::Symbol=:CGS,
                                    method::Symbol=:O, mode::Function=real)::Nothing
    fname = "cef_susceptibility_powder!"
    unit_factor = chi_units(units)
    Ts = colvar(dfcalc, :T, T, fname; example="cef_table(T=1:300)")
    E, V = eigen(cef_hamiltonian(ion, cefparams; method=method))
    E .-= minimum(E)
    chi = map(Ts) do t
        chi0 = sum(calc_chialphaalpha(op_alpha=op, Ep=E, Vp=V, T=t, mode=mode) for op in (ion.Jx, ion.Jy, ion.Jz)) / 3.0
        iszero(lmbda) ? chi0 : chi0/(1.0 - chi0*lmbda)
    end
    dfcalc[!, :CHI_CALC] = chi .* (ion.gj^2*unit_factor)
    return nothing
end


function cef_susceptibility_powder!(lfield::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_susceptibility_powder!(lfield.ion, lfield.cefparams, dfcalc; kwargs...)
    return nothing
end
