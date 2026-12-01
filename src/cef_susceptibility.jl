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
        @error "Units $units not understood. Use one of either :SI, :CGS or :ATOMIC"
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
    cef_susceptibility_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; B, lmbda=0.0, units=:CGS, method=:O, mode=real)
    cef_susceptibility_crystal!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Single-crystal static susceptibility along the direction of `B` at the
temperatures in column `dfcalc.T` (K). The result is written to a new column
`CHI_CALC`.

# Keywords
- `B`: applied field ``[B_x, B_y, B_z]`` (Tesla); its direction selects the
  susceptibility component and its magnitude enters the Hamiltonian.
- `lmbda`: molecular-field constant ``\\lambda``; the result is
  ``\\chi = \\chi_0/(1 - \\lambda\\chi_0)``.
- `units`: `:CGS` (emu mol⁻¹), `:SI` or `:ATOMIC`.
- `method`, `mode`: see [`cef_hamiltonian`](@ref) and [`thermal_average`](@ref).

# Examples
```julia
yb  = single_ion("Yb3+")
blm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5))
df  = DataFrame(T = range(1, 300, 300))
cef_susceptibility_crystal!(yb, blm, df; B = [0.0, 0.0, 0.1])
df.INV_CHI = 1 ./ df.CHI_CALC
```
"""
function cef_susceptibility_crystal!(ion::mag_ion,cefparams::DataFrame,dfcalc::DataFrame;B::Vector{<:Real},lmbda::Real=0.0,units::Symbol=:CGS,method::Symbol=:O,mode::Function=real)::Nothing
    unit_factor = chi_units(units)
    spin_ops = [ion.Jx,ion.Jy,ion.Jz]
    spin_proj = spin_ops .* normalize(B)
    E, V = eigen(cef_hamiltonian(ion,cefparams;B=B,method=method))
    E .-= minimum(E)
    @eachrow! dfcalc begin
        @newcol :CHI_CALC::Vector{Float64}
        chi0=calc_chialphaalpha(Ep=E,Vp=V,op_alpha=spin_proj[1],T=:T,mode=mode)+
            calc_chialphaalpha(Ep=E,Vp=V,op_alpha=spin_proj[2],T=:T,mode=mode)+
            calc_chialphaalpha(Ep=E,Vp=V,op_alpha=spin_proj[3],T=:T,mode=mode)
        if iszero(lmbda)
            :CHI_CALC=chi0
        else
            :CHI_CALC=chi0/(1.0-chi0*lmbda)
        end
    end
    dfcalc[:,:CHI_CALC]*=ion.gj^2*unit_factor
    return nothing
end


function cef_susceptibility_crystal!(lfield::local_env, dfcalc::DataFrame;B::Vector{<:Real},lmbda::Real=0.0,units::Symbol=:CGS,method::Symbol=:O,mode::Function=real)::Nothing
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_susceptibility_crystal!(lfield.ion,lfield.cefparams,dfcalc;B,lmbda,units,method,mode)
    return nothing
end


"""
    cef_susceptibility_powder!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; lmbda=0.0, units=:CGS, method=:O, mode=real)
    cef_susceptibility_powder!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Zero-field powder-averaged susceptibility
``\\chi = (\\chi_{xx}+\\chi_{yy}+\\chi_{zz})/3`` at the temperatures in column
`dfcalc.T` (K), written to a new column `CHI_CALC`. Keywords as in
[`cef_susceptibility_crystal!`](@ref).
"""
function cef_susceptibility_powder!(ion::mag_ion,cefparams::DataFrame,dfcalc::DataFrame;lmbda::Real=0.0,units::Symbol=:CGS,method::Symbol=:O,mode::Function=real)::Nothing
    unit_factor = chi_units(units)
    E, V = eigen(cef_hamiltonian(ion,cefparams;method=method))
    E .-= minimum(E)
    @eachrow! dfcalc begin
        @newcol :CHI_CALC::Vector{Float64}
        chixx = calc_chialphaalpha(op_alpha=ion.Jx,Ep=E,Vp=V,T=:T,mode=mode)
        chiyy = calc_chialphaalpha(op_alpha=ion.Jy,Ep=E,Vp=V,T=:T,mode=mode)
        chizz = calc_chialphaalpha(op_alpha=ion.Jz,Ep=E,Vp=V,T=:T,mode=mode)
        if iszero(lmbda)
            chitot=(chixx+chiyy+chizz)/3.0
        else
            chi0=(chixx+chiyy+chizz)/3.0
            chitot=chi0/(1.0 - chi0*lmbda)
        end
        :CHI_CALC=chitot
    end
    dfcalc[:,:CHI_CALC]*=ion.gj^2*unit_factor
    return nothing
end


function cef_susceptibility_powder!(lfield::local_env,dfcalc::DataFrame;lmbda::Real=0.0,units::Symbol=:CGS,method::Symbol=:O,mode::Function=real)::Nothing
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_susceptibility_powder!(lfield.ion,lfield.cefparams,dfcalc;lmbda,units,method,mode)
    return nothing
end