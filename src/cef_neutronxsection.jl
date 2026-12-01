"""
    TAS_resfunc(E, Epeak, width=E -> 0.2/(2√(2 ln 2))) -> Float64

Default instrumental resolution: a unit-area Gaussian centred at `Epeak` with
standard deviation `width(E)` (default: constant 0.2 meV FWHM).
"""
function TAS_resfunc(E::Float64, Epeak::Float64, width::Function=x->0.2/(2*sqrt(2*log(2))))::Float64
    return gauss(x=E, mu=Epeak, A=1.0, sigma=width(E))
end


"""
    gauss(; x, A, mu, sigma) -> Float64

Normalized Gaussian with integrated area `A`, centre `mu` and standard
deviation `sigma`.
"""
function gauss(; x::Real, A::Real, mu::Real, sigma::Real)::Float64
    return (A/(sqrt(2pi)*sigma))*exp(-(x-mu)^2/(2*sigma^2))
end


"""
    lorentz(; x, A, mu, gamma) -> Float64

Normalized Lorentzian with integrated area `A`, centre `mu` and half width at
half maximum `gamma`.
"""
function lorentz(; x::Real, A::Real, mu::Real, gamma::Real)::Float64
    return (A/pi)*(gamma/((x-mu)^2+gamma^2))
end


"""
    dipolar_formfactor(ion::mag_ion, Q::Real) -> Float64
    dipolar_formfactor(ff_coeff_j0, ff_coeff_j2, gj::Real, Q::Real) -> Float64

Magnetic form factor in the dipole approximation,
```math
F(Q) = \\langle j_0(s)\\rangle + \\frac{2-g_J}{g_J}\\langle j_2(s)\\rangle,
\\qquad s = \\frac{Q}{4\\pi},
```
for momentum transfer `Q` in Å⁻¹, with
``\\langle j_0\\rangle = A e^{-a s^2} + B e^{-b s^2} + C e^{-c s^2} + D`` and
``\\langle j_2\\rangle = s^2(A e^{-a s^2} + B e^{-b s^2} + C e^{-c s^2} + D)``.
"""
function dipolar_formfactor(ff_coeff_j0,ff_coeff_j2,gj::Real,Q::Real)::Float64
    A_j0, a_j0, B_j0, b_j0, C_j0, c_j0, D_j0 = ff_coeff_j0
    A_j2, a_j2, B_j2, b_j2, C_j2, c_j2, D_j2 = ff_coeff_j2
    s = Q / 4pi
    ff_j0 = A_j0 * exp(-a_j0*s^2) + B_j0 * exp(-b_j0*s^2) + C_j0 * exp(-c_j0*s^2) + D_j0
    ff_j2 = A_j2*s^2 * exp(-a_j2*s^2) + B_j2*s^2 * exp(-b_j2*s^2) + C_j2*s^2 * exp(-c_j2*s^2) + D_j2*s^2
    return ff_j0 + ((2.0-gj)/gj) * ff_j2
end


function dipolar_formfactor(ion::mag_ion, Q::Real)::Float64
    return dipolar_formfactor(ion.ff_coeff_j0,ion.ff_coeff_j2,ion.gj,Q)
end


"""
    calc_polmatrix(Q::Vector{Float64}) -> Matrix{Float64}

Polarization factor ``\\delta_{\\alpha\\beta} - \\hat{Q}_\\alpha\\hat{Q}_\\beta`` of
magnetic neutron scattering for a Cartesian scattering vector `Q`.
"""
function calc_polmatrix(Qcart::Vector{Float64})::Matrix{Float64}
    polmat=zeros(Float64,(3,3))
    Qhat=Qcart/sqrt(dot(Qcart,Qcart))
    polmat[1,1]=1.0-Qhat[1]*Qhat[1]
    polmat[1,2]=0.0-Qhat[1]*Qhat[2]
    polmat[1,3]=0.0-Qhat[1]*Qhat[3]
    polmat[2,1]=0.0-Qhat[2]*Qhat[1]
    polmat[2,2]=1.0-Qhat[2]*Qhat[2]
    polmat[2,3]=0.0-Qhat[2]*Qhat[3]
    polmat[3,1]=0.0-Qhat[3]*Qhat[1]
    polmat[3,2]=0.0-Qhat[3]*Qhat[2]
    polmat[3,3]=1.0-Qhat[3]*Qhat[3]
    return polmat
end


function calc_transitions(ion::mag_ion, i::Int64, Vp::Matrix{ComplexF64})::Vector{VEC{9}}
    SIGMAS = VEC{9}[]
    @views @inbounds for j in 1:size(Vp, 1) # adjoint(Jalpha)=Jalpha (alpha in x,y,z)
        sxx = real( dot( Vp[:, i], ion.Jx, Vp[:, j] ) * dot( Vp[:, j], ion.Jx, Vp[:, i] ) )
        sxy = real( dot( Vp[:, i], ion.Jx, Vp[:, j] ) * dot( Vp[:, j], ion.Jy, Vp[:, i] ) )
        sxz = real( dot( Vp[:, i], ion.Jx, Vp[:, j] ) * dot( Vp[:, j], ion.Jz, Vp[:, i] ) )
        syx = real( dot( Vp[:, i], ion.Jy, Vp[:, j] ) * dot( Vp[:, j], ion.Jx, Vp[:, i] ) )
        syy = real( dot( Vp[:, i], ion.Jy, Vp[:, j] ) * dot( Vp[:, j], ion.Jy, Vp[:, i] ) )
        syz = real( dot( Vp[:, i], ion.Jy, Vp[:, j] ) * dot( Vp[:, j], ion.Jz, Vp[:, i] ) )
        szx = real( dot( Vp[:, i], ion.Jz, Vp[:, j] ) * dot( Vp[:, j], ion.Jx, Vp[:, i] ) )
        szy = real( dot( Vp[:, i], ion.Jz, Vp[:, j] ) * dot( Vp[:, j], ion.Jy, Vp[:, i] ) )
        szz = real( dot( Vp[:, i], ion.Jz, Vp[:, j] ) * dot( Vp[:, j], ion.Jz, Vp[:, i] ) )
        push!(SIGMAS, [sxx, sxy, sxz, syx, syy, syz, szx, szy, szz])
    end
    return SIGMAS
end


function calc_polarizedspectrum_xtal(ion::mag_ion, Ep::Vector{Float64}, Vp::Matrix{ComplexF64}, Qcart::Vector{<:Real}, T::Real)::Vector{VEC{10}}
    np=population_factor(Ep, T)
    ffactor=dipolar_formfactor(ion, norm(Qcart))
    polfactors=reshape(calc_polmatrix(Qcart), 9)
    NXS = VEC{10}[]
    @inbounds for i in eachindex(Ep)
        if isapprox(np[i], 0.0, atol=PREC)
            continue
        end
        sigmas = calc_transitions(ion, i, Vp)
        @inbounds for j in eachindex(Ep)
            dE = -(Ep[i] - Ep[j])
            NINT = CC*abs2(ffactor*ion.gj)*np[i]*(polfactors .* sigmas[j])
            if dE < 0.0     # detailed balance
                NINT *= exp( -abs(dE)/(kB*T) )
            end
            push!(NXS, [dE, NINT...])
        end
    end
    return NXS
end


function calc_neutronspectrum_xtal(ion::mag_ion, Ep::Vector{Float64}, Vp::Matrix{ComplexF64}, Qcart::Vector{<:Real}, T::Real)::Vector{VEC{2}}
    np=population_factor(Ep, T)
    ffactor=dipolar_formfactor(ion, norm(Qcart))
    polfactors=reshape(calc_polmatrix(Qcart), 9)
    NXS = VEC{2}[]
    @inbounds for i in eachindex(Ep)
        if isapprox(np[i], 0.0, atol=PREC)
            continue
        end
        sigmas = calc_transitions(ion, i, Vp)
        @inbounds for j in eachindex(Ep)
            dE = -(Ep[i] - Ep[j])
            NINT = CC*abs2(ffactor*ion.gj)*np[i]*dot(polfactors, sigmas[j])
            if dE < 0.0     # detailed balance
                NINT *= exp( -abs(dE)/(kB*T) )
            end
            push!(NXS, [dE, NINT])
        end
    end
    return NXS
end


function calc_neutronspectrum_powd(ion::mag_ion, Ep::Vector{Float64}, Vp::Matrix{ComplexF64}, Qlen::Real, T::Real)::Vector{VEC{2}}
    np = population_factor(Ep, T)
    ffactor = dipolar_formfactor(ion, Qlen)
    NXS = VEC{2}[]
    @inbounds for i in eachindex(Ep)
        if isapprox(np[i], 0.0, atol=PREC)
            continue
        end
        sigmas = calc_transitions(ion, i, Vp)
        @inbounds for j in eachindex(Ep)
            dE = -(Ep[i] - Ep[j])
            NINT = CC*abs2(ffactor*ion.gj)*np[i]*(2.0/3.0)*sum(sigmas[j])
            if dE < 0.0     # detailed balance
                NINT *= exp( -abs(dE)/(kB*T) )
            end
            push!(NXS, [dE, NINT])
        end
    end
    return NXS
end


function simulate_Escan(NXS::Vector{VEC{2}}, Es::AbstractVector, R::Function=TAS_resfunc)::Vector{Float64}
    Is = zeros(length(Es))
    @inbounds for i in eachindex(Es)
        @inbounds for j in eachindex(NXS)
            E, I = NXS[j]
            Is[i] += I * R(Es[i], E)
        end
    end
    return Is
end


# Shared input handling of the single-crystal neutron routines
function _xtal_neutron_inputs(ion, cefparams, dfcalc, T, B, method, fname)
    example = "cef_table(EN=range(-2, 10, 400), T=5.0)"
    require_columns(dfcalc, (:EN,), fname; example=example)
    temp = constvar(dfcalc, :T, T, fname; example=example)
    field = nrow(dfcalc) == 0 ? zeros(3) :
            first(fieldvec(dfcalc, B, fname; constant=true, default=zeros(3), example=example))
    E, V = eigen(cef_hamiltonian(ion, cefparams; B=field, method=method))
    E .-= minimum(E)
    return E, V, temp
end


"""
    cef_polarizedxsection_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; Qcart, T=nothing, B=nothing, resfunc=TAS_resfunc, method=:EO)

Like [`cef_neutronxsection_crystal!`](@ref) but keeps the nine Cartesian
components ``\\alpha\\beta`` of the cross section separately, in columns
`Ixx_CALC`, `Ixy_CALC`, …, `Izz_CALC`. Inputs as in
[`cef_neutronxsection_crystal!`](@ref).
"""
function cef_polarizedxsection_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                                        Qcart::Vector{<:Real}, T::Union{Real,Nothing}=nothing,
                                        B::Union{AbstractVector{<:Real},Nothing}=nothing,
                                        resfunc::Function=TAS_resfunc, method::Symbol=:EO)::Nothing
    E, V, temp = _xtal_neutron_inputs(ion, cefparams, dfcalc, T, B, method, "cef_polarizedxsection_crystal!")
    NINT = calc_polarizedspectrum_xtal(ion, E, V, Qcart, temp)
    EN = dfcalc.EN
    I = zeros(length(EN), 9)
    @inbounds for i in eachindex(EN), j in eachindex(NINT)
        Ej = NINT[j][1]
        w = resfunc(EN[i], Ej)
        for k in 1:9
            I[i, k] += NINT[j][k+1] * w
        end
    end
    for (k, c) in enumerate((:Ixx_CALC, :Ixy_CALC, :Ixz_CALC, :Iyx_CALC, :Iyy_CALC,
                             :Iyz_CALC, :Izx_CALC, :Izy_CALC, :Izz_CALC))
        dfcalc[!, c] = I[:, k]
    end
    return nothing
end


function cef_polarizedxsection_crystal!(pcm::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    isempty(pcm.cefparams) && calc_cefparams!(pcm)
    cef_polarizedxsection_crystal!(pcm.ion, pcm.cefparams, dfcalc; kwargs...)
    return nothing
end


"""
    cef_neutronxsection_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; Qcart, T=nothing, B=nothing, resfunc=TAS_resfunc, method=:EO)
    cef_neutronxsection_crystal!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Unpolarized magnetic neutron cross section of crystal-field transitions for a
single crystal, evaluated on the energy-transfer grid in column `EN` (meV) and
written to a new column `I_CALC` (barn sr⁻¹ meV⁻¹ per ion):
```math
\\frac{d^2\\sigma}{d\\Omega\\,dE} \\propto \\big(g_J F(Q)\\big)^2
\\sum_{\\alpha\\beta}(\\delta_{\\alpha\\beta}-\\hat Q_\\alpha \\hat Q_\\beta)
\\sum_{pp'} n_p\\,\\langle p|J_\\alpha|p'\\rangle\\langle p'|J_\\beta|p\\rangle\\,
R(E, E_{p'}-E_p).
```

# Inputs
- Column `EN`: energy transfer (meV), required.
- `T`: temperature (K), keyword `T=…` or a column with a single value.
- Field (optional, default zero): keyword `B=[Bx, By, Bz]` (Tesla) or columns
  `Bx`, `By`, `Bz` with a single value.

Build a suitable table with [`cef_table`](@ref), e.g.
`cef_table(EN=range(-2, 10, 400), T=5.0)`. For several temperatures, loop over
`groupby(df, :T)`.

# Keywords
- `Qcart`: scattering vector in Cartesian coordinates (Å⁻¹), e.g. from [`calc_Qcart`](@ref).
- `resfunc`: resolution function `(E, Epeak) -> weight`, see [`CEF.TAS_resfunc`](@ref).
- `method`: Stevens-operator convention, see [`cef_hamiltonian`](@ref).
"""
function cef_neutronxsection_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                                      Qcart::Vector{<:Real}, T::Union{Real,Nothing}=nothing,
                                      B::Union{AbstractVector{<:Real},Nothing}=nothing,
                                      resfunc::Function=TAS_resfunc, method::Symbol=:EO)::Nothing
    E, V, temp = _xtal_neutron_inputs(ion, cefparams, dfcalc, T, B, method, "cef_neutronxsection_crystal!")
    NINT = calc_neutronspectrum_xtal(ion, E, V, Qcart, temp)
    dfcalc[!, :I_CALC] = round.(simulate_Escan(NINT, dfcalc.EN, resfunc), digits=SDIG)
    return nothing
end


function cef_neutronxsection_crystal!(pcm::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    isempty(pcm.cefparams) && calc_cefparams!(pcm)
    cef_neutronxsection_crystal!(pcm.ion, pcm.cefparams, dfcalc; kwargs...)
    return nothing
end


"""
    cef_neutronxsection_powder!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; Q=nothing, T=nothing, resfunc=TAS_resfunc, method=:EO)
    cef_neutronxsection_powder!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Powder-averaged unpolarized magnetic neutron cross section in zero field. The
orientational average replaces the polarization factor by
``\\tfrac{2}{3}\\delta_{\\alpha\\beta}``. The result is written to a new column
`I_CALC`.

# Inputs
- Column `EN`: energy transfer (meV), required.
- `Q`: momentum transfer (Å⁻¹), keyword `Q=…` or a column with a single value.
- `T`: temperature (K), keyword `T=…` or a column with a single value.

Build a suitable table with [`cef_table`](@ref), e.g.
`cef_table(EN=range(-12, 12, 300), Q=2.55, T=10.0)`. For several `Q` or `T`
values, loop over `groupby(df, [:Q, :T])`.

# Examples
```julia
yb  = single_ion("Yb3+")
blm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5, "B60" => 6.412e-7, "B66" => -8.324e-6))
df  = cef_table(EN = range(-12, 12, 300), Q = 2.55, T = [10.0, 50.0, 200.0])
for g in groupby(df, :T)
    cef_neutronxsection_powder!(yb, blm, g)
end
```
"""
function cef_neutronxsection_powder!(ion::mag_ion, cefparams::DataFrame, dfcalc::AbstractDataFrame;
                                     Q::Union{Real,Nothing}=nothing, T::Union{Real,Nothing}=nothing,
                                     resfunc::Function=TAS_resfunc, method::Symbol=:EO)::Nothing
    fname = "cef_neutronxsection_powder!"
    example = "cef_table(EN=range(-12, 12, 300), Q=2.55, T=10.0)"
    require_columns(dfcalc, (:EN,), fname; example=example)
    q = constvar(dfcalc, :Q, Q, fname; example=example)
    temp = constvar(dfcalc, :T, T, fname; example=example)
    E, V = eigen(cef_hamiltonian(ion, cefparams; method=method))
    E .-= minimum(E)
    NINT = calc_neutronspectrum_powd(ion, E, V, q, temp)
    dfcalc[!, :I_CALC] = round.(simulate_Escan(NINT, dfcalc.EN, resfunc), digits=SDIG)
    return nothing
end


function cef_neutronxsection_powder!(pcm::local_env, dfcalc::AbstractDataFrame; kwargs...)::Nothing
    isempty(pcm.cefparams) && calc_cefparams!(pcm)
    cef_neutronxsection_powder!(pcm.ion, pcm.cefparams, dfcalc; kwargs...)
    return nothing
end


"""
    calc_Qcart(Qrlu::Vector, pcm::local_env) -> Vector{Float64}
    calc_Qcart(Qrlu::Vector, lparams::Vector) -> Vector{Float64}

Convert a scattering vector from reciprocal-lattice units ``(h, k, l)`` to
Cartesian coordinates (Å⁻¹), ``\\mathbf{Q} = h\\mathbf{a}^* + k\\mathbf{b}^* + l\\mathbf{c}^*``,
using the lattice of `pcm` or the lattice parameters `[a, b, c, α, β, γ]`.
"""
function calc_Qcart(Qrlu::Vector{<:Real},pcm::local_env)::Vector{Float64}
    as=pcm.rlattvecs[:,1]
    bs=pcm.rlattvecs[:,2]
    cs=pcm.rlattvecs[:,3]
    Qcart=Qrlu[1]*as .+ Qrlu[2]*bs .+ Qrlu[3]*cs
    return Qcart
end


function calc_Qcart(Qrlu::Vector{<:Real},lparams::Vector{<:Real})::Vector{Float64}
    _,rlattvecs=lattice_vectors(lparams...)
    as=rlattvecs[:,1]
    bs=rlattvecs[:,2]
    cs=rlattvecs[:,3]
    Qcart=Qrlu[1]*as .+ Qrlu[2]*bs .+ Qrlu[3]*cs
    return Qcart
end