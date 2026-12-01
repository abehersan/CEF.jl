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
        @error "Units $units not understood. Use one of either :SI, :CGS or :ATOMIC"
    end
end


"""
    cef_magneticmoment_crystal!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; NJ=0.0, T=1.0, units=:ATOMIC, method=:O, mode=real)
    cef_magneticmoment_crystal!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Single-crystal magnetization ``M = g_J\\langle \\mathbf{J}\\rangle_T`` for each
row of `dfcalc`, which must contain field columns `Bx`, `By`, `Bz` (Tesla). The
result (sum of the ``x, y, z`` components) is written to a new column `M_CALC`.

# Keywords
- `T`: temperature in K.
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
df  = DataFrame(Bx = 0.0, By = 0.0, Bz = range(0, 12, 100))
cef_magneticmoment_crystal!(yb, blm, df; T = 2.0)
```
"""
function cef_magneticmoment_crystal!(ion::mag_ion,cefparams::DataFrame,dfcalc::DataFrame;NJ::Real=0.0,T::Real=1.0,units::Symbol=:ATOMIC,method::Symbol=:O,mode::Function=real)
    unit_factor=mag_units(units)
    @eachrow! dfcalc begin
        @newcol :M_CALC::Vector{Float64}
        extfield=[:Bx,:By,:Bz]
        E,V=eigen(cef_hamiltonian(ion,cefparams;B=extfield,method=method))
        E .-= minimum(E)
        mux=thermal_average(Ep=E,Vp=V,op=ion.Jx,T=T,mode=mode)
        muy=thermal_average(Ep=E,Vp=V,op=ion.Jy,T=T,mode=mode)
        muz=thermal_average(Ep=E,Vp=V,op=ion.Jz,T=T,mode=mode)
        if iszero(NJ)
            mutot=mux+muy+muz
        else
            beff=extfield .+ (NJ/(ion.gj*muB)^2)*[mux,muy,muz] # molecular field
            E,V=eigen(cef_hamiltonian(ion,cefparams;B=beff,method=method))
            E .-= minimum(E)
            muxp=thermal_average(Ep=E,Vp=V,op=ion.Jx,T=T,mode=mode)
            muyp=thermal_average(Ep=E,Vp=V,op=ion.Jy,T=T,mode=mode)
            muzp=thermal_average(Ep=E,Vp=V,op=ion.Jz,T=T,mode=mode)
            mutot=muxp+muyp+muzp
        end
        :M_CALC=mutot
    end
    dfcalc[:,:M_CALC]*=(ion.gj*unit_factor)
    return nothing
end


function cef_magneticmoment_crystal!(lfield::local_env,dfcalc::DataFrame;NJ::Real=0.0,T::Real=1.0,units::Symbol=:ATOMIC,method::Symbol=:O,mode::Function=real)
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_magneticmoment_crystal!(lfield.ion,lfield.cefparams,dfcalc;NJ,T,units,method,mode)
    return nothing
end


"""
    cef_magneticmoment_powder!(ion::mag_ion, cefparams::DataFrame, dfcalc::DataFrame; NJ=0.0, T=1.0, units=:ATOMIC, method=:O, mode=real)
    cef_magneticmoment_powder!(pcm::local_env, dfcalc::DataFrame; kwargs...)

Powder-averaged magnetization, approximated as the mean of the longitudinal
moments for a field of magnitude `dfcalc.B` (Tesla) applied along ``x``, ``y``
and ``z``. The result is written to a new column `M_CALC`.

Keywords as in [`cef_magneticmoment_crystal!`](@ref).
"""
function cef_magneticmoment_powder!(ion::mag_ion,cefparams::DataFrame,dfcalc::DataFrame;NJ::Real=0.0,T::Real=1.0,units::Symbol=:ATOMIC,method::Symbol=:O,mode::Function=real)
    unit_factor = mag_units(units)
    @eachrow! dfcalc begin
        @newcol :M_CALC::Vector{Float64}
        E,V=eigen(cef_hamiltonian(ion,cefparams; B=[:B,0.0,0.0],method=method))
        E .-= minimum(E)
        mux=thermal_average(Ep=E,Vp=V,op=ion.Jx,T=T,mode=mode)

        E,V=eigen(cef_hamiltonian(ion,cefparams; B=[0.0,:B,0.0],method=method))
        E .-= minimum(E)
        muy=thermal_average(Ep=E,Vp=V,op=ion.Jy,T=T,mode=mode)

        E,V=eigen(cef_hamiltonian(ion,cefparams; B=[0.0,0.0,:B],method=method))
        E .-= minimum(E)
        muz=thermal_average(Ep=E,Vp=V,op=ion.Jz,T=T,mode=mode)

        if iszero(NJ)
            :M_CALC=(mux+muy+muz)/3.0
        else
            bmf=(NJ/(ion.gj*muB)^2)*norm([mux,muy,muz]) # molecular field
            E,V=eigen(cef_hamiltonian(ion,cefparams; B=[:B+bmf*mux,0.0,0.0],method=method))
            E .-= minimum(E)
            muxp=thermal_average(Ep=E,Vp=V,op=ion.Jx,T=T,mode=mode)

            E,V=eigen(cef_hamiltonian(ion,cefparams; B=[0.0,:B+bmf*muy,0.0],method=method))
            E .-= minimum(E)
            muyp=thermal_average(Ep=E,Vp=V,op=ion.Jy,T=T,mode=mode)

            E,V=eigen(cef_hamiltonian(ion,cefparams; B=[0.0,0.0,:B+bmf*muz],method=method))
            E .-= minimum(E)
            muzp=thermal_average(Ep=E,Vp=V,op=ion.Jz,T=T,mode=mode)

            :M_CALC=(muxp+muyp+muzp)
        end
    end
    dfcalc[:,:M_CALC]*=(ion.gj*unit_factor)
    return nothing
end


function cef_magneticmoment_powder!(lfield::local_env,dfcalc::DataFrame;NJ::Real=0.0,T::Real=1.0,units::Symbol=:ATOMIC, method::Symbol=:O, mode::Function=real)
    if isempty(lfield.cefparams)
        calc_cefparams!(lfield)
    end
    cef_magneticmoment_powder!(lfield.ion,lfield.cefparams,dfcalc;NJ,T,units,method,mode)
    return nothing
end