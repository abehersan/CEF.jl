"""
    partition_function(E::Vector{Float64}, T::Real) -> Float64

Canonical partition function ``Z = \\sum_p e^{-E_p/k_B T}`` for energies `E` in
meV (measured from the ground state) and temperature `T` in K. Returns `1.0`
for ``T \\to 0``.
"""
function partition_function(Ep::Vector{Float64}, T::Real)::Float64
    if isapprox(T,0.0,atol=PREC)
        return 1.0
    else
        Z = 0.0
        @inbounds for i in eachindex(Ep)
            Z += exp( -Ep[i]/(kB*T) )
        end
        return Z
    end
end


"""
    population_factor(E::Vector{Float64}, T::Real) -> Vector{Float64}

Boltzmann occupation ``n_p = e^{-E_p/k_B T}/Z`` of each level (meV, K). At
``T \\to 0`` only the first level (assumed to be the ground state) is occupied.
"""
function population_factor(Ep::Vector{Float64}, T::Real)::Vector{Float64}
    np = similar(Ep)
    if isapprox(T,0.0,atol=PREC)
        np[1] = 1.0
        np[2:end] .= 0.0
        return np
    else
        Z = partition_function(Ep, T)
        @inbounds for i in eachindex(np)
            np[i] = exp( -Ep[i]/(kB*T) ) / Z
        end
        return np
    end
end


"""
    thermal_average(; Ep, Vp, op, T, mode=real) -> Float64

Thermal expectation value ``\\langle A \\rangle_T = \\sum_p n_p \\langle p|A|p\\rangle``
of the operator `op`, given eigenvalues `Ep` (meV) and eigenvectors `Vp`
(as columns) of the Hamiltonian at temperature `T` (K). `mode` (`real`, `imag`,
`abs`, …) is applied to the complex result.
"""
function thermal_average(; Ep::Vector{Float64}, Vp::Matrix{ComplexF64}, op::Matrix{ComplexF64}, T::Real, mode::Function=real)::Float64
    tav::ComplexF64 = 0.0
    np = population_factor(Ep, T)
    @views @inbounds for i in eachindex(Ep)
        if isapprox(np[i], 0.0, atol=PREC)
            continue
        else
            tav += dot(Vp[:, i], op, Vp[:, i]) * np[i]
        end
    end
    return mode(tav)
end