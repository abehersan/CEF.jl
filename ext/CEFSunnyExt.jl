module CEFSunnyExt

# Bridge between Sunny.jl (crystal, symmetry, exchange, field) and the MF-RPA of
# CEF.jl. Sunny stores spin operators in the basis m = J, J-1, …, -J, CEF.jl in
# m = -J, …, J; both follow the Condon–Shortley convention, so reversing the
# basis converts between them. Sunny internals used here (Sunny 0.9):
# `sys.interactions_union` (via `interactions_homog`), the `PairCoupling` fields
# and `sys.extfield`.

using CEF
using CEF: mag_ion, exchange_bond, rpa_model, cef_hamiltonian, PREC
using DataFrames: DataFrame
using LinearAlgebra
using Sunny


"""
    reverse_basis(A) -> Matrix

Matrix `A` with rows and columns in reversed order: converts an operator between
Sunny's basis (m = J … -J) and the CEF.jl basis (m = -J … J).
"""
function reverse_basis(A::AbstractMatrix)
    return A[end:-1:1, end:-1:1]
end


function CEF.cef_system(cryst::Sunny.Crystal, ion::mag_ion, cefparams::DataFrame; atom::Integer=1,
                        method::Symbol=:O)
    return CEF.cef_system(cryst, ion, [atom => cefparams]; method=method)
end


function CEF.cef_system(cryst::Sunny.Crystal, ion::mag_ion, atom_params::AbstractVector{<:Pair};
                        method::Symbol=:O)
    if ion.J < 1
        throw(ArgumentError("cef_system: a crystal field needs J ≥ 1, got J = $(ion.J)."))
    end
    # One moment per class of symmetry-equivalent atoms; Sunny propagates it
    moments = Pair{Int, Sunny.Moment}[]
    for class in unique(cryst.classes)
        atom = findfirst(==(class), cryst.classes)
        push!(moments, atom => Sunny.Moment(s=Float64(ion.J), g=ion.gj))
    end
    sys = Sunny.System(cryst, moments, :SUN)
    # Crystal-field Hamiltonian on the given atoms; Sunny rotates it onto the
    # symmetry-equivalent atoms and checks it against the site symmetry
    for (atom, blm) in atom_params
        H = Matrix(cef_hamiltonian(ion, blm; method=method))
        Sunny.set_onsite_coupling!(sys, Matrix{ComplexF64}(reverse_basis(H)), atom)
    end
    return sys
end


function CEF.rpa_model(sys::Sunny.System, ion::mag_ion; kwargs...)
    fname = "rpa_model"
    if sys.mode != :SUN
        throw(ArgumentError("$fname: the Sunny system must be in :SUN mode (the crystal field acts on " *
                            "the full J multiplet); build it with `cef_system(cryst, ion, cefparams)`."))
    end
    if !Sunny.is_homogeneous(sys)
        throw(ArgumentError("$fname: inhomogeneous Sunny systems are not supported."))
    end
    if !isnothing(sys.ewald)
        throw(ArgumentError("$fname: long-range dipolar interactions are not supported."))
    end
    # For a reshaped system, use the original chemical cell
    if isnothing(sys.origin)
        sys0 = sys
    else
        sys0 = sys.origin
    end
    cryst = sys0.crystal
    n = Sunny.natoms(cryst)

    # Spin and g-factor must be those of the ion
    dim = Int(2 * ion.J + 1)
    for i in 1:n
        if sys0.Ns[1, 1, 1, i] != dim
            throw(ArgumentError("$fname: atom $i has spin s = $((sys0.Ns[1, 1, 1, i] - 1)/2) in the Sunny " *
                                "system, but J = $(ion.J) for $(ion.ion)."))
        end
        if !isapprox(Matrix(sys0.gs[1, 1, 1, i]), ion.gj * Matrix(1.0I, 3, 3), atol=PREC)
            throw(ArgumentError("$fname: atom $i has g = $(sys0.gs[1, 1, 1, i]) in the Sunny system, but " *
                                "g_J = $(ion.gj) for $(ion.ion); use `Moment(s=$(ion.J), g=$(ion.gj))`."))
        end
    end

    interactions = Sunny.interactions_homog(sys0)

    # Single-ion Hamiltonians, converted to the CEF.jl basis
    hamiltonians = [reverse_basis(Matrix(interactions[i].onsite)) for i in 1:n]

    # Bilinear exchange; Sunny lists every bond twice and marks one copy as "culled"
    bonds = exchange_bond[]
    for i in 1:n
        for pc in interactions[i].pair
            if pc.isculled
                continue
            end
            if !iszero(pc.biquad) || !isempty(pc.general.data)
                throw(ArgumentError("$fname: only bilinear exchange is supported, but bond $(pc.bond) has " *
                                    "a biquadratic or general pair coupling."))
            end
            if pc.bilin isa Number
                J = pc.bilin * Matrix(1.0I, 3, 3)
            else
                J = Matrix(pc.bilin)
            end
            push!(bonds, exchange_bond(pc.bond.i, pc.bond.j, collect(pc.bond.n), J))
        end
    end

    # Field: Sunny stores B μ_B (meV); CEF.jl works in Tesla with H_Z = -g_J μ_B B·J
    # (moments along the field). Both describe moments parallel to B.
    meV_per_tesla = Sunny.Units(:meV, :angstrom).T
    fields = Vector{Float64}[]
    for i in 1:n
        Bcells = sys0.extfield[:, :, :, i]
        for B in Bcells
            if !isapprox(B, Bcells[1], atol=PREC)
                throw(ArgumentError("$fname: the field must be the same in every unit cell."))
            end
        end
        push!(fields, collect(Bcells[1]) / meV_per_tesla)
    end

    positions = [collect(r) for r in cryst.positions]
    return rpa_model(ion, Matrix(cryst.latvecs), positions, hamiltonians, bonds; fields=fields, kwargs...)
end

end # module
