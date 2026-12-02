# ============================================================================
# Crystal-field excitons in the mean-field random-phase approximation (MF-RPA)
#
#   H = Σ_s H_CEF(s) - g_J μ_B Σ_s B·J_s + Σ_bonds J_i·𝒥_b·J_j     (each bond once)
#   𝒥^{ss'}(Q) = Σ_{bonds s→s'} 𝒥_b exp(-i Q·d_b),  d_b = r_s' + n - r_s
#   χ(Q,ω) = [1 + χ⁰(ω) 𝒥(Q)]⁻¹ χ⁰(ω)                (3n×3n, n ions per cell)
#
# The RPA equation is solved by direct matrix inversion at every (Q, E).
# ============================================================================


"""
    exchange_bond(i, j, n, J)

One exchange bond of an [`rpa_model`](@ref): from atom `i` of the unit cell to
atom `j` in the cell displaced by the integer lattice vector `n`, with the 3×3
exchange matrix `J` (meV) in the convention ``H = \\mathbf{J}_i^T\\,\\mathsf{J}\\,\\mathbf{J}_j``
(positive = antiferromagnetic), counted once per bond. A number `J` means the
isotropic (Heisenberg) coupling `J*I`.
"""
struct exchange_bond
    i::Int
    j::Int
    n::Vector{Int}
    J::Matrix{Float64}
end

function exchange_bond(i::Integer, j::Integer, n::AbstractVector{<:Integer}, J::Real)
    return exchange_bond(i, j, collect(n), Matrix{Float64}(J * I, 3, 3))
end

function exchange_bond(i::Integer, j::Integer, n::AbstractVector{<:Integer}, J::AbstractMatrix{<:Real})
    return exchange_bond(i, j, collect(n), Matrix{Float64}(J))
end


"""
    reverse_bond(b::exchange_bond) -> exchange_bond

The same bond seen from atom `j`: from `j` to `i`, offset `-n`, transposed
exchange matrix. The model stores every bond in both directions.
"""
function reverse_bond(b::exchange_bond)
    return exchange_bond(b.j, b.i, -b.n, Matrix(transpose(b.J)))
end


"""
    rpa_model

Mean-field random-phase-approximation (MF-RPA) model of interacting
crystal-field ions on a lattice, from which the dispersion of the crystal-field
excitations ("CEF excitons") and the neutron cross section are computed.

Build it from a Sunny.jl system (`using Sunny`, see [`cef_system`](@ref)),

    rpa_model(sys::Sunny.System, ion::mag_ion; T, epsilon=0.05, epsilon_el=epsilon, meanfield=true, …)

or directly,

    rpa_model(ion, latvecs, positions, hamiltonians, bonds; T, fields=nothing, epsilon=0.05, epsilon_el=epsilon, meanfield=true, …)

with `latvecs` the lattice vectors (Å) as columns, `positions` the fractional
coordinates of the `n` magnetic atoms of the unit cell, `hamiltonians` their
single-ion (crystal-field) Hamiltonians (meV, in the basis of
[`spin_operators`](@ref), e.g. from [`cef_hamiltonian`](@ref)), `bonds` a list
of [`exchange_bond`](@ref)s, each bond given once, and `fields` the magnetic
field (Tesla) at each atom (default zero).

# Hamiltonian and conventions
```math
H = \\sum_s H_\\mathrm{CEF}(s) - g_J\\mu_B\\sum_s \\mathbf{B}\\cdot\\mathbf{J}_s
  + \\sum_{\\langle ij\\rangle} \\mathbf{J}_i^T\\,\\mathsf{J}_{ij}\\,\\mathbf{J}_j ,
```
the exchange sum running once over each bond, as in Sunny.jl (positive
couplings are antiferromagnetic). The Fourier transform of the exchange is
``\\mathsf{J}^{ss'}(\\mathbf{Q}) = \\sum_{\\mathrm{bonds}\\ s\\to s'} \\mathsf{J}\\,e^{-i\\mathbf{Q}\\cdot\\mathbf{d}}``,
see [`exchange_fourier`](@ref).

In a field, the moments ``\\langle\\mathbf{J}_s\\rangle`` are found
self-consistently in mean field (`meanfield=true`), periodic with the unit
cell; each ion then sees
``H_\\mathrm{MF}(s) = H_\\mathrm{CEF}(s) - g_J\\mu_B\\mathbf{B}\\cdot\\mathbf{J}_s + \\sum_{s'}\\mathsf{J}^{ss'}(0)\\langle\\mathbf{J}_{s'}\\rangle\\cdot\\mathbf{J}_s``.
In zero field and without `initial_moments` the paramagnetic state
``\\langle\\mathbf{J}\\rangle = 0`` is used. For a magnetically ordered state
use [`calc_meanfield_structure`](@ref).

The single-ion susceptibility ``\\chi^0`` of each ion follows from the
mean-field levels (see [`rpa_chi0`](@ref)) and the RPA susceptibility is
```math
\\chi(\\mathbf{Q},\\omega) = \\big[1 + \\chi^0(\\omega)\\,\\mathsf{J}(\\mathbf{Q})\\big]^{-1}\\chi^0(\\omega),
```
a ``3n\\times3n`` matrix equation (Jensen & Mackintosh, *Rare Earth Magnetism*,
ch. 3; the McPhase `mcdisp` formalism), see [`rpa_susceptibility`](@ref).

# Keywords
- `T`: temperature (K), required.
- `epsilon`: half width (meV) of the crystal-field transitions, i.e.
  ``\\omega \\to \\omega + i\\epsilon``.
- `epsilon_el`: half width (meV) of the quasi-elastic line of degenerate levels.
- `meanfield`: solve for the moments self-consistently (default `true`).
- `initial_moments`: starting moments ``\\langle\\mathbf{J}_s\\rangle`` of the
  mean-field iteration (one 3-vector per atom); default: the single-ion moments
  in the field.
- `degtol`: levels closer than this (meV) count as degenerate (elastic);
  default `PREC`.
- `tol`, `maxiter`, `mixing`: convergence control of the mean-field loop.

The model stores the mean-field moments in `model.moments` and the levels and
states of each ion in `model.levels` and `model.states`.
"""
struct rpa_model
    ion::mag_ion
    T::Float64
    epsilon::Float64                          # half width of the transitions (meV)
    epsilon_el::Float64                       # half width of the quasi-elastic line (meV)
    degtol::Float64                           # degeneracy tolerance (meV)
    latvecs::Matrix{Float64}                  # lattice vectors (Å) as columns
    recipvecs::Matrix{Float64}                # reciprocal lattice vectors (Å⁻¹) as columns
    positions::Vector{Vector{Float64}}        # fractional coordinates of the magnetic atoms
    hamiltonians::Vector{Matrix{ComplexF64}}  # single-ion Hamiltonians (without field)
    fields::Vector{Vector{Float64}}           # field at each atom (T)
    bonds::Vector{exchange_bond}              # each input bond followed by its reverse
    moments::Vector{Vector{Float64}}          # mean-field ⟨J⟩ of each atom
    converged::Bool                           # whether the mean-field loop converged
    levels::Vector{Vector{Float64}}           # mean-field levels (meV, ground state at 0)
    states::Vector{Matrix{ComplexF64}}        # mean-field eigenstates (columns)
    transitions::Vector{Vector{Tuple{Float64, Matrix{ComplexF64}}}}  # (delta, W) of each atom, see chi0_terms
    chiel::Vector{Matrix{ComplexF64}}         # elastic (Curie) tensor of each atom
end


function rpa_model(ion::mag_ion, latvecs::AbstractMatrix{<:Real}, positions::AbstractVector,
                   hamiltonians::AbstractVector, bonds::AbstractVector;
                   T::Real, fields=nothing, epsilon::Real=0.05, epsilon_el::Real=epsilon,
                   meanfield::Bool=true, initial_moments=nothing, degtol::Real=PREC,
                   tol::Real=1e-9, maxiter::Integer=1000, mixing::Real=0.5)
    # --- check the input
    if T < CUTOFF
        throw(ArgumentError("rpa_model: the temperature must be positive, got T=$T."))
    end
    if epsilon < CUTOFF || epsilon_el < CUTOFF
        throw(ArgumentError("rpa_model: the widths epsilon and epsilon_el must be positive."))
    end
    if size(latvecs) != (3, 3)
        throw(ArgumentError("rpa_model: `latvecs` must be a 3×3 matrix."))
    end
    n = length(positions)
    if n == 0
        throw(ArgumentError("rpa_model: at least one magnetic atom is needed."))
    end
    if length(hamiltonians) != n
        throw(ArgumentError("rpa_model: $(length(hamiltonians)) Hamiltonians for $n atoms."))
    end
    dim = Int(2 * ion.J + 1)
    for h in hamiltonians
        if size(h) != (dim, dim)
            throw(ArgumentError("rpa_model: the Hamiltonians must be $(dim)×$(dim) for J = $(ion.J)."))
        end
        if !isapprox(Matrix(h), Matrix(h)', atol=PREC)
            throw(ArgumentError("rpa_model: the single-ion Hamiltonians must be Hermitian."))
        end
    end
    if isnothing(fields)
        fieldlist = [zeros(3) for s in 1:n]
    else
        fieldlist = [Float64.(collect(f)) for f in fields]
    end
    if length(fieldlist) != n
        throw(ArgumentError("rpa_model: $(length(fieldlist)) fields for $n atoms."))
    end
    if !isnothing(initial_moments) && length(initial_moments) != n
        throw(ArgumentError("rpa_model: $(length(initial_moments)) initial moments for $n atoms."))
    end

    # --- lattice
    lat = Matrix{Float64}(latvecs)
    pos = [Float64.(collect(p)) for p in positions]
    hams = [Matrix{ComplexF64}(Matrix(h)) for h in hamiltonians]

    # --- bonds, stored in both directions
    allbonds = exchange_bond[]
    for b in bonds
        if !(1 <= b.i <= n && 1 <= b.j <= n)
            throw(ArgumentError("rpa_model: bond $(b.i) → $(b.j) refers to an atom outside 1:$n."))
        end
        if b.i == b.j && iszero(b.n)
            throw(ArgumentError("rpa_model: a bond cannot connect an atom to itself."))
        end
        push!(allbonds, b)
        push!(allbonds, reverse_bond(b))
    end

    # --- mean-field moments (needed in a field or for an ordered starting point)
    has_field = any(f -> norm(f) > CUTOFF, fieldlist)
    if meanfield && (has_field || !isnothing(initial_moments))
        if isnothing(initial_moments)
            start = [thermal_J(ion, hams[s] + Matrix(H_zeeman(ion, fieldlist[s])), T) for s in 1:n]
        else
            start = [Float64.(collect(m)) for m in initial_moments]
        end
        moments, converged = solve_meanfield(ion, hams, fieldlist, allbonds, T, start, tol, maxiter, mixing)
        if !converged
            @warn "rpa_model: the mean-field moments did not converge in $maxiter iterations; " *
                  "try a smaller `mixing` or a larger `maxiter`."
        end
    else
        moments = [zeros(3) for s in 1:n]
        converged = true
    end

    return build_rpa_model(ion, T, epsilon, epsilon_el, degtol, lat, pos, hams, fieldlist, allbonds,
                           moments, converged)
end


"""
    build_rpa_model(ion, T, epsilon, epsilon_el, degtol, latvecs, positions, hamiltonians, fields, allbonds, moments, converged) -> rpa_model

Assemble an [`rpa_model`](@ref) for given mean-field moments: diagonalize the
mean-field Hamiltonian of every atom and collect the terms of its single-ion
susceptibility. `allbonds` holds every bond in both directions.
"""
function build_rpa_model(ion::mag_ion, T, epsilon, epsilon_el, degtol, latvecs, positions, hamiltonians,
                         fields, allbonds, moments, converged)
    n = length(positions)
    recip = 2pi * Matrix(transpose(inv(latvecs)))
    levels = Vector{Vector{Float64}}(undef, n)
    states = Vector{Matrix{ComplexF64}}(undef, n)
    transitions = Vector{Vector{Tuple{Float64, Matrix{ComplexF64}}}}(undef, n)
    chiel = Vector{Matrix{ComplexF64}}(undef, n)
    for s in 1:n
        Hmf = meanfield_hamiltonian(ion, hamiltonians[s], fields[s], allbonds, moments, s)
        E, V = eigen(Hermitian(Hmf))
        E = E .- minimum(E)
        levels[s] = E
        states[s] = V
        transitions[s], chiel[s] = chi0_terms(ion, E, V, T, degtol)
    end
    return rpa_model(ion, Float64(T), Float64(epsilon), Float64(epsilon_el), Float64(degtol),
                     latvecs, recip, positions, hamiltonians, fields, allbonds, moments, converged,
                     levels, states, transitions, chiel)
end


"""
    input_bonds(model::rpa_model) -> Vector{exchange_bond}

The bonds of the model as given (each bond once), without their reverses.
"""
function input_bonds(model::rpa_model)
    return model.bonds[1:2:end]
end


"""
    rpa_model(sys::Sunny.System, ion::mag_ion; kwargs...)

Build an [`rpa_model`](@ref) from a Sunny.jl `System`; needs `using Sunny`.
"""
function rpa_model(sys, ion::mag_ion; kwargs...)
    error("rpa_model(sys, ion) needs Sunny.jl. Run `using Sunny` and build the system with " *
          "`cef_system(cryst, ion, cefparams)`.")
end


"""
    cef_system(cryst::Sunny.Crystal, ion::mag_ion, cefparams::DataFrame; atom=1, method=:O) -> Sunny.System
    cef_system(cryst::Sunny.Crystal, ion::mag_ion, atom_params::Vector{<:Pair}; method=:O) -> Sunny.System

Create a Sunny.jl `System` (`:SUN` mode, spin `ion.J`, g-factor `ion.gj`) for
the magnetic ions of the crystal `cryst`, with the crystal-field Hamiltonian
given by the Stevens parameters `cefparams` (meV, in the Cartesian frame of the
crystal) on atom `atom` and propagated by symmetry to all equivalent atoms.
For several inequivalent magnetic sites pass `[atom => cefparams, …]`.
Needs `using Sunny`.

Sunny checks that the parameters respect the point-group symmetry of the site.
Add exchange couplings with `set_exchange!(sys, J, Bond(i, j, n))` and a field
with `set_field!(sys, B .* Units(:meV, :angstrom).T)` (B in Tesla), then build
the [`rpa_model`](@ref).

All atoms of `cryst` must be magnetic; remove other atoms with Sunny's
`subcrystal(cryst, "Er3")` first.

# Examples
```julia
using CEF, Sunny
latvecs = Sunny.lattice_vectors(10.0, 10.0, 10.0, 90, 90, 90)
cryst   = Crystal(latvecs, [[1/8, 1/8, 1/8]], 227; types=["Er3"])
er      = single_ion("Er3+")
blm     = blm_dframe(Dict("B40" => -1e-3, "B44" => -5e-3, "B60" => 1e-5, "B64" => -21e-5))
sys     = cef_system(cryst, er, blm)
set_exchange!(sys, 0.01, Bond(2, 3, [0, 0, 0]))
model   = rpa_model(sys, er; T=2.0, epsilon=0.05)
```
"""
function cef_system(args...; kwargs...)
    error("cef_system needs Sunny.jl. Run `using Sunny` first.")
end


# ----------------------------------------------------------------------------
# Mean field
# ----------------------------------------------------------------------------

"""
    meanfield_hamiltonian(ion, H, field, bonds, moments, s) -> Matrix

Mean-field Hamiltonian of atom `s`: its single-ion Hamiltonian `H`, the Zeeman
term of `field` (Tesla) and the exchange field ``\\sum \\mathsf{J}\\langle\\mathbf{J}_j\\rangle``
of all bonds starting at `s` (`bonds` holds every bond in both directions).
"""
function meanfield_hamiltonian(ion::mag_ion, H::AbstractMatrix, field::AbstractVector,
                               bonds::Vector{exchange_bond}, moments::AbstractVector, s::Int)
    Hmf = Matrix{ComplexF64}(H) + Matrix(H_zeeman(ion, Vector{Float64}(field)))
    hex = zeros(3)
    for b in bonds
        if b.i == s
            hex += b.J * moments[b.j]
        end
    end
    Hmf += hex[1] * ion.Jx + hex[2] * ion.Jy + hex[3] * ion.Jz
    return Hmf
end


"""
    thermal_J(ion, H, T) -> Vector{Float64}

Thermal average ``\\langle\\mathbf{J}\\rangle`` for the Hamiltonian `H` at temperature `T`.
"""
function thermal_J(ion::mag_ion, H::AbstractMatrix, T::Real)
    E, V = eigen(Hermitian(H))
    E = E .- minimum(E)
    p = population_factor(E, T)
    m = zeros(3)
    for (k, op) in enumerate((ion.Jx, ion.Jy, ion.Jz))
        for a in eachindex(E)
            m[k] += p[a] * real(dot(V[:, a], op, V[:, a]))
        end
    end
    return m
end


"""
    solve_meanfield(ion, hams, fields, bonds, T, start, tol, maxiter, mixing) -> (moments, converged)

Self-consistent mean-field moments ``\\langle\\mathbf{J}_s\\rangle`` of all atoms,
by simple mixing iteration starting from the moments `start`:
``m \\to (1 - \\mathrm{mixing})\\,m + \\mathrm{mixing}\\,\\langle\\mathbf{J}\\rangle_{H_\\mathrm{MF}(m)}``,
until the moments change by less than `tol`.
"""
function solve_meanfield(ion::mag_ion, hams, fields, bonds, T, start, tol, maxiter, mixing)
    n = length(hams)
    moments = [copy(m) for m in start]
    for iteration in 1:maxiter
        newmoments = [thermal_J(ion, meanfield_hamiltonian(ion, hams[s], fields[s], bonds, moments, s), T)
                      for s in 1:n]
        change = maximum(norm(newmoments[s] - moments[s]) for s in 1:n)
        moments = [(1 - mixing) * moments[s] + mixing * newmoments[s] for s in 1:n]
        if change < tol
            return moments, true
        end
    end
    return moments, false
end


"""
    meanfield_free_energy(model::rpa_model) -> Float64

Mean-field free energy per magnetic ion (meV) of the state stored in `model`,
```math
F = \\frac{1}{n}\\Big[\\sum_s -k_BT\\ln \\mathrm{Tr}\\, e^{-H_\\mathrm{MF}(s)/k_BT}
    - \\sum_{\\langle ij\\rangle}\\langle\\mathbf{J}_i\\rangle^T\\mathsf{J}_{ij}\\langle\\mathbf{J}_j\\rangle\\Big],
```
the second term removing the double counting of the exchange energy in the
mean-field Hamiltonians.
"""
function meanfield_free_energy(model::rpa_model)::Float64
    n = length(model.positions)
    F = 0.0
    for s in 1:n
        Hmf = meanfield_hamiltonian(model.ion, model.hamiltonians[s], model.fields[s], model.bonds, model.moments, s)
        E = eigvals(Hermitian(Hmf))
        E0 = minimum(E)
        F += E0 - kB * model.T * log(sum(exp.(-(E .- E0) / (kB * model.T))))
    end
    # each bond appears twice in model.bonds: subtract half of the sum over both directions
    for b in model.bonds
        F -= 0.5 * dot(model.moments[b.i], b.J * model.moments[b.j])
    end
    return F / n
end


# ----------------------------------------------------------------------------
# Single-ion dynamical susceptibility χ⁰(ω)
# ----------------------------------------------------------------------------

"""
    chi0_terms(ion, E, V, T, degtol) -> (transitions, chiel)

Ingredients of the single-ion susceptibility of one ion with levels `E` and
states `V`:
- `transitions`: list of `(delta, W)` for every pair of non-degenerate levels
  ``a \\ne b`` with ``\\Delta = E_b - E_a`` and
  ``W_{\\alpha\\beta} = \\langle a|J_\\alpha|b\\rangle\\langle b|J_\\beta|a\\rangle(p_a - p_b)``;
- `chiel`: the elastic (Curie) tensor of degenerate levels,
  ``\\frac{1}{k_BT}\\sum_{E_a=E_b} p_a \\langle a|J_\\alpha-\\langle J_\\alpha\\rangle|b\\rangle\\langle b|J_\\beta-\\langle J_\\beta\\rangle|a\\rangle``.
"""
function chi0_terms(ion::mag_ion, E::Vector{Float64}, V::AbstractMatrix, T::Real, degtol::Real)
    p = population_factor(E, T)
    # matrix elements ⟨a|J_α|b⟩ in the eigenbasis
    Jab = [V' * Matrix(op) * V for op in (ion.Jx, ion.Jy, ion.Jz)]
    Jmean = [real(sum(p[a] * Jab[k][a, a] for a in eachindex(E))) for k in 1:3]

    transitions = Tuple{Float64, Matrix{ComplexF64}}[]
    chiel = zeros(ComplexF64, 3, 3)
    for a in eachindex(E), b in eachindex(E)
        if abs(E[b] - E[a]) <= degtol
            # degenerate levels: elastic contribution, with ⟨J⟩ subtracted
            if p[a] < CUTOFF
                continue
            end
            for alpha in 1:3, beta in 1:3
                Xa = Jab[alpha][a, b]
                Xb = Jab[beta][b, a]
                if a == b
                    Xa -= Jmean[alpha]
                    Xb -= Jmean[beta]
                end
                chiel[alpha, beta] += p[a] / (kB * T) * Xa * Xb
            end
        else
            # non-degenerate levels: inelastic transition a → b
            dp = p[a] - p[b]
            if abs(dp) < CUTOFF
                continue
            end
            W = zeros(ComplexF64, 3, 3)
            for alpha in 1:3, beta in 1:3
                W[alpha, beta] = Jab[alpha][a, b] * Jab[beta][b, a] * dp
            end
            push!(transitions, (E[b] - E[a], W))
        end
    end
    return transitions, chiel
end


"""
    rpa_chi0(model::rpa_model, E::Real) -> Vector{Matrix{ComplexF64}}

Single-ion dynamical susceptibility tensors ``\\chi^0_s(\\omega)`` (3×3, in
units of meV⁻¹ for the operators ``\\mathbf{J}``) of the `n` atoms of the unit
cell at energy transfer `E = ħω` (meV):
```math
\\chi^0_{\\alpha\\beta}(\\omega) = \\sum_{E_a\\neq E_b}
\\frac{\\langle a|J_\\alpha|b\\rangle\\langle b|J_\\beta|a\\rangle\\,(p_a-p_b)}{E_b-E_a-\\hbar\\omega-i\\epsilon}
+ \\chi^\\mathrm{el}_{\\alpha\\beta}\\,\\frac{i\\epsilon_\\mathrm{el}}{\\hbar\\omega+i\\epsilon_\\mathrm{el}},
```
with ``p_a`` the Boltzmann populations of the mean-field levels and the elastic
(Curie) term
``\\chi^\\mathrm{el}_{\\alpha\\beta} = \\frac{1}{k_BT}\\sum_{E_a=E_b} p_a
\\langle a|J_\\alpha-\\langle J_\\alpha\\rangle|b\\rangle\\langle b|J_\\beta-\\langle J_\\beta\\rangle|a\\rangle``
of degenerate levels, which gives a quasi-elastic Lorentzian of half width
``\\epsilon_\\mathrm{el}`` (McPhase convention).
"""
function rpa_chi0(model::rpa_model, E::Real)::Vector{Matrix{ComplexF64}}
    chi0s = Matrix{ComplexF64}[]
    for s in eachindex(model.positions)
        chi = model.chiel[s] * (im * model.epsilon_el / (E + im * model.epsilon_el))
        for (delta, W) in model.transitions[s]
            chi += W / (delta - E - im * model.epsilon)
        end
        push!(chi0s, chi)
    end
    return chi0s
end


"""
    chi0_matrix(model::rpa_model, E::Real) -> Matrix{ComplexF64}

The single-ion susceptibilities of [`rpa_chi0`](@ref) as one block-diagonal
``3n\\times3n`` matrix, block ``s`` belonging to atom ``s``.
"""
function chi0_matrix(model::rpa_model, E::Real)
    n = length(model.positions)
    chi0s = rpa_chi0(model, E)
    X0 = zeros(ComplexF64, 3n, 3n)
    for s in 1:n
        X0[3s-2:3s, 3s-2:3s] = chi0s[s]
    end
    return X0
end


# ----------------------------------------------------------------------------
# Exchange and RPA susceptibility
# ----------------------------------------------------------------------------

"""
    exchange_fourier(model::rpa_model, q) -> Matrix{ComplexF64}

Fourier transform of the exchange interaction,
``\\mathsf{J}^{ss'}(\\mathbf{Q}) = \\sum_{\\mathrm{bonds}\\ s\\to s'} \\mathsf{J}\\,
e^{-i\\mathbf{Q}\\cdot(\\mathbf{r}_{s'}+\\mathbf{n}-\\mathbf{r}_s)}``, as a Hermitian
``3n\\times3n`` matrix of 3×3 blocks (meV), for the wavevector `q` in
reciprocal-lattice units of the model's unit cell. Every bond enters in both
directions, so for a Bravais lattice with a Heisenberg coupling ``J`` to ``z``
neighbours ``\\mathsf{J}(0) = zJ``. The sign convention is that of the
Hamiltonian in [`rpa_model`](@ref) (positive = antiferromagnetic).
"""
function exchange_fourier(model::rpa_model, q::AbstractVector{<:Real})::Matrix{ComplexF64}
    if length(q) != 3
        throw(ArgumentError("exchange_fourier: `q` must be a 3-vector (r.l.u.), got $q."))
    end
    Qcart = model.recipvecs * Float64.(collect(q))
    return exchange_fourier_cartesian(model, Qcart)
end


"""
    exchange_fourier_cartesian(model::rpa_model, Qcart) -> Matrix{ComplexF64}

[`exchange_fourier`](@ref) for a Cartesian wavevector `Qcart` (Å⁻¹).
"""
function exchange_fourier_cartesian(model::rpa_model, Qcart::AbstractVector{<:Real})
    n = length(model.positions)
    JQ = zeros(ComplexF64, 3n, 3n)
    for b in model.bonds
        d = model.latvecs * (model.positions[b.j] + b.n - model.positions[b.i])   # bond vector (Å)
        phase = exp(-im * dot(Qcart, d))
        JQ[3b.i-2:3b.i, 3b.j-2:3b.j] += b.J * phase
    end
    return JQ
end


"""
    solve_rpa(X0, JQ) -> Matrix{ComplexF64}

The RPA equation ``\\chi = [1 + \\chi^0\\,\\mathsf{J}(\\mathbf{Q})]^{-1}\\chi^0`` for the
``3n\\times3n`` matrices `X0` = ``\\chi^0(\\omega)`` and `JQ` = ``\\mathsf{J}(\\mathbf{Q})``.
"""
function solve_rpa(X0::AbstractMatrix, JQ::AbstractMatrix)
    return inv(I + X0 * JQ) * X0
end


"""
    rpa_susceptibility(model::rpa_model, q, E) -> Matrix{ComplexF64}

RPA dynamical susceptibility
``\\chi(\\mathbf{Q},\\omega) = [1 + \\chi^0(\\omega)\\,\\mathsf{J}(\\mathbf{Q})]^{-1}\\chi^0(\\omega)``
(meV⁻¹) at wavevector `q` (r.l.u. of the model's unit cell) and energy transfer
`E = ħω` (meV), as the full ``3n\\times3n`` matrix: block ``(s, s')`` is the
response of atom ``s`` to a field on atom ``s'``. Use
[`sum_sublattices`](@ref) for the 3×3 tensor per ion that enters the neutron
cross section.
"""
function rpa_susceptibility(model::rpa_model, q::AbstractVector{<:Real}, E::Real)::Matrix{ComplexF64}
    X0 = chi0_matrix(model, E)
    JQ = exchange_fourier(model, q)
    return solve_rpa(X0, JQ)
end


"""
    sum_sublattices(chi::AbstractMatrix) -> Matrix{ComplexF64}

3×3 susceptibility per ion, ``\\frac{1}{n}\\sum_{ss'}\\chi^{ss'}``, from the
``3n\\times3n`` matrix of [`rpa_susceptibility`](@ref). The phases of the atomic
positions are already part of ``\\mathsf{J}(\\mathbf{Q})``, so this plain sum is
the response to a field modulated with wavevector ``\\mathbf{Q}``, as seen by
neutrons.
"""
function sum_sublattices(chi::AbstractMatrix)
    n = size(chi, 1) ÷ 3
    total = zeros(ComplexF64, 3, 3)
    for s in 1:n, s2 in 1:n
        total += chi[3s-2:3s, 3s2-2:3s2]
    end
    return total / n
end


"""
    dynamical_structure_factor(chi, E, T) -> Matrix{ComplexF64}

``S_{\\alpha\\beta}(\\mathbf{Q},\\omega) = \\frac{1}{\\pi}\\frac{\\chi''_{\\alpha\\beta}}{1-e^{-\\hbar\\omega/k_BT}}``
from the 3×3 susceptibility per ion `chi` at energy transfer `E` (meV), with
the absorptive part ``\\chi'' = (\\chi-\\chi^\\dagger)/2i``.
"""
function dynamical_structure_factor(chi::AbstractMatrix, E::Real, T::Real)
    chi2 = (chi - chi') / (2im)
    bose = 1 / (1 - exp(-E / (kB * T)))
    return chi2 * bose / pi
end


"""
    nonzero_energy(E) -> Float64

Energy at which the spectrum is evaluated: `E` itself, except within `PREC` of
zero. There ``\\chi''`` and ``1-e^{-\\hbar\\omega/k_BT}`` both vanish and their
ratio, which has a finite limit, is lost to rounding, so ``\\pm`` `PREC` is used.
"""
function nonzero_energy(E::Real)
    if abs(E) < PREC
        if E < 0
            return -PREC
        else
            return PREC
        end
    end
    return Float64(E)
end


# ----------------------------------------------------------------------------
# Stability of the mean-field state
# ----------------------------------------------------------------------------

"""
    static_chi0_matrix(model::rpa_model) -> Matrix{ComplexF64}

Static single-ion susceptibilities ``\\chi^0_s(0)`` (``\\epsilon \\to 0``) as a
block-diagonal ``3n\\times3n`` matrix: ``\\sum W/\\Delta`` plus the elastic term.
"""
function static_chi0_matrix(model::rpa_model)
    n = length(model.positions)
    C = zeros(ComplexF64, 3n, 3n)
    for s in 1:n
        Cs = copy(model.chiel[s])
        for (delta, W) in model.transitions[s]
            Cs += W / delta
        end
        C[3s-2:3s, 3s-2:3s] = (Cs + Cs') / 2
    end
    return C
end


"""
    rpa_stability(model::rpa_model, q) -> Float64

Smallest eigenvalue ``\\lambda_\\mathrm{min}`` of
``1 + \\chi^0(0)^{1/2}\\,\\mathsf{J}(\\mathbf{Q})\\,\\chi^0(0)^{1/2}`` at wavevector `q`
(r.l.u.), with ``\\chi^0(0)`` the static single-ion susceptibility of the
mean-field state. The state is stable against a static modulation at
``\\mathbf{Q}`` when ``\\lambda_\\mathrm{min} > 0`` (the Hessian of the mean-field
free energy is then positive); at ``\\lambda_\\mathrm{min} = 0`` the static
susceptibility ``\\chi(\\mathbf{Q},0)`` diverges, which in RPA marks the ordering
temperature and ordering wavevector (for a singlet ground state: induced-moment
order). For ``\\lambda_\\mathrm{min} < 0`` the RPA spectrum at that
``\\mathbf{Q}`` is unphysical; [`cef_rpa_crystal!`](@ref) and
[`cef_rpa_powder!`](@ref) warn when they meet such a wavevector.
"""
function rpa_stability(model::rpa_model, q::AbstractVector{<:Real})::Float64
    if length(q) != 3
        throw(ArgumentError("rpa_stability: `q` must be a 3-vector (r.l.u.), got $q."))
    end
    Qcart = model.recipvecs * Float64.(collect(q))
    return stability_cartesian(model, Qcart)
end


"""
    stability_cartesian(model::rpa_model, Qcart) -> Float64

[`rpa_stability`](@ref) for a Cartesian wavevector `Qcart` (Å⁻¹).
"""
function stability_cartesian(model::rpa_model, Qcart::AbstractVector{<:Real})
    sqrtC = sqrt(Hermitian(static_chi0_matrix(model)))
    JQ = exchange_fourier_cartesian(model, Qcart)
    return eigmin(Hermitian(I + sqrtC * JQ * sqrtC))
end


"""
    meanfield_stability(model::rpa_model; nq=4) -> Float64

Smallest [`rpa_stability`](@ref) over the grid ``q = (i, j, k)/n_q``,
``i, j, k = 0, …, n_q-1``, of the model's Brillouin zone. A mean-field state is
an acceptable (locally stable) solution only if this is not negative.
"""
function meanfield_stability(model::rpa_model; nq::Integer=4)::Float64
    lambda_min = Inf
    for i in 0:nq-1, j in 0:nq-1, k in 0:nq-1
        lambda_min = min(lambda_min, rpa_stability(model, [i, j, k] / nq))
    end
    return lambda_min
end


function warn_if_unstable(fname::AbstractString, lambda::Real, where::AbstractString)
    if lambda < -PREC
        @warn "$fname: the mean-field state is unstable in RPA at $where " *
              "(rpa_stability = $(round(lambda, sigdigits=3)) < 0): the temperature is below the RPA ordering " *
              "temperature for these couplings, and the spectrum there is unphysical (diverging " *
              "quasi-elastic intensity). Raise T, reduce the exchange or use calc_meanfield_structure." maxlog=1
    end
    return nothing
end


# ----------------------------------------------------------------------------
# Magnetic structure from mean field
# ----------------------------------------------------------------------------

"""
    make_supercell(model::rpa_model, supercell) -> (latvecs, positions, hamiltonians, bonds)

Lattice vectors, atomic positions (fractional coordinates of the supercell),
single-ion Hamiltonians and exchange bonds (each bond once) of the supercell
made of `supercell = [na, nb, nc]` unit cells along ``a``, ``b`` and ``c``. The
atom `s` of cell `(i, j, k)` (``0 \\le i < n_a``, …) becomes atom
`s + n*(i + na*(j + nb*k))` of the supercell, with `n` the atoms per unit cell.
"""
function make_supercell(model::rpa_model, supercell::AbstractVector{<:Integer})
    if length(supercell) != 3 || any(m -> m < 1, supercell)
        throw(ArgumentError("make_supercell: `supercell` must be three positive integers, got $supercell."))
    end
    na, nb, nc = supercell
    n = length(model.positions)
    index(s, i, j, k) = s + n * (i + na * (j + nb * k))

    latvecs = model.latvecs * Diagonal(Float64[na, nb, nc])
    positions = Vector{Vector{Float64}}(undef, n * na * nb * nc)
    hamiltonians = Vector{Matrix{ComplexF64}}(undef, n * na * nb * nc)
    for k in 0:nc-1, j in 0:nb-1, i in 0:na-1, s in 1:n
        positions[index(s, i, j, k)] = (model.positions[s] + [i, j, k]) ./ [na, nb, nc]
        hamiltonians[index(s, i, j, k)] = model.hamiltonians[s]
    end

    bonds = exchange_bond[]
    for b in input_bonds(model), k in 0:nc-1, j in 0:nb-1, i in 0:na-1
        target = [i, j, k] + b.n                 # unit cell of atom b.j
        wrapped = mod.(target, [na, nb, nc])      # that cell inside the supercell
        offset = fld.(target, [na, nb, nc])       # supercell displacement
        push!(bonds, exchange_bond(index(b.i, i, j, k), index(b.j, wrapped...), offset, b.J))
    end
    return latvecs, positions, hamiltonians, bonds
end


"""
    calc_meanfield_structure(model::rpa_model, B, T; supercell=[1, 1, 1], ntrials=10, nq=4, seed=1,
                             tol=1e-9, maxiter=5000, mixing=0.3) -> NamedTuple

Mean-field magnetic structure of the model in the field `B = [Bx, By, Bz]`
(Tesla) at temperature `T` (K), allowing moments that repeat with the
`supercell = [na, nb, nc]` (multiples of the unit cell along the lattice
vectors ``a``, ``b``, ``c``).

The self-consistent mean-field equations are solved from `ntrials` starting
configurations: the single-ion moments in the field (paramagnetic or
field-polarized start), and `ntrials - 1` random configurations of moments of
length ``J`` (random generator seeded with `seed`). Of the converged solutions,
those that are locally stable, i.e. with [`meanfield_stability`](@ref)
``\\ge 0`` on an `nq`×`nq`×`nq` grid of the supercell Brillouin zone (MF-RPA
stability), are kept, and the one with the lowest
[`meanfield_free_energy`](@ref) is returned.

Returns a named tuple with
- `model`: an [`rpa_model`](@ref) of the supercell in this state (same
  `epsilon`, `epsilon_el`), ready for [`cef_rpa_crystal!`](@ref) with wavevectors in
  reciprocal-lattice units of the **supercell**;
- `moments`: ``\\langle\\mathbf{J}_s\\rangle`` of every atom of the supercell;
- `free_energy`: mean-field free energy per ion (meV);
- `stability`: [`meanfield_stability`](@ref) of the returned state;
- `solutions`: all trial solutions `(moments, free_energy, stability, converged)`,
  sorted by free energy.

If no trial gives a stable solution, the lowest-energy converged one is
returned with a warning: the true structure then needs a different
`supercell` (e.g. one commensurate with the ordering wavevector) or more trials.

# Examples
```julia
result = calc_meanfield_structure(model, [0, 0, 0], 1.5; supercell=[2, 1, 1])
result.moments                                     # ordered ⟨J⟩ per atom
df = cef_table(HKL=[[h, 0, 0] for h in 0:0.05:2], EN=range(-1, 10, 551))
cef_rpa_crystal!(result.model, df)                 # excitations of the ordered state
```
"""
function calc_meanfield_structure(model::rpa_model, B::AbstractVector{<:Real}, T::Real;
                                  supercell::AbstractVector{<:Integer}=[1, 1, 1], ntrials::Integer=10,
                                  nq::Integer=4, seed::Integer=1, tol::Real=1e-9, maxiter::Integer=5000,
                                  mixing::Real=0.3)
    fname = "calc_meanfield_structure"
    if length(B) != 3
        throw(ArgumentError("$fname: `B` must be a 3-vector [Bx, By, Bz] (Tesla), got $B."))
    end
    if T < CUTOFF
        throw(ArgumentError("$fname: the temperature must be positive, got T=$T."))
    end
    if ntrials < 1
        throw(ArgumentError("$fname: `ntrials` must be at least 1."))
    end
    ion = model.ion
    latvecs, positions, hamiltonians, bonds = make_supercell(model, supercell)
    n = length(positions)
    fields = [Float64.(collect(B)) for s in 1:n]
    allbonds = exchange_bond[]
    for b in bonds
        push!(allbonds, b)
        push!(allbonds, reverse_bond(b))
    end

    # starting configurations
    rng = Random.MersenneTwister(seed)
    starts = Vector{Vector{Vector{Float64}}}()
    push!(starts, [thermal_J(ion, hamiltonians[s] + Matrix(H_zeeman(ion, fields[s])), T) for s in 1:n])
    for trial in 2:ntrials
        config = Vector{Float64}[]
        for s in 1:n
            direction = randn(rng, 3)
            push!(config, ion.J * direction / norm(direction))
        end
        push!(starts, config)
    end

    # solve the mean-field equations from every start
    solutions = []
    candidates = rpa_model[]
    for start in starts
        moments, converged = solve_meanfield(ion, hamiltonians, fields, allbonds, T, start, tol, maxiter, mixing)
        candidate = build_rpa_model(ion, T, model.epsilon, model.epsilon_el, model.degtol, latvecs, positions,
                                    hamiltonians, fields, allbonds, moments, converged)
        F = meanfield_free_energy(candidate)
        lambda = meanfield_stability(candidate; nq=nq)
        push!(solutions, (moments=moments, free_energy=F, stability=lambda, converged=converged))
        push!(candidates, candidate)
    end
    order = sortperm([sol.free_energy for sol in solutions])
    solutions = solutions[order]
    candidates = candidates[order]

    # lowest free energy among the converged, stable solutions
    best = 0
    for k in eachindex(solutions)
        if solutions[k].converged && solutions[k].stability >= -PREC
            best = k
            break
        end
    end
    if best == 0
        for k in eachindex(solutions)
            if solutions[k].converged
                best = k
                break
            end
        end
        if best == 0
            best = 1
            @warn "$fname: no trial converged; increase `maxiter` or reduce `mixing`."
        else
            @warn "$fname: no stable mean-field solution found (lowest stability " *
                  "$(round(solutions[best].stability, sigdigits=3))). The ordered structure probably does not " *
                  "fit the supercell $supercell; try a supercell commensurate with the ordering wavevector " *
                  "(see rpa_stability of the paramagnetic model) or more trials."
        end
    end

    return (model=candidates[best], moments=solutions[best].moments, free_energy=solutions[best].free_energy,
            stability=solutions[best].stability, solutions=solutions)
end


# ----------------------------------------------------------------------------
# Neutron cross sections
# ----------------------------------------------------------------------------

"""
    convolve_resolution(EN, I, resfunc) -> Vector

Convolve the spectrum `I`, sampled at the energies `EN` (meV), with the
resolution kernel `resfunc(E, Epeak)`:
``I_\\mathrm{conv}(E_i) = \\sum_j I(E_j)\\,R(E_i, E_j)\\,w_j``, with
trapezoidal weights ``w_j`` of the sorted grid. The grid must be fine compared
with the line widths and extend beyond the region of interest.
"""
function convolve_resolution(EN::AbstractVector, I::AbstractVector, resfunc::Function)
    n = length(EN)
    if n < 2
        return copy(I)
    end
    order = sortperm(EN)
    Es = Float64.(EN[order])
    Is = I[order]
    weights = zeros(n)
    for k in 1:n-1
        h = Es[k+1] - Es[k]
        weights[k] += h / 2
        weights[k+1] += h / 2
    end
    convolved = zeros(eltype(Is), n)
    for i in 1:n
        for j in 1:n
            convolved[i] += Is[j] * resfunc(Es[i], Es[j]) * weights[j]
        end
    end
    result = similar(convolved)
    result[order] = convolved
    return result
end


function check_energy_grid(EN::AbstractVector, epsilon::Real, fname::AbstractString)
    Es = sort(unique(EN))
    if length(Es) >= 2
        spacing = maximum(diff(Es))
        if spacing - epsilon > PREC
            @warn "$fname: the energy grid spacing ($(round(spacing, sigdigits=3)) meV) is coarser " *
                  "than the line width epsilon = $epsilon meV, so the resolution convolution undersamples " *
                  "the peaks. Use a finer `EN` grid or a larger epsilon." maxlog=1
        end
    end
    return nothing
end


function check_model_temperature(model::rpa_model, dfcalc::AbstractDataFrame, fname::AbstractString)
    if hasproperty(dfcalc, :T)
        for t in dfcalc.T
            if !isapprox(t, model.T, atol=PREC)
                throw(ArgumentError("$fname: the temperature is a property of the model (T = $(model.T) K); " *
                                    "build one `rpa_model` per temperature instead of a `T` column."))
            end
        end
    end
    return nothing
end


"""
    cef_rpa_crystal!(model::rpa_model, dfcalc::DataFrame; resfunc=nothing, components=false)

Single-crystal magnetic neutron cross section of the RPA model,
```math
\\frac{d^2\\sigma}{d\\Omega\\,dE} = \\Big(\\frac{\\gamma r_0}{2}\\Big)^2 \\big(g_J F(Q)\\big)^2
\\sum_{\\alpha\\beta}(\\delta_{\\alpha\\beta}-\\hat Q_\\alpha \\hat Q_\\beta)\\,S_{\\alpha\\beta}(\\mathbf{Q},\\omega),
\\qquad
S_{\\alpha\\beta}(\\mathbf{Q},\\omega) = \\frac{1}{\\pi}\\frac{\\chi''_{\\alpha\\beta}(\\mathbf{Q},\\omega)}{1-e^{-\\hbar\\omega/k_BT}},
```
per magnetic ion (barn sr⁻¹ meV⁻¹), with ``\\chi`` the RPA susceptibility per
ion (see [`rpa_susceptibility`](@ref) and [`sum_sublattices`](@ref)) and
``\\chi'' = (\\chi-\\chi^\\dagger)/2i``. The result is written to a new column
`I_CALC`; with `components=true` the nine components ``S_{\\alpha\\beta}``
(meV⁻¹, without the prefactors) are written to `Sxx_CALC`, `Sxy_CALC`, …,
`Szz_CALC` (diagonal components real, off-diagonal ones complex,
``S_{\\beta\\alpha} = S_{\\alpha\\beta}^*``).

# Inputs
- Columns `H`, `K`, `L`: wavevector in reciprocal-lattice units of the model's
  unit cell (for a Sunny system, its conventional cell; for a model from
  [`calc_meanfield_structure`](@ref), the supercell), required.
- Column `EN`: energy transfer (meV), required.

Build a suitable table with [`cef_table`](@ref), e.g.
`cef_table(HKL=[[h, 0, 0] for h in 0:0.05:1], EN=range(-1, 10, 551))`.

# Keywords
- `resfunc`: instrumental resolution kernel `(E, Epeak) -> weight`, as for
  [`cef_neutronxsection_crystal!`](@ref). For a Gaussian whose standard
  deviation depends on the energy transfer use [`CEF.TAS_resfunc`](@ref), e.g.
  `resfunc = (E, Epeak) -> CEF.TAS_resfunc(E, Epeak, x -> 0.05 + 0.01*abs(x))`.
  The spectrum of each wavevector is convolved with it on the `EN` grid, which
  must be fine compared with `epsilon`. Default: no convolution (lines are
  Lorentzians of half width `epsilon`).
- `components`: also store the components ``S_{\\alpha\\beta}``.
"""
function cef_rpa_crystal!(model::rpa_model, dfcalc::AbstractDataFrame; resfunc=nothing,
                          components::Bool=false)::Nothing
    fname = "cef_rpa_crystal!"
    example = "cef_table(HKL=[[h, 0, 0] for h in 0:0.05:1], EN=range(-1, 10, 551))"
    require_columns(dfcalc, (:H, :K, :L, :EN), fname; example=example)
    check_model_temperature(model, dfcalc, fname)
    if !isnothing(resfunc)
        check_energy_grid(dfcalc.EN, model.epsilon, fname)
    end

    nrows = nrow(dfcalc)
    Icalc = zeros(nrows)
    S = zeros(ComplexF64, nrows, 3, 3)
    wavevectors = unique(collect(zip(dfcalc.H, dfcalc.K, dfcalc.L)))
    for q in wavevectors
        rows = findall(r -> (dfcalc.H[r], dfcalc.K[r], dfcalc.L[r]) == q, 1:nrows)
        Qcart = model.recipvecs * Float64[q[1], q[2], q[3]]
        Qlen = norm(Qcart)
        JQ = exchange_fourier_cartesian(model, Qcart)
        warn_if_unstable(fname, stability_cartesian(model, Qcart), "q = $(collect(q)) r.l.u.")
        if Qlen > CUTOFF
            polfactor = I - Qcart * Qcart' / Qlen^2      # δ_αβ - Q̂_α Q̂_β
        else
            polfactor = (2 / 3) * Matrix(1.0I, 3, 3)
        end
        prefactor = CC * (model.ion.gj * dipolar_formfactor(model.ion, Qlen))^2

        for r in rows
            E = nonzero_energy(dfcalc.EN[r])
            X0 = chi0_matrix(model, E)
            chi = sum_sublattices(solve_rpa(X0, JQ))
            Sab = dynamical_structure_factor(chi, E, model.T)
            Icalc[r] = prefactor * real(sum(polfactor .* Sab))
            S[r, :, :] = Sab
        end

        if !isnothing(resfunc)
            ENs = dfcalc.EN[rows]
            Icalc[rows] = convolve_resolution(ENs, Icalc[rows], resfunc)
            for alpha in 1:3, beta in 1:3
                S[rows, alpha, beta] = convolve_resolution(ENs, S[rows, alpha, beta], resfunc)
            end
        end
    end

    dfcalc[!, :I_CALC] = Icalc
    if components
        labels = ("x", "y", "z")
        for alpha in 1:3, beta in 1:3
            column = Symbol("S", labels[alpha], labels[beta], "_CALC")
            if alpha == beta
                dfcalc[!, column] = real.(S[:, alpha, beta])
            else
                dfcalc[!, column] = S[:, alpha, beta]
            end
        end
    end
    return nothing
end


"""
    sphere_directions(npoints) -> Vector{Vector{Float64}}

About `npoints` quasi-uniform unit vectors on the sphere (Fibonacci lattice on
the upper hemisphere, together with their opposite vectors).
"""
function sphere_directions(npoints::Integer)
    m = max(1, cld(npoints, 2))
    golden_angle = pi * (3 - sqrt(5))
    directions = Vector{Float64}[]
    for k in 0:m-1
        z = 1 - (k + 0.5) / m
        r = sqrt(1 - z^2)
        phi = k * golden_angle
        d = [r * cos(phi), r * sin(phi), z]
        push!(directions, d)
        push!(directions, -d)
    end
    return directions
end


"""
    cef_rpa_powder!(model::rpa_model, dfcalc::DataFrame; npoints=200, resfunc=nothing)

Powder-averaged magnetic neutron cross section of the RPA model (barn sr⁻¹
meV⁻¹ per magnetic ion), the orientational average of
[`cef_rpa_crystal!`](@ref) over `npoints` directions of ``\\mathbf{Q}`` of fixed
length, written to a new column `I_CALC`.

# Inputs
- Column `Q`: momentum transfer (Å⁻¹), required.
- Column `EN`: energy transfer (meV), required.

Build a suitable table with [`cef_table`](@ref), e.g.
`cef_table(Q=range(0.2, 4, 39), EN=range(-1, 10, 551))`. The keyword `resfunc`
is as in [`cef_rpa_crystal!`](@ref). Increase `npoints` until the result no
longer changes.
"""
function cef_rpa_powder!(model::rpa_model, dfcalc::AbstractDataFrame; npoints::Integer=200,
                         resfunc=nothing)::Nothing
    fname = "cef_rpa_powder!"
    example = "cef_table(Q=range(0.2, 4, 39), EN=range(-1, 10, 551))"
    require_columns(dfcalc, (:Q, :EN), fname; example=example)
    check_model_temperature(model, dfcalc, fname)
    if !isnothing(resfunc)
        check_energy_grid(dfcalc.EN, model.epsilon, fname)
    end

    nrows = nrow(dfcalc)
    Icalc = zeros(nrows)
    directions = sphere_directions(npoints)
    for Qlen in unique(dfcalc.Q)
        if Qlen < 0
            throw(ArgumentError("$fname: negative momentum transfer Q = $Qlen."))
        end
        rows = findall(==(Qlen), dfcalc.Q)
        prefactor = CC * (model.ion.gj * dipolar_formfactor(model.ion, Qlen))^2
        JQs = [exchange_fourier_cartesian(model, Qlen * d) for d in directions]
        lambda = minimum(stability_cartesian(model, Qlen * d) for d in directions)
        warn_if_unstable(fname, lambda, "|Q| = $Qlen Å⁻¹")

        for r in rows
            E = nonzero_energy(dfcalc.EN[r])
            X0 = chi0_matrix(model, E)
            average = 0.0
            for (d, JQ) in zip(directions, JQs)
                chi = sum_sublattices(solve_rpa(X0, JQ))
                Sab = dynamical_structure_factor(chi, E, model.T)
                polfactor = I - d * d'
                average += real(sum(polfactor .* Sab))
            end
            Icalc[r] = prefactor * average / length(directions)
        end

        if !isnothing(resfunc)
            Icalc[rows] = convolve_resolution(dfcalc.EN[rows], Icalc[rows], resfunc)
        end
    end
    dfcalc[!, :I_CALC] = Icalc
    return nothing
end


function Base.show(io::IO, ::MIME"text/plain", m::rpa_model)
    n = length(m.positions)
    nbonds = length(m.bonds) ÷ 2
    println(io, "RPA model of $(m.ion.ion) (J = $(m.ion.J)), $n magnetic atom(s) per cell, $nbonds bond(s)")
    println(io, "T = $(m.T) K, epsilon = $(m.epsilon) meV, epsilon_el = $(m.epsilon_el) meV")
    for s in 1:n
        println(io, "  atom $s at $(round.(m.positions[s], digits=4)): ⟨J⟩ = $(round.(m.moments[s], digits=4)), " *
                    "levels (meV) = $(round.(m.levels[s], digits=4))")
    end
end
