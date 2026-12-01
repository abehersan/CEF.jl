"""
Tabulated Hund's-rule ground-state data for the trivalent rare-earth ions.

Each entry maps an ion label (e.g. `"Yb3+"`) to
`[J, gJ, ⟨r²⟩, ⟨r⁴⟩, ⟨r⁶⟩, σ₂, σ₄, σ₆, α, β, γ]`, i.e. total angular momentum,
Landé factor, radial expectation values (in units of the Bohr radius ``a_0^l``),
shielding factors and Stevens factors.

Sources: J. Jensen and A. R. Mackintosh, *Rare Earth Magnetism* (1991);
S. Edvardsson and M. Klintenberg, J. Alloys Compd. **275–277**, 230 (1998).
"""
const re_gs=Dict(
    # ion J gj <r2> <r4> <r6> s2 s4 s6 alpha beta gamma
    # J. Jensen and A. R. Mackintosh, Rare earth magnetism
    # S. Edvardsson and M. Klintenberg, Journal of Alloys and Compounds 275-277, 230 (1998)
    "Ce3+"=>[ 5//2,  6/7,  1.456, 5.437, 42.26, 0.510, 0.0132, -0.0294, -5.7140e-2, 63.490e-4, 00.000000],
    "Pr3+"=>[ 4//1,  4/5,  1.327, 4.537, 32.65, 0.514, 0.0150, -0.0302, -2.1010e-2, -7.346e-4, 60.990e-6],
    "Nd3+"=>[ 9//2,  8/11, 1.222, 3.875, 26.12, 0.515, 0.0164, -0.0307, -0.6428e-2, -2.911e-4, -37.99e-6],
    "Pm3+"=>[ 4//1,  3/5,  1.135, 3.366, 21.46, 0.512, 0.0175, -0.0309, 0.77140e-2, 4.0760e-4, 60.780e-6],
    "Sm3+"=>[ 5//2,  2/7,  1.061, 2.964, 17.99, 0.507, 0.0184, -0.0309, 4.12700e-2, 25.010e-4, 00.000000],
    "Tb3+"=>[ 6//1,  3/2,  0.893, 2.163, 11.75, 0.486, 0.0193, -0.0300, -1.0101e-2, 1.2240e-4, -1.121e-6],
    "Dy3+"=>[ 15//2, 4/3,  0.849, 1.977, 10.44, 0.477, 0.0193, -0.0295, -0.6349e-2, -0.592e-4, 1.0350e-6],
    "Ho3+"=>[ 8//1,  5/4,  0.810, 1.816, 9.345, 0.469, 0.0192, -0.0289, -0.2222e-2, -0.333e-4, -1.294e-6],
    "Er3+"=>[ 15//2, 6/5,  0.773, 1.677, 8.431, 0.460, 0.0190, -0.0283, 0.25400e-2, 0.4440e-4, 2.0700e-6],
    "Tm3+"=>[ 6//1,  7/6,  0.740, 1.555, 7.659, 0.450, 0.0188, -0.0277, 1.01010e-2, 1.6320e-4, -5.606e-6],
    "Yb3+"=>[ 7//2,  8/7,  0.710, 1.448, 7.003, 0.441, 0.0185, -0.0270, 3.17500e-2, -17.32e-4, 148.00e-6]
)

"""
Coefficients of the ``\\langle j_0 \\rangle`` and ``\\langle j_2 \\rangle``
magnetic form factor approximations (7 each: `A a B b C c D`) for the trivalent
rare-earth ions, as tabulated by P. J. Brown (see the
[McPhase manual](https://mcphase.github.io/webpage/manual/node148.html)).
"""
const re_ffparams=Dict(
    # j0 coeffs j2 coeffs
    # https://mcphase.github.io/webpage/manual/node148.html data from J. Brown
    "Ce3+"=>[ 0.2291,  18.180, 0.7897,  5.8070, -0.0191, 0.0000,  0.0000, 2.1284,  8.9174, 1.1229, 2.8371, 0.01108, 0.0000, 0.0000 ],
    "Pr3+"=>[ 0.0504, 24.9989, 0.2572, 12.0377,  0.7142, 5.0039, -0.0219, 0.8734, 18.9876, 1.5594, 6.0872, 0.81420, 2.4150, 0.0111 ],
    "Nd3+"=>[ 0.0540, 25.0293, 0.3101, 12.1020,  0.6575, 4.7223, -0.0216, 0.6751, 18.3421, 1.6272, 7.2600, 0.96440, 2.6016, 0.0150 ],
    "Pm3+"=>[ 0.0000,  0.0000, 0.0000,  0.0000,  0.0000, 0.0000,  0.0000, 0.0000,  0.0000, 0.0000, 0.0000, 0.00000, 0.0000, 0.0000 ],
    "Sm3+"=>[ 0.0288, 25.2068, 0.2973, 11.8311,  0.6954, 4.2117, -0.0213, 0.4707, 18.4301, 1.4261, 7.0336, 0.95740, 2.4387, 0.0182 ],
    "Tb3+"=>[ 0.0177, 25.5095, 0.2921, 10.5769,  0.7133, 3.5122, -0.0231, 0.2892, 18.4973, 1.1678, 6.7972, 0.94370, 2.2573, 0.0232 ],
    "Dy3+"=>[ 0.1157, 15.0732, 0.3270,  6.7991,  0.5821, 3.0202, -0.0249, 0.2523, 18.5172, 1.0914, 6.7362, 0.93450, 2.2082, 0.0250 ],
    "Ho3+"=>[ 0.0566, 18.3176, 0.3365,  7.6880,  0.6317, 2.9427, -0.0248, 0.2188, 18.5157, 1.0240, 6.7070, 0.92510, 2.1614, 0.0268 ],
    "Er3+"=>[ 0.0586, 17.9802, 0.3540,  7.0964,  0.6126, 2.7482, -0.0251, 0.1710, 18.5337, 0.9879, 6.6246, 0.90440, 2.1004, 0.0278 ],
    "Tm3+"=>[ 0.0581, 15.0922, 0.2787,  7.8015,  0.6854, 2.7931, -0.0224, 0.1760, 18.5417, 0.9105, 6.5787, 0.89700, 2.0622, 0.0294 ],
    "Yb3+"=>[ 0.0416, 16.0949, 0.2849,  7.8341,  0.6961, 2.6725, -0.0229, 0.1570, 18.5553, 0.8484, 6.5403, 0.88800, 2.0367, 0.0318 ]
)

"""
    single_ion(ion::String) -> mag_ion

Construct a [`mag_ion`](@ref) for a trivalent rare-earth ion from tabulated
Hund's-rule ground-state data.

The angular-momentum operators are built in the ``|J, m_J\\rangle`` basis with
``m_J = -J, \\dots, J``, and Stevens factors, ``\\langle r^l \\rangle``, shielding
factors and neutron form-factor coefficients are filled in from internal tables.

Supported ions: `"Ce3+"`, `"Pr3+"`, `"Nd3+"`, `"Pm3+"`, `"Sm3+"`, `"Tb3+"`,
`"Dy3+"`, `"Ho3+"`, `"Er3+"`, `"Tm3+"`, `"Yb3+"`. For an unsupported label an
error is logged and `nothing` is returned.

# Examples
```jldoctest
julia> yb = single_ion("Yb3+");

julia> yb.J, yb.gj
(7//2, 1.1428571428571428)

julia> size(yb.Jz)
(8, 8)
```
"""
function single_ion(ion::String)
    if !haskey(re_gs, ion)
        throw(ArgumentError("Ion $ion not supported. Available magnetic ions: $(sort(collect(keys(re_gs)))). " *
                            "Use `custom_ion` for other ions or effective spins."))
    end
    J, gj, r2, r4, r6, s2, s4, s6, alpha, beta, gamma = re_gs[ion]
    A_j0, a_j0, B_j0, b_j0, C_j0, c_j0, D_j0, A_j2, a_j2, B_j2, b_j2, C_j2, c_j2, D_j2 = re_ffparams[ion]
    return mag_ion(
            ion, J,
            spin_operators(J, "x"),
            spin_operators(J, "y"),
            spin_operators(J, "z"),
            spin_operators(J, "+"),
            spin_operators(J, "-"),
            gj,
            [alpha, beta, gamma],
            [r2, r4, r6],
            [s2, s4, s6],
            (2-gj)/gj,
            [A_j0, a_j0, B_j0, b_j0, C_j0, c_j0, D_j0],
            [A_j2, a_j2, B_j2, b_j2, C_j2, c_j2, D_j2],
        )
end


"""
    mag_ion

Single magnetic ion in its ``J``-multiplet. Usually created with
[`single_ion`](@ref); being a `Base.@kwdef` struct it can also be built
field-by-field with keyword arguments for non-standard ions.

# Fields
- `ion::String`: ion label, e.g. `"Yb3+"`.
- `J::Rational`: total angular momentum quantum number.
- `Jx, Jy, Jz, Jp, Jm::Matrix{ComplexF64}`: ``(2J+1)\\times(2J+1)`` matrices of
  ``J_x, J_y, J_z, J_+, J_-`` in the ``|J, m_J\\rangle`` basis (``m_J`` ascending).
- `gj::Real`: Landé ``g_J`` factor.
- `stevens_factors::SVector{3}`: Stevens factors ``(\\alpha_J, \\beta_J, \\gamma_J)``.
- `rad_wavefunction::SVector{3}`: radial expectation values
  ``(\\langle r^2\\rangle, \\langle r^4\\rangle, \\langle r^6\\rangle)`` in units of ``a_0^l``.
- `shielding_factors::SVector{3}`: Sternheimer shielding factors ``(\\sigma_2, \\sigma_4, \\sigma_6)``.
- `C2::Real`: ``(2-g_J)/g_J``, the weight of ``\\langle j_2 \\rangle`` in the dipolar form factor.
- `ff_coeff_j0, ff_coeff_j2::SVector{7}`: form-factor coefficients, see [`dipolar_formfactor`](@ref).
"""
Base.@kwdef mutable struct mag_ion
    ion::String
    J::Rational
    Jx::Matrix{ComplexF64}
    Jy::Matrix{ComplexF64}
    Jz::Matrix{ComplexF64}
    Jp::Matrix{ComplexF64}
    Jm::Matrix{ComplexF64}
    gj::Real
    stevens_factors::VEC{3}
    rad_wavefunction::VEC{3}
    shielding_factors::VEC{3}
    C2::Real
    ff_coeff_j0::VEC{7}
    ff_coeff_j2::VEC{7}
end


function Base.show(io::IO, ::MIME"text/plain", ion::mag_ion)
    printstyled(io, "Magnetic ion: $(ion.ion)\n")
    print(io, "Quantum number J: $(ion.J).\nHamiltonian matrix dimension: $(Int(2*ion.J+1))×$(Int(2*ion.J+1)).")
    return nothing
end


"""
    spin_operators(J::Real, a::String) -> Matrix{ComplexF64}

Return the ``(2J+1)\\times(2J+1)`` matrix of the angular-momentum component `a`
in the ``|J, m_J\\rangle`` basis, ordered ``m_J = -J, -J+1, \\dots, J``.

`a` is one of `"x"`, `"y"`, `"z"`, `"+"` or `"-"`. `J` must be a non-negative
integer or half-integer.

!!! note "Phase convention"
    The `"+"` matrix has its non-zero elements on the superdiagonal, so acting
    on coefficient vectors ordered by ascending ``m_J`` it lowers ``m_J``; the
    `"y"` matrix correspondingly equals ``J_y^*``. CEF.jl uses this
    complex-conjugate representation of ``\\mathbf{J}`` consistently (Hamiltonians
    are the complex conjugates of the textbook ones), so energies, expectation
    values and cross sections are unaffected.

# Examples
```jldoctest
julia> spin_operators(0.5, "z")
2×2 Matrix{ComplexF64}:
 -0.5+0.0im  0.0+0.0im
  0.0+0.0im  0.5+0.0im
```
"""
function spin_operators(J::Real, a::String)::Matrix{ComplexF64}
    (J >= 0 && isinteger(2J)) || throw(ArgumentError("J=$J must be a non-negative integer or half-integer"))
    J = Float64(J)
    mJ = -J:1:J
    if isequal(a, "x")
        jp_eigval = @. sqrt(J*(J+1)-mJ*(mJ+1))
        jm_eigval = @. sqrt(J*(J+1)-mJ*(mJ-1))
        Jp = diagm(1=>jp_eigval[1:end-1])
        Jm = diagm(-1=>jm_eigval[2:end])
        Jx = (Jp + Jm)/2.0
        return Jx
    elseif isequal(a, "y")
        jp_eigval = @. sqrt(J*(J+1)-mJ*(mJ+1))
        jm_eigval = @. sqrt(J*(J+1)-mJ*(mJ-1))
        Jp = diagm(1=>jp_eigval[1:end-1])
        Jm = diagm(-1=>jm_eigval[2:end])
        Jy = (Jp - Jm)/2.0im
        return Jy
    elseif isequal(a, "z")
        Jz = diagm(mJ)
        return Jz
    elseif isequal(a, "+")
        jp_eigval = @. sqrt(J*(J+1)-mJ*(mJ+1))
        Jp = diagm(1=>jp_eigval[1:end-1])
        return Jp
    elseif isequal(a, "-")
        jm_eigval = @. sqrt(J*(J+1)-mJ*(mJ-1))
        Jm = diagm(-1=>jm_eigval[2:end])
        return Jm
    else
        throw(ArgumentError("String $(a) not understood. Choose one of either {x, y, z, +, -}"))
    end
end


"""
    custom_ion(ion::String, J::Real; gj=2.0, stevens_factors=zeros(3),
               rad_wavefunction=zeros(3), shielding_factors=zeros(3),
               ff_coeff_j0=[0,0,0,0,0,0,1], ff_coeff_j2=zeros(7)) -> mag_ion

Construct a [`mag_ion`](@ref) for an arbitrary angular momentum `J` (integer or
half-integer), e.g. an effective spin-1/2 doublet, a transition-metal ion or a
rare-earth ion not tabulated in [`single_ion`](@ref).

Crystal-field Hamiltonians built from Stevens parameters, Zeeman terms and all
thermodynamic quantities only need `J` and `gj`. Point-charge calculations
([`calc_cefparams!`](@ref)) additionally need `stevens_factors`,
`rad_wavefunction` and `shielding_factors` (all zero by default, giving zero
CEF parameters). The default form-factor coefficients give ``F(Q) = 1``.

# Examples
```jldoctest
julia> s = custom_ion("Seff=1/2", 1/2; gj=4.3);

julia> s.J, size(s.Jz)
(1//2, (2, 2))

julia> gd = custom_ion("Gd3+", re_hundsrules("Gd3+").J; gj=2.0);

julia> gd.J
7//2
```
"""
function custom_ion(ion::String, J::Real;
                    gj::Real=2.0,
                    stevens_factors::AbstractVector{<:Real}=zeros(3),
                    rad_wavefunction::AbstractVector{<:Real}=zeros(3),
                    shielding_factors::AbstractVector{<:Real}=zeros(3),
                    ff_coeff_j0::AbstractVector{<:Real}=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
                    ff_coeff_j2::AbstractVector{<:Real}=zeros(7))::mag_ion
    (J > 0 && isinteger(2J)) || throw(ArgumentError("J=$J must be a positive integer or half-integer"))
    iszero(gj) && throw(ArgumentError("gj must be non-zero"))
    return mag_ion(
            ion, rationalize(Int, J),
            spin_operators(J, "x"),
            spin_operators(J, "y"),
            spin_operators(J, "z"),
            spin_operators(J, "+"),
            spin_operators(J, "-"),
            gj,
            stevens_factors,
            rad_wavefunction,
            shielding_factors,
            (2-gj)/gj,
            ff_coeff_j0,
            ff_coeff_j2,
        )
end


"Lanthanide element symbols from La (Z = 57) to Lu (Z = 71)."
const LANTHANIDES = ("La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu")


"""
    re_hundsrules(n::Integer) -> NamedTuple
    re_hundsrules(ion::String) -> NamedTuple

Ground-state quantum numbers of a ``4f^n`` configuration from Hund's rules,
returned as `(n, S, L, J, gJ)`. `S` and `J` are `Rational`s, and the Landé factor
``g_J = \\tfrac{3}{2} + \\tfrac{S(S+1) - L(L+1)}{2J(J+1)}`` is `NaN` for ``J = 0``
(Eu³⁺, Sm²⁺).

`ion` is a lanthanide label with a charge of 2+, 3+ or 4+, e.g. `"Er3+"`,
`"Eu2+"` or `"Ce4+"`; ``n`` is the number of electrons outside the Xe core.

# Examples
```jldoctest
julia> re_hundsrules("Yb3+")
(n = 13, S = 1//2, L = 3, J = 7//2, gJ = 1.1428571428571428)

julia> re_hundsrules(7).J   # Gd3+ / Eu2+
7//2
```
"""
function re_hundsrules(n::Integer)
    0 <= n <= 14 || throw(ArgumentError("number of 4f electrons n=$n must be in 0:14"))
    S = min(n, 14 - n) // 2
    mls = [3 - mod(k - 1, 7) for k in 1:n]      # fill ml = 3, 2, ..., -3, then again
    L = abs(sum(mls; init=0))
    J = n < 7 ? abs(L - S) : L + S
    gJ = iszero(J) ? NaN : 3/2 + (S*(S+1) - L*(L+1)) / (2*J*(J+1))
    return (n=Int(n), S=S, L=L, J=J, gJ=Float64(gJ))
end

function re_hundsrules(ion::String)
    mt = match(r"^([A-Z][a-z])([234])\+$", ion)
    if isnothing(mt) || !(mt[1] in LANTHANIDES)
        throw(ArgumentError("Ion label $ion not understood. Use e.g. \"Er3+\", \"Eu2+\" or \"Ce4+\"."))
    end
    Z = 56 + findfirst(==(mt[1]), LANTHANIDES)   # La: Z = 57
    n = Z - 54 - parse(Int, mt[2])               # electrons outside the Xe core
    return re_hundsrules(n)
end
