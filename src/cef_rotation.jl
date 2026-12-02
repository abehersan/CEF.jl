@doc raw"""
    rotation_operator(J::Real, α, β, γ) -> Matrix{ComplexF64}

Rotation operator ``U(R) = e^{-i\alpha J_z}\,e^{-i\beta J_y}\,e^{-i\gamma J_z}`` on the
``(2J+1)``-dimensional multiplet for the active ZYZ rotation
``R = R_z(\alpha)R_y(\beta)R_z(\gamma)`` ([`CEF.ZYZ_rotmatrix`](@ref)). It satisfies
``U^\dagger J_i U = \sum_j R_{ij} J_j``.
"""
function rotation_operator(J::Real, alpha::Real, beta::Real, gamma::Real)::Matrix{ComplexF64}
    Jy = spin_operators(J, "y")
    mJ = -Float64(J):1:Float64(J)
    Uz(phi) = Diagonal(cis.(-phi .* mJ))
    return Uz(alpha) * exp(-1im * beta * Jy) * Uz(gamma)
end


"""
    ZYZ_rotmatrix(α, β, γ) -> Matrix{Float64}

Cartesian rotation matrix ``R = R_z(\\alpha)R_y(\\beta)R_z(\\gamma)`` (active
rotation, angles in radians).
"""
function ZYZ_rotmatrix(alpha::Real, beta::Real, gamma::Real)::Matrix{Float64}
    a, b, g = map(Float64, [alpha, beta, gamma])
    return Z_rot(a) * Y_rot(b) * Z_rot(g)
end


X_rot(theta::Real)::Matrix{Float64} = [
                                    1 0 0;
                                    0 cos(theta) -sin(theta);
                                    0 sin(theta) cos(theta)]


Y_rot(theta::Real)::Matrix{Float64} = [
                                        cos(theta) 0 sin(theta);
                                        0 1 0;
                                        -sin(theta) 0 cos(theta)]


Z_rot(theta::Real)::Matrix{Float64} = [
                                        cos(theta) -sin(theta) 0;
                                        sin(theta) cos(theta) 0;
                                        0 0 1]


@doc raw"""
    get_euler_angles(v::Vector{<:Real}) -> (α, β, γ)

ZYZ Euler angles (radians) of the rotation ``R = R_z(\alpha)R_y(\beta)`` that maps
``\hat{z}`` onto the unit vector along `v`:
``\alpha = \operatorname{atan}(v_y, v_x)``, ``\beta = \arccos(v_z/|v|)``, ``\gamma = 0``.
Returns `(0, 0, 0)` for the zero vector.

Pass the result to [`rotate_blm`](@ref) to express the crystal-field parameters
in a frame whose ``z'`` axis points along `v` (the remaining rotation about
``z'``, fixed by ``\gamma = 0``, does not affect quantities that depend only on
the ``z'`` direction, such as a field applied along ``z'``).

# Examples
```jldoctest
julia> α, β, γ = get_euler_angles([1.0, 1.0, 1.0]);

julia> rad2deg.((α, β, γ))
(45.0, 54.735610317245346, 0.0)
```
"""
function get_euler_angles(v::Vector{<:Real})::Tuple{Float64, Float64, Float64}
    if iszero(v)
        return (0.0, 0.0, 0.0)
    end
    vn = v / norm(v)
    alpha = atan(vn[2], vn[1])
    beta = acos(clamp(vn[3], -1.0, 1.0))
    return (alpha, beta, 0.0)
end


"""
    wigner_D(l::Int, α, β, γ) -> Matrix{ComplexF64}

Wigner rotation matrix ``D^{(l)}(\\alpha,\\beta,\\gamma)`` for ZYZ Euler angles
in radians.
"""
function wigner_D(l::Int, alpha::Real, beta::Real, gamma::Real)::Matrix{ComplexF64}
    mdim = Int(2*l+1)
    ml = -l:1:l
    rotmat = Matrix{ComplexF64}(undef, (mdim, mdim))
    for (idmp, mm) in enumerate(ml)
        for (idm, mp) in enumerate(ml)
            rotmat[idmp, idm] = (-1)^(mp - mm) * rotation_matrix_element(l, mm, mp, alpha, beta, gamma)
        end
    end
    return rotmat
end


function small_d(l::Int, mp::Int, m::Int, beta::Real)::Float64
    if iszero(beta)
        return isequal(m, mp) * 1.0 # delta function d_m'm if beta=0
    end
    djmpm = 0.0
    smin = Int(maximum([0, -(m+mp)]))
    smax = Int(minimum([l-m, l-mp]))
    for s in smin:1:smax
        djmpm += (-1)^(l-m-s)*
            ((cos(beta/2))^(2s+mp+m))*
            ((sin(beta/2))^(2l-2s-m-mp))*
            binomial(Int(l+m), Int(l-mp-s))*
            binomial(Int(l-m), Int(s))
    end
    djmpm *= sqrt((factorial(Int(l+mp))*factorial(Int(l-mp)))/
                  (factorial(Int(l+m))*factorial(Int(l-m))))
    if isequal(djmpm, NaN) || isequal(djmpm, Inf)
        err_message =
        "Matrix element djmpm is NaN or Inf!\n"*
        "Likely there's an issue in the inputted values of l, m or mp."
        @error err_message
    else
        return djmpm
    end
end


function rotation_matrix_element(l::Int, m::Int, mp::Int, alpha::Real, beta::Real, gamma::Real)::ComplexF64
    return exp(-1.0im*mp*alpha) * small_d(l, mp, m, beta) * exp(-1.0im*m*gamma)
end


@doc raw"""
    rotate_blm(cefparams::DataFrame, α, β, γ; method=:O) -> DataFrame

Express a set of Stevens parameters in a rotated frame of reference.

The new axes are the old ones rotated by the active ZYZ rotation
``R = R_z(\alpha)R_y(\beta)R_z(\gamma)`` (angles in radians), i.e.
``\hat{e}'_i = R\,\hat{e}_i``. The returned parameters ``B'`` describe the same
crystal field in the new frame,
```math
\sum_{lm} B'^m_l\, O_l^m = U(R)^\dagger \Big(\sum_{lm} B_l^m O_l^m\Big)\, U(R),
```
with ``U(R)`` the rotation operator ([`CEF.rotation_operator`](@ref)). This is a
unitary transformation, so the energy spectrum is unchanged, while a direction
``\mathbf{n}`` of the old frame has components ``R^{T}\mathbf{n}`` in the new
one. In particular, with the angles from [`get_euler_angles`](@ref)`(v)` the new
``z'`` axis points along `v`, so a field applied along ``z'`` in the rotated
frame is equivalent to a field along `v` in the original one.

Each rank ``l`` is transformed separately and all ``2l+1`` components are
returned (columns `B`, `l`, `m`). `method` selects the operator convention of
`cefparams` (`:O` or `:EO`, see [`cef_hamiltonian`](@ref)).

# Examples
```julia
blm  = blm_dframe(Dict("B20" => 0.5, "B40" => 1e-3, "B43" => 0.02))
blm111 = rotate_blm(blm, get_euler_angles([1.0, 1.0, 1.0])...)   # z' ∥ [111]
# field along [111] of the original frame:
cef_hamiltonian(single_ion("Yb3+"), blm111; B = [0.0, 0.0, 1.0])
```
"""
function rotate_blm(cefparams::DataFrame, alpha::Real, beta::Real, gamma::Real; method::Symbol=:O)::DataFrame
    if !(method in (:O, :EO))
        throw(ArgumentError("method=$method must be :O or :EO"))
    end
    operator = method == :O ? stevens_O : stevens_EO
    rotated = DataFrame(B=Float64[], l=Int[], m=Int[])
    for l in sort(unique(cefparams.l))
        aux = custom_ion("aux", l)          # J = l carries all operators of rank l
        U = rotation_operator(l, alpha, beta, gamma)
        ops = Dict(m => Matrix(operator(aux, l, m)) for m in -l:l)
        H = zeros(ComplexF64, 2l+1, 2l+1)
        for r in eachrow(cefparams)
            if r.l == l
                H .+= r.B .* ops[r.m]
            end
        end
        Hrot = U' * H * U
        for m in -l:l
            O = ops[m]
            # Stevens operators of equal rank are orthogonal under the trace product
            b = real(tr(O * Hrot)) / real(tr(O * O))
            push!(rotated, (abs(b) < CUTOFF ? 0.0 : b, l, m))
        end
    end
    return rotated
end
