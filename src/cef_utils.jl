"""
    blm_dframe(blm_dict::Dict{String,<:Real}) -> DataFrame

Convert a dictionary of Stevens parameters into the `DataFrame` (columns `B`,
`l`, `m`) expected by the calculation routines.

Keys have the form `"Blm"`, e.g. `"B20"`, `"B43"`; negative ``m`` is written with
an `m`, e.g. `"B6m6"` for ``B_6^{-6}``. Values are in meV.

# Examples
```jldoctest
julia> df = blm_dframe(Dict("B20" => 0.5, "B4m3" => -0.01));

julia> sort(df, :l)
2×3 DataFrame
 Row │ B        l      m
     │ Float64  Int64  Int64
─────┼───────────────────────
   1 │    0.5       2      0
   2 │   -0.01      4     -3
```
"""
function blm_dframe(blm_dict::Dict{String, <:Real})::DataFrame
    l = Int[]
    m = Int[]
    B = Float64[]
    for k in keys(blm_dict)
        ll, mm = parse_blm(k)
        BB = blm_dict[k]
        push!(l, ll)
        push!(m, mm)
        push!(B, BB)
    end
    return DataFrame("B"=>B, "l"=>l, "m"=>m)
end


"""
    parse_blm(key::String) -> (l, m)

Parse a Stevens-parameter label such as `"B43"` or `"B6m2"` into `(l, m)`.
"""
function parse_blm(b::String)::Tuple{Int, Int}
    if b[3] == 'm'
        l = parse(Int, b[2])
        m = -1*parse(Int, b[end])
    else
        l = parse(Int, b[2])
        m = parse(Int, b[end])
    end
    return (l, m)
end


@doc raw"""
    get_alm!(bfactors::DataFrame, ion::mag_ion; shielded=true) -> nothing

Add a column `A` to `bfactors` with the crystal-field coefficients ``A_l^m``
(meV per ``a_0^l``), i.e. the Stevens parameters with the ion-specific factors
divided out:
```math
A_l^m = \frac{B_l^m}{\theta_l\,\langle r^l\rangle\,(1-\sigma_l)}
\quad (\texttt{shielded=true}),
\qquad
A_l^m = \frac{B_l^m}{\theta_l\,\langle r^l\rangle}
\quad (\texttt{shielded=false}),
```
with Stevens factors ``\theta_l = (\alpha_J, \beta_J, \gamma_J)``, radial
expectation values ``\langle r^l\rangle`` and shielding factors ``\sigma_l`` of
`ion`. The ``A_l^m`` characterize the crystal environment only and can be
transferred between rare-earth ions in the same host. Rows whose ``\theta_l``
vanishes (e.g. ``l = 6`` for Ce³⁺ and Sm³⁺) get `NaN`.

# Examples
```jldoctest
julia> yb = single_ion("Yb3+");

julia> df = blm_dframe(Dict("B20" => 0.5));

julia> get_alm!(df, yb; shielded=false);

julia> df.A[1] ≈ 0.5 / (yb.stevens_factors[1] * yb.rad_wavefunction[1])
true
```
"""
function get_alm!(bfactors::DataFrame, single_ion::mag_ion; shielded::Bool=true)
    alm = zeros(Float64, nrow(bfactors))
    for (i, r) in enumerate(eachrow(bfactors))
        il = findfirst(==(r.l), (2, 4, 6))
        if isnothing(il)
            alm[i] = r.B
            @warn "Stevens parameter with l=$(r.l), m=$(r.m) is not supported (l must be 2, 4 or 6). Writing unscaled Stevens parameter."
            continue
        end
        denom = single_ion.stevens_factors[il] * single_ion.rad_wavefunction[il]
        if shielded
            denom *= (1 - single_ion.shielding_factors[il])
        end
        alm[i] = iszero(denom) ? NaN : r.B / denom
    end
    bfactors[!, :A] = alm
    return nothing
end