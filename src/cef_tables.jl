"""
    cef_table(; B=nothing, T=nothing, direction=nothing, Q=nothing, EN=nothing) -> DataFrame

Build the input table for the calculation routines from the given variables.
Every argument can be a scalar or a collection (vector, range, …); the table
contains one row for every combination of the given values (Cartesian product).
Variables that are not given get no column.

| Keyword     | Columns created          | Units |
|:------------|:-------------------------|:------|
| `T`         | `T`                      | K     |
| `B`         | `B` (field magnitude)    | T     |
| `direction` | `Bx`, `By`, `Bz` = `B`·n̂ | T     |
| `Q`         | `Q`                      | Å⁻¹   |
| `EN`        | `EN`                     | meV   |

`direction` is a 3-vector (normalized internally) and requires `B`.

Which columns each routine needs:

| Routine                         | Columns (or keywords)                         |
|:--------------------------------|:----------------------------------------------|
| [`cef_magneticmoment_crystal!`](@ref) | `Bx, By, Bz`, `T`                       |
| [`cef_magneticmoment_powder!`](@ref)  | `B`, `T`                                |
| [`cef_susceptibility_crystal!`](@ref) | `T`, `Bx, By, Bz`                       |
| [`cef_susceptibility_powder!`](@ref)  | `T`                                     |
| [`cef_entropy!`](@ref)                | `T` (optional constant `Bx, By, Bz`)    |
| [`cef_neutronxsection_crystal!`](@ref)| `EN`, constant `T` (+ keyword `Qcart`)  |
| [`cef_neutronxsection_powder!`](@ref) | `EN`, constant `T`, constant `Q`        |

# Examples
```jldoctest
julia> cef_table(B=[0.0, 1.0], direction=[0, 0, 2], T=2.0)
2×5 DataFrame
 Row │ T        B        Bx       By       Bz
     │ Float64  Float64  Float64  Float64  Float64
─────┼─────────────────────────────────────────────
   1 │     2.0      0.0      0.0      0.0      0.0
   2 │     2.0      1.0      0.0      0.0      1.0

julia> size(cef_table(T=1:300))
(300, 1)

julia> names(cef_table(EN=range(-2, 10, 241), Q=2.5, T=[5.0, 50.0]))
3-element Vector{String}:
 "T"
 "Q"
 "EN"
```
"""
function cef_table(; B=nothing, T=nothing, direction=nothing, Q=nothing, EN=nothing)::DataFrame
    if !isnothing(direction)
        isnothing(B) && throw(ArgumentError("cef_table: `direction` requires the field magnitude `B`."))
        (length(direction) == 3 && !iszero(direction)) ||
            throw(ArgumentError("cef_table: `direction` must be a non-zero 3-vector, got $direction."))
    end
    vars = Pair{Symbol, Vector{Float64}}[]
    for (name, val) in ((:T, T), (:B, B), (:Q, Q), (:EN, EN))
        isnothing(val) && continue
        push!(vars, name => Float64.(collect(val isa Number ? [val] : val)))
    end
    isempty(vars) && throw(ArgumentError("cef_table: give at least one of B, T, Q or EN."))
    combos = vec(collect(Iterators.product(last.(vars)...)))
    df = DataFrame([first(p) => getindex.(combos, i) for (i, p) in enumerate(vars)])
    if !isnothing(direction)
        n = Float64.(collect(direction)) ./ norm(direction)
        insertcols!(df, findfirst(==("B"), names(df)) + 1,
                    :Bx => df.B .* n[1], :By => df.B .* n[2], :Bz => df.B .* n[3])
    end
    return df
end


# ----------------------------------------------------------------------------
# Input handling shared by the calculation routines
# ----------------------------------------------------------------------------

_present(df) = isempty(names(df)) ? "(none)" : join(names(df), ", ")

_hint(example) = isempty(example) ? "" : "\nTip: build the table with `cef_table`, e.g. `$example`."


"""
    require_columns(df, cols, fname; example="")

Throw an `ArgumentError` naming every column of `cols` missing from `df`.
"""
function require_columns(df::AbstractDataFrame, cols, fname::AbstractString; example::AbstractString="")
    missing_cols = [c for c in cols if !hasproperty(df, c)]
    isempty(missing_cols) && return nothing
    throw(ArgumentError(
        "$fname needs the DataFrame column(s) $(join(("`$c`" for c in missing_cols), ", ")).\n" *
        "Columns present: $(_present(df))." * _hint(example)))
end


"""
    colvar(df, col, kw, fname; example="") -> Vector{Float64}

Per-row values of the variable `col`: taken from the column `col` if present,
otherwise from the scalar keyword value `kw` (repeated for every row). Throws an
informative `ArgumentError` if neither or both are given.
"""
function colvar(df::AbstractDataFrame, col::Symbol, kw, fname::AbstractString; example::AbstractString="")
    has = hasproperty(df, col)
    if has && !isnothing(kw)
        throw(ArgumentError("$fname: `$col` is given both as a DataFrame column and as the keyword `$col=$kw`. " *
                            "Remove one of them."))
    elseif has
        return Float64.(df[!, col])
    elseif !isnothing(kw)
        kw isa Real || throw(ArgumentError("$fname: keyword `$col` must be a number, got $(typeof(kw))."))
        return fill(Float64(kw), nrow(df))
    end
    throw(ArgumentError(
        "$fname needs `$col`, either as a DataFrame column or as the keyword `$col=…`.\n" *
        "Columns present: $(_present(df))." * _hint(example)))
end


"""
    constvar(df, col, kw, fname; example="") -> Float64

Single value of a parameter that must be the same for all rows (e.g. the
temperature of a neutron spectrum): the keyword `kw` if given, otherwise the
column `col` provided it holds one unique value.
"""
function constvar(df::AbstractDataFrame, col::Symbol, kw, fname::AbstractString; example::AbstractString="")
    vals = colvar(df, col, kw, fname; example=example)
    isempty(vals) && throw(ArgumentError("$fname: the DataFrame has no rows."))
    if !all(==(first(vals)), vals)
        throw(ArgumentError(
            "$fname needs a single value of `$col`, but column `$col` has $(length(unique(vals))) different values.\n" *
            "Compute each value separately, e.g. `for g in groupby(df, :$col); $fname(…, g; …); end`."))
    end
    return first(vals)
end


"""
    fieldvec(df, B, fname; constant=false, default=nothing, example="") -> Vector{Vector{Float64}}

Per-row magnetic field vectors, from the keyword `B` (a 3-vector) or from the
columns `Bx`, `By`, `Bz`. With `constant=true` all rows must share the same
field. If neither source is present, `default` is used for every row, or an
error is thrown when `default === nothing`.
"""
function fieldvec(df::AbstractDataFrame, B, fname::AbstractString; constant::Bool=false,
                  default=nothing, example::AbstractString="")
    cols = (:Bx, :By, :Bz)
    ncols = count(c -> hasproperty(df, c), cols)
    if 0 < ncols < 3
        require_columns(df, cols, fname; example=example)
    end
    hascols = ncols == 3
    if hascols && !isnothing(B)
        throw(ArgumentError("$fname: the field is given both as columns `Bx, By, Bz` and as the keyword `B=$B`. " *
                            "Remove one of them."))
    end
    n = nrow(df)
    fields = if hascols
        [Float64[r.Bx, r.By, r.Bz] for r in eachrow(df)]
    elseif !isnothing(B)
        length(B) == 3 || throw(ArgumentError("$fname: keyword `B` must be a 3-vector [Bx, By, Bz], got $B."))
        fill(Float64.(collect(B)), n)
    elseif !isnothing(default)
        fill(Float64.(collect(default)), n)
    else
        throw(ArgumentError(
            "$fname needs the magnetic field, either as the DataFrame columns `Bx`, `By`, `Bz` " *
            "or as the keyword `B=[Bx, By, Bz]`.\nColumns present: $(_present(df))." * _hint(example)))
    end
    if constant && n > 0 && !all(==(first(fields)), fields)
        throw(ArgumentError("$fname needs a single field for all rows, but columns `Bx, By, Bz` vary. " *
                            "Group the table by field and call $fname for each group."))
    end
    return fields
end
