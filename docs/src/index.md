# CEF.jl

```@docs
CEF
```

CEF.jl computes the crystal-electric-field (CEF) level scheme of a rare-earth
ion and the observables that follow from it:

- energy levels and eigenstates of the CEF + Zeeman Hamiltonian,
- CEF parameters from a point-charge model,
- heat capacity and magnetic entropy,
- magnetization and static magnetic susceptibility (single crystal and powder),
- magnetic neutron scattering cross sections (single crystal and powder).
- dispersive crystal-field excitations ("CEF excitons") of exchange-coupled
  ions in the random-phase approximation, with Sunny.jl for the crystal
  structure and exchange, see [CEF excitons (RPA)](@ref).

## Installation

CEF.jl is not registered yet. Install it from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/abehersan/CEF.jl")
```

## Quick start

```julia
using CEF, DataFrames

yb  = single_ion("Yb3+")
blm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5,
                      "B60" => 6.412e-7, "B66" => -8.324e-6))

print_cef_diagonalization(yb, blm)

df = cef_table(T = range(1, 300, 300))
cef_susceptibility_powder!(yb, blm, df)   # adds column :CHI_CALC

df = cef_table(B = range(0, 12, 100), direction = [1, 1, 1], T = 2.0)
cef_magneticmoment_crystal!(yb, blm, df)  # adds :M_CALC (along B) and :Mx_CALC, :My_CALC, :Mz_CALC
```

Most calculation routines follow the same pattern: they take an ion, a table of
Stevens parameters and a `DataFrame` holding the independent variables (`T`,
`B`, `Bx`/`By`/`Bz`, `Q`, `EN`), and append a `*_CALC` column with the result.
Build the table with [`cef_table`](@ref); its docstring lists which columns each
routine needs. A variable that is the same for all rows can instead be passed as
a keyword (e.g. `T=2.0`), and a missing variable raises an error naming it.
Each routine also accepts a [`local_env`](@ref) (point-charge model) in place of
the ion and parameters.

## Conventions

- Angular-momentum operators follow the textbook (Condon–Shortley) convention,
  ``J_\pm|J,m\rangle = \sqrt{J(J+1)-m(m\pm1)}\,|J,m\pm1\rangle``, in the basis
  ``m_J = -J,\dots,J``.
- [`rotate_blm`](@ref) expresses Stevens parameters in a rotated frame; with
  [`get_euler_angles`](@ref)`(v)` the new ``z`` axis points along `v`.

## Units

| Quantity          | Unit    |
|:------------------|:--------|
| Energy            | meV     |
| Temperature       | K       |
| Magnetic field    | T       |
| Length            | Å       |
| Momentum transfer | Å⁻¹     |
| Angles            | degrees for lattice parameters, radians for Euler angles |
