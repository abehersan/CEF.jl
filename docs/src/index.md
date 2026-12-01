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

df = DataFrame(T = range(1, 300, 300))
cef_susceptibility_powder!(yb, blm, df)   # adds column :CHI_CALC
```

Most calculation routines follow the same pattern: they take an ion, a table of
Stevens parameters and a `DataFrame` holding the independent variable (`T`,
`B`, `EN`, …), and append a `*_CALC` column with the result. Each of them also
accepts a [`local_env`](@ref) (point-charge model) in place of the ion and
parameters.

## Units

| Quantity          | Unit    |
|:------------------|:--------|
| Energy            | meV     |
| Temperature       | K       |
| Magnetic field    | T       |
| Length            | Å       |
| Momentum transfer | Å⁻¹     |
| Angles            | degrees for lattice parameters, radians for Euler angles |
