# Internals

These functions are not exported and may change without notice. They are
accessible as `CEF.name`.

```@contents
Pages = ["internals.md"]
Depth = 2:2
```

## Tabulated ion data

```@docs
CEF.re_gs
CEF.re_ffparams
CEF.LANTHANIDES
```

## Hamiltonian building blocks

```@docs
CEF.H_cef
CEF.H_zeeman
CEF.ryabov_clm
CEF.parse_blm
```

## Coordinates and rotations

```@docs
CEF.tesseral_prefactor
CEF.to_spherical
CEF.to_cartesian
CEF.wigner_D
CEF.ZYZ_rotmatrix
CEF.rotation_operator
```

## Input handling

```@docs
CEF.require_columns
CEF.colvar
CEF.constvar
CEF.fieldvec
```

## Thermodynamics and response

```@docs
CEF.mag_heatcap
CEF.mag_entropy
CEF.mag_units
CEF.chi_units
CEF.calc_chialphaalpha
CEF.thermal_moment
```

## Neutron scattering

```@docs
CEF.TAS_resfunc
CEF.cef_polarizedxsection_crystal!
CEF.calc_chi0tensor
CEF.calc_rpapeaks
CEF.rpa_unpolarized_neutronxsection
```

## Index

```@index
```
