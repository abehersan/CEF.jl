# Public API

Documentation for the exported functions and types of CEF.jl.

```@contents
Pages = ["public.md"]
Depth = 2:2
```

## Magnetic ions

```@docs
mag_ion
single_ion
custom_ion
re_hundsrules
spin_operators
```

## Crystal-field Hamiltonian

```@docs
cef_hamiltonian
print_cef_diagonalization
stevens_O
stevens_EO
blm_dframe
get_alm!
```

## Point-charge model

```@docs
local_env
make_pcm
calc_cefparams!
lattice_vectors
tesseral_harmonics
plot_pcm
gnuplot_pcm
```

## Rotations of CEF parameters

```@docs
rotate_blm
get_euler_angles
```

## Input tables

```@docs
cef_table
```

## Thermodynamics

```@docs
partition_function
population_factor
thermal_average
cef_entropy!
cef_entropy_speclevels!
```

## Magnetization and susceptibility

```@docs
cef_magneticmoment_crystal!
cef_magneticmoment_powder!
cef_susceptibility_crystal!
cef_susceptibility_powder!
```

## Neutron scattering

```@docs
cef_neutronxsection_crystal!
cef_neutronxsection_powder!
dipolar_formfactor
calc_Qcart
calc_polmatrix
gauss
lorentz
```

## Powder averaging

```@docs
SOPHE_grid
```
