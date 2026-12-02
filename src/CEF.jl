"""
    CEF

Crystal-electric-field (CEF) calculations for rare-earth ions in paramagnetic
materials: Stevens-operator Hamiltonians, point-charge models, thermodynamics
(heat capacity, entropy, magnetization, susceptibility) and magnetic neutron
scattering cross sections.

Energies are in meV, temperatures in K, fields in Tesla and lengths in Å.
"""
module CEF

using DataFrames
using DataFramesMeta
using LinearAlgebra
using StaticArrays
using Statistics
using Printf
using Random

const CUTOFF::Float64 = 1e-17   # for comparisons against zero
const PREC::Float64 = 1.0e-7    # for degeneracy calculations
const SDIG::Int64 = 7           # for numerical cutoffs

# static vector/array definitions
const VEC3 = SVector{3, Float64}
const MAT3 = MMatrix{3, 3, Float64, 9}
const VEC{N} = SVector{N, Float64}
const MVEC{N} = MVector{N, Float64}
const CVEC{N} = SVector{N, ComplexF64}
const CMAT{N} = MMatrix{N, N, ComplexF64}
const HERMITIANC64 = Hermitian{ComplexF64, Matrix{ComplexF64}}

# physical constants
const meV_per_K = 0.086173332621451774  # divide E in meV by meV_per_K to get E in K
const mu0 = 1.25663706212e-6            # ( N/A )
const muB = 0.057883738013331           # ( meV/T )
const kB = 0.08617333262                # ( meV/K )
const NA = 6.02214076e23                # Avogadro constant, ( 1/mol )
const Rg = 8.314462618                  # Ideal gas constant, ( J/mol/K )
const CC = 0.07265                      # Cross-section unit factor (barn)

include("./single_ion.jl")
export single_ion
export custom_ion
export mag_ion
export spin_operators
export re_hundsrules

include("./cef_pcm.jl")
export local_env
export make_pcm, plot_pcm, gnuplot_pcm
export lattice_vectors
export tesseral_harmonics
export calc_cefparams!

include("./powder_grid.jl")
export SOPHE_grid

include("./cef_utils.jl")
export blm_dframe
export get_alm!

include("./cef_tables.jl")
export cef_table

include("./cef_system.jl")
export print_cef_diagonalization
export cef_hamiltonian
export stevens_EO, stevens_O

include("./thermodynamical_quantities.jl")
export partition_function
export population_factor
export thermal_average

include("./cef_entropy.jl")
export cef_entropy!
export cef_entropy_speclevels!

include("./cef_magneticmoment.jl")
export cef_magneticmoment_crystal!
export cef_magneticmoment_powder!

include("./cef_susceptibility.jl")
export cef_susceptibility_crystal!
export cef_susceptibility_powder!

include("./cef_neutronxsection.jl")
export cef_neutronxsection_crystal!
export cef_neutronxsection_powder!
export dipolar_formfactor
export calc_Qcart, calc_polmatrix
export gauss, lorentz

include("./cef_rotation.jl")
export get_euler_angles
export rotate_blm

include("./cef_rpa.jl")
export rpa_model, exchange_bond, cef_system
export rpa_chi0, exchange_fourier, rpa_susceptibility, sum_sublattices, rpa_stability
export calc_meanfield_structure, meanfield_free_energy, meanfield_stability
export cef_rpa_crystal!, cef_rpa_powder!

end