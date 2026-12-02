# CEF excitons (RPA)

Exchange between crystal-field ions turns the single-ion transitions into
dispersive excitations, "crystal-field excitons". CEF.jl computes them in the
mean-field random-phase approximation (MF-RPA), the formalism of Jensen &
Mackintosh (*Rare Earth Magnetism*, ch. 3) and of McPhase's `mcdisp`. The
crystal structure, its symmetry and the exchange couplings are taken from
[Sunny.jl](https://github.com/SunnySuite/Sunny.jl), which is an optional
dependency: the functions below become available after `using Sunny`.

## Workflow

```julia
using CEF, Sunny, DataFrames

# 1) Crystal: Er3+ on the 8a site of Fd-3m (only magnetic atoms)
latvecs = Sunny.lattice_vectors(10.0, 10.0, 10.0, 90, 90, 90)
cryst   = Crystal(latvecs, [[1/8, 1/8, 1/8]], 227; types=["Er3"])

# 2) Crystal field (meV, Cartesian frame of the crystal), propagated by symmetry
er  = single_ion("Er3+")
blm = blm_dframe(Dict("B40" => -1e-3, "B44" => -5e-3, "B60" => 1e-5, "B64" => -21e-5))
sys = cef_system(cryst, er, blm)

# 3) Exchange (and optionally a field), with Sunny's own functions
set_exchange!(sys, 0.01, Bond(2, 3, [0, 0, 0]))
# set_field!(sys, [0, 0, 1.0] * Units(:meV, :angstrom).T)     # 1 T along z

# 4) RPA model at a temperature, with the intrinsic half width epsilon (meV)
model = rpa_model(sys, er; T=2.0, epsilon=0.05)
exchange_fourier(model, [0.5, 0, 0])        # 𝒥(Q), 3n×3n
rpa_chi0(model, 1.0)                        # χ⁰(ω) of each ion
χ = rpa_susceptibility(model, [0.5, 0, 0], 1.0)  # χ(Q, ω), 3n×3n: [1 + χ⁰𝒥]⁻¹χ⁰
sum_sublattices(χ)                              # 3×3 per ion, as seen by neutrons

# 5) Neutron cross sections, convolved with a Gaussian resolution whose standard
#    deviation σ(E) grows with the energy transfer (as in the single-ion routines)
res = (E, Epeak) -> CEF.TAS_resfunc(E, Epeak, x -> 0.08 + 0.01 * abs(x))
df = cef_table(HKL=[[h, 0, 0] for h in 0:0.02:2], EN=range(-1, 20, 2101))
cef_rpa_crystal!(model, df; resfunc=res, components=true)

dp = cef_table(Q=range(0.2, 4, 39), EN=range(-1, 20, 2101))
cef_rpa_powder!(model, dp; npoints=300, resfunc=res)
```

`df.I_CALC` holds the cross section and `df.Sxx_CALC`, `df.Sxy_CALC`, …,
`df.Szz_CALC` the components of ``S_{\alpha\beta}(\mathbf{Q},\omega)``.
`cef_table` varies `HKL` fastest, so `reshape(df.I_CALC, nq, :)` (with `nq`
the number of wavevectors) is the map with wavevectors along the first axis.

The resolution kernel `resfunc(E, Epeak)` returns the weight of a signal at
`Epeak` observed at `E`; any function of this form can be used, e.g. a
Lorentzian or an asymmetric line shape.

## Ordered states

In zero field the model describes the paramagnetic state. Below the ordering
temperature, [`calc_meanfield_structure`](@ref) finds the mean-field magnetic
structure in a given field, temperature and supercell, from several starting
configurations, keeping only solutions that are stable in MF-RPA
([`meanfield_stability`](@ref) ``\ge 0``) and returning the one with the lowest
[`meanfield_free_energy`](@ref). The returned model describes the ordered
state, so its excitations follow from the same cross-section routines, with
wavevectors in reciprocal-lattice units of the supercell:

```julia
result = calc_meanfield_structure(model, [0.0, 0.0, 0.0], 1.5; supercell=[2, 1, 1])
result.moments          # ⟨J⟩ of each atom of the supercell
result.free_energy      # meV per ion
result.stability        # ≥ 0 for an acceptable solution
result.solutions        # all trial solutions, sorted by free energy

df = cef_table(HKL=[[h, 0, 0] for h in 0:0.05:2], EN=range(-1, 10, 551))
cef_rpa_crystal!(result.model, df)
```

The supercell must be commensurate with the ordering wavevector; a wavevector
where [`rpa_stability`](@ref) of the paramagnetic model is most negative is a
good guide. If no stable solution fits the supercell, a warning says so. For a
singlet ground state, an ordered solution appears only when the exchange is
strong enough to induce moments (``1 + \chi^0(0)\mathsf{J}(\mathbf{Q}) < 0``).

## Stability

The RPA describes the paramagnetic (or field-polarized) state only as long as
it is stable, i.e. ``1 + \chi^0(0)\,\mathsf{J}(\mathbf{Q})`` stays positive
definite. [`rpa_stability`](@ref) returns its smallest eigenvalue; where it is
negative the temperature lies below the RPA ordering temperature and the
spectrum is unphysical, and the cross-section routines warn. Following
`rpa_stability` to zero as a function of ``T`` gives the RPA ordering
temperature and wavevector.

Without Sunny the model can also be built from explicit lattice vectors,
positions, single-ion Hamiltonians and [`exchange_bond`](@ref)s, see
[`rpa_model`](@ref).

## Equations

The Hamiltonian is
```math
H = \sum_s H_\mathrm{CEF}(s) - g_J\mu_B\sum_s \mathbf{B}\cdot\mathbf{J}_s
  + \sum_{\langle ij\rangle} \mathbf{J}_i^T\,\mathsf{J}_{ij}\,\mathbf{J}_j ,
```
with each bond counted once and positive couplings antiferromagnetic, as in
Sunny's `set_exchange!`. In a field, the moments ``\langle\mathbf{J}_s\rangle``
are found self-consistently in mean field. With the mean-field levels
``E_a`` and populations ``p_a`` of each ion,
```math
\chi^0_{\alpha\beta}(\omega) = \sum_{E_a\neq E_b}
\frac{\langle a|J_\alpha|b\rangle\langle b|J_\beta|a\rangle\,(p_a-p_b)}{E_b-E_a-\hbar\omega-i\epsilon}
+ \chi^\mathrm{el}_{\alpha\beta}\,\frac{i\epsilon_\mathrm{el}}{\hbar\omega+i\epsilon_\mathrm{el}},
```
```math
\mathsf{J}^{ss'}(\mathbf{Q}) = \sum_{\mathrm{bonds}\ s\to s'} \mathsf{J}\,e^{-i\mathbf{Q}\cdot\mathbf{d}},
\qquad
\chi(\mathbf{Q},\omega) = \big[1 + \chi^0(\omega)\,\mathsf{J}(\mathbf{Q})\big]^{-1}\chi^0(\omega),
```
the last a ``3n\times3n`` matrix equation for ``n`` ions per cell. The neutron
cross section per ion is
```math
\frac{d^2\sigma}{d\Omega\,dE} = \Big(\frac{\gamma r_0}{2}\Big)^2 \big(g_J F(Q)\big)^2
\sum_{\alpha\beta}(\delta_{\alpha\beta}-\hat Q_\alpha \hat Q_\beta)\,
\frac{1}{\pi}\frac{\chi''_{\alpha\beta}(\mathbf{Q},\omega)}{1-e^{-\hbar\omega/k_BT}},
\qquad \chi_{\alpha\beta} = \frac{1}{n}\sum_{ss'}\chi^{ss'}_{\alpha\beta},
```
with ``\chi'' = (\chi-\chi^\dagger)/2i``.

## Notes

- The width `epsilon` enters through ``\omega\to\omega+i\epsilon``: each line
  is a Lorentzian of half width `epsilon`. The resolution `resfunc` is applied
  on the `EN` grid, so the grid must be finer than `epsilon` (a warning is shown
  otherwise).
- The temperature belongs to the model; build one model per temperature.
- Wavevectors `H, K, L` are in reciprocal-lattice units of Sunny's (conventional)
  cell.
- CEF.jl applies a field as ``-g_J\mu_B\mathbf{B}\cdot\mathbf{J}`` (moments and
  ``\langle\mathbf{J}\rangle`` along the field), Sunny as
  ``+\mu_B\mathbf{B}\cdot g\mathbf{S}``; both describe moments along the field
  and give the same cross section.
- `rpa_model` itself uses the paramagnetic or field-polarized state with the
  periodicity of the cell; ordered states come from
  [`calc_meanfield_structure`](@ref).
- `lattice_vectors` and `spin_operators` are exported by both packages; write
  `Sunny.lattice_vectors` (which returns only the direct lattice vectors) or
  `CEF.lattice_vectors` to disambiguate.

## Functions

```@docs
cef_system
rpa_model
exchange_bond
rpa_chi0
exchange_fourier
rpa_susceptibility
cef_rpa_crystal!
cef_rpa_powder!
sum_sublattices
rpa_stability
calc_meanfield_structure
meanfield_free_energy
meanfield_stability
```
