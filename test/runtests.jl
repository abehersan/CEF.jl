using CEF
using DataFrames
using LinearAlgebra
using Test

const ATOL = 1.0e-7
const RE_IONS = ["Ce3+", "Pr3+", "Nd3+", "Pm3+", "Sm3+", "Tb3+", "Dy3+", "Ho3+", "Er3+", "Tm3+", "Yb3+"]
const AHC = 1.43996e4          # e^2/(4πϵ0) in meV Å
const A0 = 0.52917721067       # Bohr radius in Å

# Deterministic "random" Stevens parameters for every (l, m) with l = 2, 4, 6.
function test_blm()
    d = Dict{String, Float64}()
    for l in (2, 4, 6), m in -l:l
        key = m < 0 ? "B$(l)m$(abs(m))" : "B$(l)$(m)"
        d[key] = 0.1 * sin(7.3 * l + 1.7 * m + 0.4) / 10.0^(l - 2)
    end
    return blm_dframe(d)
end

# Midpoint quadrature grid on the unit sphere.
function sphere_grid(nθ, nφ)
    θs = ((1:nθ) .- 0.5) .* (π / nθ)
    φs = ((1:nφ) .- 0.5) .* (2π / nφ)
    w = [sin(θ) * (π / nθ) * (2π / nφ) for θ in θs, φ in φs]
    x = [sin(θ) * cos(φ) for θ in θs, φ in φs]
    y = [sin(θ) * sin(φ) for θ in θs, φ in φs]
    z = [cos(θ) for θ in θs, φ in φs]
    return x, y, z, w
end

# Associated Legendre function P_l^m(x), m ≥ 0, without Condon–Shortley phase.
function legendre_plm(l, m, x)
    pmm = 1.0
    s = sqrt(1 - x^2)
    for i in 1:m
        pmm *= (2i - 1) * s
    end
    l == m && return pmm
    pm1 = x * (2m + 1) * pmm
    l == m + 1 && return pm1
    for ll in m+2:l
        pmm, pm1 = pm1, (x * (2ll - 1) * pm1 - (ll + m - 1) * pmm) / (ll - m)
    end
    return pm1
end

# Complex spherical harmonic with Condon–Shortley phase.
function ylm(l, m, x, y, z)
    am = abs(m)
    φ = atan(y, x)
    v = (-1)^am * sqrt((2l + 1) / (4π) * factorial(l - am) / factorial(l + am)) *
        legendre_plm(l, am, z) * cis(am * φ)
    return m >= 0 ? v : (-1)^am * conj(v)
end


@testset "CEF.jl" begin

    @testset "Ion data and Hund's rules" begin
        for ion in RE_IONS
            i = single_ion(ion)
            h = re_hundsrules(ion)
            @test i.J == h.J
            @test i.gj ≈ h.gJ atol = 1e-12
            @test size(i.Jz) == (Int(2i.J + 1), Int(2i.J + 1))
            J2 = i.Jx^2 + i.Jy^2 + i.Jz^2
            @test J2 ≈ i.J * (i.J + 1) * I
            ion == "Pm3+" && continue                # no tabulated form factor for Pm3+
            @test dipolar_formfactor(i, 0.0) ≈ 1.0 atol = 0.02
        end
        @test re_hundsrules("Gd3+") == (n=7, S=7//2, L=0, J=7//2, gJ=2.0)
        @test re_hundsrules("Eu3+").J == 0 && isnan(re_hundsrules("Eu3+").gJ)
        @test re_hundsrules("Ce4+").n == 0
        @test_throws ArgumentError re_hundsrules("Xx3+")
        @test_throws ArgumentError single_ion("Gd3+")
        @test_throws ArgumentError spin_operators(0.3, "z")
    end

    @testset "custom_ion" begin
        s = custom_ion("Seff", 1/2; gj=4.0)
        @test s.J == 1//2
        @test s.C2 ≈ -0.5
        @test dipolar_formfactor(s, 3.0) ≈ 1.0
        # Zeeman splitting of an effective spin-1/2: gμB B
        E = eigvals(cef_hamiltonian(s, DataFrame(B=Float64[], l=Int[], m=Int[]); B=[0.0, 0.0, 1.0]))
        @test E[2] - E[1] ≈ 4.0 * CEF.muB
        @test_throws ArgumentError custom_ion("bad", 0.7)
    end

    @testset "Stevens operators: explicit (O) vs recursive (EO)" begin
        for ion in RE_IONS
            i = single_ion(ion)
            for l in (2, 4, 6), m in -l:l
                O = stevens_O(i, l, m)
                @test isapprox(stevens_EO(i, l, m), O, rtol=1e-10, atol=ATOL * norm(O))
            end
        end
    end

    @testset "Wigner D matrices are unitary" begin
        for l in (2, 4, 6), α in 0:0.4:2π, β in 0:0.3:π
            D = CEF.wigner_D(l, α, β, 0.0)
            @test D' * D ≈ I atol = 1e-6
        end
    end

    @testset "Rotation of CEF parameters preserves the spectrum" begin
        blm = test_blm()
        for ion in ("Ce3+", "Er3+", "Yb3+")
            i = single_ion(ion)
            E0 = eigvals(cef_hamiltonian(i, blm))
            for α in 0:0.7:2π, β in 0:0.5:π
                E = eigvals(cef_hamiltonian(i, rotate_blm(blm, α, β, 0.0)))
                @test E ≈ E0 atol = 1e-5    # wigner_D rounds to SDIG = 7 digits
            end
        end
    end

    @testset "Tesseral harmonics are orthonormal" begin
        x, y, z, w = sphere_grid(120, 240)
        for l in 1:6
            T = Dict(m => tesseral_harmonics.(l, m, x, y, z, 1.0) for m in -l:l)
            for m in -l:l, mp in -l:l
                @test sum(T[m] .* T[mp] .* w) ≈ (m == mp) atol = 2e-3
            end
        end
    end

    @testset "Point-charge model" begin
        yb = single_ion("Yb3+")

        # Single charge on the z axis: closed form for B20
        q, R = -2.0, 2.3
        pcm = make_pcm(yb, [1, 1, 1, 90, 90, 90], [[0.0, 0.0, R, q]])
        calc_cefparams!(pcm)
        B20 = only(pcm.cefparams[(pcm.cefparams.l .== 2) .& (pcm.cefparams.m .== 0), :B])
        α, r2, σ2 = yb.stevens_factors[1], yb.rad_wavefunction[1], yb.shielding_factors[1]
        @test B20 ≈ -AHC * α * (1 - σ2) * r2 * A0^2 * q / (2R^3)
        # Axial symmetry: only m = 0 parameters survive
        @test all(pcm.cefparams.m .== 0)

        # Spherical and Cartesian input give the same model (angles stored in radians)
        r, θ, φ = 2.4, 63.0, 27.0
        xyz = r .* [sind(θ) * cosd(φ), sind(θ) * sind(φ), cosd(θ)]
        pc_cart = make_pcm(yb, [1, 1, 1, 90, 90, 90], [[xyz..., -1.0]])
        pc_sph = make_pcm(yb, [1, 1, 1, 90, 90, 90], [[r, θ, φ, -1.0]]; coords=:spherical)
        @test pc_cart.cartesian_pointcs[1] ≈ pc_sph.cartesian_pointcs[1]
        @test pc_cart.spherical_pointcs[1] ≈ pc_sph.spherical_pointcs[1]
        @test pc_sph.spherical_pointcs[1][2] ≈ deg2rad(θ)
        calc_cefparams!(pc_cart); calc_cefparams!(pc_sph)
        @test pc_cart.cefparams.B ≈ pc_sph.cefparams.B
        @test_throws ArgumentError make_pcm(yb, [1, 1, 1, 90, 90, 90], [[1.0, 0, 0, -1]]; coords=:polar)
    end

    @testset "Point-charge Hamiltonian vs direct integration (l = 3 electron)" begin
        # A single electron in an l = 3 shell (no spin-orbit coupling): the CEF
        # matrix ⟨m|V(r)|m'⟩ is computed by direct angular integration of the
        # point-charge potential and compared to Σ B_lm O_lm from calc_cefparams!.
        l = 3
        x, y, z, w = sphere_grid(150, 300)
        Y = Dict(m => ylm.(l, m, x, y, z) for m in -l:l)
        melem(f) = [sum(conj(Y[m]) .* f .* Y[mp] .* w) for m in -l:l, mp in -l:l]
        f1 = custom_ion("f1", l; gj=1.0, rad_wavefunction=[1.0, 1.0, 1.0])
        # Single-electron Stevens factors for l = 3
        f1.stevens_factors = [-2/45, 2/495, -4/3861]
        pcs = [[2.1, 0.3, 0.9, -2.0], [-0.4, 2.3, -0.5, -1.0], [0.2, -0.6, 2.4, -1.5],
               [-1.9, -1.1, -0.7, -2.0], [1.0, -1.8, -1.3, -0.5]]
        pcm = make_pcm(f1, [1, 1, 1, 90, 90, 90], pcs)
        calc_cefparams!(pcm)
        Hcode = Matrix(cef_hamiltonian(f1, pcm.cefparams))
        V = zeros(size(x))
        for pc in pcs
            Rv = pc[1:3]; R = norm(Rv); Rh = Rv / R
            cosγ = x .* Rh[1] .+ y .* Rh[2] .+ z .* Rh[3]
            for k in (2, 4, 6)
                V .+= (-pc[4]) * AHC * A0^k / R^(k + 1) .* legendre_plm.(k, 0, cosγ)
            end
        end
        Hdirect = melem(V)
        # CEF.jl works in the complex-conjugate representation of J (see spin_operators)
        @test maximum(abs.(Hcode - conj(Hdirect))) < 1e-3 * maximum(abs.(Hdirect))
        @test eigvals(Hermitian(Hcode)) ≈ eigvals(Hermitian(Hdirect)) rtol = 1e-3
    end

    @testset "get_alm!" begin
        yb = single_ion("Yb3+")
        df = test_blm()
        get_alm!(df, yb; shielded=true)
        for r in eachrow(df)
            il = r.l ÷ 2
            @test r.A * yb.stevens_factors[il] * yb.rad_wavefunction[il] * (1 - yb.shielding_factors[il]) ≈ r.B
        end
        ce = single_ion("Ce3+")                    # γ_J = 0 for Ce3+
        get_alm!(df, ce; shielded=false)
        @test all(isnan, df[df.l .== 6, :A])
    end

    @testset "Thermodynamics" begin
        yb = single_ion("Yb3+")
        blm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5, "B60" => 6.412e-7, "B66" => -8.324e-6))
        E = eigvals(cef_hamiltonian(yb, blm)); E .-= minimum(E)
        @test sum(population_factor(E, 30.0)) ≈ 1.0
        @test partition_function(E, 0.0) == 1.0

        df = DataFrame(T=collect(range(0.05, 2000.0, 20000)))
        cef_entropy!(yb, blm, df)
        # S is integrated from T0 ≈ 0, where the Kramers ground doublet already
        # carries R ln 2: S(∞) - S(T0) = R ln(8/2)
        @test df.SM_CALC[end] ≈ CEF.Rg * log(8 / 2) rtol = 1e-2

        df2 = DataFrame(T=df.T)
        cef_entropy_speclevels!(yb, blm, df2; levels=1:8)
        @test df2.HC_CALC ≈ df.HC_CALC
        cef_entropy_speclevels!(yb, blm, df2; levels=1:4)   # two lowest Kramers doublets
        @test df2.SM_CALC[end] ≈ CEF.Rg * log(4 / 2) rtol = 1e-2
        @test_throws ArgumentError cef_entropy_speclevels!(yb, blm, df2; levels=1:9)
    end

end
