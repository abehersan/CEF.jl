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

    @testset "Spin operators follow the textbook convention" begin
        for J in (1/2, 1, 3/2, 7/2, 15/2)
            Jx, Jy, Jz, Jp, Jm = (spin_operators(J, a) for a in ("x", "y", "z", "+", "-"))
            mJ = -J:J
            @test Jx * Jy - Jy * Jx ≈ im * Jz
            @test Jy * Jz - Jz * Jy ≈ im * Jx
            @test Jz * Jx - Jx * Jz ≈ im * Jy
            @test Jp ≈ Jx + im * Jy
            @test Jm ≈ Jp'
            @test Jz ≈ Diagonal(mJ)
            # J+|m> = sqrt(J(J+1) - m(m+1)) |m+1>
            for (k, m) in enumerate(mJ[1:end-1])
                ket = zeros(Int(2J + 1)); ket[k] = 1
                target = zeros(Int(2J + 1)); target[k+1] = sqrt(J * (J + 1) - m * (m + 1))
                @test Jp * ket ≈ target
            end
        end
    end

    @testset "Stevens operators: explicit (O) vs recursive (EO)" begin
        for ion in RE_IONS
            i = single_ion(ion)
            for l in 1:6, m in -l:l
                O = stevens_O(i, l, m)
                @test isapprox(stevens_EO(i, l, m), O, rtol=1e-10, atol=ATOL * norm(O))
            end
        end
        # O_2^1 is the operator equivalent of xz: (Jz Jx + Jx Jz)/2
        yb = single_ion("Yb3+")
        @test stevens_O(yb, 2, 1) ≈ (yb.Jz * yb.Jx + yb.Jx * yb.Jz) / 2
        @test stevens_O(yb, 2, -2) ≈ yb.Jx * yb.Jy + yb.Jy * yb.Jx
    end

    @testset "Wigner D matrices are unitary" begin
        for l in (2, 4, 6), α in 0:0.4:2π, β in 0:0.3:π
            D = CEF.wigner_D(l, α, β, 0.0)
            @test D' * D ≈ I atol = 1e-10
        end
    end

    @testset "Euler angles" begin
        for v in ([1.0, 1, 1], [1.0, -2, 0.5], [0.3, 0.4, -1.0], [0.0, 0, 1], [0.0, 0, -2], [1.0, 0, 0], [0.0, -3, 0])
            α, β, γ = get_euler_angles(v)
            @test γ == 0.0
            @test CEF.ZYZ_rotmatrix(α, β, γ) * [0, 0, 1] ≈ v / norm(v)
        end
        @test all(rad2deg.(get_euler_angles([1.0, 1, 1])[1:2]) .≈ (45.0, acosd(1 / sqrt(3))))
        @test get_euler_angles([0.0, 0, 0]) == (0.0, 0.0, 0.0)
    end

    @testset "Rotation of CEF parameters" begin
        blm = test_blm()
        yb = single_ion("Yb3+")
        Jv(n) = n[1] * yb.Jx + n[2] * yb.Jy + n[3] * yb.Jz
        # Unitary: the spectrum is unchanged
        for ion in ("Ce3+", "Er3+", "Yb3+")
            i = single_ion(ion)
            E0 = eigvals(cef_hamiltonian(i, blm))
            for α in 0:0.7:2π, β in 0:0.5:π
                @test eigvals(cef_hamiltonian(i, rotate_blm(blm, α, β, 0.3))) ≈ E0 atol = 1e-9
            end
        end
        # Quantization axis: an axial term B20*O20 along z becomes B20*(3(n·J)^2 - J(J+1))
        # with n = R^T z the old z axis expressed in the rotated frame
        for (α, β, γ) in ((0.3, 1.1, -0.4), (2.0, 0.7, 0.0), (-1.2, 2.9, 1.5))
            R = CEF.ZYZ_rotmatrix(α, β, γ)
            H = Matrix(cef_hamiltonian(yb, rotate_blm(blm_dframe(Dict("B20" => 1.0)), α, β, γ)))
            n = R' * [0, 0, 1.0]
            @test H ≈ 3 * Jv(n)^2 - yb.J * (yb.J + 1) * I atol = 1e-9
        end
        # With get_euler_angles(v), z' ∥ v: a field along z' equals a field along v
        for v in ([1.0, 1, 1], [1.0, -2, 0.5], [0.3, 0.4, -1.0]), γ in (0.0, 0.8)
            α, β, _ = get_euler_angles(v)
            blm_v = rotate_blm(blm, α, β, γ)
            E1 = eigvals(cef_hamiltonian(yb, blm_v; B=[0, 0, 2.5]))
            E2 = eigvals(cef_hamiltonian(yb, blm; B=2.5 * v / norm(v)))
            @test E1 ≈ E2 atol = 1e-9
            # Moment along z' in the rotated frame equals the moment along v
            for method in (:O, :EO)
                df1 = cef_table(B=[1.0, 4.0], direction=[0, 0, 1], T=3.0)
                df2 = cef_table(B=[1.0, 4.0], direction=v, T=3.0)
                Mz = Float64[]; Mv = Float64[]
                for (r1, r2) in zip(eachrow(df1), eachrow(df2))
                    push!(Mz, CEF.thermal_moment(yb, rotate_blm(blm, α, β, γ; method=method), [r1.Bx, r1.By, r1.Bz], 3.0; method=method)[3])
                    push!(Mv, dot(CEF.thermal_moment(yb, blm, [r2.Bx, r2.By, r2.Bz], 3.0; method=method), v / norm(v)))
                end
                @test Mz ≈ Mv atol = 1e-9
            end
        end
        # Inverse rotation restores the parameters
        back = rotate_blm(rotate_blm(blm, 0.3, 1.1, -0.4), 0.4, -1.1, -0.3)
        B0 = Dict((r.l, r.m) => r.B for r in eachrow(blm))
        @test all(isapprox(r.B, get(B0, (r.l, r.m), 0.0); atol=1e-12) for r in eachrow(back))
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
        @test maximum(abs.(Hcode - Hdirect)) < 1e-3 * maximum(abs.(Hdirect))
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

        R = CEF.Rg
        df = DataFrame(T=collect(range(0.05, 2000.0, 20000)))
        cef_entropy!(yb, blm, df)
        # absolute entropy: R ln 2 of the Kramers ground doublet at low T, R ln(2J+1) at high T
        @test df.SM_CALC[1] ≈ R * log(2) rtol = 1e-8
        @test df.SM_CALC[end] ≈ R * log(8) rtol = 1e-2
        @test all(diff(df.SM_CALC) .>= -1e-10)                      # S increases with T
        # thermodynamic consistency: S(T2) - S(T1) = ∫ C/T dT
        i1, i2 = 100, 5000
        CT = df.HC_CALC ./ df.T
        integral = sum((CT[i] + CT[i+1]) / 2 * (df.T[i+1] - df.T[i]) for i in i1:i2-1)
        @test df.SM_CALC[i2] - df.SM_CALC[i1] ≈ integral rtol = 1e-4
        # T = 0 and unsorted temperatures are allowed
        d0 = DataFrame(T=[300.0, 0.0, 10.0])
        cef_entropy!(yb, blm, d0)
        @test d0.SM_CALC[2] ≈ R * log(2)
        @test d0.HC_CALC[2] == 0.0
        @test d0.SM_CALC[[1, 3]] ≈ df.SM_CALC[[argmin(abs.(df.T .- t)) for t in (300.0, 10.0)]] rtol = 1e-3
        @test_throws ArgumentError cef_entropy!(yb, blm, DataFrame(T=[-1.0, 1.0]))
        # a field lifts the Kramers degeneracy: S → 0 as T → 0
        dB = DataFrame(T=[0.0, 0.01])
        cef_entropy!(yb, blm, dB; B=[0, 0, 2.0])
        @test dB.SM_CALC[1] == 0.0
        @test dB.SM_CALC[2] < 1e-6 * R

        df2 = DataFrame(T=df.T)
        cef_entropy_speclevels!(yb, blm, df2; levels=1:8)
        @test df2.HC_CALC ≈ df.HC_CALC
        @test df2.SM_CALC ≈ df.SM_CALC
        cef_entropy_speclevels!(yb, blm, df2; levels=1:4)   # two lowest Kramers doublets
        @test df2.SM_CALC[1] ≈ R * log(2) rtol = 1e-8
        @test df2.SM_CALC[end] ≈ R * log(4) rtol = 1e-2
        @test_throws ArgumentError cef_entropy_speclevels!(yb, blm, df2; levels=1:9)
    end

    @testset "cef_table" begin
        df = cef_table(B=0:0.5:2, direction=[0, 3, 4], T=[2.0, 5.0])
        @test names(df) == ["T", "B", "Bx", "By", "Bz"]
        @test nrow(df) == 10
        @test df.By ≈ 0.6 .* df.B && df.Bz ≈ 0.8 .* df.B && all(iszero, df.Bx)
        @test names(cef_table(EN=-1:1, Q=2.0, T=5)) == ["T", "Q", "EN"]
        @test nrow(cef_table(T=1:300)) == 300
        @test_throws ArgumentError cef_table(direction=[0, 0, 1])
        @test_throws ArgumentError cef_table(B=1.0, direction=[0, 0, 0])
        @test_throws ArgumentError cef_table()
    end

    @testset "Inputs from columns or keywords" begin
        yb = single_ion("Yb3+")
        blm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5, "B66" => -8.324e-6))

        # Magnetization: T from a column or from the keyword gives the same result
        d1 = cef_table(B=range(0, 8, 9), direction=[0, 0, 1], T=2.0)
        d2 = select(d1, Not(:T))
        cef_magneticmoment_crystal!(yb, blm, d1)
        cef_magneticmoment_crystal!(yb, blm, d2; T=2.0)
        @test d1.M_CALC ≈ d2.M_CALC
        # ... and the error messages name what is missing
        @test_throws "needs `T`, either as a DataFrame column or as the keyword `T=…`" cef_magneticmoment_crystal!(yb, blm, d2)
        @test_throws "given both as a DataFrame column and as the keyword" cef_magneticmoment_crystal!(yb, blm, d1; T=2.0)
        @test_throws "needs the DataFrame column(s) `Bx`, `By`, `Bz`" cef_magneticmoment_crystal!(yb, blm, cef_table(T=2.0))
        @test_throws "Tip: build the table with `cef_table`" cef_magneticmoment_powder!(yb, blm, cef_table(T=2.0))

        # Powder magnetization: continuous in the molecular-field constant
        dp = cef_table(B=[0.5, 3.0], T=[2.0, 10.0])
        cef_magneticmoment_powder!(yb, blm, dp)
        m0 = copy(dp.M_CALC)
        cef_magneticmoment_powder!(yb, blm, dp; NJ=1e-9)
        @test dp.M_CALC ≈ m0 rtol = 1e-6
        # and equal to the mean of the three crystal directions without NJ
        mean3 = zeros(nrow(dp))
        for n in ([1, 0, 0], [0, 1, 0], [0, 0, 1])
            dc = transform(dp, :B => (b -> b .* n[1]) => :Bx, :B => (b -> b .* n[2]) => :By, :B => (b -> b .* n[3]) => :Bz)
            cef_magneticmoment_crystal!(yb, blm, dc)
            mean3 .+= dc.M_CALC ./ 3
        end
        @test m0 ≈ mean3

        # Crystal magnetization: M_CALC is the component along the field
        dm = cef_table(B=-3.0:1.0:3.0, direction=[1, 2, -1], T=2.0)
        cef_magneticmoment_crystal!(yb, blm, dm)
        nhat = [1, 2, -1] ./ sqrt(6)
        @test dm.M_CALC ≈ [dot([r.Mx_CALC, r.My_CALC, r.Mz_CALC], nhat) for r in eachrow(dm)]
        @test dm.M_CALC ≈ -reverse(dm.M_CALC) atol = 1e-12               # odd in B along a fixed direction
        @test dm.M_CALC[dm.B .== 0.0] == [0.0]
        @test all(dm.M_CALC[dm.B .> 0] .> 0)
        # without a B column the direction is B/|B| (always positive projection)
        dn = select(dm, Not(:B))
        cef_magneticmoment_crystal!(yb, blm, dn)
        @test dn.M_CALC ≈ abs.(dm.M_CALC)
        @test dn.Mx_CALC ≈ dm.Mx_CALC
        bad = DataFrame(B=[1.0], Bx=[2.0], By=[0.0], Bz=[0.0], T=[2.0])
        @test_throws "is not the magnitude of the field" cef_magneticmoment_crystal!(yb, blm, bad)

        # hexagonal symmetry: the in-plane longitudinal moment is isotropic at low field
        hex = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5, "B60" => 6.412e-7, "B66" => -8.324e-6))
        mpar = map(range(0, 2pi, 25)) do a
            d = cef_table(B=1.0, direction=[cos(a), sin(a), 0], T=2.0)
            cef_magneticmoment_crystal!(yb, hex, d)
            (d.M_CALC[1], hypot(d.Mx_CALC[1], d.My_CALC[1], d.Mz_CALC[1]))
        end
        @test maximum(first.(mpar)) - minimum(first.(mpar)) < 1e-6 * maximum(first.(mpar))
        @test all(m -> m[1] ≈ m[2], mpar)                                # M parallel to an in-plane B

        # Susceptibility: field keyword or per-row field columns
        s1 = cef_table(T=1:5:200, B=0.1, direction=[1, 1, 0])
        s2 = select(s1, :T)
        cef_susceptibility_crystal!(yb, blm, s1)
        cef_susceptibility_crystal!(yb, blm, s2; B=0.1 .* [1, 1, 0] ./ sqrt(2))
        @test s1.CHI_CALC ≈ s2.CHI_CALC
        @test_throws "needs the magnetic field" cef_susceptibility_crystal!(yb, blm, cef_table(T=1:10))
        @test_throws "needs `T`" cef_susceptibility_powder!(yb, blm, DataFrame(Temp=1:10))

        # Neutron spectra: constant T/Q from the table, or a groupby loop
        n1 = cef_table(EN=range(-5, 40, 91), Q=2.55, T=10.0)
        n2 = select(n1, :EN)
        cef_neutronxsection_powder!(yb, blm, n1)
        cef_neutronxsection_powder!(yb, blm, n2; Q=2.55, T=10.0)
        @test n1.I_CALC == n2.I_CALC
        n3 = cef_table(EN=range(-5, 40, 91), Q=2.55, T=[10.0, 100.0])
        @test_throws "needs a single value of `T`" cef_neutronxsection_powder!(yb, blm, n3)
        for g in groupby(n3, :T)
            cef_neutronxsection_powder!(yb, blm, g)
        end
        @test n3[n3.T .== 10.0, :I_CALC] == n1.I_CALC
        @test_throws "needs `Q`" cef_neutronxsection_powder!(yb, blm, cef_table(EN=0:1, T=5))

        # Entropy: a constant field may come from the table
        e1 = cef_table(T=range(0.1, 50, 200), B=1.0, direction=[0, 0, 1])
        e2 = select(e1, :T)
        cef_entropy!(yb, blm, e1)
        cef_entropy!(yb, blm, e2; B=[0, 0, 1.0])
        @test e1.SM_CALC ≈ e2.SM_CALC
        @test_throws "needs a single field" cef_entropy!(yb, blm, cef_table(T=[1.0, 2.0], B=[0.0, 1.0], direction=[0, 0, 1]))
    end

    @testset "RPA: CEF excitons" begin
        # Singlet ground state |0⟩ and doublet |±1⟩ at D (J = 1, H = D Jz²) on a chain:
        # transverse exciton ω(h)² = D² + 2D·𝒥(h), 𝒥(h) = 2J cos 2πh
        toy = custom_ion("toy", 1)
        D, J = 1.0, 0.1
        chain = rpa_model(toy, Matrix(1.0I, 3, 3), [[0, 0, 0]], [D * toy.Jz^2],
                          [exchange_bond(1, 1, [1, 0, 0], J)]; T=0.05, epsilon=1e-3)
        @test real(exchange_fourier(chain, [0, 0, 0])) ≈ 2J * I(3)
        @test exchange_fourier(chain, [0.3, 0.1, 0.2]) ≈ exchange_fourier(chain, [0.3, 0.1, 0.2])'
        for h in (0.0, 0.2, 0.5)
            Es = range(0.5, 1.5, 20001)
            peak = Es[argmax([imag(rpa_susceptibility(chain, [h, 0, 0], E)[1, 1]) for E in Es])]
            @test peak ≈ sqrt(D^2 + 4D * J * cos(2pi * h)) atol = 1e-4
            @test maximum(abs(imag(rpa_susceptibility(chain, [h, 0, 0], E)[3, 3])) for E in Es[1:500:end]) < 1e-12
        end
        @test length(rpa_chi0(chain, 0.3)) == 1
        # Stability: 1 + χ⁰(0)𝒥(Q) with χ⁰_xx(0) = 2/D → λ_min = 1 + (2/D)·2J cos 2πh (minimum at h = 1/2)
        @test rpa_stability(chain, [0.5, 0, 0]) ≈ 1 - 4J / D rtol = 1e-6
        @test rpa_stability(chain, [0.0, 0, 0]) ≈ 1.0 rtol = 1e-6          # zz channel: χ⁰_zz(0) = 0
        unstable = rpa_model(toy, Matrix(1.0I, 3, 3), [[0, 0, 0]], [D * toy.Jz^2],
                             [exchange_bond(1, 1, [1, 0, 0], 0.3)]; T=0.05, epsilon=1e-3)
        @test rpa_stability(unstable, [0.5, 0, 0]) ≈ 1 - 1.2 rtol = 1e-6
        @test_logs (:warn, r"unstable in RPA") match_mode=:any cef_rpa_crystal!(unstable, cef_table(HKL=[0.5, 0, 0], EN=[0.5]))
        @test_logs min_level=Base.CoreLogging.Warn cef_rpa_crystal!(chain, cef_table(HKL=[0.5, 0, 0], EN=[0.5]))

        # The same lattice described by a doubled cell gives the same χ(Q,ω) per ion
        H = 1.0 * toy.Jz^2 + 0.2 * (toy.Jx^2 - toy.Jy^2)
        Jx = [0.08 0.01 0; 0.01 0.05 0; 0 0 0.03]
        B = [0.5, 0.2, 1.0]
        prim = rpa_model(toy, Matrix(2.0I, 3, 3), [[0, 0, 0]], [H],
                         [exchange_bond(1, 1, [1, 0, 0], Jx), exchange_bond(1, 1, [0, 1, 0], 0.04)];
                         T=3.0, epsilon=0.02, fields=[B])
        dbl = rpa_model(toy, Matrix(Diagonal([4.0, 2.0, 2.0])), [[0, 0, 0], [0.5, 0, 0]], [H, H],
                        [exchange_bond(1, 2, [0, 0, 0], Jx), exchange_bond(2, 1, [1, 0, 0], Jx),
                         exchange_bond(1, 1, [0, 1, 0], 0.04), exchange_bond(2, 2, [0, 1, 0], 0.04)];
                        T=3.0, epsilon=0.02, fields=[B, B])
        @test dbl.moments[1] ≈ prim.moments[1] && dbl.moments[2] ≈ prim.moments[1]
        for q in ([0.13, 0.27, 0.0], [0.5, 0.5, 0.0], [0.71, 0.0, 0.3]), E in (-0.4, 0.0, 0.9, 1.3)
            @test sum_sublattices(rpa_susceptibility(prim, q, E)) ≈ sum_sublattices(rpa_susceptibility(dbl, [2q[1], q[2], q[3]], E))
        end
        χfull = rpa_susceptibility(dbl, [0.1, 0, 0], 0.5)
        @test size(χfull) == (6, 6)
        X0 = CEF.chi0_matrix(dbl, 0.5); JQ = exchange_fourier(dbl, [0.1, 0, 0])
        @test (I + X0 * JQ) * χfull ≈ X0                         # the RPA equation itself
        d1 = cef_table(HKL=[0.13, 0.27, 0.0], EN=range(-1, 2, 61))
        d2 = cef_table(HKL=[0.26, 0.27, 0.0], EN=range(-1, 2, 61))
        cef_rpa_crystal!(prim, d1; components=true)
        cef_rpa_crystal!(dbl, d2; components=true)
        @test d1.I_CALC ≈ d2.I_CALC && d1.Sxy_CALC ≈ d2.Sxy_CALC
        @test d1.Syx_CALC ≈ conj.(d1.Sxy_CALC)
        @test all(>(0), d1.I_CALC) && all(>(0), d1.Sxx_CALC)

        # Mean field: the induced moment is the single-ion moment in B - 𝒥(0)⟨J⟩/(g μB)
        yb = single_ion("Yb3+")
        blm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5, "B60" => 6.412e-7, "B66" => -8.324e-6))
        Hyb = Matrix(cef_hamiltonian(yb, blm))
        mf = rpa_model(yb, Matrix(4.0I, 3, 3), [[0, 0, 0]], [Hyb], [exchange_bond(1, 1, [0, 0, 1], 0.02)];
                       T=2.0, fields=[[0, 0, 3.0]])
        mz = mf.moments[1][3]
        Beff = 3.0 - 2 * 0.02 * mz / (yb.gj * CEF.muB)
        dm = cef_table(B=Beff, direction=[0, 0, 1], T=2.0)
        cef_magneticmoment_crystal!(yb, blm, dm)
        @test yb.gj * mz ≈ dm.M_CALC[1] rtol = 1e-6
        @test mf.moments[1][1:2] ≈ [0, 0] atol = 1e-10

        # Mean-field magnetic structures
        lat1 = Matrix(1.0I, 3, 3)
        s12 = custom_ion("s12", 1//2; gj=2.0)
        # S = 1/2 ferromagnetic chain (J = -1 meV, z = 2): T_c = z|J|S(S+1)/3k_B = 5.80 K
        fm = rpa_model(s12, lat1, [[0, 0, 0]], [zeros(2, 2)], [exchange_bond(1, 1, [1, 0, 0], -1.0)]; T=2.0)
        rfm = calc_meanfield_structure(fm, [0, 0, 0], 2.0)
        mfm = norm(rfm.moments[1])
        @test mfm ≈ 0.5 * tanh(2 * mfm / (2 * CEF.kB * 2.0)) rtol = 1e-6       # m = S tanh(z|J|m / 2k_BT)
        @test rfm.stability >= -CEF.PREC
        @test rfm.free_energy < meanfield_free_energy(fm)                      # below the paramagnet
        @test rfm.solutions[end].stability < 0                                 # the paramagnetic start is unstable
        @test norm(calc_meanfield_structure(fm, [0, 0, 0], 10.0).moments[1]) < 1e-6
        # S = 1/2 antiferromagnetic chain: no stable state in one cell, Néel state in a doubled cell
        afm = rpa_model(s12, lat1, [[0, 0, 0]], [zeros(2, 2)], [exchange_bond(1, 1, [1, 0, 0], 1.0)];
                        T=0.05, epsilon=0.002)
        @test rpa_stability(afm, [0.5, 0, 0]) < 0
        @test_logs (:warn, r"no stable mean-field solution") calc_meanfield_structure(afm, [0, 0, 0], 0.05; ntrials=3)
        rafm = calc_meanfield_structure(afm, [0, 0, 0], 0.05; supercell=[2, 1, 1])
        @test rafm.moments[1] ≈ -rafm.moments[2]
        @test norm(rafm.moments[1]) ≈ 0.5 rtol = 1e-6
        @test rafm.stability >= -CEF.PREC
        @test length(rafm.model.positions) == 2 && rafm.model.latvecs ≈ Diagonal([2.0, 1.0, 1.0])
        @test real(sum_sublattices(exchange_fourier(rafm.model, [0, 0, 0]))) ≈ 2 * 1.0 * I(3)   # z J per ion
        # its RPA spectrum at low T is the linear spin wave ω = 2JS|sin 2πh| (h in the original cell)
        for h in (0.1, 0.25)
            Es = range(0.05, 1.5, 2901)
            absorptive = [real(tr((c -> (c - c') / 2im)(sum_sublattices(rpa_susceptibility(rafm.model, [2h, 0, 0], E)))))
                          for E in Es]
            @test Es[argmax(absorptive)] ≈ abs(sin(2pi * h)) atol = 1e-3
        end
        # Singlet ground state (J = 1, H = D Jz²): induced-moment order only for |J| > D/4
        for (Jex, ordered) in ((-0.2, false), (-0.3, true))
            singlet = rpa_model(toy, lat1, [[0, 0, 0]], [1.0 * toy.Jz^2], [exchange_bond(1, 1, [1, 0, 0], Jex)]; T=0.05)
            rs = calc_meanfield_structure(singlet, [0, 0, 0], 0.05)
            @test (norm(rs.moments[1]) > 0.1) == ordered
            @test abs(rs.moments[1][3]) < 1e-8                                  # moment in the xy plane
            @test rs.stability >= -CEF.PREC
        end
        @test_throws ArgumentError calc_meanfield_structure(fm, [0, 0], 1.0)
        @test_throws ArgumentError calc_meanfield_structure(fm, [0, 0, 0], 1.0; supercell=[0, 1, 1])

        # Without exchange: single-ion spectrum, including detailed balance (E < 0)
        width = 0.002
        free = rpa_model(yb, Matrix(5.0I, 3, 3), [[0, 0, 0]], [Hyb], exchange_bond[]; T=50.0, epsilon=width)
        q = [0.3, 0.1, 0.7]
        EN = collect(-8:width/5:8)
        dr = cef_table(HKL=q, EN=EN)
        cef_rpa_crystal!(free, dr)
        ds = cef_table(EN=EN, T=50.0)
        cef_neutronxsection_crystal!(yb, blm, ds; Qcart=collect(free.recipvecs * q), method=:O,
                                     resfunc=(E, E0) -> lorentz(x=E, mu=E0, A=1.0, gamma=width))
        for c in (-6.7, 0.0, 6.7)                        # 6.7 meV: transition between excited doublets
            w = findall(e -> abs(e - c) < 0.5, EN)
            @test sum(dr.I_CALC[w]) ≈ sum(ds.I_CALC[w]) rtol = 0.01
        end
        Δ = free.levels[1][5] - free.levels[1][3]
        wp = findall(e -> abs(e - Δ) < 0.5, EN)
        wm = findall(e -> abs(e + Δ) < 0.5, EN)
        @test sum(ds.I_CALC[wm]) / sum(ds.I_CALC[wp]) ≈ exp(-Δ / (CEF.kB * 50.0)) rtol = 0.01

        # Quasi-elastic line of a free J = 1 ion: S(ω→0) = J(J+1)/(3π epsilon_el), from either side of 0
        para = rpa_model(toy, Matrix(2.0I, 3, 3), [[0, 0, 0]], [zeros(3, 3)], exchange_bond[]; T=5.0, epsilon=0.01)
        for E in (0.0, 1e-16, -1e-16)
            ω = CEF.nonzero_energy(E)
            Sab = CEF.dynamical_structure_factor(rpa_susceptibility(para, [0.1, 0, 0], ω), ω, 5.0)
            @test real(Sab[1, 1]) ≈ 2 / (3pi * 0.01) rtol = 1e-4
        end
        # sum rule ∫ Σα Sαα dω = J(J+1) for a paramagnet
        sr = rpa_model(toy, Matrix(2.0I, 3, 3), [[0, 0, 0]], [H], exchange_bond[]; T=3.0, epsilon=1e-3)
        Es = range(-6, 6, 60001)
        total = 0.0
        for E in Es
            ω = CEF.nonzero_energy(E)
            Sab = CEF.dynamical_structure_factor(rpa_susceptibility(sr, [0.1, 0, 0], ω), ω, 3.0)
            total += real(tr(Sab)) * step(Es)
        end
        @test total ≈ 2.0 rtol = 2e-3

        # Powder average without exchange → (2/3) Tr S
        dp = cef_table(Q=1.0, EN=[-0.9, 0.3, 1.1])
        cef_rpa_powder!(sr, dp; npoints=2000)
        q1 = [1 / (2pi / 2), 0, 0]                       # |Q| = 1 Å⁻¹ for a = 2 Å
        tr23 = map(dp.EN) do E
            Sab = CEF.dynamical_structure_factor(rpa_susceptibility(sr, q1, E), E, 3.0)
            CEF.CC * (toy.gj * dipolar_formfactor(toy, 1.0))^2 * (2/3) * real(tr(Sab))
        end
        @test dp.I_CALC ≈ tr23 rtol = 1e-3

        # Resolution convolution conserves the integrated intensity
        dc = cef_table(HKL=[0.2, 0, 0], EN=range(-3, 4, 1401))
        dn = copy(dc)
        cef_rpa_crystal!(prim, dn)
        cef_rpa_crystal!(prim, dc; resfunc=(E, Epeak) -> CEF.TAS_resfunc(E, Epeak, x -> 0.2 / (2sqrt(2log(2)))))
        @test sum(dc.I_CALC) ≈ sum(dn.I_CALC) rtol = 1e-2
        @test maximum(dc.I_CALC) < maximum(dn.I_CALC)

        # The resolution kernel may depend on the energy transfer (TAS_resfunc with σ(E))
        dw = copy(dn)
        cef_rpa_crystal!(prim, dw; resfunc=(E, Epeak) -> CEF.TAS_resfunc(E, Epeak, x -> 0.05 + 0.05 * abs(x)))
        @test sum(dw.I_CALC) ≈ sum(dn.I_CALC) rtol = 2e-2
        @test !(dw.I_CALC ≈ dc.I_CALC)

        # Input checks
        @test_throws "needs the DataFrame column(s) `H`, `K`, `L`" cef_rpa_crystal!(chain, cef_table(EN=0:1))
        @test_throws "needs the DataFrame column(s) `Q`" cef_rpa_powder!(chain, cef_table(EN=0:1))
        @test_throws "temperature is a property of the model" cef_rpa_crystal!(chain, cef_table(HKL=[0, 0, 0], EN=0:1, T=7.0))
        @test_throws ArgumentError rpa_model(toy, Matrix(1.0I, 3, 3), [[0, 0, 0]], [H], exchange_bond[]; T=0.0)
        @test_throws ArgumentError rpa_model(toy, Matrix(1.0I, 3, 3), [[0, 0, 0]], [H], [exchange_bond(1, 1, [0, 0, 0], 1.0)]; T=1.0)
        @test_throws ArgumentError rpa_model(toy, Matrix(1.0I, 3, 3), [[0, 0, 0]], [H], [exchange_bond(1, 2, [0, 0, 0], 1.0)]; T=1.0)
        if isnothing(Base.get_extension(CEF, :CEFSunnyExt))
            @test_throws "using Sunny" cef_system(nothing, toy, blm)
        end
    end

    if !isnothing(Base.find_package("Sunny"))
        @eval import Sunny
        @testset "RPA with Sunny.jl" begin
            er = single_ion("Er3+")
            # Sunny's basis is m = J…-J: reversing it gives the CEF.jl operators
            Ss = Sunny.spin_matrices(er.J)
            @test all(Matrix(Ss[k])[end:-1:1, end:-1:1] ≈ op for (k, op) in enumerate((er.Jx, er.Jy, er.Jz)))

            cryst = Sunny.Crystal(Sunny.lattice_vectors(10.0, 10.0, 10.0, 90, 90, 90), [[1/8, 1/8, 1/8]], 227;
                                  types=["Er3"])
            blm = blm_dframe(Dict("B40" => -1e-3, "B44" => -5e-3, "B60" => 1e-5, "B64" => -21e-5))
            sys = cef_system(cryst, er, blm)
            Sunny.set_exchange!(sys, 0.01, Sunny.Bond(2, 3, [0, 0, 0]))
            model = rpa_model(sys, er; T=2.0, epsilon=0.02)
            E0 = eigvals(cef_hamiltonian(er, blm)); E0 .-= minimum(E0)
            @test length(model.positions) == 8
            @test all(l -> l ≈ E0, model.levels)
            JQ = exchange_fourier(model, [0, 0, 0])
            @test all(s -> real(sum(JQ[3s-2, 1:3:end])) ≈ 0.04, 1:8)       # diamond lattice: z = 4
            @test_throws "Symmetry-violating" cef_system(cryst, er, blm_dframe(Dict("B20" => 0.1)))

            # A Sunny model equals the same model built by hand
            ybion = single_ion("Yb3+")
            ybblm = blm_dframe(Dict("B20" => 0.5622, "B40" => 1.6087e-5))
            tet = Sunny.Crystal(Sunny.lattice_vectors(4.0, 4.0, 6.0, 90, 90, 90), [[0, 0, 0]], 123)
            sys2 = cef_system(tet, ybion, ybblm)
            Sunny.set_exchange!(sys2, 0.03, Sunny.Bond(1, 1, [1, 0, 0]))
            Sunny.set_field!(sys2, [0.0, 0.0, 2.0] * Sunny.Units(:meV, :angstrom).T)
            m1 = rpa_model(sys2, ybion; T=3.0, epsilon=0.05)
            m2 = rpa_model(ybion, Matrix(Diagonal([4.0, 4.0, 6.0])), [[0, 0, 0]],
                           [Matrix(cef_hamiltonian(ybion, ybblm))],
                           [exchange_bond(1, 1, [1, 0, 0], 0.03), exchange_bond(1, 1, [0, 1, 0], 0.03)];
                           T=3.0, epsilon=0.05, fields=[[0, 0, 2.0]])
            @test m1.moments[1] ≈ m2.moments[1]
            @test m1.moments[1][3] > 0                                   # moment along the field
            for q in ([0.1, 0.2, 0.3], [0.5, 0, 0]), E in (-1.0, 0.0, 2.0)
                @test rpa_susceptibility(m1, q, E) ≈ rpa_susceptibility(m2, q, E)
            end
            # Spin or g-factor inconsistent with the ion are rejected
            sysbad = Sunny.System(tet, [1 => Sunny.Moment(s=7/2, g=2.0)], :SUN)
            @test_throws "g_J" rpa_model(sysbad, ybion; T=1.0)
            @test_throws ":SUN mode" rpa_model(Sunny.System(tet, [1 => Sunny.Moment(s=7/2, g=8/7)], :dipole), ybion; T=1.0)
        end
    end

    @testset "Point-charge model plotting" begin
        yb = single_ion("Yb3+")
        pcm = make_pcm(yb, [4, 4, 6, 90, 90, 120], [[0.3, 0, 0, -2.0], [0, 0.3, 0, -2.0], [0, 0, 0.4, 1.0]])
        # Without a Makie backend loaded, plot_pcm explains what to do
        if isnothing(Base.get_extension(CEF, :CEFMakieExt))
            @test_throws "using CairoMakie" plot_pcm(pcm)
        end
        mktempdir() do dir
            path = gnuplot_pcm(pcm; path=joinpath(dir, "pcm.gp"))
            @test isfile(path) && isabspath(path)
            script = read(path, String)
            @test occursin("splot \$charges", script)
            @test count(==('\n'), split(script, "\$charges << EOD")[2] |> x -> split(x, "EOD")[1]) == 4
        end
    end

end
