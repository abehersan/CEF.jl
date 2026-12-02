"""
    local_env

Point-charge model (PCM) of the local environment of a magnetic ion. Create it
with [`make_pcm`](@ref) and compute crystal-field parameters with
[`calc_cefparams!`](@ref).

Every high-level routine that accepts `(ion, cefparams, ...)` also accepts a
`local_env` in their place; the parameters are then computed on demand.

# Fields
- `ion::mag_ion`: the central magnetic ion (placed at the origin).
- `lparams::SVector{6}`: lattice parameters ``[a, b, c, \\alpha, \\beta, \\gamma]`` (Å, degrees).
- `dlattvecs::MMatrix{3,3}`: direct lattice vectors ``\\mathbf{a}, \\mathbf{b}, \\mathbf{c}`` as columns (Å).
- `rlattvecs::MMatrix{3,3}`: reciprocal lattice vectors ``\\mathbf{a}^*, \\mathbf{b}^*, \\mathbf{c}^*`` as columns (Å⁻¹, including ``2\\pi``).
- `Vd::Real`, `Vr::Real`: direct and reciprocal unit-cell volumes.
- `cartesian_pointcs::Vector{SVector{4}}`: point charges as ``(x, y, z, Z)`` (Å, units of ``|e|``).
- `spherical_pointcs::Vector{SVector{4}}`: point charges as ``(r, \\theta, \\phi, Z)``
  (Å, radians, units of ``|e|``), whichever input convention was used.
- `cefparams::DataFrame`: Stevens parameters with columns `B`, `l`, `m`
  (empty until [`calc_cefparams!`](@ref) is called).
"""
Base.@kwdef mutable struct local_env
    ion::mag_ion
    lparams::VEC{6}
    dlattvecs::MAT3
    rlattvecs::MAT3
    Vr::Real
    Vd::Real
    cartesian_pointcs::Vector{VEC{4}}
    spherical_pointcs::Vector{VEC{4}}
    cefparams::DataFrame
end


function Base.show(io::IO, ::MIME"text/plain", pcenv::local_env)
    display(pcenv.ion)
    println()
    printstyled(io,"Lattice parameters [a, b, c, α, β, γ]: $(pcenv.lparams)\n")
    println()
    printstyled(io,"Lattice vector a (Å): \t\t$(pcenv.dlattvecs[:,1])\n")
    printstyled(io,"Lattice vector b (Å): \t\t$(pcenv.dlattvecs[:,2])\n")
    printstyled(io,"Lattice vector c (Å): \t\t$(pcenv.dlattvecs[:,3])\n")
    printstyled(io,"Lattice vector a* (1/Å): \t$(pcenv.rlattvecs[:,1])\n")
    printstyled(io,"Lattice vector b* (1/Å): \t$(pcenv.rlattvecs[:,2])\n")
    printstyled(io,"Lattice vector c* (1/Å): \t$(pcenv.rlattvecs[:,3])\n")
    println()
    println("Point charge coordinates")
    printstyled(io, "Cartesian (Å, Ze):\n\tx\t\ty\t\tz\t\tZ\n")
    for pc in pcenv.cartesian_pointcs
        x,y,z,Z=pc
        LBL=@sprintf("\t%+3.5f\t%+3.5f\t%+3.5f\t%+3.5f\n",x,y,z,Z)
        printstyled(io,LBL)
    end
    println()
    printstyled(io, "Spherical (Å, deg., Ze):\n\tr\t\tθ\t\tϕ\t\tZ\n")
    for pc in pcenv.spherical_pointcs
        rr,th,ph,Z=pc
        LBL=@sprintf("\t%+3.5f\t%+3.5f\t%+3.5f\t%+3.5f\n",rr,th*180/pi,ph*180/pi,Z)
        printstyled(io,LBL)
    end
    return nothing
end


"""
    make_pcm(ion::mag_ion, lparams, pointcharges; coords=:cartesian) -> local_env

Build a point-charge model around `ion`, which sits at the origin.

# Arguments
- `lparams`: lattice parameters `[a, b, c, α, β, γ]` in Å and degrees.
- `pointcharges`: iterable of 4-vectors `[p1, p2, p3, Z]` where `Z` is the charge
  in units of ``|e|`` (ligand anions are typically negative).
- `coords`:
  - `:cartesian` — `(p1, p2, p3)` are *fractional* coordinates relative to the
    lattice vectors; they are converted to Cartesian Å with [`lattice_vectors`](@ref).
  - `:spherical` — `(p1, p2, p3) = (r, θ, ϕ)` with `r` in Å and angles in degrees.

The returned `local_env` has an empty `cefparams` table; call
[`calc_cefparams!`](@ref) to fill it.

# Examples
```julia
yb  = single_ion("Yb3+")
pcs = [[0, 0,  0.5, -2.0],
       [0, 0, -0.5, -2.0]]          # two O²⁻ along c
pcm = make_pcm(yb, [4.0, 4.0, 4.0, 90, 90, 90], pcs)
calc_cefparams!(pcm)
pcm.cefparams
```
"""
function make_pcm(ion,lparams,pointcharges;coords::Symbol=:cartesian)::local_env
    dlattvecs,rlattvecs=lattice_vectors(lparams...)
    cartesian_pointcs=VEC{4}[]
    spherical_pointcs=VEC{4}[]
    if isequal(coords,:cartesian)
        for pc in pointcharges
            pccart=dlattvecs*pc[1:3]
            pcsphe=to_spherical(pccart)
            push!(cartesian_pointcs,VEC{4}(pccart...,pc[end]))
            push!(spherical_pointcs,VEC{4}(pcsphe...,pc[end]))
        end
    elseif isequal(coords,:spherical)
        for pc in pointcharges
            r,th,ph=pc[1:3]                  # input angles in degrees
            pccart=to_cartesian(pc[1:3])
            push!(cartesian_pointcs,VEC{4}(pccart...,pc[end]))
            push!(spherical_pointcs,VEC{4}(r,deg2rad(th),deg2rad(ph),pc[end]))  # stored in radians
        end
    else
        throw(ArgumentError("Coordinates $coords not understood. Use one of either :spherical or :cartesian"))
    end
    lenv=local_env(
        ion=ion,
        lparams=VEC{6}(lparams),
        dlattvecs=dlattvecs,
        rlattvecs=rlattvecs,
        Vd=abs(dot(dlattvecs[:,1],cross(dlattvecs[:,2],dlattvecs[:,3]))),
        Vr=abs(dot(rlattvecs[:,1],cross(rlattvecs[:,2],rlattvecs[:,3]))),
        cartesian_pointcs=cartesian_pointcs,
        spherical_pointcs=spherical_pointcs,
        cefparams=DataFrame()
    )
    return lenv
end


"""
    lattice_vectors(a, b, c, α, β, γ) -> (dlattvecs, rlattvecs)

Direct and reciprocal lattice vectors from lattice parameters (Å, degrees).

The convention places ``\\mathbf{a} \\parallel \\hat{x}`` and ``\\mathbf{b}`` in the
``xy``-plane. Vectors are returned as the *columns* of two `3×3` matrices; the
reciprocal vectors satisfy ``\\mathbf{a}_i \\cdot \\mathbf{a}^*_j = 2\\pi\\delta_{ij}``.

# Examples
```jldoctest
julia> d, r = lattice_vectors(2.0, 2.0, 2.0, 90, 90, 90);

julia> d[:, 1] ≈ [2, 0, 0]
true

julia> d' * r ≈ 2π * I
true
```
"""
function lattice_vectors(a,b,c,alpha,beta,gamma)
    @assert all(0 < x < 180 for x in (alpha, beta, gamma))
    sgamma=sind(gamma)
    cgamma=cosd(gamma)
    cbeta=cosd(beta)
    calpha=cosd(alpha)
    a1=[a,0.0,0.0]
    a2=[b*cgamma,b*sgamma,0]
    a3x=c*cbeta
    a3y=(c/sgamma)*(calpha-cbeta*cgamma)
    a3z=(c/sgamma)*sqrt(sgamma^2-calpha^2-cbeta^2+2*calpha*cbeta*cgamma)
    a3=[a3x,a3y,a3z]
    dlattvecs=MAT3(hcat(a1,a2,a3))

    VV=dot(a1,cross(a2,a3))
    b1=(2pi/VV)*cross(a2,a3)
    b2=(2pi/VV)*cross(a3,a1)
    b3=(2pi/VV)*cross(a1,a2)
    rlattvecs=MAT3(hcat(b1,b2,b3))

    return (dlattvecs,rlattvecs)
end


"""
    to_spherical(v) -> SVector{3}

Convert Cartesian `(x, y, z)` to spherical `(r, θ, ϕ)`, angles in radians.
"""
function to_spherical(cartvec)::VEC3
    x,y,z=cartvec
    r=sqrt(x^2+y^2+z^2)
    theta=if isapprox(r,0,atol=PREC)
        0.0
    else
        acos(clamp(z/r,-1,1))
    end
    phi=atan(y,x)
    return VEC3(r,theta,phi)
end


"""
    to_cartesian(v) -> SVector{3}

Convert spherical `(r, θ, ϕ)` with angles in **degrees** to Cartesian `(x, y, z)`.
"""
function to_cartesian(sphvec)::VEC3
    r,th,ph=sphvec
    x=r*sind(th)*cosd(ph)
    y=r*sind(th)*sind(ph)
    z=r*cosd(th)
    return VEC3(x,y,z)
end


# Implemented in ext/CEFMakieExt.jl, loaded together with any Makie backend.
function plot_pcm_makie end


"""
    plot_pcm(pcm::local_env; bonds=true, lattice=true, lattice_scale=:auto, labels=false,
             colormap=:balance, size=(720, 640), azimuth=1.275π, elevation=π/8) -> Makie.Figure

Draw the point-charge model in 3D with Makie: the central ion at the origin,
the point charges coloured (and sized) by their charge, dashed ion–charge bonds,
and the direct lattice vectors **a**, **b**, **c**.

Requires a Makie backend to be loaded first:
```julia
using CEF, CairoMakie            # static figures (PNG, PDF, SVG)
fig = plot_pcm(pcm)
save("pcm.pdf", fig)
```
With `using GLMakie` instead, the figure opens in a window that can be rotated
with the mouse.

# Keywords
- `bonds`: draw dashed lines from the ion to every charge.
- `lattice`: draw the lattice vectors.
- `lattice_scale`: factor applied to the drawn lattice vectors. `:auto` shrinks
  them to the size of the charge shell when they are much longer (the factor
  is then given in the title); use `1` to draw them to scale.
- `labels`: annotate each charge with its value.
- `colormap`: diverging colormap for the charges (symmetric around zero).
- `size`, `azimuth`, `elevation`: figure size and initial viewing angles.

Without Makie, use [`gnuplot_pcm`](@ref) to write a gnuplot script instead.
"""
function plot_pcm(pcm::local_env; path=nothing, kwargs...)
    if !isnothing(path)
        Base.depwarn("`plot_pcm(pcm; path=…)` writing a gnuplot script is deprecated; " *
                     "use `gnuplot_pcm(pcm; path=…)` instead.", :plot_pcm)
        return gnuplot_pcm(pcm; path=path)
    end
    if isempty(methods(plot_pcm_makie))
        error("plot_pcm needs a Makie backend. Run `using CairoMakie` (static figures) or " *
              "`using GLMakie` (interactive window) and call plot_pcm again.\n" *
              "Without Makie, write a gnuplot script with `gnuplot_pcm(pcm)`.")
    end
    return plot_pcm_makie(pcm; kwargs...)
end


"""
    gnuplot_pcm(pcm::local_env; path="pcm.gp", terminal=nothing, output=nothing, run=false) -> String

Write a gnuplot script drawing the point-charge model in 3D (central ion,
charges coloured by their value, ion–charge bonds and lattice vectors) and
return its absolute path. Instructions for viewing it are printed.

To view the plot:
- from a shell: `gnuplot -persist pcm.gp`
- inside an interactive gnuplot session: `load 'pcm.gp'`
- directly from Julia: `gnuplot_pcm(pcm; run=true)` (needs `gnuplot` on the `PATH`)

Drag with the mouse to rotate the view in interactive terminals.

# Keywords
- `path`: file name of the script.
- `terminal`: gnuplot terminal, e.g. `"qt"`, `"wxt"` or `"pngcairo size 800,700"`;
  by default gnuplot's own default terminal is used.
- `output`: output file for file terminals (e.g. `"pcm.png"` with `terminal="pngcairo"`).
- `run`: launch gnuplot on the script right away.
"""
function gnuplot_pcm(pcm::local_env; path::AbstractString="pcm.gp", terminal=nothing, output=nothing, run::Bool=false)::String
    path = abspath(path)
    pcs = pcm.cartesian_pointcs
    qmax = isempty(pcs) ? 1.0 : max(maximum(abs(pc[4]) for pc in pcs), CUTOFF)
    open(path, "w") do io
        println(io, "# CEF.jl point-charge model: $(pcm.ion.ion)")
        println(io, "# View with:  gnuplot -persist $(path)   or, inside gnuplot:  load '$(path)'")
        if !isnothing(terminal)
            println(io, "set terminal $terminal")
        end
        if !isnothing(output)
            println(io, "set output '$output'")
        end
        println(io, "\$ion << EOD\n0 0 0\nEOD")
        println(io, "\$charges << EOD")
        for pc in pcs
            println(io, join(pc, " "))
        end
        println(io, "EOD")
        println(io, "\$lattice << EOD")
        for v in eachcol(pcm.dlattvecs)
            println(io, "0 0 0 ", join(v, " "))
        end
        println(io, "EOD")
        println(io, """
            set title 'Point-charge model: $(pcm.ion.ion)'
            set xlabel 'x (Å)'; set ylabel 'y (Å)'; set zlabel 'z (Å)'
            set view equal xyz
            set ticslevel 0
            set palette defined (-1 'blue', 0 'grey90', 1 'red')
            set cbrange [$(-qmax):$(qmax)]
            set cblabel 'Z (|e|)'
            splot \$charges using (0):(0):(0):1:2:3 with vectors nohead dt 3 lc rgb 'grey50' notitle, \\
                  \$lattice every ::0::0 using 1:2:3:4:5:6 with vectors head filled lw 2 lc rgb 'red' title 'a', \\
                  \$lattice every ::1::1 using 1:2:3:4:5:6 with vectors head filled lw 2 lc rgb 'dark-green' title 'b', \\
                  \$lattice every ::2::2 using 1:2:3:4:5:6 with vectors head filled lw 2 lc rgb 'blue' title 'c', \\
                  \$charges using 1:2:3:4 with points pt 7 ps 2 lc palette title 'point charges', \\
                  \$ion using 1:2:3 with points pt 7 ps 3 lc rgb 'purple' title '$(pcm.ion.ion)'""")
        if !isnothing(output)
            println(io, "unset output")
        end
    end
    gp = Sys.which("gnuplot")
    if run && !isnothing(gp)
        Base.run(`$gp -persist $path`; wait=false)
        @info "Point-charge model written to $path and opened in gnuplot."
    else
        msg = "Point-charge model written to $path\n" *
              "View it with:\n" *
              "    gnuplot -persist $path          (from a shell)\n" *
              "    load '$path'                    (inside gnuplot)\n" *
              "    gnuplot_pcm(pcm; run=true)      (from Julia)"
        if isnothing(gp)
            msg *= "\ngnuplot was not found on your PATH; install it first " *
                   "(e.g. `brew install gnuplot` or `sudo apt install gnuplot`)."
        end
        @info msg
    end
    return path
end


"""
    tesseral_harmonics(l::Int, m::Int, x, y, z, r) -> Real

Normalized real (tesseral) spherical harmonic ``Z_{lm}`` evaluated at the point
``(x, y, z)`` with ``r = \\sqrt{x^2+y^2+z^2}``, for ``0 \\le l \\le 6`` and
``-l \\le m \\le l``. Negative ``m`` gives the sine-type (``\\sin m\\phi``) harmonic,
positive ``m`` the cosine-type one. No Condon–Shortley phase is included: every
``Z_{lm}`` is a positive prefactor times the Cartesian polynomial associated
with the Stevens operator ``O_l^m`` (see [`CEF.tesseral_prefactor`](@ref)).

Used by [`calc_cefparams!`](@ref) to evaluate the crystal-field lattice sums.
"""
function tesseral_harmonics(l::Int64,m::Int64,x::Real,y::Real,z::Real,r::Real)::Real
    if isequal(l,0)
        T00=+sqrt(1/(4*pi))
        return T00
    end
    if isequal(l,1)
        if isequal(m,-1)
            T1m1=+sqrt(3/(4*pi))*(y/r)
            return T1m1
        elseif isequal(m,0)
            T10=+sqrt(3/(4*pi))*(z/r)
            return T10
        elseif isequal(m,+1)
            T11=+sqrt(3/(4*pi))*(x/r)
            return T11
        end
    end
    if isequal(l,2)
        if isequal(m,-2)
            T2m2=+sqrt(15/pi)*(1/4)*((2*x*y)/r^2)
            return T2m2
        elseif isequal(m,-1)
            T2m1=+sqrt(15/pi)*(1/2)*((y*z)/r^2)
            return T2m1
        elseif isequal(m,0)
            T20=+sqrt(5/pi)*(1/4)*((3*z^2-r^2)/r^2)
            return T20
        elseif isequal(m,+1)
            T21=+sqrt(15/pi)*(1/2)*((x*z)/r^2)
            return T21
        elseif isequal(m,+2)
            T22=+sqrt(15/pi)*(1/4)*((x^2-y^2)/r^2)
            return T22
        end
    end
    if isequal(l,3)
        if isequal(m,-3)
            T3m3=+sqrt(35/(32*pi))*((3*x^2*y-y^3)/r^3)
            return T3m3
        elseif isequal(m,-2)
            T3m2=+sqrt(105/(16*pi))*((2*x*y*z)/r^3)
            return T3m2
        elseif isequal(m,-1)
            T3m1=+sqrt(21/(32*pi))*(y*(5*z^2-r^2)/r^3)
            return T3m1
        elseif isequal(m,0)
            T30=+sqrt(7/(16*pi))*(z*(5*z^2-3*r^2)/r^3)
            return T30
        elseif isequal(m,+1)
            T31=+sqrt(21/(32*pi))*(x*(5*z^2-r^2)/r^3)
            return T31
        elseif isequal(m,+2)
            T32=+sqrt(105/(16*pi))*(z*(x^2-y^2)/r^3)
            return T32
        elseif isequal(m,+3)
            T33=+sqrt(35/(32*pi))*((x^3-3*x*y^2)/r^3)
            return T33
        end
    end
    if isequal(l,4)
        if isequal(m,-4)
            T4m4=+sqrt(35/pi)*(3/16)*(4*(x^3*y-x*y^3)/r^4)
            return T4m4
        elseif isequal(m,-3)
            T4m3=+sqrt(70/pi)*(3/8)*(z*(3*x^2*y-y^3)/r^4)
            return T4m3
        elseif isequal(m,-2)
            T4m2=+sqrt(5/pi)*(3/8)*(2*x*y*(7*z^2-r^2)/r^4)
            return T4m2
        elseif isequal(m,-1)
            T4m1=+sqrt(5/(2*pi))*(3/4)*(y*z*(7*z^2-3*r^2)/r^4)
            return T4m1
        elseif isequal(m,0)
            T40=+sqrt(1/pi)*(3/16)*((35*z^4-30*z^2*r^2+3*r^4)/r^4)
            return T40
        elseif isequal(m,1)
            T41=+sqrt(5/(2*pi))*(3/4)*(x*z*(7*z^2-3*r^2)/r^4)
            return T41
        elseif isequal(m,2)
            T42=+sqrt(5/pi)*(3/8)*((x^2-y^2)*(7*z^2-r^2)/r^4)
            return T42
        elseif isequal(m,3)
            T43=+sqrt(70/pi)*(3/8)*(z*(x^3-3*x*y^2)/r^4)
            return T43
        elseif isequal(m,4)
            T44=+sqrt(35/pi)*(3/16)*((x^4-6*x^2*y^2+y^4)/r^4)
            return T44
        end
    end
    if isequal(l,5)
        if isequal(m,-5)
            T5m5=sqrt(693/(512*pi))*((5*x^4*y-10*x^2*y^3+y^5)/r^5)
            return T5m5
        elseif isequal(m,-4)
            T5m4=sqrt(3465/(256*pi))*(4*z*(x^3*y-x*y^3)/r^5)
            return T5m4
        elseif isequal(m,-3)
            T5m3=sqrt(385/(512*pi))*((3*x^2*y-y^3)*(9*z^2-r^2)/r^5)
            return T5m3
        elseif isequal(m,-2)
            T5m2=sqrt(1155/(64*pi))*(2*x*y*(3*z^3-z*r^2)/r^5)
            return T5m2
        elseif isequal(m,-1)
            T5m1=sqrt(165/(256*pi))*(y*(21*z^4-14*z^2*r^2+r^4)/r^5)
            return T5m1
        elseif isequal(m,0)
            T50=sqrt(11/(256*pi))*((63*z^5-70*z^3*r^2+15*z*r^4)/r^5)
            return T50
        elseif isequal(m,+1)
            T51=+sqrt(165/(256*pi))*(x*(21*z^4-14*z^2*r^2+r^4)/r^5)
            return T51
        elseif isequal(m,+2)
            T52=sqrt(1155/(64*pi))*((x^2-y^2)*(3*z^3-z*r^2)/r^5)
            return T52
        elseif isequal(m,+3)
            T53=+sqrt(385/(512*pi))*((x^3-3*x*y^2)*(9*z^2-r^2)/r^5)
            return T53
        elseif isequal(m,+4)
            T54=sqrt(3465/(256*pi))*(z*(x^4-6*x^2*y^2+y^4)/r^5)
            return T54
        elseif isequal(m,+5)
            T55=+sqrt(693/(512*pi))*((x^5-10*x^3*y^2+5*x*y^4)/r^5)
            return T55
        end
    end
    if isequal(l,6)
        if isequal(m,-6)
            T6m6=sqrt(26/(231*pi))*(231/64)*((6*x^5*y-20*x^3*y^3+6*x*y^5)/r^6)
            return T6m6
        elseif isequal(m,-5)
            T6m5=sqrt(9009/(512*pi))*(z*(5*x^4*y-10*x^2*y^3+y^5)/r^6)
            return T6m5
        elseif isequal(m,-4)
            T6m4=sqrt(13/(7*pi))*(21/32)*(4*(x^3*y-x*y^3)*(11*z^2-r^2)/r^6)
            return T6m4
        elseif isequal(m,-3)
            T6m3=sqrt(2730/pi)*(1/32)*((3*x^2*y-y^3)*(11*z^3-3*z*r^2)/r^6)
            return T6m3
        elseif isequal(m,-2)
            T6m2=sqrt(2730/pi)*(1/64)*(2*x*y*(33*z^4-18*z^2*r^2+r^4)/r^6)
            return T6m2
        elseif isequal(m,-1)
            T6m1=sqrt(273/(4*pi))*(1/8)*(y*z*(33*z^4-30*z^2*r^2+5*r^4)/r^6)
            return T6m1
        elseif isequal(m,0)
            T60=sqrt(13/pi)*(1/32)*((231*z^6-315*z^4*r^2+105*z^2*r^4-5*r^6)/r^6)
            return T60
        elseif isequal(m,1)
            T61=+sqrt(273/(4*pi))*(1/8)*(x*z*(33*z^4-30*z^2*r^2+5*r^4)/r^6)
            return T61
        elseif isequal(m,2)
            T62=sqrt(2730/pi)*(1/64)*((x^2-y^2)*(33*z^4-18*z^2*r^2+r^4)/r^6)
            return T62
        elseif isequal(m,3)
            T63=+sqrt(2730/pi)*(1/32)*((x^3-3*x*y^2)*(11*z^3-3*z*r^2)/r^6)
            return T63
        elseif isequal(m,4)
            T64=sqrt(13/(7*pi))*(21/32)*((x^4-6*x^2*y^2+y^4)*(11*z^2-r^2)/r^6)
            return T64
        elseif isequal(m,5)
            T65=+sqrt(9009/(512*pi))*(z*(x^5-10*x^3*y^2+5*x*y^4)/r^6)
            return T65
        elseif isequal(m,6)
            T66=sqrt(26/(231*pi))*(231/64)*((x^6-15*x^4*y^2+15*x^2*y^4-y^6)/r^6)
            return T66
        end
    end
    @error("Values of l=$(l) and/or m=$(m) invalid. l must be one of [1,2,3,4,5,6] and m takes values between -l and l.")
end


@doc raw"""
    tesseral_prefactor(l::Int, m::Int) -> Float64

Normalization prefactor ``p_{lm}`` of the tesseral harmonic, defined by
``r^l Z_{lm}(\hat{\mathbf{r}}) = p_{lm}\, f_{lm}(x, y, z)``, where ``f_{lm}`` is the
Cartesian polynomial whose operator equivalent is the Stevens operator
``O_l^m`` (e.g. ``f_{20} = 3z^2 - r^2``, ``f_{22} = x^2 - y^2``,
``f_{2,-2} = 2xy``). Defined for ``1 \le l \le 6``; ``p_{l,-m} = p_{lm}``.
"""
function tesseral_prefactor(l::Int, m::Int)::Float64
    am = abs(m)
    @assert 1 <= l <= 6 && am <= l "tesseral_prefactor: invalid l=$l, m=$m"
    p = if l == 1
        sqrt(3/(4pi))
    elseif l == 2
        (sqrt(15/pi)/4, sqrt(15/pi)/2, sqrt(5/pi)/4)[3-am]
    elseif l == 3
        (sqrt(35/(32pi)), sqrt(105/(16pi)), sqrt(21/(32pi)), sqrt(7/(16pi)))[4-am]
    elseif l == 4
        (sqrt(35/pi)*3/16, sqrt(70/pi)*3/8, sqrt(5/pi)*3/8, sqrt(5/(2pi))*3/4, sqrt(1/pi)*3/16)[5-am]
    elseif l == 5
        (sqrt(693/(512pi)), sqrt(3465/(256pi)), sqrt(385/(512pi)), sqrt(1155/(64pi)),
         sqrt(165/(256pi)), sqrt(11/(256pi)))[6-am]
    else # l == 6
        (sqrt(26/(231pi))*231/64, sqrt(9009/(512pi)), sqrt(13/(7pi))*21/32, sqrt(2730/pi)/32,
         sqrt(2730/pi)/64, sqrt(273/(4pi))/8, sqrt(13/pi)/32)[7-am]
    end
    return p
end


@doc raw"""
    calc_cefparams!(pcm::local_env) -> nothing

Compute the Stevens crystal-field parameters ``B_l^m`` (meV) of the point-charge
model and store them in `pcm.cefparams` (columns `B`, `l`, `m`; only non-zero
parameters with ``l \in \{2,4,6\}`` are kept).

The electrostatic potential energy of a 4f electron in the field of point
charges ``q_i|e|`` at positions ``\mathbf{R}_i`` is expanded in tesseral harmonics
(Hutchings, Solid State Phys. **16**, 227 (1964)):
```math
B_l^m = -\frac{e^2}{4\pi\varepsilon_0}\,\theta_l\,(1-\sigma_l)\,\langle r^l\rangle\,
        \frac{4\pi}{2l+1}\, p_{lm} \sum_i \frac{q_i\, Z_{lm}(\hat{\mathbf{R}}_i)}{R_i^{\,l+1}},
```
with ``Z_{lm}`` the [`tesseral_harmonics`](@ref), ``p_{lm}`` their prefactors
([`CEF.tesseral_prefactor`](@ref)), ``\theta_l`` the Stevens factors
``(\alpha_J, \beta_J, \gamma_J)``, ``\sigma_l`` the shielding factors and
``\langle r^l\rangle`` the radial expectation values of the ion (in ``a_0^l``).
For example, a charge ``q`` on the ``z`` axis at distance ``R`` gives
``B_2^0 = -\tfrac{e^2}{4\pi\varepsilon_0}\,\alpha_J(1-\sigma_2)\langle r^2\rangle\, q/(2R^3)``.
"""
function calc_cefparams!(pcm::local_env)
    cefparams=DataFrame(B=Float64[],l=Int[],m=Int[])
    radwav=pcm.ion.rad_wavefunction
    sfactors=pcm.ion.stevens_factors
    shielding=pcm.ion.shielding_factors
    ahc=1.43996e4           # e^2/(4πϵ0) in meV Å
    a0=0.52917721067        # Bohr radius in Å
    for (il, l) in enumerate((2, 4, 6))
        rl=radwav[il]
        al=sfactors[il]
        sig=shielding[il]
        for m in -l:1:l
            Alm=0.0
            for pc in pcm.cartesian_pointcs
                x,y,z,Z=pc
                R=sqrt(x^2+y^2+z^2)
                Tlm=tesseral_harmonics(l,m,x,y,z,R)
                Alm+=((4pi)/(2*l+1))*(-Z*Tlm)/(R^(l+1))   # electron charge -|e|
            end
            Blm=al*(1-sig)*rl*tesseral_prefactor(l,m)*Alm*ahc*a0^l
            if abs(Blm) < CUTOFF
                continue
            end
            append!(cefparams,DataFrame(:B=>Blm,:l=>l,:m=>m))
        end
    end
    pcm.cefparams=cefparams
    return nothing
end