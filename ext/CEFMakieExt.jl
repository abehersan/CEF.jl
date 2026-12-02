module CEFMakieExt

using CEF
using Makie

function CEF.plot_pcm_makie(pcm::CEF.local_env; bonds::Bool=true, lattice::Bool=true, lattice_scale=:auto,
                             labels::Bool=false, colormap=:balance, size=(720, 640),
                             azimuth=1.275pi, elevation=pi/8)
    pcs = pcm.cartesian_pointcs
    xs = [pc[1] for pc in pcs]
    ys = [pc[2] for pc in pcs]
    zs = [pc[3] for pc in pcs]
    qs = [pc[4] for pc in pcs]
    qmax = isempty(qs) ? 1.0 : max(maximum(abs, qs), 1e-12)

    # Lattice vectors much longer than the charge shell would squash the plot
    rmax = isempty(pcs) ? 0.0 : maximum(sqrt(x^2 + y^2 + z^2) for (x, y, z) in zip(xs, ys, zs))
    lmax = maximum(sqrt(sum(abs2, v)) for v in eachcol(pcm.dlattvecs))
    scale = if lattice_scale === :auto
        (rmax > 0 && lmax > 1.5rmax) ? 1.2rmax / lmax : 1.0
    else
        Float64(lattice_scale)
    end
    title = "Point-charge model: $(pcm.ion.ion)"
    if lattice && !isone(scale)
        title *= "\n(lattice vectors scaled ×$(round(scale; sigdigits=2)))"
    end

    fig = Figure(; size=size)
    ax = Axis3(fig[1, 1]; aspect=:data, azimuth=azimuth, elevation=elevation,
               xlabel="x (Å)", ylabel="y (Å)", zlabel="z (Å)", title=title)

    if bonds
        for (x, y, z) in zip(xs, ys, zs)
            lines!(ax, [0.0, x], [0.0, y], [0.0, z]; color=(:gray50, 0.6), linestyle=:dash)
        end
    end

    if lattice
        for (v0, c, l) in zip(eachcol(pcm.dlattvecs), (:red, :darkgreen, :blue), ("a", "b", "c"))
            v = scale .* v0
            lines!(ax, [0.0, v[1]], [0.0, v[2]], [0.0, v[3]]; color=c, linewidth=3)
            scatter!(ax, [v[1]], [v[2]], [v[3]]; color=c, marker=:diamond, markersize=10)
            text!(ax, v[1], v[2], v[3]; text=l, color=c, fontsize=18, offset=(6, 6))
        end
    end

    if !isempty(pcs)
        scatter!(ax, xs, ys, zs; color=qs, colormap=colormap, colorrange=(-qmax, qmax),
                 markersize=14 .+ 10 .* abs.(qs) ./ qmax, strokewidth=1, strokecolor=:black)
        if labels
            text!(ax, xs, ys, zs; text=[string(round(q; sigdigits=3)) for q in qs],
                  fontsize=12, offset=(8, 4))
        end
        Colorbar(fig[1, 2]; colormap=colormap, limits=(-qmax, qmax), label="Z (|e|)")
    end

    scatter!(ax, [0.0], [0.0], [0.0]; color=:purple, markersize=28, strokewidth=1, strokecolor=:black)
    text!(ax, 0.0, 0.0, 0.0; text=pcm.ion.ion, color=:purple, fontsize=16, offset=(10, -14))

    return fig
end


end # module
