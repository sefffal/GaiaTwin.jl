# Stage 8: image parameter determination. (a) the fitted centroid of a close pair against its along-scan
# separation, relative to the primary, with the photocentre for comparison; (b) the fraction of windows flagged
# multi-peak; (c) the per-CCD centroid scatter of an isolated star against G.
include(joinpath(@__DIR__, "theme.jl"))
using Base.Threads: @threads
m = docs_model()

seps = collect(range(10.0, 1500.0; length = 60))
dGs = (0.5, 1.5, 3.0)
G1 = 13.0
pair = cached("ipd_pair") do
    out = Dict{Float64,Any}()
    lk = ReentrantLock()
    @threads for dG in collect(dGs)
        n = length(seps); R = 6                             # 6 noise realisations per separation
        jd = fill(2457000.0, n * R); ψ = fill(π / 2, n * R)  # ψ = 90°: along scan = east
        tr = Transits(jd, ψ, zeros(n * R))
        dE = repeat(seps, R)
        s = PairScene(G1, dG, dE, zeros(n * R); beta_m = 0.0, teff = (5800.0, 5000.0), logg = (4.5, 4.5))
        sim = simulate(m, tr, s; seed = round(Int, 10dG), fov = fill(1, n * R))
        c = reshape(sim.centroid, n, R); p = reshape(sim.p_mp, n, R)
        lock(lk) do
            out[dG] = (; centroid = vec(mean(c; dims = 2)), p_mp = vec(mean(p; dims = 2)))
        end
    end
    out
end

Gs = collect(8.0:1.0:20.0)
iso = cached("ipd_isolated") do
    sd = zeros(length(Gs))
    @threads for i in eachindex(Gs)
        n = 60
        tr = Transits(fill(2457000.0, n), fill(π / 2, n), zeros(n))
        sim = simulate(m, tr, single_scene(Gs[i], n); seed = i, fov = fill(1, n))
        X = sim.ccd_centroid                           # per CCD across transits: removes each CCD's fixed offset
        sd[i] = sqrt(mean(var(filter(isfinite, X[k, :])) for k in axes(X, 1)))
    end
    sd
end

fig = Figure(size = (1150, 420))
ax = Axis(fig[1, 1]; xlabel = "separation along scan (mas)", ylabel = "(centroid − primary) / separation", xscale = log10,
          title = "a  fitted centroid of a pair (G₁ = $(G1))", xticks = [10, 30, 100, 300, 1000])
for (dG, col) in zip(dGs, (OI.blue, OI.green, OI.orange))
    f = 10^(-0.4dG)
    hlines!(ax, [f / (1 + f)]; color = (col, 0.6), linestyle = :dash)
    lines!(ax, seps, pair[dG].centroid ./ seps; color = col, label = "ΔG = $dG")
end
axislegend(ax; position = :rt, labelsize = 12)
text!(ax, 12, 0.39; text = "photocentre (dashed)", align = (:left, :bottom), fontsize = 11, color = :gray40)
ax2 = Axis(fig[1, 2]; xlabel = "separation along scan (mas)", ylabel = "windows flagged multi-peak",
           title = "b  multi-peak flag")
for (dG, col) in zip(dGs, (OI.blue, OI.green, OI.orange))
    lines!(ax2, seps, pair[dG].p_mp; color = col)
end
ax3 = Axis(fig[1, 3]; xlabel = "G", ylabel = "per-CCD AL centroid scatter (mas)", yscale = log10,
           title = "c  centroid precision, isolated star", yticks = [0.01, 0.03, 0.1, 0.3, 1, 3])
scatterlines!(ax3, Gs, iso; color = :black)
savefig(fig, "ipd_pairs")
@info "iso" collect(zip(Gs, iso))
