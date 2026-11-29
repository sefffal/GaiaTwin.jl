# Statistics of the micro-clank attitude residual against the EDR3 description (Lindegren+2016 App. E.4,
# Lindegren+2021 App. A.2): per-CCD residual distribution for ungated and gated windows, CCD-to-CCD correlation
# within a transit, the share of ungated CCD integrations that contain a clank, and the residual's spectrum.
#   julia --project=scripts scripts/clanks/clank_stats.jl [hours]
using GaiaTwin, Statistics, Printf
const G = GaiaTwin
function main(hours)
    an = G.AttitudeNoise(G.MicroClanks())
    T = hours * 3600
    t0 = 86400 * 2000.0
    ts = t0 .+ (0:4.86:T)
    ung = [G.attitude_residual(an, t, G.T_CCD) for t in ts]                 # ungated, every 4.86 s
    g9 = [G.attitude_residual(an, t, G.T_CCD * 512 / 4494) for t in ts]       # gate 9
    wc0b = [G.attitude_residual(an, t, G.T_CCD * 2900 / 4494; corrective = false) for t in ts]   # WC0b, gate 12, no q_c
    q(x) = join([@sprintf("%.3f", quantile(abs.(x), p)) for p in (0.5, 0.84, 0.95, 0.99, 0.999)], " ")
    println("per-CCD |residual| [mas] 50/84/95/99/99.9 %  ungated: ", q(ung))
    println("                                          gate 9:  ", q(g9))
    println("                              WC0b (no q_c, gate 12): ", q(wc0b))
    @printf("rms ungated %.3f mas, gate 9 %.3f mas, WC0b without q_c %.3f mas\n", std(ung), std(g9), std(wc0b))
    @printf("CCD-to-CCD (4.86 s) correlation %.2f; 9.72 s %.2f; 29 s %.2f\n", cor(ung[1:end-1], ung[2:end]),
            cor(ung[1:end-2], ung[3:end]), cor(ung[1:end-6], ung[7:end]))
    # per-transit: mean of 9 consecutive CCDs
    tr = [mean(ung[i:i+8]) for i in 1:9:length(ung)-8]
    @printf("per-transit mean |.| 50/84/99 %%: %s ; rms %.3f mas (vs per-CCD rms/3 = %.3f)\n",
            join([@sprintf("%.3f", quantile(abs.(tr), p)) for p in (0.5, 0.84, 0.99)], " "), std(tr), std(ung) / 3)
    # clanks per 72 min and share of ungated integrations containing one
    nb = 0; ndet = 0; nall = 0
    blocks = floor(Int, t0 / an.clanks.block):floor(Int, (t0 + T) / an.clanks.block)
    for b in blocks
        bl = G._block(an, b)
        nall += length(bl.events); ndet += count(bl.detected)
        nb += count(e -> abs(e[2]) >= 0.3, bl.events)
    end
    span = length(blocks) * an.clanks.block / 60
    @printf("clanks per 72 min: |J|>0.3 mas %.0f, detected %.0f, all %.0f\n", nb / span * 72, ndet / span * 72, nall / span * 72)
    ev = reduce(vcat, [G._block(an, b).events for b in blocks])
    big = sort([e[1] for e in ev if abs(e[2]) >= 0.3])
    hit = count(t -> any(e -> abs(e - t) < G.T_CCD / 2, big), ts)
    @printf("ungated integrations containing a clank > 0.3 mas: %.1f %% (Lindegren+2016: at least ~10 %%)\n", 100 * hit / length(ts))
end
main(length(ARGS) > 0 ? parse(Float64, ARGS[1]) : 6.0)
