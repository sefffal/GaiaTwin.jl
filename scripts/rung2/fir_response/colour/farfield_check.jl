# Far-field check of the response-colour rules: a secondary at rho_al >= 2900 mas (no light in the window) must leave
# the transit identical to the same-seed single star (noise-cancelled shift exactly 0 and the same IPD flux), at every
# G (saturated and gated ones included), for equal and for different colours; near field unchanged in kind.
include(joinpath(@__DIR__, "..", "allon_cell.jl"))
using Printf
m = twin_model()
NT = 32
for G in (2.0, 3.0, 4.5, 6.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 19.0, 21.0), dg in (0.0, 1.0, 3.0), te in ((5800.0, 5800.0), (5800.0, 3000.0), (3400.0, 10000.0))
    for (ral, rac) in ((2950.0, 0.0), (3000.0, 1500.0), (2900.0, 3000.0))
        r = cell_sim(m, G, dg, ral, rac, 1, 4242, NT; teff = te)
        d = r.c .- r.c0; g = r.gf .- r.gf0
        @printf("G %5.1f dG %4.1f teff %5.0f/%5.0f rho (%5.0f, %5.0f): max|shift| %.3e mas  max|dflux| %.3e\n", G, dg, te..., ral, rac, maximum(abs, d), maximum(abs, g))
    end
end
