# Per-field-of-view response sub-table of GaiaTwin `rung2_wfe` (model behaviour of commit 5231fe3) for the
# matched arm of the reference-SBC gate test. Same cell definition as scripts/export_response.jl (rung2_ref):
# every cell is a static scene (rho_al, rho_ac relative to the primary), NSEED transits of 9 CCDs each with
# their own sub-pixel phases and window noise; here NSEED transits PER FIELD OF VIEW.
#
#   julia --project=scripts scripts/rung2/fir_response/export_response_wfe.jl <out.arrow> [smoke]
#
# Columns (rows ordered G, dG, rho_al, rho_ac; rho_ac fastest):
#   c_frac, c_var, sigma_c_twin   pooled over both fields of view (what a fit that ignores the field of view sees;
#                                 the field-of-view-signed shift is inside c_var)
#   c_frac_fov1, c_frac_fov2      centroid offset from the primary / rho_al in each field of view
#   c_var_fov1, c_var_fov2        per-transit variance within one field of view (mas^2)
#   sigma_c_twin_fov1/2           sqrt(max(c_var_fov - c_var_iso, 0)) / rho_al
#   p_mp, p_sm, c_var_iso         as in the rung2_ref table (p_sm from the model's on-board layer)
# The table is for rho_al >= 0 (secondary on the +AL side). For rho_al < 0 use the OTHER field of view's column
# at |rho_al|: the wavefront of field of view 2 is the mirror image of field of view 1.
using GaiaTwin, Arrow, JSON
const GT = GaiaTwin
const SMOKE = get(ARGS, 2, "") == "smoke"
const G_AX = SMOKE ? [7.0] : [6.0, 6.3, 6.5, 7.0, 8.0]                                   # response_rung2_ref_v3 nodes
const DG_AX = SMOKE ? [0.0, 1.0] : [0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
const RAL_AX = SMOKE ? [0.0, 50.0, 100.0] : vcat(collect(0.0:10.0:190.0), [200.0, 225.0, 250.0])
const RAC_AX = SMOKE ? [0.0, 300.0] : vcat(collect(0.0:30.0:570.0), collect(600.0:100.0:3000.0))
const NSEED = 16; const NPH = 8
v(x) = (μ = sum(x) / length(x); sum(abs2, x .- μ) / (length(x) - 1))
# Star colours: the PHOENIX table through the EDR3 passband when GAIATWIN_SPECLIB / GAIATWIN_PASSBANDS point to the
# files, else the blackbody placeholder. The data this table is matched to must use the same source, so the choice
# is explicit: GAIATWIN_SED=phoenix (error if the files are missing) or GAIATWIN_SED=blackbody.
const SED = get(ENV, "GAIATWIN_SED", "")
SED in ("phoenix", "blackbody") || error("set GAIATWIN_SED to phoenix or blackbody (it must match the data being fitted)")
const HAVE_LIB = GT.sed_library() !== nothing
SED == "phoenix" && !HAVE_LIB && error("GAIATWIN_SED=phoenix but the PHOENIX table or the passband files were not found (GAIATWIN_SPECLIB, GAIATWIN_PASSBANDS)")
SED == "blackbody" && HAVE_LIB && error("GAIATWIN_SED=blackbody but the PHOENIX files are present: unset GAIATWIN_SPECLIB/GAIATWIN_PASSBANDS or point them at an empty directory")
println("star colours: ", SED); flush(stdout)
m = rung2_wfe()
ral = repeat(RAL_AX; inner = length(RAC_AX)); rac = repeat(RAC_AX; outer = length(RAL_AX)); n = length(ral)
names = ("rho_al", "rho_ac", "p_mp", "p_sm", "c_frac", "c_var", "c_var_iso", "sigma_c_twin",
         "c_frac_fov1", "c_frac_fov2", "c_var_fov1", "c_var_fov2", "sigma_c_twin_fov1", "sigma_c_twin_fov2")
col = Dict(k => Float32[] for k in names); Gc = Float64[]; dGc = Float64[]
for G in G_AX
    t0 = time()
    ci, _ = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, 30.0, zeros(400), zeros(400); seed = 7919, fov = fill(1, 400))
    viso = v(vec(sum(ci; dims = 1)) ./ size(ci, 1))
    for (a, dg) in enumerate(DG_AX)
        f = 10^(-0.4dg)
        sm = zeros(n)
        for k in 1:NPH
            sm .+= GT.resolve_prob(m.onboard, m.optics, m.detector, G, dg, ral, rac, GT.sampling_phases(n, 101 + k; sm = true)...)
        end
        for i in 1:n
            ct = Vector{Vector{Float64}}(undef, 2); mp = 0.0
            for fv in 1:2
                c, fl = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, dg, fill(ral[i], NSEED), fill(rac[i], NSEED);
                                         seed = 1000i + 37a + 500000fv, fov = fill(fv, NSEED))
                ct[fv] = vec(sum(c; dims = 1)) ./ size(c, 1); mp += sum(fl) / length(fl) / 2
            end
            all_ = vcat(ct...); mean_(x) = sum(x) / length(x)
            fr(x) = ral[i] > 0 ? x / ral[i] : f / (1 + f)
            sg(x) = ral[i] > 0 ? sqrt(max(x - viso, 0.0)) / ral[i] : 0.0
            push!(Gc, G); push!(dGc, dg)
            for (k, val) in zip(names, (ral[i], rac[i], mp, sm[i] / NPH, fr(mean_(all_)), v(all_), viso, sg(v(all_)),
                                        fr(mean_(ct[1])), fr(mean_(ct[2])), v(ct[1]), v(ct[2]), sg(v(ct[1])), sg(v(ct[2]))))
                push!(col[k], val)
            end
        end
    end
    println("G = $G done in $(round((time() - t0) / 60; digits = 1)) min"); flush(stdout)
end
meta = Dict("model" => "GaiaTwin rung2_wfe (behaviour of commit 5231fe3)", "sed_source" => SED, "params" => sprint(show, m), "nseed_per_fov" => string(NSEED),
            "note" => "per-field-of-view response; for rho_al < 0 use the other field of view's column at |rho_al|; pooled columns include the field-of-view-signed shift as variance",
            "axes" => JSON.json(Dict("G" => G_AX, "dG" => DG_AX, "rho_al" => RAL_AX, "rho_ac" => RAC_AX)),
            "order" => "G, dG, rho_al, rho_ac (rho_ac fastest)",
            "G_convention" => "G is the PRIMARY's magnitude; the secondary is dG fainter")
mkpath(dirname(abspath(ARGS[1])))
Arrow.write(ARGS[1], merge((; G = Gc, dG = dGc), (; (Symbol(k) => col[k] for k in names)...)); metadata = meta, compress = :zstd)
println("wrote ", ARGS[1], ", ", length(Gc), " rows")
