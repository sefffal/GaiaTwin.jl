# Shared look for every documentation figure. Each figure script does
#
#     include(joinpath(@__DIR__, "theme.jl"))
#
# and saves with `savefig(fig, "name")`, which writes docs/src/assets/figures/name.png (2× pixel density, white
# background so the figures read in both the light and dark site themes).
#
# Run a script with   julia +1.12.6 -t 8 --project=docs docs/figures/<name>.jl   from the repository root.
# The scripts read the data GaiaTwin itself reads (PHOENIX library and Gaia passbands: GAIATWIN_SPECLIB,
# GAIATWIN_PASSBANDS; commanded scan law: GAIATWIN_SCANLAW). Slow intermediate results are cached in
# GAIATWIN_DOCS_CACHE.

using CairoMakie
using GaiaTwin
using Random, Statistics, Serialization

const GTw = GaiaTwin
const FIGDIR = normpath(joinpath(@__DIR__, "..", "src", "assets", "figures"))
const CACHE = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "dr4/docs-cache/gaiatwin"), ENV, "GAIATWIN_DOCS_CACHE")
mkpath(FIGDIR); mkpath(CACHE)

# Okabe–Ito: distinguishable under the common colour-vision deficiencies.
const OI = (
    black = colorant"#000000",
    orange = colorant"#E69F00",
    sky = colorant"#56B4E9",
    green = colorant"#009E73",
    yellow = colorant"#F0E442",
    blue = colorant"#0072B2",
    vermillion = colorant"#D55E00",
    purple = colorant"#CC79A7",
)
const PALETTE = [OI.blue, OI.vermillion, OI.green, OI.orange, OI.purple, OI.sky, OI.yellow, OI.black]

# Fixed meanings, used on every page.
const C_TRUTH = OI.black          # true positions / signals
const C_FOV1 = OI.blue            # preceding field of view
const C_FOV2 = OI.vermillion      # following field of view
const C_CONTAM = OI.orange        # other sources of the universe
const C_DATA = colorant"#444444"  # simulated measurements

const DOCS_THEME = Theme(
    fontsize = 15,
    size = (720, 450),
    backgroundcolor = :white,
    palette = (color = PALETTE, patchcolor = PALETTE),
    Axis = (
        xgridvisible = false, ygridvisible = false,
        topspinevisible = false, rightspinevisible = false,
        xtickalign = 1, ytickalign = 1,
        titlefont = :regular, titlealign = :left, titlesize = 16,
    ),
    Legend = (framevisible = false,),
    Lines = (linewidth = 2,),
    Scatter = (markersize = 6, strokewidth = 0),
)
set_theme!(DOCS_THEME)
CairoMakie.activate!(px_per_unit = 2)

"Save `fig` as docs/src/assets/figures/`name`.png and return the path."
function savefig(fig, name::AbstractString)
    path = joinpath(FIGDIR, name * ".png")
    save(path, fig)
    @info "wrote $path"
    return path
end

"Load `name` from the cache, or compute it with `f()` and store it."
function cached(f, name::AbstractString)
    path = joinpath(CACHE, name * ".jls")
    isfile(path) && return deserialize(path)
    x = f()
    serialize(path, x)
    return x
end

"The highest-fidelity configuration (the one the simulated test sets use): rung-2 wavefront optics with field- and
time-dependent terms, a lagging DPAC template, and CCD effects."
docs_model() = rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3, time_defocus = 15.0,
                         template = GTw.DPACTemplate(lag = 0.1),
                         effects = GTw.CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.05,
                                                  gvpu_sigma_sat = 0.3))

"An isolated star as a `PairScene` (a companion 25 mag fainter at zero offset)."
single_scene(G, n; teff = 5800.0, logg = 4.5) =
    PairScene(G, 25.0, zeros(n), zeros(n); beta_m = 0.0, teff = (teff, 5800.0), logg = (logg, 4.5))
