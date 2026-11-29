using Documenter
using DocumenterVitepress
using GaiaTwin

DocMeta.setdocmeta!(GaiaTwin, :DocTestSetup, :(using GaiaTwin); recursive = true)

makedocs(;
    modules = [GaiaTwin],
    authors = "William Thompson and contributors",
    sitename = "GaiaTwin.jl",
    # Docstrings link to internal names that have no page here; those links are reported, and flattened to code spans
    # after makedocs (below), instead of stopping the build.
    warnonly = [:missing_docs, :cross_references, :docs_block],
    pages = [
        "Home" => "index.md",
        "Getting started" => "getting-started.md",
        "The chain" => [
            "Overview" => "chain/overview.md",
            "1. Sources and the sky" => "chain/sources.md",
            "2. Spectra and passbands" => "chain/photometry.md",
            "3. Scanning law and transits" => "chain/scanning.md",
            "4. Optics" => "chain/optics.md",
            "5. Detector and windows" => "chain/detector.md",
            "6. Other sources in the window" => "chain/crowding.md",
            "7. Attitude and micro-clanks" => "chain/attitude.md",
            "8. Image parameter determination" => "chain/ipd.md",
            "9. Epoch astrometry and AGIS" => "chain/astrometry.md",
            "10. Photometry and RVS spectra" => "chain/spectra.md",
        ],
        "Fidelity ladder" => "ladder.md",
        "Simulated test sets" => "testsets.md",
        "API reference" => "api.md",
    ],
    format = DocumenterVitepress.MarkdownVitepress(
        repo = "https://github.com/sefffal/GaiaTwin.jl",
        devbranch = "main",
        devurl = "dev",
        description = "A transit-level forward model of Gaia, from sources to released data products",
        deploy_url = "https://sefffal.github.io/GaiaTwin.jl",
        # Vitepress is run below, after leftover @ref links are flattened.
        build_vitepress = false,
    ),
)

# Documenter leaves `[`name`](@ref)` links to names without a docs page unresolved; Vitepress then fails on them as
# dead links. Render those as plain code.
for (root, _, files) in walkdir(joinpath(@__DIR__, "build", ".documenter")), f in files
    endswith(f, ".md") || continue
    path = joinpath(root, f)
    txt = read(path, String)
    new = replace(txt, r"\[(`[^`\]]+`)\]\(@ref[^)]*\)" => s"\1")
    new == txt || write(path, new)
end

DocumenterVitepress.build_docs(joinpath(@__DIR__, "build"); md_output_path = ".documenter")

# DocumenterVitepress.deploydocs pushes the built site to gh-pages (CI only; a no-op elsewhere).
DocumenterVitepress.deploydocs(;
    repo = "github.com/sefffal/GaiaTwin.jl",
    target = joinpath(@__DIR__, "build"),
    branch = "gh-pages",
    devbranch = "main",
    push_preview = true,
)

# Local preview:
#   julia +1.12.6 --project=docs docs/make.jl
#   npm --prefix docs run docs:preview
