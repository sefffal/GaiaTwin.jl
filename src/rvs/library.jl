# RVS spectrum rung: the synthetic spectral library.
#
# PHOENIX-ACES HiRes (Husser et al. 2013, 2013A&A...553A...6H), solar [Fe/H],
# cut to 840–880 nm by scripts/spectral/fetch_phoenix.py and stored outside the
# repository (GAIATWIN_SPECLIB; see `data_path`). Checksums: data/spectral/phoenix_manifest.tsv.

const C_KMS = 299792.458

"""Read a little-endian float32/float64 1-D .npy array."""
function read_npy(path)
    open(path) do io
        magic = read(io, 6)
        magic == UInt8[0x93, 'N', 'U', 'M', 'P', 'Y'] || error("not an .npy file: $path")
        major = read(io, UInt8); read(io, UInt8)
        hlen = major == 1 ? Int(read(io, UInt16)) : Int(read(io, UInt32))
        header = String(read(io, hlen))
        T = occursin("'<f4'", header) ? Float32 : occursin("'<f8'", header) ? Float64 : error("dtype in $header")
        n = parse(Int, match(r"'shape': \((\d+),?\)", header).captures[1])
        return Vector{T}(reinterpret(T, read(io, n * sizeof(T))))
    end
end

"""
    RVSLibrary(; path)

The PHOENIX grid on a common log-λ grid at `dv` km/s (default 0.5), each
spectrum convolved with the RVS instrumental profile (Gaussian of resolving
power `R`, then the pixel box of `dv_pix` km/s) and normalised to unit mean
flux over the RVS band (846–870 nm).
"""
struct RVSLibrary
    lnλ0::Float64                    # ln λ (Å) of the first fine-grid point
    dlnλ::Float64
    teffs::Vector{Float64}
    loggs::Vector{Float64}
    spectra::Dict{Tuple{Int,Float64},Vector{Float64}}
    R::Float64
    dv_pix::Float64
end

function RVSLibrary(; path = speclib_dir(), dv = 0.5, R = 11500.0, dv_pix = 8.53)
    wave = read_npy(joinpath(path, "wave_840_880nm.npy"))
    dlnλ = dv / C_KMS
    lnλ = collect(log(8450.0):dlnλ:log(8720.0))
    files = filter(f -> startswith(f, "lte") && endswith(f, "_840_880nm.npy"), readdir(path))
    σv = C_KMS / R / 2.3548                                  # Gaussian σ (km/s)
    kg = [exp(-0.5 * (k * dv / σv)^2) for k in -ceil(Int, 5σv / dv):ceil(Int, 5σv / dv)]; kg ./= sum(kg)
    nb = max(1, round(Int, dv_pix / dv)); kb = fill(1.0 / nb, nb)
    band = (lnλ .>= log(8460.0)) .& (lnλ .<= log(8700.0))
    spectra = Dict{Tuple{Int,Float64},Vector{Float64}}()
    for f in files
        m = match(r"lte(\d+)-(\d\.\d+)-", f)
        T, g = parse(Int, m.captures[1]), parse(Float64, m.captures[2])
        flux = Float64.(read_npy(joinpath(path, f)))
        s = _interp_sorted(exp.(lnλ), wave, flux)
        s = np_convolve_same(np_convolve_same(s, kg), kb)
        spectra[(T, g)] = s ./ (sum(s[band]) / count(band))
    end
    teffs = sort(unique(Float64(k[1]) for k in keys(spectra)))
    loggs = sort(unique(k[2] for k in keys(spectra)))
    return RVSLibrary(lnλ[1], dlnλ, teffs, loggs, spectra, R, dv_pix)
end

function _interp_sorted(x, xs, ys)
    out = similar(x, Float64)
    for (k, v) in enumerate(x)
        i = clamp(searchsortedlast(xs, v), 1, length(xs) - 1)
        t = (v - xs[i]) / (xs[i+1] - xs[i])
        out[k] = (1 - t) * ys[i] + t * ys[i+1]
    end
    return out
end

"""
Rest-frame normalised spectrum on the fine grid at (Teff, log g).

The grid need not be rectangular (the giant extension covers log g 2.0–3.5 only
for 3500–6000 K). Among the log g nodes whose Teff range contains `teff`, the
nearest to `logg` is used, and the spectrum is interpolated linearly in Teff
between that node's neighbouring Teff points. A Teff outside the whole library
is an error, as is a library with no node covering it.
"""
function library_spectrum(lib::RVSLibrary, teff, logg)
    lo, hi = lib.teffs[1], lib.teffs[end]
    (lo <= teff <= hi) || throw(ArgumentError("Teff = $teff K outside the RVS library ($(lo)–$(hi) K)"))
    best = nothing
    for g in sort(lib.loggs; by = x -> abs(x - logg))
        ts = sort([Float64(k[1]) for k in keys(lib.spectra) if k[2] == g])
        if ts[1] <= teff <= ts[end]
            best = (g, ts); break
        end
    end
    best === nothing && throw(ArgumentError("no log g node of the RVS library covers Teff = $teff K"))
    g, ts = best
    i = clamp(searchsortedlast(ts, teff), 1, length(ts) - 1)
    T1, T2 = ts[i], ts[i+1]
    s1, s2 = lib.spectra[(Int(T1), g)], lib.spectra[(Int(T2), g)]
    t = (teff - T1) / (T2 - T1)
    return (1 - t) .* s1 .+ t .* s2
end

"""Sample a fine-grid spectrum, Doppler-shifted by `v` km/s, at log-wavelengths `lnλ`."""
function sample_shifted(lib::RVSLibrary, s::Vector{Float64}, v, lnλ)
    out = similar(lnλ, Float64)
    sh = log1p(v / C_KMS)
    n = length(s)
    for (k, x) in enumerate(lnλ)
        u = (x - sh - lib.lnλ0) / lib.dlnλ
        i = clamp(floor(Int, u), 0, n - 2)
        t = clamp(u - i, 0.0, 1.0)
        out[k] = (1 - t) * s[i+1] + t * s[i+2]
    end
    return out
end
