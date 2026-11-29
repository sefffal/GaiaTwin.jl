# Extract the Epochalypse null-set DR4 transits of the scan-law sources in scanlaw_map.csv (run on fir).
#   julia --project=<env with Arrow> extract_scanlaw.jl scanlaw_map.csv <epochalypse_ids.arrow> <0_companion dir> <out.arrow>
using Arrow
mp = readlines(ARGS[1]); h = split(mp[1], ',')
isrc = findfirst(==("scan_source_id"), h)
need = Set(parse(Int64, split(l, ',')[isrc]) for l in mp[2:end])
E0 = Arrow.Table(ARGS[2])
files = sort(unique(Int(E0.file[i]) for i in eachindex(E0.source_id) if E0.source_id[i] in need))
names = sort(filter(x -> startswith(x, "epochs_rank"), readdir(ARGS[3])))
cols = (:source_id, :transit_id, :epoch, :scan_pos_angle, :parallax_factor_al, :fov, :centroid_pos_error_al,
        :sigma_ueva_catalog, :outlier_flag)
out = Dict(c => Any[] for c in cols)
for k in files
    E = Arrow.Table(joinpath(ARGS[3], names[k]))
    s = convert(Vector{Int64}, E.source_id)
    keep = findall(in(need), s)
    for c in cols; append!(out[c], collect(getproperty(E, c))[keep]); end
end
Arrow.write(ARGS[4], (; (c => [x for x in out[c]] for c in cols)...))
println(length(need), " sources requested, ", length(unique(out[:source_id])), " found, ", length(out[:source_id]), " transits, from ", length(files), " files")
