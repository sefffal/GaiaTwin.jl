# Unique source ids (and transit counts) of the epochalypse 0_companion DR4 null geometry.
using Arrow
DATA = "/scratch/$(ENV["USER"])/epochalypse/feather/0_companion"
ids = Int64[]; ns = Int32[]; files = Int16[]
for (k, f) in enumerate(sort(filter(x -> startswith(x, "epochs_rank"), readdir(DATA))))
    E = Arrow.Table(joinpath(DATA, f)); s = convert(Vector{Int64}, E.source_id)
    i = 1
    while i <= length(s)
        j = i; while j < length(s) && s[j+1] == s[i]; j += 1; end
        push!(ids, s[i]); push!(ns, j - i + 1); push!(files, k); i = j + 1
    end
end
Arrow.write("/scratch/$(ENV["USER"])/simtest/scanlaw/epochalypse_ids.arrow", (; source_id = ids, n_transits = ns, file = files))
println(length(ids), " runs, ", length(unique(ids)), " unique")
