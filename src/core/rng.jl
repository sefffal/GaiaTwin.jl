# Keyed random streams. Every stochastic draw is keyed by
# (star seed, purpose), so changing the rung of one layer leaves the draws of
# every other layer unchanged and an effect is attributable to one operator.

"""A reproducible RNG for `(seed, purpose)`; `purpose` is a Symbol."""
keyed_rng(seed::Integer, purpose::Symbol) = Xoshiro(hash((UInt64(seed), purpose)))

"""
    sampling_phases(n, seed; sm=false)

Sub-pixel sampling phase of the primary per transit, (AL, AC), uniform in
±½ sample. Rung 1 makes the response a deterministic function of the seed.
These do NOT reproduce numpy's stream; parity tests pass phases explicitly.
"""
function sampling_phases(n::Integer, seed::Integer; sm::Bool = false)
    rng = keyed_rng(seed, sm ? :phase_sm : :phase_af)
    return rand(rng, n) .- 0.5, rand(rng, n) .- 0.5
end
