using GaiaTwin
using Test

@testset "GaiaTwin" begin
    include("unit/runtests.jl")
    include("unit/dr4_reader.jl")
    include("unit/attitude.jl")
    include("unit/universe.jl")
    include("unit/clanks.jl")
    include("parity/runtests.jl")
    # Slow, data-dependent; runs only when GAIATWIN_DATA points at the
    # calibration inputs (see test/regression/README.md).
    if haskey(ENV, "GAIATWIN_DATA")
        include("regression/runtests.jl")
    else
        @info "Skipping the DR3 regression suite (set GAIATWIN_DATA to run it)"
    end
end
