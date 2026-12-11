using Test

using HartreeFockBogoliubov
using HartreeFockBogoliubov.Spec
using HartreeFockBogoliubov.Generator
using HartreeFockBogoliubov.HFB


@generated function ≂(x, y)
    if !isempty(fieldnames(x)) && x == y
        mapreduce(n -> :(x.$n == y.$n), (a,b)->:($a && $b), fieldnames(x))
    else
        :(x == y)
    end
end

include("coord.jl")
include("unitcell.jl")

include("hamiltonian-terms.jl")
include("spec.jl")
include("generator.jl")
include("pairing.jl")


include("hfb.jl")
include("linearizedgap.jl")
include("dictify.jl")
include("looper.jl")
include("topology.jl")
include("dumper.jl")
include("bosonic.jl")
include("condensate.jl")
include("test_deprecated.jl")
