module HFB

using ..Lattice
using ..Spec
using ..Generator

# `isvalid` extends the function in Base so that it need not be qualified
import Base: isvalid

include("model.jl")
include("hfbfield.jl")
include("computer.jl")
include("solver.jl")
include("freeenergy.jl")

end
