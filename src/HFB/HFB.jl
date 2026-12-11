module HFB

using ..Lattice
using ..Spec
using ..Generator
import ..ParticleStatistics, ..Fermionic, ..Bosonic
import ..nambuoccupation, ..nambuparaunitaryeigen

# one generic function for both the specification and the mean-field Hamiltonian
import ..Spec: addinteraction!

# `isvalid` extends the function in Base so that it need not be qualified
import Base: isvalid

include("model.jl")
include("hfbfield.jl")
include("computer.jl")
include("solver.jl")
include("freeenergy.jl")
include("condensate.jl")

end
