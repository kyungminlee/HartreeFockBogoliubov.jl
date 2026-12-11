"""
    Submodule `Spec`

"""
module Spec

using ..Lattice
import ..ParticleStatistics, ..Fermionic, ..Bosonic

export HoppingDiagonal,
       HoppingOffdiagonal,
       Pairing,
       InteractionDiagonal,
       InteractionOffdiagonal
export Hopping, Interaction
export hoppingbycarte, pairingbycarte, interactionbycarte
export addhopping!, addpairing!, addinteraction!
export islocal, localized

export FullHamiltonian
export simplify

include("./terms.jl")
include("./hamiltonian.jl")

end # Spec
