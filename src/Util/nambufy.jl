
using ..Lattice
using ..Spec
using ..HFB
import ..HFB: freeze

export nambufy
export freeze

"""
    nambufy

Makes two copies of the given hopping element, one in the particle basis, and another in the hole basis.
The Nambu space index is the least significant subindex of the new basis.
In other words, given a hopping from `i` to `j` with amplitude `t` (i and j starting from 1), the function `nambufy` returns
two hoppings, one from `2*i-1` to `2*j-1` with amplitude `t`, and another from `2*i` to `2*j` with amplitude `-conj(t)`.
"""
function nambufy(hop::HoppingDiagonal{R}) where {R<:Real}
    hop1 = HoppingDiagonal{R}( hop.amplitude, hop.i*2-1, hop.Ri)
    hop2 = HoppingDiagonal{R}(-hop.amplitude, hop.i*2  , hop.Ri)
    return (hop1, hop2)
end

function nambufy(hop::HoppingOffdiagonal{C}) where {C<:Number}
    hop1 = HoppingOffdiagonal{C}(      hop.amplitude,  hop.i*2-1, hop.j*2-1, hop.Ri, hop.Rj)
    hop2 = HoppingOffdiagonal{C}(-conj(hop.amplitude), hop.i*2  , hop.j*2  , hop.Ri, hop.Rj)
    return (hop1, hop2)
end

"""
    nambufy

Generate a "nambufied" version of a given unitcell, i.e. double the number of orbitals by considering the "particle"
orbitals and the "hole" orbitals. The new orbitals acquire a new name which follows the row-first convention
of Julia. For `UnitCell{<:Any, O}`, if `O` is a tuple of type `Tuple{A, B, ...}`, the new orbital type is
`Tuple{A, B, ..., String}`. If `O` is not `Tuple`, then the new orbital type is `Tuple{O, String}`.

For example, given a `UnitCell` with orbitals `["UP", "DN"]`, the new `UnitCell` has orbitals
`[("UP", "Particle"), ("UP", "Hole"), ("DN", "Particle"), ("DN", "Hole")]`
If, on the other hand, the original `UnitCell` has orbitals
```julia
[
    ("A", "UP"),
    ("A", "DN"),
    ("B", "UP"),
    ("B", "DN"),
]
```
then the new `UnitCell` has orbitals
```julia
[
    ("A", "UP", "Particle"),
    ("A", "UP", "Hole"),
    ("A", "DN", "Particle"),
    ("A", "DN", "Hole"),
    ("B", "UP", "Particle"),
    ("B", "UP", "Hole"),
    ("B", "DN", "Particle"),
    ("B", "DN", "Hole"),
]
```
"""
function nambufy(unitcell::UnitCell{S, O}) where {S, O<:Tuple}
    NewOrbitalType = Tuple{O.parameters..., String}
    nambuunitcell = Lattice.makeunitcell(unitcell.latticevectors; SiteType=S, OrbitalType=NewOrbitalType)
    for (sitename, sitecoord) in unitcell.sites
        addsite!(nambuunitcell, sitename, sitecoord)
    end
    for (orb, siteindex) in unitcell.orbitals
        addorbital!(nambuunitcell, (orb..., "Particle"), siteindex)
        addorbital!(nambuunitcell, (orb..., "Hole"), siteindex)
    end
    return nambuunitcell
end

function nambufy(unitcell::UnitCell{S, O}) where {S, O}
    NewOrbitalType = Tuple{O, String}
    nambuunitcell = Lattice.makeunitcell(unitcell.latticevectors; SiteType=S, OrbitalType=NewOrbitalType)
    for (sitename, sitecoord) in unitcell.sites
        addsite!(nambuunitcell, sitename, sitecoord)
    end
    for (orb, siteindex) in unitcell.orbitals
        addorbital!(nambuunitcell, (orb, "Particle"), siteindex)
        addorbital!(nambuunitcell, (orb, "Hole"), siteindex)
    end
    return nambuunitcell
end


"""
    freeze(computer, hfbfield)

Create a hopping Hamiltonian in the Nambu basis out of the HFB computer and a
mean field: returns `(nambuunitcell, hoppings_diagonal, hoppings_offdiagonal)`
such that `Generator.hopping_inplace` of them reproduces the Bogoliubov-de
Gennes matrix of `make_hamiltonian(computer, hfbfield)`.

The orbitals are ordered as in [`nambufy`](@ref): particle `2i-1`, hole `2i`.
The hoppings, the mean fields `Γ` and `Δ`, and the fixed pairing terms of the
computer are all included.

Only a fermionic `computer` is supported: the bosonic Bogoliubov-de Gennes
matrix is not diagonalized as a hopping Hamiltonian, and an `ArgumentError`
is thrown.
"""
function freeze(computer ::HFBComputer{O},
                hfbfield ::HFBField) where {O}
    if isa(computer.statistics, HFB.Bosonic)
        throw(ArgumentError("freeze is not supported for a bosonic Hamiltonian"))
    end
    norb = numorbitals(computer.unitcell)
    unitcell = computer.unitcell
    nambuunitcell = nambufy(unitcell)
    hoppings_diagonal = HoppingDiagonal[]
    hoppings_offdiagonal = HoppingOffdiagonal[]

    for hop in computer.hoppings_diagonal
        (hop1, hop2) = nambufy(hop)
        push!(hoppings_diagonal, hop1)
        push!(hoppings_diagonal, hop2)
    end
    for hop in computer.hoppings_offdiagonal
        (hop1, hop2) = nambufy(hop)
        push!(hoppings_offdiagonal, hop1)
        push!(hoppings_offdiagonal, hop2)
    end

    # 2/3. Gamma
    for (idx, Γ) in enumerate(hfbfield.Γ)
        (isdiag, i, j, r, _) = computer.Γ_registry[idx]
        if isdiag
            @assert(i==j && all(x -> isapprox(x, 0.0), r))
            @assert(isapprox(imag(Γ), 0.0))

            iname, icoord = getorbitalname(unitcell, i), getorbitalcoord(unitcell, i)
            Ri = whichorbitalunitcell(unitcell, iname, fract2carte(unitcell, icoord))

            push!(hoppings_diagonal, HoppingDiagonal{Float64}( real(Γ), i*2-1, Ri))
            push!(hoppings_diagonal, HoppingDiagonal{Float64}(-real(Γ), i*2  , Ri))
        else
            @assert(!(i==j && all(x -> isapprox(x, 0.0), r)))

            iname, icoord = getorbitalname(unitcell, i), getorbitalcoord(unitcell, i)
            jname, jcoord = getorbitalname(unitcell, j), getorbitalcoord(unitcell, j)
            Ri = whichorbitalunitcell(unitcell, iname, fract2carte(unitcell, icoord))
            Rj = whichorbitalunitcell(unitcell, jname, fract2carte(unitcell, icoord) + r)

            push!(hoppings_offdiagonal, HoppingOffdiagonal{ComplexF64}( Γ      , i*2-1, j*2-1, Ri, Rj))
            push!(hoppings_offdiagonal, HoppingOffdiagonal{ComplexF64}(-conj(Γ), i*2  , j*2  , Ri, Rj))
        end
    end

    # 3/3. Delta
    for (idx, Δ) in enumerate(hfbfield.Δ)
        (isdiag, i, j, r, _) = computer.Δ_registry[idx]

        @assert( !isdiag )
        @assert( !(i==j && all(x -> isapprox(x, 0.0), r)) )

        iname, icoord = getorbitalname(unitcell, i), getorbitalcoord(unitcell, i)
        jname, jcoord = getorbitalname(unitcell, j), getorbitalcoord(unitcell, j)
        Ri = whichorbitalunitcell(unitcell, iname, fract2carte(unitcell, icoord))
        Rj = whichorbitalunitcell(unitcell, jname, fract2carte(unitcell, icoord) + r)

        push!(hoppings_offdiagonal, HoppingOffdiagonal{ComplexF64}( Δ , i*2-1, j*2, Ri, Rj))
        push!(hoppings_offdiagonal, HoppingOffdiagonal{ComplexF64}(-Δ , j*2-1, i*2, Rj, Ri))
    end

    # Fixed pairing terms
    for pairing in computer.pairings
        Δ = ComplexF64(pairing.amplitude)
        (i, j, Ri, Rj) = (pairing.i, pairing.j, pairing.Ri, pairing.Rj)
        push!(hoppings_offdiagonal, HoppingOffdiagonal{ComplexF64}( Δ , i*2-1, j*2, Ri, Rj))
        push!(hoppings_offdiagonal, HoppingOffdiagonal{ComplexF64}(-Δ , j*2-1, i*2, Rj, Ri))
    end
    return (nambuunitcell, hoppings_diagonal, hoppings_offdiagonal)
end
