"""
    FullHamiltonian

  # Members
  * `unitcell ::UnitCell`
  * `hoppings_diagonal ::Vector{HoppingDiagonal}`
  * `hoppings_offdiagonal ::Vector{HoppingOffdiagonal}`
  * `interactions_diagonal ::Vector{InteractionDiagonal}`
  * `interactions_offdiagonal ::Vector{InteractionOffdiagonal}`
  * `pairings ::Vector{Pairing}`: fixed anomalous terms `Δ c†c† + h.c.`
  * `statistics ::ParticleStatistics`: `Fermionic()` (the default of every
    constructor) or `Bosonic()`. It decides how the Hamiltonian is decomposed
    and solved; the terms themselves do not carry it.
"""
mutable struct FullHamiltonian{O}
    unitcell ::UnitCell{<:Any, O}
    hoppings_diagonal ::Vector{HoppingDiagonal}
    hoppings_offdiagonal ::Vector{HoppingOffdiagonal}
    interactions_diagonal ::Vector{InteractionDiagonal}
    interactions_offdiagonal ::Vector{InteractionOffdiagonal}
    pairings ::Vector{Pairing}
    statistics ::ParticleStatistics
end


function FullHamiltonian{O}(unitcell ::UnitCell{<:Any, O},
                            hoppings_diagonal ::AbstractVector,
                            hoppings_offdiagonal ::AbstractVector,
                            interactions_diagonal ::AbstractVector,
                            interactions_offdiagonal ::AbstractVector,
                            pairings ::AbstractVector) where {O}
    return FullHamiltonian{O}(unitcell,
                              hoppings_diagonal,
                              hoppings_offdiagonal,
                              interactions_diagonal,
                              interactions_offdiagonal,
                              pairings,
                              Fermionic())
end


function FullHamiltonian{O}(unitcell ::UnitCell{<:Any, O},
                            hoppings_diagonal ::AbstractVector,
                            hoppings_offdiagonal ::AbstractVector,
                            interactions_diagonal ::AbstractVector,
                            interactions_offdiagonal ::AbstractVector) where {O}
    return FullHamiltonian{O}(unitcell,
                              hoppings_diagonal,
                              hoppings_offdiagonal,
                              interactions_diagonal,
                              interactions_offdiagonal,
                              Pairing[])
end


"""
    Hamiltonian

  Create an empty Hamiltonian

  # Arguments
  * `unitcell ::UnitCell`
  * `statistics ::ParticleStatistics` : Optional keyword. Defaults to `Fermionic()`
"""
function FullHamiltonian(unitcell::UnitCell{<:Any, O};
                         statistics::ParticleStatistics=Fermionic()) where {O}
    return FullHamiltonian{O}(unitcell,
                              HoppingDiagonal[],
                              HoppingOffdiagonal[],
                              InteractionDiagonal[],
                              InteractionOffdiagonal[],
                              Pairing[],
                              statistics)
end

"""
    addhopping!

  # Arguments
  * `hamiltonian ::Hamiltonian`
  * `hopping ::HoppingDiagonal`
"""
function addhopping!(hamiltonian ::FullHamiltonian{O},
                     hopping ::HoppingDiagonal{R};
                     tol::Real=eps(Float64)) where {O, R<:Real}
    @assert(1 <= hopping.i <= numorbitals(hamiltonian.unitcell),
            "orbital $(hopping.i) not defined in unit cell")
    if abs(hopping.amplitude) > tol
        push!(hamiltonian.hoppings_diagonal, hopping)
    end
end


"""
    addhopping!

  # Arguments
  * `hamiltonian ::Hamiltonian`
  * `hopping ::HoppingOffdiagonal`
"""
function addhopping!(hamiltonian ::FullHamiltonian{O},
                     hopping ::HoppingOffdiagonal{C};
                     tol ::Real=eps(Float64)) where {O, C<:Number}
    @assert(1 <= hopping.i <= numorbitals(hamiltonian.unitcell),
            "orbital $(hopping.i) not defined in unit cell")
    @assert(1 <= hopping.j <= numorbitals(hamiltonian.unitcell),
            "orbital $(hopping.j) not defined in unit cell")
    if abs(hopping.amplitude) > tol
        push!(hamiltonian.hoppings_offdiagonal, hopping)
    end
end


"""
    addpairing!

Add the anomalous term `Δ c†(i) c†(j) + h.c.` to the Hamiltonian.

  # Arguments
  * `hamiltonian ::Hamiltonian`
  * `pairing ::Pairing`
"""
function addpairing!(hamiltonian ::FullHamiltonian{O},
                     pairing ::Pairing{C};
                     tol ::Real=eps(Float64)) where {O, C<:Number}
    @assert(1 <= pairing.i <= numorbitals(hamiltonian.unitcell),
            "orbital $(pairing.i) not defined in unit cell")
    @assert(1 <= pairing.j <= numorbitals(hamiltonian.unitcell),
            "orbital $(pairing.j) not defined in unit cell")
    if abs(pairing.amplitude) > tol
        push!(hamiltonian.pairings, pairing)
    end
end


"""
    addinteraction!

  # Arguments
  * `hamiltonian ::Hamiltonian`
  * `interaction ::InteractionDiagonal`
"""
function addinteraction!(hamiltonian ::FullHamiltonian{O},
                         interaction ::InteractionDiagonal{R};
                         tol ::Real=eps(Float64)) where {O, R<:Real}
    @assert(1 <= interaction.i <= numorbitals(hamiltonian.unitcell),
            "orbital $(interaction.i) not defined in unit cell")
    @assert(1 <= interaction.j <= numorbitals(hamiltonian.unitcell),
            "orbital $(interaction.j) not defined in unit cell")
    if abs(interaction.amplitude) > tol
        push!(hamiltonian.interactions_diagonal, interaction)
    end
end


"""
    addinteraction!

  # Arguments
  * `hamiltonian ::Hamiltonian`
  * `interaction ::InteractionOffdiagonal`
"""
function addinteraction!(hamiltonian ::FullHamiltonian{O},
                         interaction::InteractionOffdiagonal{C};
                         tol=eps(Float64)) where {O, C<:Number}
    @assert(1 <= interaction.i <= numorbitals(hamiltonian.unitcell),
            "orbital $(interaction.i) not defined in unit cell")
    @assert(1 <= interaction.j <= numorbitals(hamiltonian.unitcell),
            "orbital $(interaction.j) not defined in unit cell")
    @assert(1 <= interaction.k <= numorbitals(hamiltonian.unitcell),
            "orbital $(interaction.k) not defined in unit cell")
    @assert(1 <= interaction.l <= numorbitals(hamiltonian.unitcell),
            "orbital $(interaction.l) not defined in unit cell")
    if abs(interaction.amplitude) > tol
        push!(hamiltonian.interactions_offdiagonal, interaction)
    end
end


# Sum the amplitudes of terms with the same key, keeping the order of first
# appearance, and rebuild the terms whose amplitude exceeds `tol`.
function _merge_terms(keyof, make, terms, tol)
    order = Any[]
    amplitudes = Dict{Any, Any}()
    for term in terms
        key = keyof(term)
        if haskey(amplitudes, key)
            amplitudes[key] += term.amplitude
        else
            push!(order, key)
            amplitudes[key] = term.amplitude
        end
    end
    return [make(amplitudes[key], key) for key in order if abs(amplitudes[key]) > tol]
end


"""
    simplify(hamiltonian; tol=eps(Float64))

Return a new `FullHamiltonian` in which terms that are the same up to a
lattice translation are merged into one (their amplitudes added), and terms
whose total amplitude does not exceed `tol` in magnitude are dropped.
Every term is moved so that its first orbital is in the unit cell at the
origin. The Hamiltonian is unchanged as an operator, since every term stands
for the sum of its lattice translates. The particle statistics is kept.
"""
function simplify(hamiltonian::FullHamiltonian{O}; tol::Real=eps(Float64)) where {O}
    origin = zeros(Int, dimension(hamiltonian.unitcell))
    statistics = hamiltonian.statistics
    # The constructors order the orbitals of a term in a translation-invariant
    # way, so the relative unit-cell coordinates identify a term.
    hoppings_diagonal = _merge_terms(
        t -> t.i,
        (v, k) -> HoppingDiagonal(v, k, origin),
        hamiltonian.hoppings_diagonal, tol)
    hoppings_offdiagonal = _merge_terms(
        t -> (t.i, t.j, t.Rj - t.Ri),
        (v, k) -> HoppingOffdiagonal(v, k[1], k[2], origin, k[3]),
        hamiltonian.hoppings_offdiagonal, tol)
    interactions_diagonal = _merge_terms(
        t -> (t.i, t.j, t.Rj - t.Ri),
        (v, k) -> InteractionDiagonal(v, k[1], k[2], origin, k[3]; statistics=statistics),
        hamiltonian.interactions_diagonal, tol)
    interactions_offdiagonal = _merge_terms(
        t -> (t.i, t.j, t.k, t.l, t.Rj - t.Ri, t.Rk - t.Ri, t.Rl - t.Ri),
        (v, k) -> InteractionOffdiagonal(v, k[1], k[2], k[3], k[4], origin, k[5], k[6], k[7]; statistics=statistics),
        hamiltonian.interactions_offdiagonal, tol)
    pairings = _merge_terms(
        t -> (t.i, t.j, t.Rj - t.Ri),
        (v, k) -> Pairing(v, k[1], k[2], origin, k[3]; statistics=statistics),
        hamiltonian.pairings, tol)
    return FullHamiltonian{O}(hamiltonian.unitcell,
                              hoppings_diagonal,
                              hoppings_offdiagonal,
                              interactions_diagonal,
                              interactions_offdiagonal,
                              pairings,
                              statistics)
end
