export HFBHamiltonian
export addinteraction!


"""
    HoppingMeanField{C<:Number}

Contribution of an interaction to the particle-hole (Hartree-Fock) channel:
the mean field ``Γ_{ij}(R_{ij})`` (`target`) receives `amplitude` times the
expectation value ``ρ_{kl}(R_{kl})`` (`source`).

The three-argument constructor brings both index pairs to canonical order
(`i <= j`, `k <= l`), flipping the displacements and conjugating as needed.

# Fields
* `amplitude ::C`: interaction strength
* `target ::Tuple{Int, Int, Vector{Int}}`: `(i, j, Rij)` of the mean field Γ
* `source ::Tuple{Int, Int, Vector{Int}}`: `(k, l, Rkl)` of the expectation value ρ
* `star ::Bool`: whether the source enters complex conjugated
"""
struct HoppingMeanField{C<:Number}
    amplitude ::C
    target ::Tuple{Int, Int, Vector{Int}}
    source ::Tuple{Int, Int, Vector{Int}}
    star ::Bool
    function HoppingMeanField{C}(
            amplitude ::C,
            target::Tuple{<:Integer, <:Integer, <:AbstractVector{<:Integer}},
            source::Tuple{<:Integer, <:Integer, <:AbstractVector{<:Integer}},
            star ::Bool,
            ) where {C<:Number}
        (i, j, Rij) = target
        (k, l, Rkl) = source
        @assert(i <= j)
        @assert(k <= l)
        new{C}(amplitude, target, source, star)
    end
end


function HoppingMeanField(
            amplitude ::C,
            target::Tuple{<:Integer, <:Integer, <:AbstractVector{<:Integer}},
            source::Tuple{<:Integer, <:Integer, <:AbstractVector{<:Integer}}
        ) where {C<:Number}
    (i, j, Rij) = target
    (k, l, Rkl) = source
    star = false
    if i > j
        (i,j) = (j,i)
        Rij = -Rij
        amplitude = conj(amplitude)
        star = !star
    end
    if k > l
        (k,l) = (l,k)
        Rkl = -Rkl
        star = !star
    end
    HoppingMeanField{C}(amplitude, (i,j,Rij), (k,l,Rkl), star)
end


"""
    PairingMeanField{C<:Number}

Contribution of an interaction to the particle-particle (Bogoliubov) channel:
the mean field ``Δ_{ij}(R_{ij})`` (`target`) receives `amplitude` times the
pairing expectation value ``t_{kl}(R_{kl})`` (`source`).

The three-argument constructor brings both index pairs to canonical order
(`i <= j`, `k <= l`), flipping the displacements and the sign of `amplitude`
as needed. With the keyword argument `statistics=Bosonic()` the sign of
`amplitude` is kept, since the bosonic Δ and t are symmetric under the
exchange of the two orbitals.

# Fields
* `amplitude ::C`: interaction strength
* `target ::Tuple{Int, Int, Vector{Int}}`: `(i, j, Rij)` of the mean field Δ
* `source ::Tuple{Int, Int, Vector{Int}}`: `(k, l, Rkl)` of the expectation value t
* `negate ::Bool`: whether the source enters with an additional minus sign
"""
struct PairingMeanField{C<:Number}
    amplitude ::C
    target ::Tuple{Int, Int, Vector{Int}}
    source ::Tuple{Int, Int, Vector{Int}}
    negate ::Bool
    function PairingMeanField{C}(
                amplitude ::C,
                target::Tuple{<:Integer, <:Integer, <:AbstractVector{<:Integer}},
                source::Tuple{<:Integer, <:Integer, <:AbstractVector{<:Integer}},
                negate ::Bool,
            ) where {C<:Number}
        (i, j, Rij) = target
        (k, l, Rkl) = source
        @assert(i <= j)
        @assert(k <= l)
        new{C}(amplitude, target, source, negate)
  end
end


function PairingMeanField(
            amplitude ::C,
            target::Tuple{<:Integer, <:Integer, <:AbstractVector{<:Integer}},
            source::Tuple{<:Integer, <:Integer, <:AbstractVector{<:Integer}};
            statistics ::ParticleStatistics=Fermionic(),
        ) where {C<:Number}
    (i, j, Rij) = target
    (k, l, Rkl) = source
    negate = false
    exchangesign = isa(statistics, Bosonic) ? 1 : -1
    if i > j
        (i,j) = (j,i)
        Rij = -Rij
        amplitude = exchangesign * amplitude
    end
    if k > l
        (k,l) = (l,k)
        Rkl = -Rkl
        amplitude = exchangesign * amplitude
    end
    PairingMeanField{C}(amplitude, (i,j,Rij), (k,l,Rkl), negate)
end


"""
    HFBHamiltonian{O}

Hamiltonian with its interactions decomposed into the Hartree-Fock-Bogoliubov
mean-field channels.

    HFBHamiltonian(fullhamiltonian::FullHamiltonian)
    HFBHamiltonian(unitcell, hoppings_diagonal, hoppings_offdiagonal,
                   particle_hole_interactions, particle_particle_interactions,
                   pairings=Pairing[]; statistics=Fermionic())

Construct from a `Spec.FullHamiltonian`, decomposing each of its interactions
with [`addinteraction!`](@ref), or from the individual fields. The particle
statistics is taken from the `FullHamiltonian`, or from the keyword argument.

# Fields
* `unitcell ::UnitCell{<:Any, O}`
* `hoppings_diagonal ::Vector{HoppingDiagonal}`
* `hoppings_offdiagonal ::Vector{HoppingOffdiagonal}`
* `particle_hole_interactions ::Vector{HoppingMeanField}`
* `particle_particle_interactions ::Vector{PairingMeanField}`
* `pairings ::Vector{Pairing}`: fixed (externally imposed) pairing terms
* `statistics ::ParticleStatistics`: `Fermionic()` or `Bosonic()`
"""
mutable struct HFBHamiltonian{O}
    unitcell ::UnitCell{<:Any, O}
    hoppings_diagonal ::Vector{HoppingDiagonal}
    hoppings_offdiagonal ::Vector{HoppingOffdiagonal}
    particle_hole_interactions ::Vector{HoppingMeanField}
    particle_particle_interactions ::Vector{PairingMeanField}
    pairings ::Vector{Pairing}
    statistics ::ParticleStatistics
end


function HFBHamiltonian{O}(unitcell ::UnitCell{<:Any, O},
                           hoppings_diagonal ::AbstractVector,
                           hoppings_offdiagonal ::AbstractVector,
                           particle_hole_interactions ::AbstractVector,
                           particle_particle_interactions ::AbstractVector,
                           pairings ::AbstractVector) where {O}
    return HFBHamiltonian{O}(unitcell,
                             hoppings_diagonal,
                             hoppings_offdiagonal,
                             particle_hole_interactions,
                             particle_particle_interactions,
                             pairings,
                             Fermionic())
end


function HFBHamiltonian{O}(unitcell ::UnitCell{<:Any, O},
                           hoppings_diagonal ::AbstractVector,
                           hoppings_offdiagonal ::AbstractVector,
                           particle_hole_interactions ::AbstractVector,
                           particle_particle_interactions ::AbstractVector) where {O}
    return HFBHamiltonian{O}(unitcell,
                             hoppings_diagonal,
                             hoppings_offdiagonal,
                             particle_hole_interactions,
                             particle_particle_interactions,
                             Pairing[])
end


function HFBHamiltonian(
            unitcell ::UnitCell{<:Any, O},
            hoppings_diagonal ::AbstractVector{HoppingDiagonal},
            hoppings_offdiagonal ::AbstractVector{HoppingOffdiagonal},
            particle_hole_interactions ::AbstractVector{HoppingMeanField},
            particle_particle_interactions ::AbstractVector{PairingMeanField},
            pairings ::AbstractVector{<:Pairing}=Pairing[];
            statistics ::ParticleStatistics=Fermionic(),
        ) where {O}
    return HFBHamiltonian{O}(unitcell,
                             hoppings_diagonal,
                             hoppings_offdiagonal,
                             particle_hole_interactions,
                             particle_particle_interactions,
                             pairings,
                             statistics)
end


function HFBHamiltonian(fullhamiltonian ::FullHamiltonian{O}) where {O}
    unitcell = fullhamiltonian.unitcell
    hoppings_diagonal = fullhamiltonian.hoppings_diagonal
    hoppings_offdiagonal = fullhamiltonian.hoppings_offdiagonal
    model = HFBHamiltonian{O}(unitcell, hoppings_diagonal, hoppings_offdiagonal, [], [], fullhamiltonian.pairings,
                              fullhamiltonian.statistics)
    for interaction in fullhamiltonian.interactions_diagonal
        addinteraction!(model, interaction)
    end
    for interaction in fullhamiltonian.interactions_offdiagonal
        addinteraction!(model, interaction)
    end
    return model
end


# Sign picked up when two operators are exchanged.
_exchangesign(::Fermionic) = -1
_exchangesign(::Bosonic) = 1


"""
    addinteraction!(model::HFBHamiltonian, interaction)

Decompose `interaction` (an `InteractionDiagonal` or `InteractionOffdiagonal`)
into its Hartree, Fock, and Bogoliubov channels and append the resulting
`HoppingMeanField`s and `PairingMeanField`s to `model`. The signs of the
channels follow `model.statistics`: compared to a fermionic model, a bosonic
one has the opposite sign in the Fock (exchange) channel, and the same sign in
the Hartree (direct) and Bogoliubov (pairing) channels.
"""
function addinteraction!(model ::HFBHamiltonian{O},
                         specint ::InteractionDiagonal{R}) where {O,R<:Real}
    v = specint.amplitude
    (i, j) = (specint.i, specint.j)
    (Ri, Rj) = (specint.Ri, specint.Rj)
    # Wick decomposition of v a†(i) a†(j) a(j) a(i), with ρ(i,j) = <a†(j) a(i)>
    # and t(i,j) = <a(j) a(i)>:
    #
    #   v ρ(j,j) a†(i) a(i) + v ρ(i,i) a†(j) a(j)       (Hartree)
    #   + ζ v [ρ(i,j) a†(i) a(j) + h.c.]                (Fock)
    #   + v [t(i,j) a†(i) a†(j) + h.c.]                 (Bogoliubov)
    #
    # The Hartree and Bogoliubov contractions pair the operators without
    # reordering them past one another an odd number of times; the Fock
    # contraction <a†(j) a(i)> needs one exchange of a†(i) and a†(j), which
    # gives ζ = -1 for fermions and ζ = +1 for bosons.
    #
    # The same holds when i and j are one and the same orbital (bosons only),
    #
    #   v a†(i) a†(i) a(i) a(i)  →  4 v ρ(i,i) a†(i) a(i) + v [t(i,i) a†(i) a†(i) + h.c.]
    #
    # The target of the Fock term is then a diagonal element, which stands for
    # a†(i) a(i) alone rather than for a†(i) a(j) + h.c., so that the Hermitian
    # conjugate has to be counted explicitly.
    ζ = _exchangesign(model.statistics)
    fock = ((i, Ri) == (j, Rj)) ? 2*ζ*v : ζ*v
    Γs = [
        HoppingMeanField( v, (i, i, Ri-Ri), (j, j, Rj-Rj)),
        HoppingMeanField( v, (j, j, Rj-Rj), (i, i, Ri-Ri)),
        HoppingMeanField(fock, (i, j, Rj-Ri), (i, j, Rj-Ri)),
    ]
    Δs = [
        PairingMeanField( v, (i, j, Rj-Ri), (i, j, Rj-Ri); statistics=model.statistics),
    ]
    append!(model.particle_hole_interactions, Γs)
    append!(model.particle_particle_interactions, Δs)
end


function addinteraction!(model ::HFBHamiltonian{O},
                         specint ::InteractionOffdiagonal{C}) where {O,C<:Number}
    v = specint.amplitude
    (i, j) = (specint.i, specint.j)
    (k, l) = (specint.k, specint.l)
    (Ri, Rj) = (specint.Ri, specint.Rj)
    (Rk, Rl) = (specint.Rk, specint.Rl)
    # Wick decomposition of v a†(i) a†(j) a(l) a(k) + h.c., as above:
    #
    #   v [  ρ(l,j) a†(i) a(k) + ζ ρ(k,j) a†(i) a(l)
    #      + ζ ρ(l,i) a†(j) a(k) + ρ(k,i) a†(j) a(l)] + h.c.
    #   + v t(k,l) a†(i) a†(j) + conj(v) t(i,j) a†(k) a†(l) + h.c.
    #
    # with ζ = -1 for fermions and ζ = +1 for bosons.
    ζ = _exchangesign(model.statistics)
    Γs = [
        HoppingMeanField( v, (i, k, Rk-Ri), (l, j, Rj-Rl)),
        HoppingMeanField(ζ*v, (i, l, Rl-Ri), (k, j, Rj-Rk)),
        HoppingMeanField(ζ*v, (j, k, Rk-Rj), (l, i, Ri-Rl)),
        HoppingMeanField( v, (j, l, Rl-Rj), (k, i, Ri-Rk)),
    ]
    # A target which is a diagonal element stands for a†(i) a(i) alone
    # rather than for a†(i) a(k) + h.c., so that the Hermitian conjugate,
    # conj(v) ρ(j,l) a†(i) a(i) for the first term, is added explicitly.
    for Γ in copy(Γs)
        (a, b, Rab) = Γ.target
        if a == b && iszero(Rab)
            push!(Γs, HoppingMeanField{typeof(v)}(conj(Γ.amplitude), Γ.target, Γ.source, !Γ.star))
        end
    end
    Δs = [
        PairingMeanField( v, (i, j, Rj-Ri), (k, l, Rl-Rk); statistics=model.statistics),
        PairingMeanField( conj(v), (k, l, Rl-Rk), (i, j, Rj-Ri); statistics=model.statistics),
    ]
    append!(model.particle_hole_interactions, Γs)
    append!(model.particle_particle_interactions, Δs)
end
