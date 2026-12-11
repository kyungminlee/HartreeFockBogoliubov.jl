export HFBComputer
export make_hfbamplitude,
       make_hfbfield,
       compute_hfbfield!,
       make_hamiltonian,
       make_greencollector,
       make_hint,
       randomize!,
       isvalid

export clearΓ!,
       clearΔ!

export make_hoppingmatrix,
       make_Gammamatrix,
       make_Deltamatrix,
       make_pairingmatrix

using LinearAlgebra
import DataStructures
using HartreeFockBogoliubov

"""
`CollectRow` holds info on how to compute ρ or t.
Its elements are:
1. Is diagonal? (only for rho)
2. row orbital
3. col orbital
4. displacement r(col) - r(row)

A row of t with the same row and column orbital and zero displacement (bosons
only) is not flagged as diagonal: it is complex in general.
"""
const CollectRow = Tuple{Bool, Int, Int, Vector{Float64}}


"""
`DeployRow` holds info on how to compute Γ or Δ.
Its elements are:
1. Is diagonal
2. row orbital
3. col orbital
4. displacement r(col) - r(row)
5. list of sources, each of which is a tuple of
  1. index of ρ or t from which to compute this Γ or Δ.
  2. amplitude (coefficient to multiply to ρ or t)
  3. boolean indicating whether
     (1) conjugation is needed (for ρ/Γ) or
     (2) minus sign is needed (for t/Δ).

A diagonal row of Γ stands for the real `Γ a†(i) a(i)`. Any other row of Γ
stands for `Γ a†(i) a(j) + h.c.`, and a row of Δ for `Δ a†(i) a†(j) + h.c.`,
also when (for bosons) `i` and `j` are one and the same orbital.
"""
const DeployRow = Tuple{Bool, Int, Int, Vector{Float64}, Vector{Tuple{Int, ComplexF64, Bool}}}


"""
    HFBComputer{O}

`HFBComputer` is a type holding the registries of ρ, t and Γ, Δ of a
Hartree-Fock-Bogoliubov Hamiltonian, i.e. which expectation values need to be
computed, and how the mean fields are computed from them.

# Members
* `unitcell ::UnitCell{<:Any, O}`
* `hoppings_diagonal ::Vector{Spec.HoppingDiagonal}`
* `hoppings_offdiagonal ::Vector{Spec.HoppingOffdiagonal}`
* `temperature ::Float64`
* `fermi ::Function`: occupation of an eigenmode of the Hartree-Fock-Bogoliubov
  Hamiltonian as a function of its eigenvalue, at `temperature`. For fermions
  it is the Fermi-Dirac distribution function. For bosons it is the
  Bose-Einstein distribution function `n(e)` for a positive eigenvalue, and
  `1 + n(-e)` for a negative one.
* `ρ_registry ::Vector{CollectRow}`: particle-hole expectation values to compute
* `t_registry ::Vector{CollectRow}`: particle-particle expectation values to compute
* `Γ_registry ::Vector{DeployRow}`: particle-hole mean fields, and their sources in `ρ_registry`
* `Δ_registry ::Vector{DeployRow}`: particle-particle mean fields, and their sources in `t_registry`
* `pairings ::Vector{Spec.Pairing}`: fixed anomalous terms, added to the pairing block as they are
* `statistics ::ParticleStatistics`: `Fermionic()` or `Bosonic()`
"""
mutable struct HFBComputer{O}
    unitcell ::UnitCell{<:Any, O}
    hoppings_diagonal ::Vector{Spec.HoppingDiagonal}
    hoppings_offdiagonal ::Vector{Spec.HoppingOffdiagonal}
    temperature ::Float64

    fermi ::Function
    ρ_registry ::Vector{CollectRow}
    t_registry ::Vector{CollectRow}
    Γ_registry ::Vector{DeployRow}
    Δ_registry ::Vector{DeployRow}

    "fixed anomalous terms, added to the pairing block as they are"
    pairings ::Vector{Spec.Pairing}

    statistics ::ParticleStatistics
end


function HFBComputer{O}(unitcell ::UnitCell{<:Any, O},
                        hoppings_diagonal ::AbstractVector,
                        hoppings_offdiagonal ::AbstractVector,
                        temperature ::Real,
                        fermi ::Function,
                        ρ_registry ::AbstractVector,
                        t_registry ::AbstractVector,
                        Γ_registry ::AbstractVector,
                        Δ_registry ::AbstractVector,
                        pairings ::AbstractVector) where {O}
    return HFBComputer{O}(unitcell, hoppings_diagonal, hoppings_offdiagonal, temperature,
                          fermi, ρ_registry, t_registry, Γ_registry, Δ_registry, pairings, Fermionic())
end


function HFBComputer{O}(unitcell ::UnitCell{<:Any, O},
                        hoppings_diagonal ::AbstractVector,
                        hoppings_offdiagonal ::AbstractVector,
                        temperature ::Real,
                        fermi ::Function,
                        ρ_registry ::AbstractVector,
                        t_registry ::AbstractVector,
                        Γ_registry ::AbstractVector,
                        Δ_registry ::AbstractVector) where {O}
    return HFBComputer{O}(unitcell, hoppings_diagonal, hoppings_offdiagonal, temperature,
                          fermi, ρ_registry, t_registry, Γ_registry, Δ_registry, Spec.Pairing[])
end


"""
    fixedpairingrows(computer)

The fixed anomalous terms of `computer` as rows `(i, j, r, Δ)`, with `r` the
cartesian displacement from orbital `i` to orbital `j`. Each row stands for
`Δ c†(i) c†(j) + h.c.` and enters the pairing block the way a row of the
`Δ_registry` does.
"""
function fixedpairingrows(computer ::HFBComputer)
    uc = computer.unitcell
    return map(computer.pairings) do pairing
        ri = fract2carte(uc, getorbitalcoord(uc, pairing.i))
        rj = fract2carte(uc, getorbitalcoord(uc, pairing.j) + (pairing.Rj - pairing.Ri))
        (pairing.i, pairing.j, Vector{Float64}(rj - ri), ComplexF64(pairing.amplitude))
    end
end


"""
    HFBComputer(unitcell, hoppings_diagonal, hoppings_offdiagonal, temperature;
                pairings=Spec.Pairing[], statistics=Fermionic())

Construct an `HFBComputer` with the given hoppings and empty registries (no mean field).
"""
function HFBComputer(unitcell ::UnitCell{<:Any, O},
                     hoppings_diagonal ::AbstractVector{Spec.HoppingDiagonal},
                     hoppings_offdiagonal ::AbstractVector{Spec.HoppingOffdiagonal},
                     temperature ::Real;
                     pairings ::AbstractVector{<:Spec.Pairing}=Spec.Pairing[],
                     statistics ::ParticleStatistics=Fermionic()) where {O}
    fermi = nambuoccupation(statistics, temperature)
    return HFBComputer{O}(unitcell, hoppings_diagonal, hoppings_offdiagonal, temperature, fermi, [], [], [], [], pairings, statistics)
end


"""
    make_particleholeregistry(ham)

Return `(ρ_registry, Γ_registry)` for the particle-hole channel interactions of `ham`.
All the diagonal elements (local densities) are always included.
"""
function make_particleholeregistry(ham::HFBHamiltonian)
    function getdistance(i ::Int, j ::Int, Rij::Vector{Int}) ::Vector{Float64}
        ri, rj = getorbitalcoord(ham.unitcell, i), getorbitalcoord(ham.unitcell, j)
        rj = rj + Rij
        ri, rj = fract2carte(ham.unitcell, ri), fract2carte(ham.unitcell, rj)
        return rj - ri
    end

    collect_reg = Dict()
    deploy_reg = Dict()

    let
        R = zeros(Int, dimension(ham.unitcell))
        r = zeros(Float64, dimension(ham.unitcell))
        for i in 1:numorbitals(ham.unitcell)
            collect_reg[i, i, zero(R)] = (length(collect_reg)+1, (true, i, i, zero(r)))
        end
        for i in 1:numorbitals(ham.unitcell)
            deploy_reg[i, i, zero(R)] = (length(deploy_reg)+1, (true, i, i, zero(r), []))
        end
    end

    for hopmf in ham.particle_hole_interactions
        (i,j,Rij) = hopmf.target
        (k,l,Rkl) = hopmf.source
        rij = getdistance(i, j, Rij)
        rkl = getdistance(k, l, Rkl)
        if !haskey(deploy_reg, (i,j, Rij))
            isdiag = (i == j) && iszero(Rij)
            deploy_reg[i,j,Rij] = (length(deploy_reg)+1, (isdiag, i, j, rij, []))
        end
        if !haskey(collect_reg, (k,l, Rkl))
            isdiag = (k == l) && iszero(Rkl)
            collect_reg[k,l,Rkl] = (length(collect_reg)+1, (isdiag, k, l, rkl))
        end
    end

    # Add sources to targets
    for hopmf in ham.particle_hole_interactions
        v = hopmf.amplitude
        (i,j,Rij) = hopmf.target
        (k,l,Rkl) = hopmf.source
        srcidx = collect_reg[k,l,Rkl][1]
        star = hopmf.star
        if abs(v) > eps(Float64)
            push!( deploy_reg[i,j,Rij][2][5], (srcidx, v, star) )
        end
    end

    let indices = [idx for (key, (idx, val)) in collect_reg]
        @assert(length(unique(indices)) == length(indices))
    end
    let indices = [idx for (key, (idx, val)) in deploy_reg]
        @assert(length(unique(indices)) == length(indices))
    end

    ρ_registry = sort([(idx, val) for (key, (idx, val)) in collect_reg], by=(x) -> x[1])
    Γ_registry = sort([(idx, val) for (key, (idx, val)) in deploy_reg ], by=(x) -> x[1])
    ρ_registry = [val for (idx, val) in ρ_registry]
    Γ_registry = [val for (idx, val) in Γ_registry]

    return (ρ_registry, Γ_registry)
end


"""
    make_particleparticleregistry(ham)

Return `(t_registry, Δ_registry)` for the particle-particle channel interactions of `ham`.
"""
function make_particleparticleregistry(ham::HFBHamiltonian)
    function getdistance(i ::Int, j ::Int, Rij::Vector{Int}) ::Vector{Float64}
        ri, rj = getorbitalcoord(ham.unitcell, i), getorbitalcoord(ham.unitcell, j)
        rj = rj + Rij
        ri, rj = fract2carte(ham.unitcell, ri), fract2carte(ham.unitcell, rj)
        return rj - ri
    end

    collect_reg = Dict()
    deploy_reg = Dict()

    for hopmf in ham.particle_particle_interactions
        (i,j,Rij) = hopmf.target
        (k,l,Rkl) = hopmf.source
        rij = getdistance(i, j, Rij)
        rkl = getdistance(k, l, Rkl)
        # Only bosons can pair on one and the same orbital.
        @assert( isa(ham.statistics, Bosonic) || !(i==j && iszero(Rij)) )
        @assert( isa(ham.statistics, Bosonic) || !(k==l && iszero(Rkl)) )
        if !haskey(collect_reg, (k,l,Rkl))
            collect_reg[k,l,Rkl] = (length(collect_reg)+1, (false, k, l, rkl))
        end
        if !haskey(deploy_reg, (i,j,Rij))
            deploy_reg[i,j,Rij] = (length(deploy_reg)+1, (false, i, j, rij, []))
        end
    end

    for hopmf in ham.particle_particle_interactions
        v = hopmf.amplitude
        (i,j,Rij) = hopmf.target
        (k,l,Rkl) = hopmf.source
        srcidx = collect_reg[k,l,Rkl][1]
        neg = hopmf.negate
        if abs(v) > eps(Float64)
            push!( deploy_reg[i,j,Rij][2][5], (srcidx, v, neg) )
        end
    end

    let indices = [idx for (key, (idx, val)) in collect_reg]
        @assert(length(unique(indices)) == length(indices))
    end
    let indices = [idx for (key, (idx, val)) in deploy_reg]
        @assert(length(unique(indices)) == length(indices))
    end

    t_registry = sort([(idx, val) for (key, (idx, val)) in collect_reg], by=(x) -> x[1])
    Δ_registry = sort([(idx, val) for (key, (idx, val)) in deploy_reg], by=(x) -> x[1])
    t_registry = [val for (idx, val) in t_registry]
    Δ_registry = [val for (idx, val) in Δ_registry]
    return (t_registry, Δ_registry)
end


"""
    HFBComputer(ham, temperature; ttol=eps(Float64), etol=sqrt(eps(Float64)))

Construct an `HFBComputer` from the mean-field decomposed Hamiltonian `ham`,
with the particle statistics of `ham`.
The optional arguments `ttol` and `etol` are currently not used.
"""
function HFBComputer(ham ::HFBHamiltonian{O},
                     temperature ::Real;
                     ttol ::Real=eps(Float64),
                     etol ::Real=sqrt(eps(Float64))) where {O}
    dim = dimension(ham.unitcell)

    unitcell = ham.unitcell
    hoppings_diagonal = ham.hoppings_diagonal
    hoppings_offdiagonal = ham.hoppings_offdiagonal
    fermi = nambuoccupation(ham.statistics, temperature)

    (ρ_registry, Γ_registry) = make_particleholeregistry(ham)
    (t_registry, Δ_registry) = make_particleparticleregistry(ham)

    return HFBComputer{O}(unitcell,
                          hoppings_diagonal,
                          hoppings_offdiagonal,
                          temperature, fermi,
                          ρ_registry, t_registry,
                          Γ_registry, Δ_registry,
                          Vector{Spec.Pairing}(ham.pairings),
                          ham.statistics)
end


"""
    clearΓ!(computer)

Remove all the sources of the particle-hole mean fields Γ, so that Γ computed by `computer` is zero.
"""
function clearΓ!(computer::HFBComputer)
    for (i, item) in enumerate(computer.Γ_registry)
        computer.Γ_registry[i] = (item[1:end-1]..., [])
    end
end


"""
    clearΔ!(computer)

Remove all the sources of the particle-particle mean fields Δ, so that Δ computed by `computer` is zero.
"""
function clearΔ!(computer::HFBComputer)
    for (i, item) in enumerate(computer.Δ_registry)
        computer.Δ_registry[i] = (item[1:end-1]..., [])
    end
end


"""
    make_hfbamplitude(computer, funcρ, funct)

Create an `HFBAmplitude` whose elements are given by the functions `funcρ` and
`funct`, both of which are called as `func(idx, i, j, r)`, with `idx` the index in
the registry, `i` and `j` the indices of the orbitals, and `r` the displacement.
The diagonal elements of ρ are made real.
"""
function make_hfbamplitude(computer ::HFBComputer,
                          funcρ ::Function, funct ::Function) ::HFBAmplitude
    ρs = zeros(ComplexF64, length(computer.ρ_registry))
    ts = zeros(ComplexF64, length(computer.t_registry))

    for (idx, (isdiag, i, j, r)) in enumerate(computer.ρ_registry)
        v = funcρ(idx, i, j, r)
        if isdiag
            ρs[idx] = real(v)
        else
            ρs[idx] = v
        end
    end
    for (idx, (_, i, j, r)) in enumerate(computer.t_registry)
        ts[idx] = funct(idx, i, j, r)
    end
    return HFBAmplitude(ρs, ts)
end


"""
    make_hfbamplitude(computer)

Create an `HFBAmplitude` filled with zeros.
"""
function make_hfbamplitude(computer ::HFBComputer) ::HFBAmplitude
    ρs = zeros(ComplexF64, length(computer.ρ_registry))
    ts = zeros(ComplexF64, length(computer.t_registry))
    return HFBAmplitude(ρs, ts)
end


"""
    make_hfbfield(computer)

Create an `HFBField` filled with zeros.
"""
function make_hfbfield(computer ::HFBComputer) ::HFBField
    Γs = zeros(ComplexF64, length(computer.Γ_registry))
    Δs = zeros(ComplexF64, length(computer.Δ_registry))
    return HFBField(Γs, Δs)
end


"""
    make_hfbfield(computer, hfbamplitude)

Compute Γ and Δ from ρ and t.
"""
function make_hfbfield(computer ::HFBComputer,
                       hfbamplitude ::HFBAmplitude) ::HFBField
    ρs = hfbamplitude.ρ
    ts = hfbamplitude.t
    Γs = zeros(ComplexF64, length(computer.Γ_registry))
    Δs = zeros(ComplexF64, length(computer.Δ_registry))
    for (tgtidx, (_, i, j, r, srcs)) in enumerate(computer.Γ_registry)
        value = zero(ComplexF64)
        for (srcidx, amplitude, star) in srcs
            value += amplitude * (star ? conj(ρs[srcidx]) : ρs[srcidx])
        end
        Γs[tgtidx] = value
    end

    for (tgtidx, (_, i, j, r, srcs)) in enumerate(computer.Δ_registry)
        value = zero(ComplexF64)
        for (srcidx, amplitude, neg) in srcs
            value += amplitude * (neg ? -ts[srcidx] : ts[srcidx])
        end
        Δs[tgtidx] = value
    end
    return HFBField(Γs, Δs)
end


"""
    compute_hfbfield!(hfbfield, computer, hfbamplitude)

Compute Γ and Δ from ρ and t, and store them in `hfbfield`.
"""
function compute_hfbfield!(hfbfield ::HFBField,
                           computer ::HFBComputer,
                           hfbamplitude ::HFBAmplitude) ::HFBField
    fill!(hfbfield.Γ, 0)
    fill!(hfbfield.Δ, 0)
    ρs = hfbamplitude.ρ
    ts = hfbamplitude.t
    for (tgtidx, (_, i, j, r, srcs)) in enumerate(computer.Γ_registry)
        value = zero(ComplexF64)
        for (srcidx, amplitude, star) in srcs
            value += amplitude * (star ? conj(ρs[srcidx]) : ρs[srcidx])
        end
        hfbfield.Γ[tgtidx] = value
    end

    for (tgtidx, (_, i, j, r, srcs)) in enumerate(computer.Δ_registry)
        value = zero(ComplexF64)
        for (srcidx, amplitude, neg) in srcs
            value += amplitude * (neg ? -ts[srcidx] : ts[srcidx])
        end
        hfbfield.Δ[tgtidx] = value
    end
    hfbfield
end



"""
    make_hoppingmatrix(computer)

Return a generator of hopping matrix (which is a function of momentum)
"""
function make_hoppingmatrix(computer::HFBComputer) ::Function
    norb = numorbitals(computer.unitcell)
    hk = Generator.hopping_inplace(computer.unitcell, computer.hoppings_diagonal, computer.hoppings_offdiagonal)

    function ret(momentum ::AbstractVector{Float64}) ::Matrix{ComplexF64}
        out = zeros(ComplexF64, (norb, norb))
        hk(momentum, out)
        return out
    end
end


"""
    make_Gammamatrix(computer, Γs)
    make_Gammamatrix(computer, hfbfield)

Return a generator of Γ matrix (which is a function of momentum)
"""
function make_Gammamatrix(computer::HFBComputer,
                          theΓs ::AbstractVector{<:Number}) ::Function
    norb = numorbitals(computer.unitcell)
    Γ_registry = deepcopy(computer.Γ_registry)
    Γs = Vector{ComplexF64}(theΓs)
    @assert(length(Γ_registry) == length(Γs))
    for ((isdiag, i, j, r, _), Γ) in zip(Γ_registry, Γs)
        if isdiag
            @assert(i==j && all(x -> isapprox(x, 0), r))
            @assert(isapprox(imag(Γ), 0))
        else
            @assert(!(i==j && all(x -> isapprox(x, 0), r)))
        end
    end
    function ret(momentum ::AbstractVector{Float64}) ::Matrix{ComplexF64}
        out = zeros(ComplexF64, (norb, norb))
        for ((isdiag, i, j, r, _), Γ) in zip(Γ_registry, Γs)
            if isdiag
                out[i,i] += real(Γ)
            else
                phase = cis(dot(momentum, r))
                Γp = Γ * phase
                out[i,j] += Γp
                out[j,i] += conj(Γp)
            end
        end
        return out
    end
end

function make_Gammamatrix(computer ::HFBComputer,
                          hfbfield ::HFBField) ::Function
    return make_Gammamatrix(computer, hfbfield.Γ)
end


"""
    make_Deltamatrix(computer, Δs)
    make_Deltamatrix(computer, hfbfield)

Return a generator of Δ matrix (which is a function of momentum). The matrix
is antisymmetric under `(i, k) ↔ (j, -k)` for fermions, and symmetric for bosons.
"""
function make_Deltamatrix(computer::HFBComputer,
                          theΔs ::AbstractVector{<:Number}) ::Function
    norb = numorbitals(computer.unitcell)
    Δ_registry = deepcopy(computer.Δ_registry)
    Δs = Vector{ComplexF64}(theΔs)
    @assert(length(Δ_registry) == length(Δs))
    for ((isdiag, i, j, r, _), Δ) in zip(Δ_registry, Δs)
        @assert( !isdiag )
        @assert( isa(computer.statistics, Bosonic) || !(i==j && all(x -> isapprox(x, 0), r)) )
    end
    ζ = _exchangesign(computer.statistics)
    function ret(momentum ::AbstractVector{Float64}) ::Matrix{ComplexF64}
        out = zeros(ComplexF64, (norb, norb))
        for ((isdiag, i, j, r, _), Δ) in zip(Δ_registry, Δs)
            phase = cis(dot(momentum, r))
            out[i,j] += Δ * phase
            out[j,i] += ζ * Δ * conj(phase)
        end
        return out
    end
end

function make_Deltamatrix(computer ::HFBComputer,
                          hfbfield ::HFBField) ::Function
    return make_Deltamatrix(computer, hfbfield.Δ)
end


"""
    make_pairingmatrix(computer)

Return a generator (a function of momentum) of the pairing block due to the
fixed anomalous terms `computer.pairings`, in the convention of
[`make_Deltamatrix`](@ref). Unlike the mean field Δ, it is part of the
Hamiltonian itself: its energy `Σ_ij P[i,j] conj(t[i,j])` counts in full,
without the factor ½ of the mean-field terms.
"""
function make_pairingmatrix(computer ::HFBComputer) ::Function
    norb = numorbitals(computer.unitcell)
    fixedpairings = fixedpairingrows(computer)
    ζ = _exchangesign(computer.statistics)
    function ret(momentum ::AbstractVector{Float64}) ::Matrix{ComplexF64}
        out = zeros(ComplexF64, (norb, norb))
        for (i, j, r, Δ) in fixedpairings
            phase = cis(dot(momentum, r))
            out[i,j] += Δ * phase
            out[j,i] += ζ * Δ * conj(phase)
        end
        return out
    end
end


"""
    make_hamiltonian(computer, Γs, Δs)
    make_hamiltonian(computer, hfbfield)
    make_hamiltonian(computer, hfbamplitude)

Return a generator (a function of momentum) of the Hartree-Fock-Bogoliubov
Hamiltonian matrix of size `(2n, 2n)`, where `n` is the number of orbitals.
With the basis ordered as `(c(k,1), c†(-k,1), c(k,2), c†(-k,2), ...)`, the
matrix consists of the blocks `h(k) + Γ(k)`, `Δ(k)`, `Δ(k)†`, and `-(h(-k) + Γ(-k))ᵀ`.

For a bosonic `computer` the last block is `+(h(-k) + Γ(-k))ᵀ`, and `Δ(k)` is
symmetric rather than antisymmetric under `(i, k) ↔ (j, -k)`. The Hamiltonian
is `(1/2) Σ_k ψ(k)† H(k) ψ(k)` up to a constant in both cases; the bosonic
matrix is to be diagonalized by a paraunitary transformation
(see [`paraunitaryeigen`](@ref)) rather than a unitary one.
"""
function make_hamiltonian(computer ::HFBComputer,
                          theΓs ::AbstractVector{<:Number},
                          theΔs ::AbstractVector{<:Number}) ::Function
    norb = numorbitals(computer.unitcell)
    hk = Generator.hopping_inplace(computer.unitcell, computer.hoppings_diagonal, computer.hoppings_offdiagonal)
    Γ_registry = deepcopy(computer.Γ_registry)
    Δ_registry = deepcopy(computer.Δ_registry)
    Γs = Vector{ComplexF64}(theΓs)
    Δs = Vector{ComplexF64}(theΔs)

    @assert(length(Γ_registry) == length(Γs))
    @assert(length(Δ_registry) == length(Δs))

    for ((isdiag, i, j, r, _), Γ) in zip(Γ_registry, Γs)
        if isdiag
            @assert(i==j && all(x -> isapprox(x, 0), r))
            @assert(isapprox(imag(Γ), 0))
        else
            @assert(!(i==j && all(x -> isapprox(x, 0), r)))
        end
    end
    for ((isdiag, i, j, r, _), Δ) in zip(Δ_registry, Δs)
        @assert( !isdiag )
        @assert( isa(computer.statistics, Bosonic) || !(i==j && all(x -> isapprox(x, 0), r)) )
    end
    fixedpairings = fixedpairingrows(computer)
    # Sign of the exchange of two operators. Rewriting the normal-ordered
    # a†(k) h(k) a(k) as a(-k) [ζ h(-k)ᵀ] a†(-k), and a†(i) a†(j) as ζ a†(j) a†(i),
    # gives the hole block and the symmetry of the pairing block.
    ζ = _exchangesign(computer.statistics)

    function ret(momentum ::AbstractVector{Float64}) ::Matrix{ComplexF64}
        out = zeros(ComplexF64, (2, norb, 2, norb))
        h11 = view(out, 1, :, 1, :)
        h12 = view(out, 1, :, 2, :)
        h21 = view(out, 2, :, 1, :)
        h22 = view(out, 2, :, 2, :)

        # 1/3. non-interacting kinetic part
        hk( momentum, h11)
        hk(-momentum, h22)

        # 2/3. Gamma
        for ((isdiag, i, j, r, _), Γ) in zip(Γ_registry, Γs)
            if isdiag
                h11[i,i] += real(Γ)
                h22[i,i] += real(Γ) # Note: The sign will be flipped after the loop (for fermions)
            else
                phase = cis(dot(momentum, r))
                h11[i,j] += Γ * phase
                h22[i,j] += Γ * conj(phase)
                h11[j,i] += conj(Γ * phase)
                h22[j,i] += conj(Γ) * phase
            end
        end
        h22[:,:] = ζ * transpose(h22)

        # 3/3. Delta
        for ((isdiag, i, j, r, _), Δ) in zip(Δ_registry, Δs)
            phase = cis(dot(momentum, r))
            val1 = Δ * phase
            val2 = Δ * conj(phase)
            h12[i,j] += val1
            h12[j,i] += ζ * val2
            h21[j,i] += conj(val1)
            h21[i,j] += ζ * conj(val2)
        end
        # the fixed (not self-consistent) anomalous terms
        for (i, j, r, Δ) in fixedpairings
            phase = cis(dot(momentum, r))
            val1 = Δ * phase
            val2 = Δ * conj(phase)
            h12[i,j] += val1
            h12[j,i] += ζ * val2
            h21[j,i] += conj(val1)
            h21[i,j] += ζ * conj(val2)
        end
        return reshape(out, (2*norb, 2*norb))
    end
end

function make_hamiltonian(computer ::HFBComputer,
                          hfbfield ::HFBField) ::Function
    return make_hamiltonian(computer, hfbfield.Γ, hfbfield.Δ)
end

function make_hamiltonian(computer ::HFBComputer,
                          hfbamplitude ::HFBAmplitude) ::Function
    hfbfield = make_hfbfield(computer, hfbamplitude)
    return make_hamiltonian(computer, hfbfield.Γ, hfbfield.Δ)
end


"""
    make_greencollector(computer)

Returns a function which has the following signature
```
collector(k, eigenvalues, eigenvectors, hfbamplitude)
```
which adds to `hfbamplitude` the contributions to ρ and t of the momentum `k`,
given the eigenvalues and eigenvectors of the Hamiltonian at `k`.

For a bosonic `computer`, `eigenvalues` are those of `ηH`, with `η` the
commutators of the basis operators (`n` positive and `n` negative ones), and
`eigenvectors` is the paraunitary matrix of the matching eigenmodes, as the
default eigensolver of a bosonic [`HFBSolver`](@ref) returns them.
"""
function make_greencollector(computer::HFBComputer{O}) ::Function where {O}
    fermi = computer.fermi
    norb = numorbitals(computer.unitcell)
    ρ_registry = deepcopy(computer.ρ_registry)
    t_registry = deepcopy(computer.t_registry)

    for (isdiag, i, j, r) in ρ_registry
        @assert(isdiag == (i==j && all(x -> isapprox(x, 0), r)))
    end
    for (isdiag, i, j, r) in t_registry
        @assert(!isdiag)
        @assert(isa(computer.statistics, Bosonic) || !(i==j && all(x -> isapprox(x, 0), r)))
    end

    function ret(k::AbstractVector{<:Real},
                 eigenvalues ::AbstractVector{<:Real},
                 eigenvectors ::AbstractMatrix{<:Number},
                 hfbamplitude ::HFBAmplitude) ::Nothing

        @assert(length(eigenvalues) == 2*norb)
        @assert(size(eigenvectors) == (2*norb, 2*norb))

        f = [fermi(e) for e in eigenvalues]
        ψ = reshape(eigenvectors, (2, norb, 2*norb))
        u = view(ψ, 1, :, :)
        v = view(ψ, 2, :, :)

        uf = u * Diagonal(f)
        ρmat = uf * (u')
        tmat = uf * (v')

        for (idx, (isdiag, i, j, r)) in enumerate(ρ_registry)
            if isdiag
                hfbamplitude.ρ[idx] += real( ρmat[i,i] )
            else
                hfbamplitude.ρ[idx] += ρmat[i, j] * cis(-dot(k, r))
            end
        end
        for (idx, (isdiag, i, j, r)) in enumerate(t_registry)
            hfbamplitude.t[idx] += tmat[i, j] * cis(-dot(k, r))
        end
        nothing
    end
end


"""
    make_hfbamplitude(computer, hint)

Create an `HFBAmplitude` from `hint`. The elements of ρ and t which are not in
`hint` are set to zero.
"""
function make_hfbamplitude(computer::HFBComputer{O}, hint::HFBAmplitudeHint{O}) ::HFBAmplitude where {O}
    hfbamplitude = HFB.make_hfbamplitude(computer)
    unitcell = computer.unitcell

    for (ρidx, (_, i, j, r)) in enumerate(computer.ρ_registry)
        iname, icoord = getorbitalname(unitcell, i), getorbitalcoord(unitcell, i)
        jname, jcoord = getorbitalname(unitcell, j), getorbitalcoord(unitcell, j)
        Ri = whichorbitalunitcell(unitcell, iname, fract2carte(unitcell, icoord))
        Rj = whichorbitalunitcell(unitcell, jname, fract2carte(unitcell, icoord) + r)
        R = Rj - Ri
        if haskey(hint.ρ, (iname, jname, R))
            hfbamplitude.ρ[ρidx] = hint.ρ[iname, jname, R]
        elseif haskey(hint.ρ, (jname, iname, -R))
            hfbamplitude.ρ[ρidx] = conj(hint.ρ[jname, iname, -R])
        end
    end

    for (tidx, (_, i, j, r)) in enumerate(computer.t_registry)
        iname, icoord = getorbitalname(unitcell, i), getorbitalcoord(unitcell, i)
        jname, jcoord = getorbitalname(unitcell, j), getorbitalcoord(unitcell, j)
        Ri = whichorbitalunitcell(unitcell, iname, fract2carte(unitcell, icoord))
        Rj = whichorbitalunitcell(unitcell, jname, fract2carte(unitcell, icoord) + r)
        R = Rj - Ri
        if haskey(hint.t, (iname, jname, R))
            hfbamplitude.t[tidx] = hint.t[iname, jname, R]
        elseif haskey(hint.t, (jname, iname, -R))
            # t(i, j, R) = <a(j, R) a(i, 0)> is antisymmetric under the exchange
            # of the two operators for fermions, and symmetric for bosons
            hfbamplitude.t[tidx] = _exchangesign(computer.statistics) * hint.t[jname, iname, -R]
        end
    end
    return hfbamplitude
end


"""
    make_hint(computer, hfbamplitude)

Create an `HFBAmplitudeHint` from `hfbamplitude`, i.e. the values of ρ and t
labeled by the names of the orbitals and the lattice displacement, rather than
by the index in the registries of `computer`.
"""
function make_hint(computer::HFBComputer{O}, sol::HFBAmplitude) ::HFBAmplitudeHint{O} where {O}
    ρ = DataStructures.OrderedDict{Tuple{O, O, Vector{Int}}, ComplexF64}()
    t = DataStructures.OrderedDict{Tuple{O, O, Vector{Int}}, ComplexF64}()
    uc = computer.unitcell

    for (ρidx, (_, i, j, rij)) in enumerate(computer.ρ_registry)
        iname, icoord = getorbitalname(uc, i), getorbitalcoord(uc, i)
        jname, jcoord = getorbitalname(uc, j), getorbitalcoord(uc, j)
        Ri = whichorbitalunitcell(uc, iname, fract2carte(uc, icoord))
        Rj = whichorbitalunitcell(uc, jname, fract2carte(uc, icoord) + rij)
        @assert(!haskey(ρ, (iname, jname, Rj-Ri)))
        ρ[iname,jname,Rj-Ri] = sol.ρ[ρidx]
    end

    for (tidx, (_, i, j, rij)) in enumerate(computer.t_registry)
        iname, icoord = getorbitalname(uc, i), getorbitalcoord(uc, i)
        jname, jcoord = getorbitalname(uc, j), getorbitalcoord(uc, j)
        Ri = whichorbitalunitcell(uc, iname, fract2carte(uc, icoord))
        Rj = whichorbitalunitcell(uc, jname, fract2carte(uc, icoord) + rij)
        @assert(!haskey(t, (iname, jname, Rj-Ri)))
        t[iname,jname,Rj-Ri] = sol.t[tidx]
    end

    return HFBAmplitudeHint{O}(ρ, t)
end


"""
    randomize!(computer, hfbamplitude)

Randomize a hfbamplitude
"""
function randomize!(computer::HFBComputer, sol ::HFBAmplitude)
    sol.ρ[:] = rand(Float64, length(sol.ρ))
    sol.t[:] = rand(ComplexF64, length(sol.t))
end


"""
    isvalid(computer, hfbamplitude; tolerance=sqrt(eps(Float64)))

Check that `hfbamplitude` has the sizes required by `computer`, and that the
diagonal elements of ρ are real.
"""
function isvalid(computer ::HFBComputer,
                 solution ::HFBAmplitude;
                 tolerance ::Real=sqrt(eps(Float64))) ::Bool
    if (length(computer.ρ_registry) != length(solution.ρ) ||
        length(computer.t_registry) != length(solution.t))
        return false
    end
    for (idx, (isdiag, i, j, r)) in enumerate(computer.ρ_registry)
        if isdiag && ! isapprox(imag(solution.ρ[idx]), 0; atol=tolerance)
            return false
        end
    end
    return true
end


"""
    isvalid(computer, hfbfield; tolerance=sqrt(eps(Float64)))

Check that `hfbfield` has the sizes required by `computer`, and that the
diagonal elements of Γ are real.
"""
function isvalid(computer ::HFBComputer,
                 solution ::HFBField;
                 tolerance ::Real=sqrt(eps(Float64))) ::Bool
    if (length(computer.Γ_registry) != length(solution.Γ) ||
        length(computer.Δ_registry) != length(solution.Δ) )
        return false
    end
    for (idx, (isdiag, i, j, r, _)) in enumerate(computer.Γ_registry)
        if isdiag && ! isapprox(imag(solution.Γ[idx]), 0; atol=tolerance)
            return false
        end
    end
    return true
end
