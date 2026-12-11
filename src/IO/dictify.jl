module Dictify

using DataStructures

using ..Lattice
import ..Spec
import ..HFB
import ..statisticsname, ..parsestatistics

export dictify, objectify

"""
    dictify(obj)

Turn `obj` into nested `OrderedDict`s, arrays, strings, and real numbers,
which JSON and YAML can store. Every composite value carries a `"type"`
entry, which [`objectify`](@ref) uses to rebuild it. A complex number
becomes `{"type": "Complex", "re": ..., "im": ...}`.
"""
dictify(obj::Number) = obj
dictify(obj::Complex) = OrderedDict("type" => "Complex", "re" => real(obj), "im" => imag(obj))
dictify(obj::AbstractString) = obj
dictify(obj::AbstractArray) = [dictify(x) for x in obj]
dictify(obj::AbstractDict) = OrderedDict(dictify(k) => dictify(v) for (k, v) in obj)
dictify(obj::Symbol) = OrderedDict("type" => "Symbol", "value" => string(obj))

function dictify(obj::Tuple)
    OrderedDict(
        "type" => "Tuple",
        "value" => [dictify(x) for x in obj])
end

# An exact (rational) fraction is written as a pair of its numerator and denominator.
_dictfraction(fc::FractCoord) = fc.fraction
_dictfraction(fc::FractCoord{<:Rational}) = [[numerator(x), denominator(x)] for x in fc.fraction]

function dictify(fc::FractCoord)
    OrderedDict(
        "type" => "FractCoord",
        "whole" => fc.whole,
        "fraction" => _dictfraction(fc))
end

function dictify(uc::UnitCell)
    OrderedDict(
        "type" => "UnitCell",
        "latticevectors" => [uc.latticevectors[:, i] for i in 1:size(uc.latticevectors, 2)],
        "sites" => dictify(uc.sites),
        "orbitals" => dictify(uc.orbitals))
end

function dictify(hopdiag::Spec.HoppingDiagonal{R}) where {R}
    OrderedDict(
        "type" => "HoppingDiagonal",
        "amplitude" => dictify(hopdiag.amplitude),
        "i" => hopdiag.i,
        "Ri" => hopdiag.Ri)
end

function dictify(hopoff::Spec.HoppingOffdiagonal{C}) where {C}
    OrderedDict(
        "type" => "HoppingOffdiagonal",
        "amplitude" => dictify(hopoff.amplitude),
        "i" => hopoff.i,
        "j" => hopoff.j,
        "Ri" => hopoff.Ri,
        "Rj" => hopoff.Rj,
        )
end

function dictify(intdiag ::Spec.InteractionDiagonal{R}) where {R}
    OrderedDict(
        "type" => "InteractionDiagonal",
        "amplitude" => dictify(intdiag.amplitude),
        "i" => intdiag.i,
        "j" => intdiag.j,
        "Ri" => intdiag.Ri,
        "Rj" => intdiag.Rj,
        )
end

function dictify(intoff ::Spec.InteractionOffdiagonal{C}) where {C}
    OrderedDict(
        "type" => "InteractionOffdiagonal",
        "amplitude" => dictify(intoff.amplitude),
        "i" => intoff.i,
        "j" => intoff.j,
        "k" => intoff.k,
        "l" => intoff.l,
        "Ri" => intoff.Ri,
        "Rj" => intoff.Rj,
        "Rk" => intoff.Rk,
        "Rl" => intoff.Rl,
        )
end

function dictify(pairing ::Spec.Pairing{C}) where {C}
    OrderedDict(
        "type" => "Pairing",
        "amplitude" => dictify(pairing.amplitude),
        "i" => pairing.i,
        "j" => pairing.j,
        "Ri" => pairing.Ri,
        "Rj" => pairing.Rj,
        )
end

function dictify(hamspec::Spec.FullHamiltonian{O}) where {O}
    OrderedDict(
        "type" => "FullHamiltonian",
        "unitcell" => dictify(hamspec.unitcell),
        "hoppings_diagonal" => dictify(hamspec.hoppings_diagonal),
        "hoppings_offdiagonal" => dictify(hamspec.hoppings_offdiagonal),
        "interactions_diagonal" => dictify(hamspec.interactions_diagonal),
        "interactions_offdiagonal" => dictify(hamspec.interactions_offdiagonal),
        "pairings" => dictify(hamspec.pairings),
        "statistics" => statisticsname(hamspec.statistics),
        )
end

function dictify(hop::HFB.HoppingMeanField{R}) where {R}
    OrderedDict(
        "type" => "HoppingMeanField",
        "amplitude" => dictify(hop.amplitude),
        "target" => dictify(hop.target),
        "source" => dictify(hop.source),
        "star" => hop.star,
        )
end

function dictify(pairing::HFB.PairingMeanField{R}) where {R}
    OrderedDict(
        "type" => "PairingMeanField",
        "amplitude" => dictify(pairing.amplitude),
        "target" => dictify(pairing.target),
        "source" => dictify(pairing.source),
        "negate" => pairing.negate,
        )
end

function dictify(ham::HFB.HFBHamiltonian{O}) where {O}
    OrderedDict(
        "type" => "HFBHamiltonian",
        "unitcell" => dictify(ham.unitcell),
        "hoppings_diagonal" => dictify(ham.hoppings_diagonal),
        "hoppings_offdiagonal" => dictify(ham.hoppings_offdiagonal),
        "particle_hole_interactions" => dictify(ham.particle_hole_interactions),
        "particle_particle_interactions" => dictify(ham.particle_particle_interactions),
        "pairings" => dictify(ham.pairings),
        "statistics" => statisticsname(ham.statistics),
        )
end

function dictify(computer::HFB.HFBComputer{O}) where {O}
    OrderedDict(
        "type" => "HFBComputer",
        "unitcell" => dictify(computer.unitcell),
        "hoppings_diagonal" => dictify(computer.hoppings_diagonal),
        "hoppings_offdiagonal" => dictify(computer.hoppings_offdiagonal),
        "temperature" => computer.temperature,
        "rho_registry" => dictify(computer.ρ_registry),
        "t_registry"   => dictify(computer.t_registry),
        "Gamma_registry" => dictify(computer.Γ_registry),
        "Delta_registry" => dictify(computer.Δ_registry),
        "pairings" => dictify(computer.pairings),
        "statistics" => statisticsname(computer.statistics),
    )
end


function dictify(solver::HFB.HFBSolver{O}) where {O}
    OrderedDict(
        "type" => "HFBSolver",
        "hamiltonian" => dictify(solver.hamiltonian),
        "size" => dictify(solver.size),
        "temperature" => dictify(solver.temperature)
        )
end


function dictify(solution::HFB.HFBAmplitude)
    OrderedDict(
        "type" => "HFBAmplitude",
        "rho" => dictify(solution.ρ),
        "t" => dictify(solution.t),
        )
end


function dictify(solution::HFB.HFBField)
    OrderedDict(
        "type" => "HFBField",
        "Gamma" => dictify(solution.Γ),
        "Delta" => dictify(solution.Δ),
        )
end


"""
    objectify(obj)

Inverse of [`dictify`](@ref). A dictionary with a known `"type"` entry is
rebuilt as that type; any other dictionary, and arrays, are converted
element by element. The input may be the output of `dictify` or what a JSON
or YAML parser returns for it.
"""
objectify(obj::Number) = obj
objectify(obj::AbstractString) = obj
objectify(obj::Nothing) = obj

function objectify(obj::AbstractArray{T,N}) where {T,N}
    out = [objectify(x) for x in obj]
    DType = Union{}
    for x in out
        DType = typejoin(DType, typeof(x))
    end
    if DType <: Union{}
        DType = Any
    end
    return convert(AbstractArray{DType,N}, out)
end

_ints(x) = Vector{Int}(objectify(x))
_floats(x) = Vector{Float64}(objectify(x))
_complexes(x) = Vector{ComplexF64}(objectify(x))
_site(x) = convert(Tuple{Int, Int, Vector{Int}}, objectify(x))

function _fractcoord(d)
    fraction = d["fraction"]
    if !isempty(fraction) && all(x -> x isa AbstractVector && length(x) == 2, fraction)
        return FractCoord(_ints(d["whole"]), [Int(x[1]) // Int(x[2]) for x in fraction])
    end
    return FractCoord(_ints(d["whole"]), _floats(fraction))
end

_orbitaltype(::UnitCell{S, O}) where {S, O} = O

# The common type of the names (first elements) of `items`, or `Any` if that is not a concrete
# type that can name sites or orbitals.
function _nametype(items)
    T = mapreduce(item -> typeof(item[1]), typejoin, items; init=Union{})
    return isa(T, DataType) && T !== Union{} ? T : Any
end

# Data written before the particle statistics was stored is fermionic
_statistics(d) = parsestatistics(get(d, "statistics", "Fermionic"))

function _latticevectors(x)
    lv = objectify(x)
    lv isa AbstractMatrix && return Matrix{Float64}(lv)
    return Matrix{Float64}(hcat([Vector{Float64}(v) for v in lv]...))
end

# The dictionary of an interaction or pairing term does not hold the particle
# statistics, which its constructor needs (two bosons may sit on the same
# orbital). A term inside a Hamiltonian is built with the statistics of that
# Hamiltonian, and a term on its own as a fermionic one.
_interactiondiagonal(d, statistics=_statistics(d)) = Spec.InteractionDiagonal(
    objectify(d["amplitude"]), objectify(d["i"]), objectify(d["j"]),
    _ints(d["Ri"]), _ints(d["Rj"]); statistics=statistics)

_interactionoffdiagonal(d, statistics=_statistics(d)) = Spec.InteractionOffdiagonal(
    objectify(d["amplitude"]),
    objectify(d["i"]), objectify(d["j"]), objectify(d["k"]), objectify(d["l"]),
    _ints(d["Ri"]), _ints(d["Rj"]), _ints(d["Rk"]), _ints(d["Rl"]); statistics=statistics)

_pairing(d, statistics=_statistics(d)) = Spec.Pairing(
    objectify(d["amplitude"]), objectify(d["i"]), objectify(d["j"]),
    _ints(d["Ri"]), _ints(d["Rj"]); statistics=statistics)

_pairings(d) = Spec.Pairing[_pairing(x, _statistics(d)) for x in get(d, "pairings", [])]

function _fullhamiltonian(d)
    unitcell = objectify(d["unitcell"])
    statistics = _statistics(d)
    return Spec.FullHamiltonian{_orbitaltype(unitcell)}(
        unitcell,
        Spec.HoppingDiagonal[objectify(get(d, "hoppings_diagonal", []))...],
        Spec.HoppingOffdiagonal[objectify(get(d, "hoppings_offdiagonal", []))...],
        Spec.InteractionDiagonal[_interactiondiagonal(x, statistics) for x in get(d, "interactions_diagonal", [])],
        Spec.InteractionOffdiagonal[_interactionoffdiagonal(x, statistics) for x in get(d, "interactions_offdiagonal", [])],
        _pairings(d),
        statistics)
end

const DICTHANDLER = Dict(
    "Symbol" => ( d -> Symbol(d["value"]) ),
    "Complex" => ( d -> complex(d["re"], d["im"]) ),
    "Tuple" => ( d -> tuple(objectify(d["value"])...) ),
    "FractCoord" => _fractcoord,
    "UnitCell" => d -> begin
        latticevectors = _latticevectors(d["latticevectors"])
        orbitals = objectify(d["orbitals"])
        if haskey(d, "sites")
            # orbitals are tuples of name and site index
            sites = objectify(d["sites"])
            uc = makeunitcell(latticevectors; SiteType=_nametype(sites), OrbitalType=_nametype(orbitals))
            for site in sites
                addsite!(uc, site[1], site[2])
            end
            for orb in orbitals
                addorbital!(uc, orb[1], Int(orb[2]))
            end
        else
            # format without sites: orbitals are tuples of name and FractCoord, and each
            # orbital is placed on a site named after it
            NameType = _nametype(orbitals)
            uc = makeunitcell(latticevectors; SiteType=NameType, OrbitalType=NameType)
            for orb in orbitals
                addorbital!(uc, orb[1], orb[2])
            end
        end
        return uc
    end,
    "HoppingDiagonal" => d -> Spec.HoppingDiagonal(
        objectify(d["amplitude"]), objectify(d["i"]), _ints(d["Ri"])),
    "HoppingOffdiagonal" => d -> Spec.HoppingOffdiagonal(
        objectify(d["amplitude"]), objectify(d["i"]), objectify(d["j"]),
        _ints(d["Ri"]), _ints(d["Rj"])),
    "InteractionDiagonal" => d -> _interactiondiagonal(d),
    "InteractionOffdiagonal" => d -> _interactionoffdiagonal(d),
    "Pairing" => d -> _pairing(d),
    "FullHamiltonian" => _fullhamiltonian,
    "Hamiltonian" => _fullhamiltonian,    # name used before FullHamiltonian
    "HoppingMeanField" => d -> begin
        amplitude = objectify(d["amplitude"])
        HFB.HoppingMeanField{typeof(amplitude)}(amplitude, _site(d["target"]), _site(d["source"]), d["star"])
    end,
    "PairingMeanField" => d -> begin
        amplitude = objectify(d["amplitude"])
        HFB.PairingMeanField{typeof(amplitude)}(amplitude, _site(d["target"]), _site(d["source"]), d["negate"])
    end,

    "HFBHamiltonian" => d -> begin
        unitcell = objectify(d["unitcell"])
        hoppings_diagonal = Spec.HoppingDiagonal[objectify(d["hoppings_diagonal"])...]
        hoppings_offdiagonal = Spec.HoppingOffdiagonal[objectify(d["hoppings_offdiagonal"])...]
        particle_hole_interactions = HFB.HoppingMeanField[objectify(d["particle_hole_interactions"])...]
        particle_particle_interactions = HFB.PairingMeanField[objectify(d["particle_particle_interactions"])...]
        return HFB.HFBHamiltonian(unitcell,
                                  hoppings_diagonal,
                                  hoppings_offdiagonal,
                                  particle_hole_interactions,
                                  particle_particle_interactions,
                                  _pairings(d);
                                  statistics=_statistics(d))
    end,

    "HFBComputer" => d -> begin
        unitcell = objectify(d["unitcell"])
        hoppings_diagonal = Spec.HoppingDiagonal[objectify(d["hoppings_diagonal"])...]
        hoppings_offdiagonal = Spec.HoppingOffdiagonal[objectify(d["hoppings_offdiagonal"])...]
        temperature = d["temperature"]
        pairings = _pairings(d)
        comp = HFB.HFBComputer(unitcell, hoppings_diagonal, hoppings_offdiagonal, temperature;
                               pairings=pairings, statistics=_statistics(d))
        comp.ρ_registry = HFB.CollectRow[objectify(d["rho_registry"])...]
        comp.t_registry = HFB.CollectRow[objectify(d["t_registry"])...]
        comp.Γ_registry = HFB.DeployRow[objectify(d["Gamma_registry"])...]
        comp.Δ_registry = HFB.DeployRow[objectify(d["Delta_registry"])...]
        return comp
    end,

    "HFBSolver" => d -> HFB.HFBSolver(
        objectify(d["hamiltonian"]), _ints(d["size"]), objectify(d["temperature"])),

    "HFBAmplitude" => d -> HFB.HFBAmplitude(_complexes(d["rho"]), _complexes(d["t"])),
    "HFBField" => d -> HFB.HFBField(_complexes(d["Gamma"]), _complexes(d["Delta"])),
)


function objectify(dict::AbstractDict)
    type = get(dict, "type", nothing)
    if type isa AbstractString && haskey(DICTHANDLER, type)
        return DICTHANDLER[type](dict)
    else
        return OrderedDict(objectify(k) => objectify(v) for (k, v) in dict)
    end
end

end # module Dictify
