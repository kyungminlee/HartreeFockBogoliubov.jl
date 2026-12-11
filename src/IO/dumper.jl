export dumpall
export mydump

using Printf

"""
    mydump(io, x)

Write `x` to `io` as text. Integers are written in decimal, floating point
numbers with 18 digits after the decimal point, complex numbers as
`{ real: ..., imag: ...}`, vectors and tuples as bracketed lists, strings and
symbols verbatim, and a `UnitCell` as a block that lists its dimension, lattice
vectors, orbital type, and orbitals.

# Arguments
* `io ::IO`: output stream
* `x`: value to write
"""
function mydump(io::IO, x::Integer)
    @printf(io, "%d", x)
end

function mydump(io::IO, x::AbstractFloat)
    @printf(io, "%.18e", x)
end

function mydump(io::IO, x::Complex{T}) where T <:Real
    print(io, "{ real: ")
    mydump(io, real(x))
    print(io, ", imag: ")
    mydump(io, imag(x))
    print(io, "}")
end

function mydump(io::IO, arr::AbstractVector{T}) where T
    print(io, "[")
    n = length(arr)
    first = true
    for i = 1:n
        if !first
            print(io, ", ")
        end
        mydump(io, arr[i])
        first = false
    end
    print(io, "]")
end

function mydump(io::IO, tup::Tuple)
    arr = collect(tup)
    mydump(io, arr)
end

function mydump(io::IO, str::AbstractString)
    print(io, str)
end

function mydump(io ::IO, x::Symbol)
    print(io, string(x))
end

function mydump(io::IO, uc::UnitCell{<:Any, T}) where T
    FMT(x...) = begin
        foreach(z -> mydump(io, z), x)
        println(io)
    end
    dim = dimension(uc)

    FMT(    "\"UnitCell\": {")
    FMT(    "  \"Dimension\": $(dim),")
    FMT(    "  \"LatticeVectors\": [")
    for i=1:dim
        FMT(  "    ", uc.latticevectors[:, i])
    end
    FMT(    "  OrbitalType : \"$(T)\"")
    FMT(    "  Orbitals:")
    for idx in 1:numorbitals(uc)
        name, coord = getorbitalname(uc, idx), getorbitalcoord(uc, idx)
        FMT(  "    - Index: $idx")
        FMT(  "      Name: ", name)
        FMT(  "      Coord: { whole: ", coord.whole,
        ", fraction: ", coord.fraction, " }")
    end
end


"""
    dumpall(io, unitcell)
    dumpall(io, solver)
    dumpall(io, hamspec, solver, currentsolution, previoussolution)

Write a YAML-like text dump to `io`.

With a `UnitCell`, write its dimension, lattice vectors, orbital type, and
orbitals. With an `HFBSolver`, write its particle statistics, the registries of ρ, t, Γ, and Δ of its
`HFBComputer`, and its momentum grid. With a `FullHamiltonian`, an `HFBSolver`,
and two `HFBAmplitude`s, write the unit cell, the solver, and then the ρ and t
of both amplitudes.

# Arguments
* `io ::IO`: output stream
* `unitcell ::UnitCell`
* `solver ::HFB.HFBSolver`
* `hamspec ::Spec.FullHamiltonian`
* `currentsolution ::HFB.HFBAmplitude`
* `previoussolution ::HFB.HFBAmplitude`
"""
function dumpall(io::IO, uc::UnitCell{<:Any, T}) where T
    FMT(x...) = begin
        foreach(z -> mydump(io, z), x)
        println(io)
    end
    dim = dimension(uc)

    FMT(    "UnitCell:")
    FMT(    "  Dimension: $(dim)")
    FMT(    "  LatticeVectors:")
    for i=1:dim
        FMT(  "    - ", uc.latticevectors[:, i])
    end
    FMT(    "  OrbitalType : \"$(T)\"")
    FMT(    "  Orbitals:")
    for idx in 1:numorbitals(uc)
        name, coord = getorbitalname(uc, idx), getorbitalcoord(uc, idx)
        FMT(  "    - Index: $idx")
        FMT(  "      Name: ", name)
        FMT(  "      Coord: { whole: ", coord.whole,
        ", fraction: ", coord.fraction, " }")
    end
end

function dumpall(io::IO, solver::HFB.HFBSolver{T}) where T
    FMT(x...) = begin
        foreach(z -> mydump(io, z), x)
        println(io)
    end
    FMT(    "Statistics: ", statisticsname(solver.hfbcomputer.statistics))
    FMT(    "Registry:")
    FMT(    "  rho:")
    for (idx, (diag, i, j, r)) in enumerate(solver.hfbcomputer.ρ_registry)
        FMT(  "    - Index: $idx")
        FMT(  "      Diag: $diag")
        FMT(  "      Row: $i")
        FMT(  "      Col: $j")
        FMT(  "      Vec: ", r)
    end
    FMT(    "  t:")
    for (idx, (diag, i, j, r)) in enumerate(solver.hfbcomputer.t_registry)
        FMT(  "    - Index: $idx")
        FMT(  "      Diag: $diag")
        FMT(  "      Row: $i")
        FMT(  "      Col: $j")
        FMT(  "      Vec: ", r)
    end
    FMT(    "  Gamma:")
    for (idx, (diag, i, j, r, srcs)) in enumerate(solver.hfbcomputer.Γ_registry)
        FMT(  "    - Index: $idx")
        FMT(  "      Diag: $diag")
        FMT(  "      Row: $i")
        FMT(  "      Col: $j")
        FMT(  "      Vec: ", r)
        FMT(  "      Sources:")
        for (srcidx, amplitude, cj) in srcs
            FMT("        - Index: $srcidx")
            FMT("          Amplitude: ", amplitude)
            FMT("          Conjugate: $cj")
        end
    end
    FMT(    "  Delta:")
    for (idx, (diag, i, j, r, srcs)) in enumerate(solver.hfbcomputer.Δ_registry)
        FMT(  "    - Index: $idx")
        FMT(  "      Diag: $diag")
        FMT(  "      Row: $i")
        FMT(  "      Col: $j")
        FMT(  "      Vec: ", r)
        FMT(  "      Sources:")
        for (srcidx, amplitude, minussign) in srcs
            FMT("        - Index: $srcidx")
            FMT("          Amplitude: ", amplitude)
            FMT("          Sign: $minussign")
        end
    end
    kpoints = reshape(solver.momentumgrid, length(solver.momentumgrid))
    FMT(    "  Momenta:")
    for k in kpoints
        FMT(  "    - ", k)
    end
end

function dumpall(io::IO,
    hamspec ::Spec.FullHamiltonian{T},
    solver ::HFB.HFBSolver{T},
    currentsolution ::HFB.HFBAmplitude,
    previoussolution ::HFB.HFBAmplitude) where T
    uc = hamspec.unitcell

    FMT(x...) = begin
        foreach(z -> mydump(io, z), x)
        println(io)
    end

    dim = dimension(uc)
    dumpall(io, uc)
    dumpall(io, solver)

    FMT(    "CurrentSolution:")
    FMT(    "  rho:")
    for ρ in currentsolution.ρ
        FMT(  "    - ", ρ)
    end
    FMT(    "  t:")
    for t in currentsolution.t
        FMT(  "    - ", t)
    end

    FMT(    "PreviousSolution:")
    FMT(    "  rho:")
    for ρ in previoussolution.ρ
        FMT(  "    - ", ρ)
    end
    FMT(    "  t:")
    for t in previoussolution.t
        FMT(  "    - ", t)
    end
end
