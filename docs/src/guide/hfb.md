# HFB: Hartree-Fock-Bogoliubov

## HFBAmplitude and HFBField

The mean-field solution is stored in two structs.
`HFBAmplitude` holds the expectation values ρ(i,j) and t(i,j), and `HFBField` holds the mean fields Γ(i,j) and Δ(i,j) which enter the Hartree-Fock-Bogoliubov Hamiltonian.
```julia
mutable struct HFBAmplitude
    ρ ::Vector{ComplexF64}
    t ::Vector{ComplexF64}
end

mutable struct HFBField
    Γ ::Vector{ComplexF64}
    Δ ::Vector{ComplexF64}
end
```
Only the elements that the interactions of the Hamiltonian require are stored. Which element each entry of the vectors refers to is recorded in the "registries" of `HFBComputer`.

## HFBComputer

`HFBComputer` is a struct which is used to calculate the Hartree-Fock-Bogoliubov Hamiltonian from mean-field parameters, and the parameters from the eigenstates of Hartree-Fock-Bogoliubov Hamiltonian.

```julia
mutable struct HFBComputer{O}
    unitcell ::UnitCell{O}
    hoppings_diagonal ::Vector{Spec.HoppingDiagonal}
    hoppings_offdiagonal ::Vector{Spec.HoppingOffdiagonal}
    temperature ::Float64

    fermi ::Function
    ρ_registry ::Vector{CollectRow}
    t_registry ::Vector{CollectRow}
    Γ_registry ::Vector{DeployRow}
    Δ_registry ::Vector{DeployRow}

    pairings ::Vector{Spec.Pairing}
end
```

The type `CollectRow` keeps record of the "observables" that need to be measured in order to calculate the mean-field parameters. They are the ρ(i,j) and t(i,j) as defined by Goodman.
```julia
const CollectRow = Tuple{Bool, Int, Int, Vector{Float64}}
```
The elements are `(isdiagonal, i, j, r)`, where `i` and `j` are indices of orbitals and `r` is the displacement between them in Cartesian coordinates.

`DeployRow` contains necessary information to calculate Γ(i,j) and Δ(i,j), using the measured ρ(i,j) and t(i,j)
```julia
const DeployRow = Tuple{Bool, Int, Int, Vector{Float64}, Vector{Tuple{Int, ComplexF64, Bool}}}
```
The first four elements are the same as those of `CollectRow`. The last element lists the sources of the field: each source is `(index, amplitude, flag)`, where `index` points to an entry of `ρ_registry` (for Γ) or `t_registry` (for Δ), `amplitude` is the interaction strength it is multiplied by, and `flag` tells whether the source enters complex-conjugated (for Γ) or with a minus sign (for Δ).

Given an `HFBComputer`,

- `make_hfbamplitude(computer)` and `make_hfbfield(computer)` return an `HFBAmplitude` and an `HFBField` of the right sizes, filled with zeros,
- `make_hfbfield(computer, hfbamplitude)` computes the mean fields from the amplitudes,
- `make_hamiltonian(computer, hfbfield)` returns a function which takes a momentum `k` and returns the Hartree-Fock-Bogoliubov (Bogoliubov-de Gennes) Hamiltonian matrix at `k`, in the basis ``(c_{k,1}, c_{-k,1}^{\dagger}, c_{k,2}, c_{-k,2}^{\dagger}, \ldots)``.

## HFBSolver

`HFBSolver` solves the Hartree-Fock-Bogoliubov self-consistency equations of a `FullHamiltonian` on a uniform grid of momenta, at a given temperature.

```julia
mutable struct HFBSolver{O}
    # Originals
    hamiltonian ::FullHamiltonian{O}
    size ::Vector{Int}
    temperature ::Float64

    # Derivatives
    momentumgrid ::Array{Vector{Float64}}
    hfbhamiltonian ::HFBHamiltonian{O}
    hfbcomputer ::HFBComputer{O}
    greencollector ::Function

    # Optional
    eigensolver ::Function
end
```

HFBSolver contains:

1. The full interacting Hamiltonian,
2. Size of the system (i.e. number of k-points in the Brillouin zone along each reciprocal lattice vector)
3. Temperature (needed to calculate the ρ and t)

And using these properties, the constructor
```julia
solver = HFBSolver(hamiltonian, [8, 8], 0.1)
```
derives the rest:

- `momentumgrid`: the momenta of the grid,
- `hfbhamiltonian`: the decomposition of the interactions of `hamiltonian` into the particle-hole (Γ) and particle-particle (Δ) channels,
- `hfbcomputer`: the `HFBComputer` made from `hfbhamiltonian` and the temperature,
- `greencollector`: a function which accumulates ρ and t from the eigenvalues and eigenvectors of the Hartree-Fock-Bogoliubov Hamiltonian at a momentum,
- `eigensolver`: the function used to diagonalize the Hartree-Fock-Bogoliubov Hamiltonian. It can be replaced with the keyword argument `eigensolver` of the constructor.

The functions of `HFBComputer` listed above also accept an `HFBSolver` in place of the computer.


### Using HFBSolver to Find Self-Consistent Solution

One step of the self-consistency loop takes a mean field, computes the amplitudes ρ and t of the corresponding Hartree-Fock-Bogoliubov Hamiltonian, and computes the new mean field from them:
```julia
hfbamplitude = next_hfbamplitude(solver, hfbfield)
newhfbfield = make_hfbfield(solver, hfbamplitude)
```

The function `loop` repeats this step, starting from the given mean field, which it updates in place.
```julia
(hfbamplitude, hfbfield) = loop(solver, hfbfield, 100)
```
It returns the amplitudes computed in the last iteration, and the updated mean field.
The number of iterations is fixed unless a positive `tolerance` is given, in which case the loop stops as soon as the largest absolute change of the elements of Γ and Δ in an iteration is `tolerance` or less.
The change is also passed to the `callback` function as its third argument, which can be used to monitor the convergence:
```julia
changes = Float64[]
(hfbamplitude, hfbfield) = loop(solver, hfbfield, 1000;
                                tolerance=1E-10,
                                callback=(i, run, change) -> push!(changes, change))
```
After the call, `length(changes)` is the number of iterations performed, and `changes[end] <= 1E-10` tells whether the loop has converged within them.

By default, the mean field is replaced by the new one in every iteration (`simpleupdate`). A different rule can be given as the keyword argument `update`, which is a function `update(hfbfield, newhfbfield)` that modifies `hfbfield` in place.
`loop_threaded` is the same as `loop`, with the sum over momenta done in parallel.

### Free Energy

```julia
(E, S, Ω) = hfbgrandpotential(solver, hfbfield)
```
returns the energy and the entropy summed over the momentum grid, and the grand potential per unit cell, of the thermal state of the Hartree-Fock-Bogoliubov Hamiltonian defined by `hfbfield`.

### Running in Batches

The function `runloop` of the submodule `HFBLooper` runs the self-consistency loop in batches, starting from a random solution, and writes the solution to `result.json` in the directory `outpath` after every batch. When it is called again with the same `outpath`, it continues from the stored result.
```julia
using HartreeFockBogoliubov.HFBLooper
(hfbamplitude, hfbfield) = runloop(solver; outpath="out", nwarmup=200, nbunch=100, nbatch=500)
```
It stops when the largest change of ρ and t over a batch is smaller than `tolerance`, or after `nbatch` batches, and returns the final solution.
