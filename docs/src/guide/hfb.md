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
    unitcell ::UnitCell{<:Any, O}
    hoppings_diagonal ::Vector{Spec.HoppingDiagonal}
    hoppings_offdiagonal ::Vector{Spec.HoppingOffdiagonal}
    temperature ::Float64

    fermi ::Function
    ρ_registry ::Vector{CollectRow}
    t_registry ::Vector{CollectRow}
    Γ_registry ::Vector{DeployRow}
    Δ_registry ::Vector{DeployRow}

    pairings ::Vector{Spec.Pairing}
    statistics ::ParticleStatistics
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


## Bosons

The Hamiltonian is fermionic unless told otherwise. A bosonic Hamiltonian is made by passing `statistics=Bosonic()` to `FullHamiltonian`, and to the functions which create its interaction and pairing terms:
```julia
hamiltonian = FullHamiltonian(unitcell; statistics=Bosonic())
addhopping!(hamiltonian, hoppingbycarte(unitcell, -μ, :A, [0.0]))
addhopping!(hamiltonian, hoppingbycarte(unitcell, -t, :A, :A, [0.0], [1.0]))
addinteraction!(hamiltonian,
                interactionbycarte(unitcell, V, :A, :A, [0.0], [1.0]; statistics=Bosonic()))
solver = HFBSolver(hamiltonian, [16], 0.1)
(hfbamplitude, hfbfield) = loop(solver, make_hfbfield(solver), 1000; tolerance=1E-10)
(E, S, Ω) = hfbgrandpotential(solver, hfbfield)
```
The statistics is stored in the Hamiltonian (`hamiltonian.statistics`), from which `HFBHamiltonian`, `HFBComputer`, and `HFBSolver` take it; it is kept by `simplify`, by `squarify`, and by `dictify`/`objectify` (data written without it is read as fermionic). The terms do not store it. The constructors of `Pairing`, `InteractionDiagonal`, and `InteractionOffdiagonal`, and `pairingbycarte` and `interactionbycarte` put the orbitals of a term in a fixed order, and need the keyword `statistics` to know the sign of the reordering: without it they apply the fermionic sign, and refuse a term with two creation (or two annihilation) operators on the same orbital, which is allowed for bosons only. For the same reason `objectify` reads the terms of a `FullHamiltonian`, an `HFBHamiltonian`, or an `HFBComputer` with the statistics of that object, and a term given on its own as a fermionic one.

The same functions are then used as for fermions, with the following differences.

- **Decomposition.** With ``\rho_{ij} = \langle b_{j}^{\dagger} b_{i} \rangle`` and ``t_{ij} = \langle b_{j} b_{i} \rangle`` as for fermions, the interaction ``V b_{1}^{\dagger} b_{2}^{\dagger} b_{2} b_{1}`` gives
  ```math
  \Gamma_{11} = V \rho_{22}, \quad
  \Gamma_{22} = V \rho_{11}, \quad
  \Gamma_{12} = \zeta V \rho_{12}, \quad
  \Delta_{12} = V t_{12},
  ```
  where ``\zeta = -1`` for fermions and ``\zeta = +1`` for bosons: the direct (Hartree) and pairing terms are the same, and the exchange (Fock) term has the opposite sign. The pairing field is symmetric, ``\Delta_{21} = \zeta \Delta_{12}``, as is ``t``.
- **Two bosons on the same orbital.** The two orbitals of a bosonic interaction or pairing may be one and the same. Such a term is the general expression with the orbitals set equal, without any additional factor: an `InteractionDiagonal` of amplitude ``v`` on the orbital 1 is ``v b_{1}^{\dagger} b_{1}^{\dagger} b_{1} b_{1} = v n_{1} (n_{1} - 1)``, so that the on-site interaction ``\frac{U}{2} n (n - 1)`` of the Bose-Hubbard model has the amplitude ``U/2``:
  ```julia
  addinteraction!(hamiltonian,
                  interactionbycarte(unitcell, U/2, :A, :A, [0.0], [0.0]; statistics=Bosonic()))
  ```
  Likewise a `Pairing` of amplitude ``\delta`` is ``\delta b_{1}^{\dagger} b_{1}^{\dagger} + \delta^{*} b_{1} b_{1}``, and an `InteractionOffdiagonal` may have ``i = j`` and/or ``k = l``, as in the pair hopping ``v b_{1}^{\dagger} b_{1}^{\dagger} b_{2} b_{2} + v^{*} b_{2}^{\dagger} b_{2}^{\dagger} b_{1} b_{1}``. The mean fields follow from the same decomposition; the direct and the exchange contractions now both contribute to ``\Gamma_{11}``, each of them twice. For ``v b_{1}^{\dagger} b_{1}^{\dagger} b_{1} b_{1}``,
  ```math
  \Gamma_{11} = 4 v \rho_{11}, \quad
  \Delta_{11} = v t_{11},
  ```
  i.e. the mean-field Hamiltonian is ``4 v \rho_{11} b_{1}^{\dagger} b_{1} + v (t_{11} b_{1}^{\dagger} b_{1}^{\dagger} + t_{11}^{*} b_{1} b_{1})``, and the energy is ``v (2 \rho_{11}^{2} + |t_{11}|^{2})``. With ``v = U/2``, the Hartree-Fock shift of the Bose-Hubbard model is ``2 U \rho``. For the pair hopping,
  ```math
  \Gamma_{12} = 4 v \rho_{21}, \quad
  \Delta_{11} = v t_{22}, \quad
  \Delta_{22} = v^{*} t_{11}.
  ```
  Since ``\Delta_{11}`` (or ``\delta``) multiplies ``b_{1}^{\dagger} b_{1}^{\dagger}`` in the Hamiltonian, the diagonal element of the pairing block ``\Delta(k)`` of the matrix below is ``2 \Delta_{11}`` (or ``2 \delta``).
- **Hamiltonian matrix.** In the basis ``(b_{k,1}, b_{-k,1}^{\dagger}, b_{k,2}, b_{-k,2}^{\dagger}, \ldots)``, the Hamiltonian is ``\frac{1}{2} \psi_{k}^{\dagger} H(k) \psi_{k}`` with the blocks
  ```math
  H(k) = \begin{pmatrix} h(k) & \Delta(k) \\ \Delta(k)^{\dagger} & \zeta h(-k)^{T} \end{pmatrix},
  \qquad \Delta(k)^{T} = \zeta \Delta(-k),
  ```
  where ``h = T + \Gamma``.
- **Diagonalization.** The matrix is not diagonalized by a unitary matrix but by a paraunitary one, ``T^{\dagger} \eta T = \eta`` with ``\eta = \mathrm{diag}(1, -1, 1, -1, \ldots)``, which keeps the commutation relations. This is done with Colpa's method (`paraunitaryeigen`), which requires ``H(k)`` to be positive definite. The default `eigensolver` of a bosonic `HFBSolver` is `HFB.paraeigh`, which returns the quasiparticle energies ``E`` followed by ``-E``, and the matrix ``T``.
- **Occupation.** The quasiparticles are occupied following the Bose-Einstein distribution ``n(E) = 1/(e^{E/T} - 1)`` (`boseeinstein`); at zero temperature none is.
- **Free energy.** The energy is given by the same expression as for fermions, and the entropy is ``S = \sum [(1+n) \log (1+n) - n \log n]``. For a quadratic Hamiltonian, the grand potential is
  ```math
  \Omega = \frac{1}{2} \sum_{k,n} \left[ 2 T \log \left( 1 - e^{-E_{n}(k)/T} \right) + E_{n}(k) \right] - \frac{1}{2} \sum_{k} \mathrm{tr}\, h(k)
  ```
  where the sum is over the positive energies.

### Condensate

Without a condensate, the expectation value ``\langle b \rangle`` is zero, and only the normal and anomalous densities are treated. When the Hartree-Fock-Bogoliubov Hamiltonian is not positive definite at some momentum of the grid (for example when the chemical potential is not below the bottom of the band, or when the pairing is too strong), the quasiparticle energies are not real and positive, which signals a condensate. The solver then throws an `ArgumentError` naming the momentum.

A condensate is a vector with one complex number for every orbital, ``\phi_{i} = \langle b_{i} \rangle``, the same in every unit cell. Writing ``b_{i} = \phi_{i} + \tilde{b}_{i}``, the amplitudes of the state are
```math
\rho_{ij} = \tilde{\rho}_{ij} + \phi_{i} \phi_{j}^{*},
\qquad
t_{ij} = \tilde{t}_{ij} + \phi_{i} \phi_{j},
```
where ``\tilde{\rho}`` and ``\tilde{t}`` are those of the fluctuations ``\tilde{b}``. The quasiparticles are those of the Hartree-Fock-Bogoliubov Hamiltonian built from the mean field of ``\rho`` and ``t``, and the condensate minimizes the energy
```math
e = e[\tilde{\rho}, \tilde{t}]
  + \frac{1}{2} \psi^{\dagger} \left( H_{0} + H_{\mathrm{int}}[\tilde{\rho}, \tilde{t}] + \frac{1}{6} H_{\mathrm{int}}[\phi] \right) \psi ,
\qquad
\psi = (\phi_{1}, \phi_{1}^{*}, \phi_{2}, \phi_{2}^{*}, \ldots),
```
where ``H_{0} + H_{\mathrm{int}}[\cdot]`` is the Hamiltonian matrix at zero momentum, whose interaction part is linear in the amplitudes. The factor ``1/6`` makes the interaction of the condensate with itself counted once (as in the Gross-Pitaevskii energy functional) and not three times. The functions are

| Function | |
|:---|:---|
| `condensateamplitude(solver, condensate)` | amplitudes ``\phi_{i} \phi_{j}^{*}`` and ``\phi_{i} \phi_{j}`` |
| `condensateenergy(solver, hfbamplitude, condensate)` | the second term of ``e``, per unit cell |
| `condensategradient(solver, hfbamplitude, condensate)` | ``\partial e / \partial \phi^{*}`` |
| `solvecondensate(solver, hfbamplitude, condensate)` | condensate which minimizes ``e`` at fixed ``\tilde{\rho}``, ``\tilde{t}`` |
| `loop(solver, hfbfield, condensate, run; ...)` | self-consistency loop |
| `hfbgrandpotential(solver, hfbfield, condensate)` | ``(E, S, \Omega)`` including the condensate |

where `hfbamplitude` is that of the fluctuations. For example, for the Bose-Hubbard model ``-t \sum (b^{\dagger}_{r} b_{r'} + \mathrm{h.c.}) - \mu \sum n_{r} + v \sum b^{\dagger}_{r} b^{\dagger}_{r} b_{r} b_{r}`` on the square lattice:

```julia
solver = HFBSolver(hamiltonian, [16, 16], 0.0)

# Gross-Pitaevskii: no fluctuations. |φ|² = (μ + 4t) / 2v
condensate = solvecondensate(solver, make_hfbamplitude(solver), [1.0 + 0.0im])

# Start from a slightly larger condensate
condensate *= 1.1
hfbfield = make_hfbfield(solver, condensateamplitude(solver, condensate))
(hfbamplitude, hfbfield, condensate) = loop(solver, hfbfield, condensate, 1000; tolerance=1E-10)

(E, S, Ω) = hfbgrandpotential(solver, hfbfield, condensate)
```

After the loop, `hfbamplitude` holds the amplitudes of the fluctuations, and `hfbfield` the mean field of the fluctuations and the condensate together, from which `make_hamiltonian(solver, hfbfield)` gives the quasiparticle Hamiltonian. Some remarks:

- **Starting point.** The Hamiltonian of the Gross-Pitaevskii condensate without fluctuations has a zero mode at zero momentum (the Bogoliubov spectrum is gapless), which cannot be diagonalized, and with a smaller condensate it is not positive definite; both throw an `ArgumentError`. Hence the starting condensate above is made slightly larger. Zero is always a stationary point of the energy, so `solvecondensate` should not be started from zero.
- **Gap.** The self-consistent Hartree-Fock-Bogoliubov spectrum has a gap at zero momentum, although the exact spectrum is gapless (the Hugenholtz-Pines theorem). This is a known property of the approximation, which is conserving and variational but not gapless.
- **Phase.** Unless the Hamiltonian has fixed pairing terms, the overall phase of the condensate is arbitrary; it stays that of the starting point.
- **Chemical potential.** As without a condensate, the chemical potential is a hopping term of the Hamiltonian and is kept fixed; the density is ``\tilde{\rho}_{ii} + |\phi_{i}|^{2}``.

### Limitations

- The energy has to be bounded from below as a function of the condensate: the interaction has to keep the density of every orbital finite (an on-site repulsion, for example). Otherwise `solvecondensate` throws an error.
- A condensate has to be the same in every unit cell. For a condensate with a nonzero momentum, enlarge the unit cell.
- The self-consistency loop can take the mean field out of the region where the Hartree-Fock-Bogoliubov Hamiltonian is positive definite, in which case an `ArgumentError` is thrown; a smaller step (the `update` argument of `loop`) or a better starting point may help.
- The linearized gap equation (`linearizedpairingkernel`) and `freeze` are defined for fermions only, and throw an `ArgumentError` for a bosonic Hamiltonian. The functions of `Topology` assume a fermionic Hamiltonian.
