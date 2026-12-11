# LinearizedGap: Linearized Gap Equation

This module produces the kernel ``K`` of the linearized gap equation ``\Delta = K \Delta`` in the particle-particle channel.

``K`` is the derivative of the self-consistency map ``\Delta \rightarrow t \rightarrow \Delta`` at zero mean field: ``K = V \chi``, where ``\chi`` is the pair susceptibility of the non-interacting bands at the temperature of the solver, and ``V`` is the interaction in the pairing channel.
The normal state is unstable towards pairing when the largest eigenvalue of ``K`` exceeds one.

## Usage

```julia
using HartreeFockBogoliubov.LinearizedGap

solver = HFBSolver(...)
kernel = linearizedpairingkernel(solver)
```
`kernel` is a square complex matrix whose rows and columns follow the order of the pairing fields `Δ` of an `HFBField` (i.e. `solver.hfbcomputer.Δ_registry`).
The mean field Γ is not included: the bands are those of the hopping terms alone.
In general ``K`` is not Hermitian; it is when all the pairing channels have the same coupling.
