using LinearAlgebra
using Random
using HartreeFockBogoliubov.Util
using HartreeFockBogoliubov.LinearizedGap
using HartreeFockBogoliubov.Topology
using HartreeFockBogoliubov.Dictify

# Bosons on a chain with one orbital per unit cell:
#   Σ_r [ -t (b†(r) b(r+1) + h.c.) - μ b†(r) b(r) ]
#   + V Σ_r b†(r) b†(r+1) b(r+1) b(r) + δ Σ_r [ b†(r) b†(r+1) + h.c. ]
function make_bosechain(μ::Real, t::Real, V::Real, δ::Number; statistics=Bosonic())
    unitcell = makeunitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
    addorbital!(unitcell, :A, FractCoord([0], [0.0]))
    ham = FullHamiltonian(unitcell; statistics=statistics)
    addhopping!(ham, hoppingbycarte(unitcell, -μ, :A, [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -t, :A, :A, [0.0], [1.0]))
    iszero(V) || addinteraction!(ham, interactionbycarte(unitcell, V, :A, :A, [0.0], [1.0]; statistics=statistics))
    iszero(δ) || addpairing!(ham, pairingbycarte(unitcell, δ, :A, :A, [0.0], [1.0]; statistics=statistics))
    return ham
end

# Two orbitals per unit cell, at the same position:
#   -t Σ_r [ b†_A(r) b_B(r) + b†_B(r) b_A(r+1) + h.c. ] - Σ_r [ μA n_A(r) + μB n_B(r) ]
#   + V Σ_r b†_A(r) b†_B(r) b_B(r) b_A(r) + Σ_r [ δ b†_B(r) b†_A(r) + h.c. ]
# The fixed pairing is given with the orbitals in decreasing order on purpose.
function make_boseladder(μA::Real, μB::Real, t::Real, V::Real, δ::Number)
    unitcell = makeunitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
    addorbital!(unitcell, :A, FractCoord([0], [0.0]))
    addorbital!(unitcell, :B, FractCoord([0], [0.0]))
    ham = FullHamiltonian(unitcell; statistics=Bosonic())
    addhopping!(ham, hoppingbycarte(unitcell, -μA, :A, [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -μB, :B, [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -t, :A, :B, [0.0], [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -t, :B, :A, [0.0], [1.0]))
    addinteraction!(ham, interactionbycarte(unitcell, V, :B, :A, [0.0], [0.0]; statistics=Bosonic()))
    addpairing!(ham, pairingbycarte(unitcell, δ, :B, :A, [0.0], [0.0]; statistics=Bosonic()))
    return ham
end

# coth(E/2T), which is 1 + 2n(E)
bose_coth(E, T) = T == 0 ? 1.0 : coth(E / (2T))

# Momentum sums of the chain with dispersion ξ(k) and pairing Δ(k), for
# (1/2) Σ_k [ξ (b†(k) b(k) + b(-k) b†(-k)) + Δ b†(k) b†(-k) + conj(Δ) b(-k) b(k)]:
#   <b†(k) b(k)> = (ξ/E coth(E/2T) - 1)/2,  <b(-k) b(k)> = -Δ/(2E) coth(E/2T)
function chain_amplitudes(ξ, Δ, ks, T)
    (ρ0, ρ1, t1) = (0.0, 0.0, 0.0im)
    for k in ks
        E = sqrt(ξ(k)^2 - abs2(Δ(k)))
        c = bose_coth(E, T)
        ρ0 += (ξ(k) / E * c - 1) / 2
        ρ1 += (ξ(k) / E * c - 1) / 2 * cos(k)
        t1 += -Δ(k) / (2E) * c * cos(k)
    end
    return (ρ0, ρ1, t1) ./ length(ks)
end

# Selfconsistent solution of the chain, by iteration of the three numbers
# ρ0 = <b†(r) b(r)>, ρ1 = <b†(r+1) b(r)>, t1 = <b(r+1) b(r)>
function chain_bruteforce(μ, t, V, δ, ks, T; maxiter=2000, tol=1e-13)
    (ρ0, ρ1, t1) = (0.1, 0.0, 0.0im)
    for iter in 1:maxiter
        ξ(k) = -2t * cos(k) - μ + 2V * ρ0 + 2V * ρ1 * cos(k)
        Δ(k) = 2 * (δ + V * t1) * cos(k)
        new = chain_amplitudes(ξ, Δ, ks, T)
        change = maximum(abs, new .- (ρ0, ρ1, t1))
        (ρ0, ρ1, t1) = new
        change < tol && break
    end
    return (ρ0, ρ1, t1)
end

function chain_solution(μ, t, V, δ, n, T)
    solver = HFBSolver(make_bosechain(μ, t, V, δ), [n], T)
    field = make_hfbfield(solver)
    (amp, _) = loop(solver, field, 2000; tolerance=1e-13)
    return (solver, field, amp)
end

# Single-band Bose-Hubbard chain with a fixed on-site pairing:
#   Σ_r [ -t (b†(r) b(r+1) + h.c.) - μ n(r) + (U/2) n(r) (n(r) - 1) + δ b†(r) b†(r) + conj(δ) b(r) b(r) ]
# The on-site interaction is (U/2) b† b† b b, an InteractionDiagonal of amplitude U/2.
function make_bosehubbard(μ::Real, t::Real, U::Real, δ::Number)
    unitcell = makeunitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
    addorbital!(unitcell, :A, FractCoord([0], [0.0]))
    ham = FullHamiltonian(unitcell; statistics=Bosonic())
    addhopping!(ham, hoppingbycarte(unitcell, -μ, :A, [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -t, :A, :A, [0.0], [1.0]))
    addinteraction!(ham, interactionbycarte(unitcell, U / 2, :A, :A, [0.0], [0.0]; statistics=Bosonic()))
    addpairing!(ham, pairingbycarte(unitcell, δ, :A, :A, [0.0], [0.0]; statistics=Bosonic()))
    return ham
end

# Selfconsistent solution of the Bose-Hubbard chain, by iteration of the two
# numbers ρ = <b†(r) b(r)> and s = <b(r) b(r)>. The Wick decomposition
#   (U/2) b† b† b b  →  2Uρ b† b + (U/2) (s b† b† + conj(s) b b)
# gives, in momentum space,
#   Σ_k ξ(k) b†(k) b(k) + (1/2) Σ_k [D b†(k) b†(-k) + conj(D) b(-k) b(k)]
# with
#   ξ(k) = -2t cos(k) - μ + 2Uρ,   D = 2δ + U s,   E(k) = sqrt(ξ(k)² - |D|²)
#   ρ = (1/N) Σ_k [ξ(k)/E(k) coth(E(k)/2T) - 1] / 2
#   s = (1/N) Σ_k [-D / (2E(k)) coth(E(k)/2T)]
function bosehubbard_bruteforce(μ, t, U, δ, ks, T; maxiter=5000, tol=1e-14)
    (ρ, s) = (0.1, 0.0im)
    for iter in 1:maxiter
        (ρnew, snew) = (0.0, 0.0im)
        D = 2δ + U * s
        for k in ks
            ξ = -2t * cos(k) - μ + 2U * ρ
            E = sqrt(ξ^2 - abs2(D))
            c = bose_coth(E, T)
            ρnew += (ξ / E * c - 1) / 2
            snew += -D / (2E) * c
        end
        (ρnew, snew) = (ρnew, snew) ./ length(ks)
        change = max(abs(ρnew - ρ), abs(snew - s))
        (ρ, s) = (ρnew, snew)
        change < tol && break
    end
    return (ρ, s)
end

function bosehubbard_solution(μ, t, U, δ, n, T)
    solver = HFBSolver(make_bosehubbard(μ, t, U, δ), [n], T)
    field = make_hfbfield(solver)
    (amp, _) = loop(solver, field, 5000; tolerance=1e-14)
    return (solver, field, amp)
end

# Two orbitals A (index 1) and B (index 2) per unit cell, with every kind of
# term which has two operators on the same orbital:
#   Σ_r [ -μA n_A - μB n_B - t0 (b†_A(r) b_B(r) + h.c.) - t1 (b†_B(r) b_A(r+1) + h.c.) ]
#   + Σ_r [ uA b†_A b†_A b_A b_A + uB b†_B b†_B b_B b_B ]
#   + Σ_r [ V0 b†_A(r) b†_B(r) b_B(r) b_A(r) + V1 b†_B(r) b†_A(r+1) b_A(r+1) b_B(r) ]
#   + Σ_r [ J b†_A b†_A b_B b_B + W b†_A b†_A b_A b_B + h.c. ]
#   + Σ_r [ δA b†_A b†_A + δB b†_B b†_B + δAB b†_A b†_B + h.c. ]
function make_bosesameorbital(; μA=-3.0, μB=-3.5, t0=0.6, t1=0.4, uA=0.35, uB=0.25, V0=0.3, V1=0.2,
                              J=0.15 + 0.1im, W=0.1 - 0.05im, δA=0.2 + 0.1im, δB=-0.1 + 0.15im, δAB=0.1 - 0.2im)
    unitcell = makeunitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
    addorbital!(unitcell, :A, FractCoord([0], [0.0]))
    addorbital!(unitcell, :B, FractCoord([0], [0.5]))
    ham = FullHamiltonian(unitcell; statistics=Bosonic())
    addhopping!(ham, HoppingDiagonal(-μA, 1, [0]))
    addhopping!(ham, HoppingDiagonal(-μB, 2, [0]))
    addhopping!(ham, HoppingOffdiagonal(-t0, 1, 2, [0], [0]))
    addhopping!(ham, HoppingOffdiagonal(-t1, 2, 1, [0], [1]))
    addinteraction!(ham, InteractionDiagonal(uA, 1, 1, [0], [0]; statistics=Bosonic()))
    addinteraction!(ham, InteractionDiagonal(uB, 2, 2, [0], [0]; statistics=Bosonic()))
    addinteraction!(ham, InteractionDiagonal(V0, 1, 2, [0], [0]; statistics=Bosonic()))
    addinteraction!(ham, InteractionDiagonal(V1, 2, 1, [0], [1]; statistics=Bosonic()))
    addinteraction!(ham, InteractionOffdiagonal(J, 1, 1, 2, 2, [0], [0], [0], [0]; statistics=Bosonic()))
    addinteraction!(ham, InteractionOffdiagonal(W, 1, 1, 1, 2, [0], [0], [0], [0]; statistics=Bosonic()))
    addpairing!(ham, Pairing(δA, 1, 1, [0], [0]; statistics=Bosonic()))
    addpairing!(ham, Pairing(δB, 2, 2, [0], [0]; statistics=Bosonic()))
    addpairing!(ham, Pairing(δAB, 1, 2, [0], [0]; statistics=Bosonic()))
    return ham
end

@testset "Bosonic" begin
    @testset "statistics" begin
        @test Fermionic() isa ParticleStatistics
        @test Bosonic() isa ParticleStatistics
        ham = make_bosechain(-3.0, 1.0, 0.5, 0.3)
        @test ham.statistics == Bosonic()
        @test FullHamiltonian(ham.unitcell).statistics == Fermionic()
        @test simplify(ham).statistics == Bosonic()
        @test HFBHamiltonian(ham).statistics == Bosonic()
        solver = HFBSolver(ham, [4], 0.1)
        @test solver.hfbcomputer.statistics == Bosonic()
        fsolver = HFBSolver(make_bosechain(-3.0, 1.0, 0.5, 0.3; statistics=Fermionic()), [4], 0.1)
        @test fsolver.hfbcomputer.statistics == Fermionic()
        @test fsolver.eigensolver === HFB.eigh
        @test HFBComputer(ham.unitcell, ham.hoppings_diagonal, ham.hoppings_offdiagonal, 0.1).statistics == Fermionic()
        @test HFBComputer(ham.unitcell, ham.hoppings_diagonal, ham.hoppings_offdiagonal, 0.1;
                          statistics=Bosonic()).statistics == Bosonic()
        @test squarify(ham).statistics == Bosonic()
        @test squarify(HFBHamiltonian(ham)).statistics == Bosonic()
    end

    @testset "terms" begin
        # exchange of the two creation operators: sign for fermions, none for bosons
        @test Pairing(0.5, 2, 1, [0], [1]).amplitude == -0.5
        pb = Pairing(0.5, 2, 1, [0], [1]; statistics=Bosonic())
        @test (pb.amplitude, pb.i, pb.j, pb.Ri, pb.Rj) == (0.5, 1, 2, [1], [0])
        @test InteractionOffdiagonal(0.5, 2, 1, 1, 2, [0], [0], [1], [1]).amplitude == -0.5
        @test InteractionOffdiagonal(0.5, 2, 1, 1, 2, [0], [0], [1], [1]; statistics=Bosonic()).amplitude == 0.5
        @test HFB.PairingMeanField(0.5, (2, 1, [1]), (1, 2, [0])).amplitude == -0.5
        @test HFB.PairingMeanField(0.5, (2, 1, [1]), (1, 2, [0]); statistics=Bosonic()).amplitude == 0.5
        # two bosons on the same orbital are allowed, two fermions are not
        ib = InteractionDiagonal(1.0, 1, 1, [0], [0]; statistics=Bosonic())
        @test (ib.amplitude, ib.i, ib.j, ib.Ri, ib.Rj) == (1.0, 1, 1, [0], [0])
        pb = Pairing(0.5im, 1, 1, [0], [0]; statistics=Bosonic())
        @test (pb.amplitude, pb.i, pb.j, pb.Ri, pb.Rj) == (0.5im, 1, 1, [0], [0])
        ob = InteractionOffdiagonal(0.5im, 2, 2, 1, 1, [0], [0], [0], [0]; statistics=Bosonic())
        @test (ob.amplitude, ob.i, ob.j, ob.k, ob.l) == (-0.5im, 1, 1, 2, 2)
        ob = InteractionOffdiagonal(0.5, 1, 1, 2, 1, [0], [0], [0], [0]; statistics=Bosonic())
        @test (ob.amplitude, ob.i, ob.j, ob.k, ob.l) == (0.5, 1, 1, 1, 2)
        @test_throws ArgumentError InteractionOffdiagonal(0.5, 1, 1, 1, 1, [0], [0], [0], [0]; statistics=Bosonic())
        @test_throws ArgumentError InteractionDiagonal(1.0, 1, 1, [0], [0])
        @test_throws ArgumentError InteractionDiagonal(1.0, 1, 1, [0], [0]; statistics=Fermionic())
        @test_throws ArgumentError Pairing(1.0, 1, 1, [0], [0])
        @test_throws ArgumentError Pairing(1.0, 1, 1, [0], [0]; statistics=Fermionic())
        @test_throws ArgumentError InteractionOffdiagonal(0.5, 1, 1, 2, 3, [0], [0], [0], [0])
        @test_throws ArgumentError InteractionOffdiagonal(0.5, 1, 2, 3, 3, [0], [0], [0], [0]; statistics=Fermionic())
        unitcell = makeunitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
        addorbital!(unitcell, :A, FractCoord([0], [0.0]))
        @test interactionbycarte(unitcell, 1.0, :A, :A, [0.0], [0.0]; statistics=Bosonic()).j == 1
        @test pairingbycarte(unitcell, 1.0, :A, :A, [0.0], [0.0]; statistics=Bosonic()).j == 1
        @test interactionbycarte(unitcell, 1.0, :A, :A, :A, :A, [0.0], [0.0], [1.0], [1.0]; statistics=Bosonic()).Rl == [1]
        @test_throws ArgumentError interactionbycarte(unitcell, 1.0, :A, :A, [0.0], [0.0])
        @test_throws ArgumentError pairingbycarte(unitcell, 1.0, :A, :A, [0.0], [0.0])
        @test_throws ArgumentError interactionbycarte(unitcell, 1.0, :A, :A, :A, :A, [0.0], [0.0], [1.0], [1.0])
    end

    @testset "boseeinstein" begin
        n = boseeinstein(0.5)
        @test n(1.0) ≈ 1 / (exp(2.0) - 1)
        @test n(1e-8) ≈ 0.5e8 rtol=1e-6
        @test_throws DomainError n(0.0)
        @test_throws DomainError n(-1.0)
        n0 = boseeinstein(0)
        @test n0(1.0) == 0
        @test_throws DomainError n0(-1.0)
        @test_throws ArgumentError boseeinstein(-1.0)
        @test_throws ArgumentError boseeinstein(1.0; ttol=-1.0)
    end

    @testset "paraunitaryeigen" begin
        rng = MersenneTwister(11)
        for n in [1, 2, 3, 5], trial in 1:5
            A = randn(rng, ComplexF64, 2n, 2n)
            H = A' * A + 0.1 * I
            η = Diagonal(vcat(ones(n), -ones(n)))
            (E, T) = paraunitaryeigen(H)
            @test length(E) == 2n && all(E .> 0)
            @test issorted(E[1:n]) && issorted(E[n+1:end])
            @test T' * η * T ≈ η
            @test T' * H * T ≈ Diagonal(E)
            # the energies are the eigenvalues of ηH, in magnitude
            @test sort(E) ≈ sort(abs.(eigvals(η * H)))
        end
        # Bogoliubov-de Gennes structure [A B; conj(B) conj(A)]: both halves are the same
        for n in [1, 2, 4], trial in 1:5
            A = randn(rng, ComplexF64, n, n); A = A' * A + 4n * I
            B = randn(rng, ComplexF64, n, n); B = 0.2 * (B + transpose(B))
            H = [A B; conj(B) conj(A)]
            @test isposdef(Hermitian(H))
            η = Diagonal(vcat(ones(n), -ones(n)))
            (E, T) = paraunitaryeigen(H)
            @test E[1:n] ≈ E[n+1:end]
            @test T' * η * T ≈ η
            @test T' * H * T ≈ Diagonal(E)
        end
        # a single mode: E = sqrt(ξ² - |Δ|²)
        (E, T) = paraunitaryeigen([2.0 0.5im; -0.5im 2.0])
        @test E ≈ [sqrt(3.75), sqrt(3.75)]

        @test_throws ArgumentError paraunitaryeigen([1.0 2.0; 2.0 1.0])
        @test_throws ArgumentError paraunitaryeigen([-1.0 0.0; 0.0 1.0])
        @test_throws ArgumentError paraunitaryeigen(zeros(2, 2))
        @test_throws ArgumentError paraunitaryeigen(ones(3, 3))
        @test_throws ArgumentError paraunitaryeigen(ones(2, 4))
        err = try
            paraunitaryeigen([1.0 2.0; 2.0 1.0]; momentum=[0.25])
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("not positive definite at momentum [0.25]", err.msg)
        @test occursin("condensate", err.msg)
    end

    @testset "Hamiltonian matrix" begin
        ham = make_boseladder(-3.0, -3.5, 1.0, 0.4, 0.2 + 0.1im)
        solver = HFBSolver(ham, [6], 0.3)
        rng = MersenneTwister(5)
        amp = make_hfbamplitude(solver)
        amp.ρ[:] = 0.2 * rand(rng, Float64, length(amp.ρ))
        amp.t[:] = 0.2 * rand(rng, ComplexF64, length(amp.t))
        field = make_hfbfield(solver, amp)
        Hk = make_hamiltonian(solver, field)
        hop = make_hoppingmatrix(solver)
        Γ = make_Gammamatrix(solver, field)
        Δ = make_Deltamatrix(solver, field)
        P = make_pairingmatrix(solver)
        for k in [[0.3], [-1.1], [2.5]]
            H = Hk(k)
            @test H ≈ H'
            (h11, h12, h21, h22) = (H[1:2:end, 1:2:end], H[1:2:end, 2:2:end], H[2:2:end, 1:2:end], H[2:2:end, 2:2:end])
            @test h11 ≈ hop(k) + Γ(k)
            @test h22 ≈ transpose(hop(-k) + Γ(-k))
            @test h12 ≈ Δ(k) + P(k)
            # bosonic pairing block: symmetric under (i, k) ↔ (j, -k)
            @test Δ(k) ≈ transpose(Δ(-k))
            @test P(k) ≈ transpose(P(-k))
            @test norm(P(k)) > 0.1
            # eigenvalues come in ± pairs between k and -k
            (e1, T1) = solver.eigensolver(H)
            (e2, _) = solver.eigensolver(Hk(-k))
            @test all(e1[1:2] .> 0) && all(e1[3:4] .< 0)
            @test e1[1:2] ≈ -e2[3:4]
            η = Diagonal([1.0, -1.0, 1.0, -1.0])
            @test T1' * η * T1 ≈ Diagonal([1.0, 1.0, -1.0, -1.0])
            @test T1' * H * T1 ≈ Diagonal(abs.(e1))
        end
    end

    @testset "fixed pairing on a chain" begin
        (μ, t, V, δ, n) = (-3.0, 1.0, 0.5, 0.3, 16)
        ks = [2π * i / n for i in 0:n-1]
        ξ(k) = -2t * cos(k) - μ
        Δ(k) = 2δ * cos(k)
        for T in [0.0, 0.4, 1.5]
            solver = HFBSolver(make_bosechain(μ, t, V, δ), [n], T)
            # zero mean field: free bosons with the fixed pairing
            field = make_hfbfield(solver)
            Hk = make_hamiltonian(solver, field)
            for k in solver.momentumgrid
                E = sqrt(ξ(k[1])^2 - abs2(Δ(k[1])))
                (e, _) = solver.eigensolver(Hk(k))
                @test e ≈ [E, -E]
            end
            amp = next_hfbamplitude(solver, field)
            hint = make_hint(solver, amp)
            (ρ0, ρ1, t1) = chain_amplitudes(ξ, Δ, ks, T)
            @test hint.ρ[:A, :A, [0]] ≈ ρ0
            @test only(v for ((i, j, R), v) in hint.ρ if R != [0]) ≈ ρ1
            @test only(values(hint.t)) ≈ t1
            @test ρ0 > 0 && abs(t1) > 1e-3
            if T == 0
                # quantum depletion only
                @test ρ0 ≈ sum((ξ(k) / sqrt(ξ(k)^2 - Δ(k)^2) - 1) / 2 for k in ks) / n
            end
            amp_t = next_hfbamplitude_threaded(solver, field)
            @test amp_t.ρ ≈ amp.ρ && amp_t.t ≈ amp.t
        end
        # without pairing and at zero temperature nothing is occupied
        solver = HFBSolver(make_bosechain(μ, t, V, 0.0), [n], 0.0)
        amp = next_hfbamplitude(solver, make_hfbfield(solver))
        @test all(iszero, amp.ρ) && all(iszero, amp.t)
        # ... and at finite temperature the Bose-Einstein distribution
        solver = HFBSolver(make_bosechain(μ, t, V, 0.0), [n], 0.8)
        hint = make_hint(solver, next_hfbamplitude(solver, make_hfbfield(solver)))
        @test hint.ρ[:A, :A, [0]] ≈ sum(1 / (exp(ξ(k) / 0.8) - 1) for k in ks) / n
    end

    @testset "selfconsistency: chain" begin
        (μ, t, V, n) = (-3.0, 1.0, 0.5, 12)
        ks = [2π * i / n for i in 0:n-1]
        for (δ, T) in [(0.3, 0.0), (0.3, 0.7), (0.2 - 0.25im, 0.7), (0.0, 1.0)]
            (solver, field, amp) = chain_solution(μ, t, V, δ, n, T)
            @test isvalid(solver, field) && isvalid(solver, amp)
            next = next_hfbfield(solver, field)
            @test isapprox(next.Γ, field.Γ; atol=1e-10)
            @test isapprox(next.Δ, field.Δ; atol=1e-10)

            (ρ0, ρ1, t1) = chain_bruteforce(μ, t, V, δ, ks, T)
            hint = make_hint(solver, amp)
            @test isapprox(hint.ρ[:A, :A, [0]], ρ0; atol=1e-9)
            @test isapprox(only(v for ((i, j, R), v) in hint.ρ if R != [0]), ρ1; atol=1e-9)
            @test isapprox(only(values(hint.t)), t1; atol=1e-9)
            if !iszero(δ)
                @test abs(t1) > 1e-3
                @test abs(ρ1) > 1e-3
            end

            (amp_t, field_t) = loop_threaded(solver, make_hfbfield(solver), 2000; tolerance=1e-13)
            @test isapprox(amp_t.ρ, amp.ρ; atol=1e-9) && isapprox(amp_t.t, amp.t; atol=1e-9)
        end
    end

    @testset "selfconsistency: two orbitals" begin
        (μA, μB, t, V, δ, n, T) = (-3.0, -3.6, 1.0, 0.8, 0.5 + 0.3im, 10, 0.9)
        solver = HFBSolver(make_boseladder(μA, μB, t, V, δ), [n], T)
        field = make_hfbfield(solver)
        (amp, _) = loop(solver, field, 2000; tolerance=1e-13)
        hint = make_hint(solver, amp)

        # Independent calculation: with ψ = (b_A(k), b_B(k), b†_A(-k), b†_B(-k)),
        # H = (1/2) ψ† H(k) ψ and <ψ ψ†> = (1 - exp(-ηH/T))⁻¹ η
        ks = [2π * i / n for i in 0:n-1]
        η = Diagonal([1.0, 1.0, -1.0, -1.0])
        (nA, nB, ρAB, tAB) = (0.1, 0.1, 0.0im, 0.0im)   # <b†_B b_A>, <b_B b_A>
        for iter in 1:2000
            h(k) = [(-μA + V * nB)                      (-t * (1 + cis(-k)) + V * ρAB);
                    (-t * (1 + cis(k)) + V * conj(ρAB))  (-μB + V * nA)]
            D = [0 (δ + V * tAB); (δ + V * tAB) 0]
            (mA, mB, mAB, sAB) = (0.0, 0.0, 0.0im, 0.0im)
            for k in ks
                H = [h(k) D; conj(D) transpose(h(-k))]
                G = inv(I - exp(-(η * H) / T)) * η
                mA += real(G[1, 1]) - 1
                mB += real(G[2, 2]) - 1
                mAB += G[1, 2]       # <b_A b†_B> = <b†_B b_A>
                sAB += G[1, 4]       # <b_A(k) b_B(-k)>
            end
            new = (mA, mB, mAB, sAB) ./ n
            change = maximum(abs, new .- (nA, nB, ρAB, tAB))
            (nA, nB, ρAB, tAB) = new
            change < 1e-13 && break
        end
        @test isapprox(hint.ρ[:A, :A, [0]], nA; atol=1e-9)
        @test isapprox(hint.ρ[:B, :B, [0]], nB; atol=1e-9)
        @test isapprox(hint.ρ[:A, :B, [0]], ρAB; atol=1e-9)
        @test isapprox(hint.t[:A, :B, [0]], tAB; atol=1e-9)
        @test abs(ρAB) > 1e-2 && abs(tAB) > 1e-2 && abs(imag(tAB)) > 1e-3
    end

    @testset "grand potential" begin
        (μ, t, n) = (-3.0, 1.0, 12)
        ks = [2π * i / n for i in 0:n-1]
        # quadratic Hamiltonian: Ω = Σ_k [T log(1 - exp(-E/T)) + (E - ξ)/2] per unit cell
        for δ in [0.0, 0.3, 0.2 - 0.25im], T in [0.0, 0.5, 2.0]
            solver = HFBSolver(make_bosechain(μ, t, 0.0, δ), [n], T)
            (E, S, Ω) = hfbgrandpotential(solver, make_hfbfield(solver))
            expected = 0.0
            for k in ks
                ξ = -2t * cos(k) - μ
                Ek = sqrt(ξ^2 - abs2(2δ * cos(k)))
                expected += (Ek - ξ) / 2
                T > 0 && (expected += T * log(1 - exp(-Ek / T)))
            end
            @test isapprox(Ω, expected / n; atol=1e-12)
            @test S >= 0
            T == 0 && @test S == 0
            @test (E - T * S) / n ≈ Ω
            (E3, S3, Ω3) = HFB.hfbfreeenergy_naive(solver, make_hfbfield(solver))
            @test (E3, S3, Ω3) == (E, S, Ω)
        end

        # interacting: thermodynamic derivatives at the selfconsistent solution
        (V, δ, T) = (0.5, 0.3, 0.7)
        function solution(μ, T)
            (sol, fld, amp) = chain_solution(μ, t, V, δ, n, T)
            return (hfbgrandpotential(sol, fld)..., real(make_hint(sol, amp).ρ[:A, :A, [0]]), sol, fld)
        end
        (E, S, Ω, N, solver, field) = solution(μ, T)
        @test N > 0.01 && S / n > 0.01
        # stationary, and equal to the free energy with the fields of the fixed point
        (E2, S2, Ω2) = hfbfreeenergy(solver, field, next_hfbfield(solver, field))
        @test (E2, S2, Ω2) == (E, S, Ω)
        (_, _, Ω3) = HFB.hfbfreeenergy_naive(solver, field)
        @test isapprox(Ω3, Ω; atol=1e-9)
        rng = MersenneTwister(7)
        for trial in 1:3
            perturbed = deepcopy(field)
            perturbed.Γ .+= 1e-4 * randn(rng, length(field.Γ))
            perturbed.Δ .+= 1e-4 * randn(rng, ComplexF64, length(field.Δ))
            (_, _, Ωp) = hfbgrandpotential(solver, perturbed)
            @test abs(Ωp - Ω) < 1e-6
        end
        h = 1e-4
        dΩdμ = (solution(μ + h, T)[3] - solution(μ - h, T)[3]) / (2h)
        @test isapprox(dΩdμ, -N; atol=1e-7)
        dΩdT = (solution(μ, T + h)[3] - solution(μ, T - h)[3]) / (2h)
        @test isapprox(dΩdT, -S / n; atol=1e-7)
    end

    @testset "same orbital: mean fields" begin
        # v b† b† b b  →  Γ = 4 v ρ, Δ = v t
        solver = HFBSolver(make_bosehubbard(-3.0, 1.0, 0.8, 0.0), [4], 0.5)
        computer = solver.hfbcomputer
        @test computer.ρ_registry == [(true, 1, 1, [0.0])]
        @test computer.t_registry == [(false, 1, 1, [0.0])]
        (isdiag, i, j, r, sources) = only(computer.Γ_registry)
        @test (isdiag, i, j, r) == (true, 1, 1, [0.0])
        @test all(src[1] == 1 for src in sources)
        @test sum(src[2] for src in sources) ≈ 4 * 0.4
        (isdiag, i, j, r, sources) = only(computer.Δ_registry)
        @test (isdiag, i, j, r) == (false, 1, 1, [0.0])
        @test sources == [(1, 0.4, false)]
        # the diagonal of the pairing block is 2 Δ = 2 v t, and that of a fixed pairing is 2 δ
        field = make_hfbfield(solver)
        field.Γ[1] = 0.7
        field.Δ[1] = 0.2 - 0.1im
        H = make_hamiltonian(computer, field)([0.3])
        @test H[1, 1] ≈ -2 * cos(0.3) + 3.0 + 0.7
        @test H[2, 2] ≈ H[1, 1]
        @test H[1, 2] ≈ 2 * (0.2 - 0.1im)
        @test H[2, 1] ≈ conj(H[1, 2])
        @test make_Deltamatrix(computer, field)([0.3]) ≈ fill(2 * (0.2 - 0.1im), 1, 1)
        solver = HFBSolver(make_bosehubbard(-3.0, 1.0, 0.0, 0.3 + 0.1im), [4], 0.5)
        @test make_pairingmatrix(solver.hfbcomputer)([0.3]) ≈ fill(2 * (0.3 + 0.1im), 1, 1)
        # the mean fields from the amplitudes
        solver = HFBSolver(make_bosehubbard(-3.0, 1.0, 0.8, 0.0), [4], 0.5)
        amp = HFB.make_hfbamplitude(solver.hfbcomputer)
        amp.ρ[1] = 0.3
        amp.t[1] = 0.1 + 0.2im
        field = make_hfbfield(solver.hfbcomputer, amp)
        @test field.Γ ≈ [4 * 0.4 * 0.3]
        @test field.Δ ≈ [0.4 * (0.1 + 0.2im)]

        # pair hopping v b†_A b†_A b_B b_B + h.c. and v b†_A b†_A b_A b_B + h.c.
        ham = make_bosesameorbital()
        mf = HFBHamiltonian(ham)
        gamma(target, source) = [(x.amplitude, x.star) for x in mf.particle_hole_interactions
                                 if x.target == target && x.source == source]
        delta(target, source) = [x.amplitude for x in mf.particle_particle_interactions
                                 if x.target == target && x.source == source]
        (J, W) = (0.15 + 0.1im, 0.1 - 0.05im)
        # J: Γ_AB = 4 J ρ(B,A), Δ_AA = J t_BB, Δ_BB = conj(J) t_AA
        @test gamma((1, 2, [0]), (1, 2, [0])) == [(0.3, false), (J, true), (J, true), (J, true), (J, true)]
        @test delta((1, 1, [0]), (2, 2, [0])) == [J]
        @test delta((2, 2, [0]), (1, 1, [0])) == [conj(J)]
        # W: Γ_AA = 2 W ρ(B,A) + c.c., Γ_AB = 2 W ρ(A,A), Δ_AA = W t_AB, Δ_AB = conj(W) t_AA
        @test gamma((1, 1, [0]), (1, 2, [0])) == [(W, true), (W, true), (conj(W), false), (conj(W), false)]
        @test gamma((1, 2, [0]), (1, 1, [0])) == [(W, false), (W, false)]
        @test delta((1, 1, [0]), (1, 2, [0])) == [W]
        @test delta((1, 2, [0]), (1, 1, [0])) == [conj(W)]
    end

    @testset "same orbital: Bose-Hubbard chain" begin
        (μ, t, U, n, T) = (-3.0, 1.0, 0.8, 12, 0.7)
        ks = [2π * i / n for i in 0:n-1]
        # no pairing: the anomalous amplitude stays zero
        (solver, field, amp) = bosehubbard_solution(μ, t, U, 0.0, n, T)
        hint = make_hint(solver, amp)
        (ρ, s) = bosehubbard_bruteforce(μ, t, U, 0.0, ks, T)
        @test ρ > 0.05
        @test isapprox(hint.ρ[:A, :A, [0]], ρ; atol=1e-9)
        @test hint.t[:A, :A, [0]] == 0
        @test s == 0
        # the Hartree-Fock shift is 2 U ρ, not U ρ
        ρ0 = bosehubbard_bruteforce(μ, t, 0.0, 0.0, ks, T)[1]
        @test abs(ρ - ρ0) > 1e-2
        @test isapprox(only(field.Γ), 2U * ρ; atol=1e-9)

        # with a fixed complex on-site pairing
        for δ in [0.3, 0.2 - 0.25im]
            (solver, field, amp) = bosehubbard_solution(μ, t, U, δ, n, T)
            hint = make_hint(solver, amp)
            (ρ, s) = bosehubbard_bruteforce(μ, t, U, δ, ks, T)
            @test abs(s) > 1e-2
            @test isapprox(hint.ρ[:A, :A, [0]], ρ; atol=1e-9)
            @test isapprox(hint.t[:A, :A, [0]], s; atol=1e-9)
            @test isapprox(only(field.Γ), 2U * ρ; atol=1e-9)
            @test isapprox(only(field.Δ), U / 2 * s; atol=1e-9)
            # energy per unit cell
            (E, S, Ω) = hfbgrandpotential(solver, field)
            hop = 0.0
            D = 2δ + U * s
            for k in ks
                ξ = -2t * cos(k) - μ + 2U * ρ
                Ek = sqrt(ξ^2 - abs2(D))
                hop += (-2t * cos(k) - μ) * (ξ / Ek * bose_coth(Ek, T) - 1) / 2
            end
            expected = hop / n + U / 2 * (2ρ^2 + abs2(s)) + 2 * real(δ * conj(s))
            @test isapprox(E / n, expected; atol=1e-9)
        end
        # zero temperature
        (solver, field, amp) = bosehubbard_solution(μ, t, U, 0.2 - 0.25im, n, 0.0)
        hint = make_hint(solver, amp)
        (ρ, s) = bosehubbard_bruteforce(μ, t, U, 0.2 - 0.25im, ks, 0.0)
        @test isapprox(hint.ρ[:A, :A, [0]], ρ; atol=1e-9)
        @test isapprox(hint.t[:A, :A, [0]], s; atol=1e-9)
    end

    @testset "same orbital: thermodynamics" begin
        (μ, t, U, δ, n, T) = (-3.0, 1.0, 0.8, 0.2 - 0.25im, 12, 0.7)
        function solution(μ, T)
            (sol, fld, amp) = bosehubbard_solution(μ, t, U, δ, n, T)
            return (hfbgrandpotential(sol, fld)..., real(make_hint(sol, amp).ρ[:A, :A, [0]]), sol, fld)
        end
        (E, S, Ω, N, solver, field) = solution(μ, T)
        @test N > 0.01 && S / n > 0.01
        @test (E - T * S) / n ≈ Ω
        (E2, S2, Ω2) = hfbfreeenergy(solver, field, next_hfbfield(solver, field))
        @test (E2, S2, Ω2) == (E, S, Ω)
        (_, _, Ω3) = HFB.hfbfreeenergy_naive(solver, field)
        @test isapprox(Ω3, Ω; atol=1e-9)
        # stationary at the selfconsistent solution
        rng = MersenneTwister(11)
        for trial in 1:3
            perturbed = deepcopy(field)
            perturbed.Γ .+= 1e-4 * randn(rng, length(field.Γ))
            perturbed.Δ .+= 1e-4 * randn(rng, ComplexF64, length(field.Δ))
            (_, _, Ωp) = hfbgrandpotential(solver, perturbed)
            @test abs(Ωp - Ω) < 1e-6
        end
        h = 1e-4
        dΩdμ = (solution(μ + h, T)[3] - solution(μ - h, T)[3]) / (2h)
        @test isapprox(dΩdμ, -N; atol=1e-7)
        dΩdT = (solution(μ, T + h)[3] - solution(μ, T - h)[3]) / (2h)
        @test isapprox(dΩdT, -S / n; atol=1e-7)
    end

    @testset "same orbital: Wick factors" begin
        (μA, μB, t0, t1, uA, uB, V0, V1) = (-3.0, -3.5, 0.6, 0.4, 0.35, 0.25, 0.3, 0.2)
        (J, W, δA, δB, δAB) = (0.15 + 0.1im, 0.1 - 0.05im, 0.2 + 0.1im, -0.1 + 0.15im, 0.1 - 0.2im)
        (n, T) = (6, 0.7)
        solver = HFBSolver(make_bosesameorbital(), [n], T)
        field = make_hfbfield(solver)
        (amp, _) = loop(solver, field, 5000; tolerance=1e-14)
        hint = make_hint(solver, amp)
        # ρ(i, j, R) = <b†_j(R) b_i(0)> = conj(ρ(j, i, -R)),  t(i, j, R) = <b_j(R) b_i(0)> = t(j, i, -R)
        ρ(i, j, R) = haskey(hint.ρ, (i, j, R)) ? hint.ρ[i, j, R] : conj(hint.ρ[j, i, -R])
        s(i, j, R) = haskey(hint.t, (i, j, R)) ? hint.t[i, j, R] : hint.t[j, i, -R]
        (nA, nB) = (real(ρ(:A, :A, [0])), real(ρ(:B, :B, [0])))
        c0 = ρ(:B, :A, [0])       # <b†_A(r) b_B(r)>
        c1 = ρ(:A, :B, [-1])      # <b†_B(r) b_A(r+1)>
        (sA, sB) = (s(:A, :A, [0]), s(:B, :B, [0]))
        s0 = s(:A, :B, [0])       # <b_B(r) b_A(r)>
        s1 = s(:B, :A, [1])       # <b_A(r+1) b_B(r)>
        # <a† b† c d> = <a† b†> <c d> + <a† c> <b† d> + <a† d> <b† c>
        expected = (-μA * nA - μB * nB - 2t0 * real(c0) - 2t1 * real(c1)
                    + uA * (2nA^2 + abs2(sA)) + uB * (2nB^2 + abs2(sB))
                    + V0 * (nA * nB + abs2(c0) + abs2(s0))
                    + V1 * (nA * nB + abs2(c1) + abs2(s1))
                    + 2 * real(J * (conj(sA) * sB + 2 * c0^2))
                    + 2 * real(W * (conj(sA) * s0 + 2 * nA * c0))
                    + 2 * real(δA * conj(sA)) + 2 * real(δB * conj(sB)) + 2 * real(δAB * conj(s0)))
        (E, S, Ω) = hfbgrandpotential(solver, field)
        @test isapprox(E / n, expected; atol=1e-9)
        (E2, _, _) = hfbfreeenergy(solver, field, next_hfbfield(solver, field))
        @test isapprox(E2 / n, expected; atol=1e-9)
        # every amplitude is at work
        @test all(x -> abs(x) > 1e-3, (nA, nB, c0, c1, sA, sB, s0, s1))
        @test all(x -> abs(imag(x)) > 1e-4, (c0, sA, sB, s0))
        # the mean fields, from the same contractions
        Γof(i, j) = only(Γ for ((_, a, b, r, _), Γ) in zip(solver.hfbcomputer.Γ_registry, field.Γ)
                         if (a, b) == (i, j) && r[1] >= 0)
        Δof(i, j) = only(Δ for ((_, a, b, r, _), Δ) in zip(solver.hfbcomputer.Δ_registry, field.Δ)
                         if (a, b) == (i, j) && r[1] >= 0)
        # coefficient of b†_A b_A
        @test isapprox(Γof(1, 1), 4uA * nA + (V0 + V1) * nB + 2 * real(2W * c0); atol=1e-9)
        # coefficient of b†_B b_B
        @test isapprox(Γof(2, 2), 4uB * nB + (V0 + V1) * nA; atol=1e-9)
        # coefficient of b†_A(r) b_B(r)
        @test isapprox(Γof(1, 2), V0 * conj(c0) + 4J * c0 + 2W * nA; atol=1e-9)
        # coefficients of b†_A b†_A, b†_B b†_B and b†_A(r) b†_B(r)
        @test isapprox(Δof(1, 1), uA * sA + J * sB + W * s0; atol=1e-9)
        @test isapprox(Δof(2, 2), uB * sB + conj(J) * sA; atol=1e-9)
        @test isapprox(Δof(1, 2), V0 * s0 + conj(W) * sA; atol=1e-9)
    end

    @testset "same orbital: simplify and IO" begin
        ham = make_bosesameorbital()
        addinteraction!(ham, InteractionDiagonal(0.05, 1, 1, [0], [0]; statistics=Bosonic()))
        addpairing!(ham, Pairing(0.05, 1, 1, [0], [0]; statistics=Bosonic()))
        addinteraction!(ham, InteractionOffdiagonal(0.05, 1, 1, 2, 2, [0], [0], [0], [0]; statistics=Bosonic()))
        simple = simplify(ham)
        @test simple.statistics == Bosonic()
        @test length(simple.interactions_diagonal) == 4
        @test length(simple.interactions_offdiagonal) == 2
        @test length(simple.pairings) == 3
        @test simple.interactions_diagonal[1].amplitude ≈ 0.4
        @test simple.interactions_offdiagonal[1].amplitude ≈ 0.2 + 0.1im
        @test simple.pairings[1].amplitude ≈ 0.25 + 0.1im
        @test (simple.pairings[1].i, simple.pairings[1].j, simple.pairings[1].Rj) == (1, 1, [0])

        ham = make_bosesameorbital()
        solver = HFBSolver(ham, [4], 0.7)
        field = make_hfbfield(solver)
        (amp, _) = loop(solver, field, 5000; tolerance=1e-14)
        for conv in (identity, viajson, viayaml)
            ham2 = objectify(conv(dictify(ham)))
            @test ham2.statistics == Bosonic()
            for name in (:interactions_diagonal, :interactions_offdiagonal, :pairings)
                (terms, terms2) = (getfield(ham, name), getfield(ham2, name))
                @test length(terms) == length(terms2)
                @test all(typeof(x) == typeof(y) && x ≂ y for (x, y) in zip(terms, terms2))
            end
            @test roundtrips(ham)
            @test roundtrips(solver.hfbhamiltonian)
            @test roundtrips(solver.hfbcomputer)
            @test objectify(conv(dictify(solver.hfbhamiltonian))).pairings[1].j == 1
            @test objectify(conv(dictify(solver.hfbcomputer))).pairings[1].j == 1
            solver2 = objectify(conv(dictify(solver)))
            field2 = objectify(conv(dictify(field)))
            next = next_hfbamplitude(solver2, field2)
            @test isapprox(next.ρ, amp.ρ; atol=1e-10) && isapprox(next.t, amp.t; atol=1e-10)
            @test hfbgrandpotential(solver2, field2)[3] ≈ hfbgrandpotential(solver, field)[3]
            # the same data read as fermionic is refused
            fermionic = conv(dictify(ham))
            fermionic["statistics"] = "Fermionic"
            @test_throws ArgumentError objectify(fermionic)
            # a term on its own carries no statistics, and is read as fermionic
            @test_throws ArgumentError objectify(conv(dictify(ham.interactions_diagonal[1])))
            @test_throws ArgumentError objectify(conv(dictify(ham.pairings[1])))
            @test objectify(conv(dictify(ham.interactions_diagonal[3]))) ≂ ham.interactions_diagonal[3]
        end
        dump2str(f, args...) = (io = IOBuffer(); f(io, args...); String(take!(io)))
        @test occursin("Statistics: Bosonic", dump2str(dumpall, solver))
    end

    @testset "no condensate" begin
        # chemical potential above the bottom of the band
        solver = HFBSolver(make_bosechain(-1.0, 1.0, 0.5, 0.0), [8], 0.1)
        field = make_hfbfield(solver)
        err = try
            loop(solver, field, 10)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("not positive definite at momentum", err.msg)
        @test occursin("condensate", err.msg)
        @test_throws ArgumentError next_hfbamplitude(solver, field)
        @test_throws ArgumentError next_hfbfield(solver, field)
        @test_throws ArgumentError hfbgrandpotential(solver, field)
        @test_throws ArgumentError HFB.hfbfreeenergy_naive(solver, field)
        # pairing too strong
        solver = HFBSolver(make_bosechain(-3.0, 1.0, 0.5, 0.8), [8], 0.1)
        @test_throws ArgumentError loop(solver, make_hfbfield(solver), 10)
        # zero mode
        solver = HFBSolver(make_bosechain(-2.0, 1.0, 0.5, 0.0), [8], 0.1)
        @test_throws ArgumentError loop(solver, make_hfbfield(solver), 10)
    end

    @testset "fermionic-only features" begin
        solver = HFBSolver(make_bosechain(-3.0, 1.0, 0.5, 0.3), [8], 0.1)
        field = make_hfbfield(solver)
        @test_throws ArgumentError linearizedpairingkernel(solver)
        @test_throws ArgumentError freeze(solver, field)
        @test_throws ArgumentError freeze(solver.hfbcomputer, field)
    end

    @testset "hint" begin
        (solver, field, amp) = chain_solution(-3.0, 1.0, 0.5, 0.2 - 0.25im, 8, 0.7)
        hint = make_hint(solver, amp)
        back = make_hfbamplitude(solver, hint)
        @test back.ρ == amp.ρ && back.t == amp.t
        # the same amplitudes labeled by the opposite displacement:
        # ρ(i, j, R) = conj(ρ(j, i, -R)) and, for bosons, t(i, j, R) = t(j, i, -R)
        flipped = HFB.HFBAmplitudeHint{Symbol}(
            typeof(hint.ρ)((j, i, -R) => conj(v) for ((i, j, R), v) in hint.ρ),
            typeof(hint.t)((j, i, -R) => v for ((i, j, R), v) in hint.t))
        back = make_hfbamplitude(solver, flipped)
        @test back.ρ ≈ amp.ρ && back.t ≈ amp.t
        @test abs(imag(only(amp.t))) > 1e-3
    end

    @testset "IO" begin
        (solver, field, amp) = chain_solution(-3.0, 1.0, 0.5, 0.2 - 0.25im, 8, 0.7)
        ham = solver.hamiltonian
        for conv in (identity, viajson, viayaml)
            d = conv(dictify(ham))
            @test d["statistics"] == "Bosonic"
            ham2 = objectify(d)
            @test ham2 isa FullHamiltonian{Symbol}
            @test ham2.statistics == Bosonic()
            @test roundtrips(ham)

            hfbham2 = objectify(conv(dictify(solver.hfbhamiltonian)))
            @test hfbham2.statistics == Bosonic()
            @test roundtrips(solver.hfbhamiltonian)

            computer2 = objectify(conv(dictify(solver.hfbcomputer)))
            @test computer2.statistics == Bosonic()
            @test computer2.fermi(-1.0) ≈ 1 + computer2.fermi(1.0)
            @test roundtrips(solver.hfbcomputer)

            solver2 = objectify(conv(dictify(solver)))
            @test solver2.hamiltonian.statistics == Bosonic()
            @test solver2.hfbcomputer.statistics == Bosonic()
            field2 = objectify(conv(dictify(field)))
            amp2 = objectify(conv(dictify(amp)))
            @test field2.Γ == field.Γ && field2.Δ == field.Δ
            @test amp2.ρ == amp.ρ && amp2.t == amp.t
            # the restored solver reproduces the solution
            next = next_hfbamplitude(solver2, field2)
            @test isapprox(next.ρ, amp.ρ; atol=1e-10) && isapprox(next.t, amp.t; atol=1e-10)
            @test hfbgrandpotential(solver2, field2)[3] ≈ hfbgrandpotential(solver, field)[3]

            # data written before the statistics was stored is fermionic
            for obj in (ham, solver.hfbhamiltonian, solver.hfbcomputer)
                old = conv(dictify(obj))
                delete!(old, "statistics")
                @test objectify(old).statistics == Fermionic()
            end
            bad = conv(dictify(ham))
            bad["statistics"] = "Anyonic"
            @test_throws ArgumentError objectify(bad)
        end
        fham = make_hubbard(0.3, 1.0, 1.5, 0.7)
        @test dictify(fham)["statistics"] == "Fermionic"
        @test objectify(dictify(fham)).statistics == Fermionic()

        dump2str(f, args...) = (io = IOBuffer(); f(io, args...); String(take!(io)))
        s = dump2str(dumpall, solver)
        @test occursin("Statistics: Bosonic", s)
        fsolver = HFBSolver(fham, [2, 2], 0.1)
        @test occursin("Statistics: Fermionic", dump2str(dumpall, fsolver))
    end
end
