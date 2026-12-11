using LinearAlgebra
using Random
using HartreeFockBogoliubov.Util
using HartreeFockBogoliubov.Topology

# Square-lattice Hubbard model with on-site U and nearest-neighbor V
function make_hubbard(μ::Real, t::Real, U::Real, V::Real)
    unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Symbol)
    addorbital!(unitcell, :UP, FractCoord([0, 0], [0.0, 0.0]))
    addorbital!(unitcell, :DN, FractCoord([0, 0], [0.0, 0.0]))
    ham = FullHamiltonian(unitcell)
    for sp in [:UP, :DN]
        addhopping!(ham, hoppingbycarte(unitcell, -μ, sp, [0.0, 0.0]))
        addhopping!(ham, hoppingbycarte(unitcell, -t, sp, sp, [0.0, 0.0], [1.0, 0.0]))
        addhopping!(ham, hoppingbycarte(unitcell, -t, sp, sp, [0.0, 0.0], [0.0, 1.0]))
    end
    iszero(U) || addinteraction!(ham, interactionbycarte(unitcell, U, :UP, :DN, [0.0, 0.0], [0.0, 0.0]))
    if !iszero(V)
        for sp1 in [:UP, :DN], sp2 in [:UP, :DN]
            addinteraction!(ham, interactionbycarte(unitcell, V, sp1, sp2, [0.0, 0.0], [1.0, 0.0]))
            addinteraction!(ham, interactionbycarte(unitcell, V, sp1, sp2, [0.0, 0.0], [0.0, 1.0]))
        end
    end
    return ham
end

function random_field(solver, rng)
    amp = make_hfbamplitude(solver)
    amp.ρ[:] = rand(rng, Float64, length(amp.ρ))
    amp.t[:] = rand(rng, ComplexF64, length(amp.t))
    return make_hfbfield(solver, amp)
end

@testset "HFB" begin
    @testset "attractive Hubbard" begin
        # Half filling: μ = U/2 cancels the Hartree shift, leaving BCS with
        # ξ(k) = -2t (cos kx + cos ky) and the gap equation 1 = |U|/N Σ 1/(2E)
        (t, U, n) = (1.0, -4.0, 8)
        ham = make_hubbard(U/2, t, U, 0.0)
        solver = HFBSolver(ham, [n, n], 0.0)
        rng = MersenneTwister(1)
        field = random_field(solver, rng)
        field_t = deepcopy(field)

        calls = Int[]
        (amp, out) = loop(solver, field, 300; callback=(i, run) -> push!(calls, i))
        @test out === field
        @test calls == 1:300
        @test isvalid(solver, field)
        @test isvalid(solver, amp)

        (amp_t, _) = loop_threaded(solver, field_t, 300)
        @test field_t.Γ ≈ field.Γ
        @test field_t.Δ ≈ field.Δ
        @test amp_t.ρ ≈ amp.ρ
        @test amp_t.t ≈ amp.t

        # fixed point
        next = next_hfbfield(solver, field)
        @test isapprox(next.Γ, field.Γ; atol=1e-8)
        @test isapprox(next.Δ, field.Δ; atol=1e-8)

        Hk = make_hamiltonian(solver, field)
        gap = minimum(minimum(abs, eigvals(Hermitian(Hk(k)))) for k in solver.momentumgrid)
        @test gap > 0.1
        ξ(k) = -2t * (cos(k[1]) + cos(k[2]))
        rhs = abs(U) / n^2 * sum(1 / (2 * sqrt(ξ(k)^2 + gap^2)) for k in solver.momentumgrid)
        @test isapprox(rhs, 1; atol=1e-6)
        for k in solver.momentumgrid
            E = sqrt(ξ(k)^2 + gap^2)
            @test isapprox(eigvals(Hermitian(Hk(k))), [-E, -E, E, E]; atol=1e-6)
        end

        # at the fixed point the variational grand potential is the free energy
        (E1, S1, Ω1) = hfbgrandpotential(solver, field)
        (E2, S2, Ω2) = hfbfreeenergy(solver, field, next)
        @test (E1, S1, Ω1) == (E2, S2, Ω2)
        (E3, S3, Ω3) = HFB.hfbfreeenergy_naive(solver, field)
        @test isapprox(Ω1, Ω3; atol=1e-6)
        # and it is below that of the normal state (zero field)
        (E0, S0, Ω0) = hfbgrandpotential(solver, make_hfbfield(solver))
        @test Ω1 < Ω0
    end

    @testset "freeze" begin
        ham = make_hubbard(0.3, 1.0, 1.5, 0.7)
        uc = ham.unitcell
        addpairing!(ham, pairingbycarte(uc, 0.2 + 0.1im, :UP, :DN, [0.0, 0.0], [0.0, 0.0]))
        addpairing!(ham, pairingbycarte(uc, -0.15im, :UP, :UP, [0.0, 0.0], [1.0, 0.0]))
        addpairing!(ham, pairingbycarte(uc, 0.05, :DN, :UP, [0.0, 0.0], [0.0, 1.0]))
        solver = HFBSolver(ham, [3, 3], 0.1)
        rng = MersenneTwister(2)
        field = random_field(solver, rng)
        @test any(!iszero, field.Γ) && any(!iszero, field.Δ)

        (nambuuc, hd, ho) = freeze(solver, field)
        @test numorbitals(nambuuc) == 4
        @test getorbitalname(nambuuc, 1) == (:UP, "Particle")
        @test getorbitalname(nambuuc, 2) == (:UP, "Hole")
        gen = Generator.hopping_inplace(nambuuc, hd, ho)
        Hk = make_hamiltonian(solver, field)
        for _ in 1:5
            k = 2π * (rand(rng, 2) .- 0.5)
            out = zeros(ComplexF64, 4, 4)
            gen(k, out)
            @test out ≈ Hk(k)
        end

        # without the fixed pairings and with zero field: two decoupled copies
        solver0 = HFBSolver(make_hubbard(0.3, 1.0, 1.5, 0.7), [3, 3], 0.1)
        (nambuuc0, hd0, ho0) = freeze(solver0.hfbcomputer, make_hfbfield(solver0))
        gen0 = Generator.hopping_inplace(nambuuc0, hd0, ho0)
        out = zeros(ComplexF64, 4, 4)
        gen0([0.3, -0.4], out)
        ε = -2 * (cos(0.3) + cos(0.4)) - 0.3
        @test out ≈ Diagonal([ε, -ε, ε, -ε])
    end

    @testset "simplify" begin
        uc = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Symbol)
        addorbital!(uc, :A, FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(uc, :B, FractCoord([0, 0], [0.5, 0.5]))
        ham = FullHamiltonian(uc)
        # the same terms, written in different cells
        push!(ham.hoppings_diagonal, HoppingDiagonal(0.3, 1, [0, 0]))
        push!(ham.hoppings_diagonal, HoppingDiagonal(0.2, 1, [2, -1]))
        push!(ham.hoppings_diagonal, HoppingDiagonal(0.5, 2, [0, 0]))
        push!(ham.hoppings_diagonal, HoppingDiagonal(-0.5, 2, [1, 1]))    # cancels
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(1.0 + 0.5im, 1, 2, [0, 0], [1, 0]))
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(0.25 + 0.0im, 1, 2, [3, 3], [4, 3]))
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(0.25 - 0.0im, 2, 1, [1, 2], [0, 2]))  # h.c. form
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(0.7, 1, 2, [0, 0], [0, 0]))
        push!(ham.interactions_diagonal, InteractionDiagonal(1.0, 1, 2, [0, 0], [0, 0]))
        push!(ham.interactions_diagonal, InteractionDiagonal(2.0, 2, 1, [5, 5], [5, 5]))
        push!(ham.interactions_diagonal, InteractionDiagonal(0.5, 1, 1, [0, 0], [1, 0]))
        push!(ham.interactions_offdiagonal, InteractionOffdiagonal(0.3im, 1, 2, 1, 2, [0, 0], [0, 0], [1, 0], [1, 0]))
        push!(ham.interactions_offdiagonal, InteractionOffdiagonal(0.2im, 1, 2, 1, 2, [2, 2], [2, 2], [3, 2], [3, 2]))
        push!(ham.pairings, Pairing(0.4, 1, 2, [0, 0], [0, 1]))
        push!(ham.pairings, Pairing(0.1, 1, 2, [1, 1], [1, 2]))
        push!(ham.pairings, Pairing(0.1, 2, 1, [1, 2], [1, 1]))    # opposite sign

        s = simplify(ham)
        @test s.unitcell === ham.unitcell
        @test length(ham.hoppings_diagonal) == 4    # input untouched
        @test length(s.hoppings_diagonal) == 1
        @test s.hoppings_diagonal[1].i == 1 && s.hoppings_diagonal[1].amplitude ≈ 0.5
        @test s.hoppings_diagonal[1].Ri == [0, 0]
        @test length(s.hoppings_offdiagonal) == 2
        @test sort([h.amplitude for h in s.hoppings_offdiagonal]; by=real) ≈ [0.7, 1.5 + 0.5im]
        @test all(h -> h.Ri == [0, 0], s.hoppings_offdiagonal)
        @test length(s.interactions_diagonal) == 2
        @test sort([v.amplitude for v in s.interactions_diagonal]) ≈ [0.5, 3.0]
        @test length(s.interactions_offdiagonal) == 1
        @test s.interactions_offdiagonal[1].amplitude ≈ 0.5im
        @test length(s.pairings) == 1
        @test s.pairings[1].amplitude ≈ 0.4
        @test s.pairings[1].Rj - s.pairings[1].Ri == [0, 1]

        # same band structure
        (g1, g2) = (Generator.hopping_inplace(ham), Generator.hopping_inplace(s))
        for k in ([0.0, 0.0], [0.3, -1.2], [2.0, 0.7])
            (o1, o2) = (zeros(ComplexF64, 2, 2), zeros(ComplexF64, 2, 2))
            g1(k, o1); g2(k, o2)
            @test o1 ≈ o2
        end
        # idempotent, and nothing left of terms that cancel
        s2 = simplify(s)
        @test length(s2.hoppings_offdiagonal) == 2 && length(s2.pairings) == 1
        z = FullHamiltonian(uc)
        push!(z.hoppings_offdiagonal, HoppingOffdiagonal(1.0, 1, 2, [0, 0], [0, 0]))
        push!(z.hoppings_offdiagonal, HoppingOffdiagonal(-1.0, 1, 2, [1, 0], [1, 0]))
        @test isempty(simplify(z).hoppings_offdiagonal)
        @test length(simplify(z; tol=-1).hoppings_offdiagonal) == 1
    end

    @testset "squarify and chern number" begin
        uc = makeunitcell([1.0 0.5; 0.0 0.8]; OrbitalType=Symbol)
        addorbital!(uc, :A, FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(uc, :B, FractCoord([0, 0], [0.5, 0.25]))
        sq = squarify(uc)
        @test sq.latticevectors == [1.0 0.0; 0.0 1.0]
        @test numorbitals(sq) == 2
        @test all(fc -> all(iszero, fc.whole) && all(iszero, fc.fraction), [getorbitalcoord(sq, i) for i in 1:2])

        ham = FullHamiltonian(uc)
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(1.0, 1, 2, [0, 0], [1, 0]))
        push!(ham.pairings, Pairing(0.4, 1, 2, [0, 0], [0, 1]))
        sqham = squarify(ham)
        @test sqham isa FullHamiltonian{Symbol}
        @test sqham.unitcell.latticevectors == [1.0 0.0; 0.0 1.0]
        @test length(sqham.hoppings_offdiagonal) == 1 && length(sqham.pairings) == 1
        sqhfb = squarify(HFBHamiltonian(ham))
        @test sqhfb isa HFBHamiltonian{Symbol}
        @test length(sqhfb.pairings) == 1

        # Qi-Wu-Zhang model: sin kx σx + sin ky σy + (m + cos kx + cos ky) σz
        function qwz(m)
            c = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Symbol)
            addorbital!(c, :A, FractCoord([0, 0], [0.0, 0.0]))
            addorbital!(c, :B, FractCoord([0, 0], [0.0, 0.0]))
            hops = Hopping[
                HoppingDiagonal(m, 1, [0, 0]),
                HoppingDiagonal(-m, 2, [0, 0]),
                HoppingOffdiagonal(0.5, 1, 1, [0, 0], [1, 0]),
                HoppingOffdiagonal(0.5, 1, 1, [0, 0], [0, 1]),
                HoppingOffdiagonal(-0.5, 2, 2, [0, 0], [1, 0]),
                HoppingOffdiagonal(-0.5, 2, 2, [0, 0], [0, 1]),
                HoppingOffdiagonal(-0.5im, 1, 2, [0, 0], [1, 0]),
                HoppingOffdiagonal(0.5im, 1, 2, [0, 0], [-1, 0]),
                HoppingOffdiagonal(-0.5, 1, 2, [0, 0], [0, 1]),
                HoppingOffdiagonal(0.5, 1, 2, [0, 0], [0, -1]),
            ]
            return (c, hops)
        end
        (c, hops) = qwz(1.0)
        gen = Generator.hopping_inplace(c, hops)
        out = zeros(ComplexF64, 2, 2)
        (kx, ky) = (0.3, -0.8)
        gen([kx, ky], out)
        @test out ≈ sin(kx) * [0 1; 1 0] + sin(ky) * [0 -im; im 0] + (1 + cos(kx) + cos(ky)) * [1 0; 0 -1]
        ch = chernnumber(c, hops, 12, 12, [1])
        @test isapprox(abs(ch), 1; atol=1e-8)
        @test isapprox(chernnumber(c, hops, 12, 12, [2]), -ch; atol=1e-8)
        @test isapprox(chernnumber(c, hops, 12, 12, [1, 2]), 0; atol=1e-8)
        (c3, hops3) = qwz(3.0)
        @test isapprox(chernnumber(c3, hops3, 12, 12, [1]), 0; atol=1e-8)
    end

    @testset "loop tolerance" begin
        (t, U, n) = (1.0, -4.0, 6)
        solver = HFBSolver(make_hubbard(U/2, t, U, 0.0), [n, n], 0.0)
        # a fixed starting point: the streams of the random number generators
        # depend on the version of Julia, and some starting points end up in a
        # cycle of period two instead of a fixed point
        startamp = make_hfbamplitude(solver)
        @test length(startamp.ρ) == 3
        @test length(startamp.t) == 1
        startamp.ρ[:] = [0.6, 0.3, 0.1 + 0.05im]
        startamp.t[:] = [0.2 + 0.1im]
        start = make_hfbfield(solver, startamp)

        for looper in [loop, loop_threaded]
            # tolerance = 0 (default): all the iterations, and the change of every one is reported
            field0 = deepcopy(start)
            history0 = Tuple{Int, Int, Float64}[]
            looper(solver, field0, 40; callback=(i, run, change) -> push!(history0, (i, run, change)))
            @test [i for (i, run, change) in history0] == 1:40
            @test all(run == 40 for (i, run, change) in history0)
            @test all(change >= 0 for (i, run, change) in history0)

            # the reported change is the largest absolute change of the field
            field1 = deepcopy(start)
            previous = deepcopy(field1)
            changes = Float64[]
            looper(solver, field1, 1; callback=(i, run, change) -> push!(changes, change))
            @test changes ≈ [max(maximum(abs, field1.Γ - previous.Γ), maximum(abs, field1.Δ - previous.Δ))]

            # tolerance > 0: stops at the first iteration whose change is small enough
            tolerance = 1E-6
            field = deepcopy(start)
            history = Tuple{Int, Float64}[]
            (amp, out) = looper(solver, field, 1000; tolerance=tolerance,
                                callback=(i, run, change) -> push!(history, (i, change)))
            @test out === field
            nstep = length(history)
            @test 1 < nstep < 1000
            @test [i for (i, change) in history] == 1:nstep
            @test history[end][2] <= tolerance
            @test all(change > tolerance for (i, change) in history[1:end-1])
            @test [change for (i, change) in history[1:min(nstep, 40)]] ≈ [change for (i, run, change) in history0[1:min(nstep, 40)]]
            next = next_hfbfield(solver, field)
            @test isapprox(next.Γ, field.Γ; atol=10 * tolerance)
            @test isapprox(next.Δ, field.Δ; atol=10 * tolerance)

            # two-argument callbacks keep working, and see the early stop
            field2 = deepcopy(start)
            calls = Int[]
            looper(solver, field2, 1000; tolerance=tolerance, callback=(i, run) -> push!(calls, i))
            @test calls == 1:nstep
            @test field2.Δ ≈ field.Δ

            @test_throws ArgumentError looper(solver, deepcopy(start), 10; tolerance=-1E-6)
        end
    end

    @testset "amplitude constructors and hint" begin
        solver = HFBSolver(make_hubbard(0.3, 1.0, -4.0, -1.5), [4, 4], 0.1)
        computer = solver.hfbcomputer
        @test length(computer.ρ_registry) > 2
        @test length(computer.t_registry) > 1

        # elementwise constructor: called with (idx, i, j, r) of the registries
        amp = make_hfbamplitude(computer,
                                (idx, i, j, r) -> (idx + 0.5im) * (i + j) + sum(r),
                                (idx, i, j, r) -> (idx - 0.25im) * (i - j) + sum(r))
        @test length(amp.ρ) == length(computer.ρ_registry)
        @test length(amp.t) == length(computer.t_registry)
        for (idx, (isdiag, i, j, r)) in enumerate(computer.ρ_registry)
            v = (idx + 0.5im) * (i + j) + sum(r)
            @test amp.ρ[idx] == (isdiag ? real(v) : v)
        end
        for (idx, (isdiag, i, j, r)) in enumerate(computer.t_registry)
            @test amp.t[idx] == (idx - 0.25im) * (i - j) + sum(r)
        end
        @test isvalid(solver, amp)

        # hint: labeled by orbital names and lattice displacement, and back
        hint = make_hint(solver, amp)
        @test hint isa HFBAmplitudeHint{Symbol}
        @test length(hint.ρ) == length(amp.ρ)
        @test length(hint.t) == length(amp.t)
        @test collect(values(hint.ρ)) == amp.ρ
        @test collect(values(hint.t)) == amp.t
        @test hint.ρ[(:UP, :UP, [0, 0])] == amp.ρ[1]
        for ((iname, jname, R), (isdiag, i, j, r)) in zip(keys(hint.t), computer.t_registry)
            @test iname == getorbitalname(solver.hamiltonian.unitcell, i)
            @test jname == getorbitalname(solver.hamiltonian.unitcell, j)
            @test R == round.(Int, r)   # both orbitals at the origin of a unit square cell
        end
        amp2 = make_hfbamplitude(solver, hint)
        @test amp2.ρ == amp.ρ
        @test amp2.t == amp.t

        # hint with the two orbitals exchanged: ρ is Hermitian, t antisymmetric
        hintx = make_hint(solver, amp)
        empty!(hintx.ρ)
        empty!(hintx.t)
        for ((iname, jname, R), v) in hint.ρ
            hintx.ρ[(jname, iname, -R)] = conj(v)
        end
        for ((iname, jname, R), v) in hint.t
            hintx.t[(jname, iname, -R)] = -v
        end
        ampx = make_hfbamplitude(solver, hintx)
        @test ampx.ρ == amp.ρ
        @test ampx.t == amp.t

        # entries missing in the hint are zero
        key = first(keys(hint.t))
        delete!(hint.t, key)
        amp3 = make_hfbamplitude(solver, hint)
        @test amp3.t[1] == 0
        @test amp3.t[2:end] == amp.t[2:end]
    end

    # An off-diagonal interaction whose mean field is the coefficient of a
    # number operator: the density-assisted hopping
    #   W n_A(r) a†_B(r) a_B(r+1) + h.c.
    # with a complex amplitude W.
    @testset "interaction with a diagonal mean field" begin
        (μA, μB, t0, t1, V0, V1) = (0.3, -0.2, 0.6, 0.4, -0.8, 0.5)
        (W, δ) = (0.25 - 0.15im, 0.2 + 0.1im)
        unitcell = makeunitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
        addorbital!(unitcell, :A, FractCoord([0], [0.0]))
        addorbital!(unitcell, :B, FractCoord([0], [0.5]))
        ham = FullHamiltonian(unitcell)
        addhopping!(ham, HoppingDiagonal(-μA, 1, [0]))
        addhopping!(ham, HoppingDiagonal(-μB, 2, [0]))
        addhopping!(ham, HoppingOffdiagonal(-t0, 1, 2, [0], [0]))
        addhopping!(ham, HoppingOffdiagonal(-t1, 2, 1, [0], [1]))
        addinteraction!(ham, InteractionDiagonal(V0, 1, 2, [0], [0]))
        addinteraction!(ham, InteractionDiagonal(V1, 2, 1, [0], [1]))
        addinteraction!(ham, InteractionOffdiagonal(W, 1, 2, 1, 2, [0], [0], [0], [1]))
        addpairing!(ham, Pairing(δ, 1, 2, [0], [0]))
        (n, T) = (6, 0.7)
        solver = HFBSolver(ham, [n], T)
        field = make_hfbfield(solver)
        (amp, _) = loop(solver, field, 5000; tolerance=1e-14)
        hint = make_hint(solver, amp)
        # ρ(i, j, R) = <a†_j(R) a_i(0)> = conj(ρ(j, i, -R)),  t(i, j, R) = <a_j(R) a_i(0)> = -t(j, i, -R)
        ρ(i, j, R) = haskey(hint.ρ, (i, j, R)) ? hint.ρ[i, j, R] : conj(hint.ρ[j, i, -R])
        t(i, j, R) = haskey(hint.t, (i, j, R)) ? hint.t[i, j, R] : -hint.t[j, i, -R]
        (nA, nB) = (real(ρ(:A, :A, [0])), real(ρ(:B, :B, [0])))
        c0 = ρ(:B, :A, [0])       # <a†_A(r) a_B(r)>
        c1 = ρ(:A, :B, [-1])      # <a†_B(r) a_A(r+1)>
        cB = ρ(:B, :B, [-1])      # <a†_B(r) a_B(r+1)>
        cA = ρ(:B, :A, [-1])      # <a†_A(r) a_B(r+1)>
        s0 = t(:A, :B, [0])       # <a_B(r) a_A(r)>
        s1 = t(:B, :A, [1])       # <a_A(r+1) a_B(r)>
        sW = t(:A, :B, [1])       # <a_B(r+1) a_A(r)>
        # <a† b† c d> = <a† b†> <c d> - <a† c> <b† d> + <a† d> <b† c>
        expected = (-μA * nA - μB * nB - 2t0 * real(c0) - 2t1 * real(c1)
                    + V0 * (nA * nB - abs2(c0) + abs2(s0))
                    + V1 * (nA * nB - abs2(c1) + abs2(s1))
                    + 2 * real(W * (conj(s0) * sW - cA * conj(c0) + nA * cB))
                    + 2 * real(δ * conj(s0)))
        (E, _, _) = hfbgrandpotential(solver, field)
        @test isapprox(E / n, expected; atol=1e-9)
        @test all(x -> abs(x) > 1e-3, (nA, nB, c0, c1, cA, cB, s0, s1, sW))
        @test abs(imag(cB)) > 1e-3
        # coefficient of a†_A a_A
        ΓAA = only(Γ for ((_, a, b, r, _), Γ) in zip(solver.hfbcomputer.Γ_registry, field.Γ)
                   if (a, b) == (1, 1) && iszero(r))
        @test isapprox(ΓAA, (V0 + V1) * nB + 2 * real(W * cB); atol=1e-9)
    end
end
