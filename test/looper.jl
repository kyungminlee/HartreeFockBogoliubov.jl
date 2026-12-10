using JSON
using HartreeFockBogoliubov.HFBLooper

@testset "HFBLooper" begin
    (t, U, n) = (1.0, -4.0, 6)
    ham = make_hubbard(U/2, t, U, 0.0)
    solver = HFBSolver(ham, [n, n], 0.0)

    mktempdir() do outpath
        @test detectresult(outpath) == (0, nothing, nothing)
        @test_throws ArgumentError runloop(solver; outpath=outpath, nbunch=0)

        runloop(solver; outpath=outpath, nwarmup=50, nbunch=50, nbatch=20, tolerance=1e-10)
        @test isfile(joinpath(outpath, "result.json"))
        (batch, amplitude, field) = detectresult(outpath)
        @test batch >= 1
        @test amplitude isa HFBAmplitude
        @test field isa HFBField
        @test iscompatible(field, make_hfbfield(solver))

        # converged: the stored field is a fixed point with a nonzero gap
        (_, newfield) = loop(solver, deepcopy(field), 1)
        @test isapprox(newfield.Γ, field.Γ; atol=1e-7)
        @test isapprox(newfield.Δ, field.Δ; atol=1e-7)
        @test maximum(abs.(field.Δ)) > 0.1

        # restart from the stored result, with noise and a different looper
        runloop(solver; outpath=outpath, nbunch=50, nbatch=20, tolerance=1e-10, noise=1e-3, loop=loop_threaded)
        (batch2, _, field2) = detectresult(outpath)
        @test batch2 > batch
        @test isfile(joinpath(outpath, "previous_result.json"))
        @test isapprox(abs.(field2.Δ), abs.(field.Δ); atol=1e-6)

        # compressed results take precedence and are readable
        result = JSON.parsefile(joinpath(outpath, "result.json"))
        result["BatchRun"] = 1234
        open(joinpath(outpath, "result.json.xz"), "w") do file
            stream = HFBLooper.XzCompressorStream(file)
            JSON.print(stream, result)
            close(stream)
        end
        (batch3, _, field3) = detectresult(outpath)
        @test batch3 == 1234
        @test field3.Δ ≈ field2.Δ
    end
end
