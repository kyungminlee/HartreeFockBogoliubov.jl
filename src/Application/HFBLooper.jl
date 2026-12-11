module HFBLooper

export detectresult
export runloop

using Dates
using JSON
using DataStructures
using CodecXz

using ProgressMeter
using HartreeFockBogoliubov
import HartreeFockBogoliubov.Spec
import HartreeFockBogoliubov.Generator
import HartreeFockBogoliubov.HFB
using HartreeFockBogoliubov.HFB

"""
    detectresult(outpath)

Look for a result file (`result.json.xz`, and then `result.json`) written by
[`runloop`](@ref) in the directory `outpath`.

# Returns
`(batchrun, hfbamplitude, hfbfield)` of the stored result, or `(0, nothing, nothing)`
if no readable result file is found.
"""
function detectresult(outpath ::AbstractString)
    for resultfilename in ["result.json.xz", "result.json",]
        result = nothing
        resultfilepath = joinpath(outpath, resultfilename)
        try
            if isfile(resultfilepath)
                if endswith(resultfilepath, ".json.xz")
                    open(resultfilepath) do file
                        stream = XzDecompressorStream(file)
                        result = JSON.parse(stream)
                    end
                elseif endswith(resultfilepath, ".json")
                    open(resultfilepath) do file
                        result = JSON.parse(file)
                    end
                end
            end
        catch y
            result = nothing
        end
        if result != nothing
            ρ = [ float(x["re"]) + 1im * float(x["im"]) for x in result["rho"] ]
            t = [ float(x["re"]) + 1im * float(x["im"]) for x in result["t"] ]
            Γ = [ float(x["re"]) + 1im * float(x["im"]) for x in result["Gamma"] ]
            Δ = [ float(x["re"]) + 1im * float(x["im"]) for x in result["Delta"] ]
            return (result["BatchRun"], HFBAmplitude(ρ, t), HFBField(Γ, Δ))
        end
    end
    return (0, nothing, nothing)
end


"""
    runloop(solver; outpath="out", nwarmup=200, nbunch=100, nbatch=500, tolerance=sqrt(eps(Float64)), noise=0, verbose=false, update=simpleupdate, loop=HFB.loop)

Run the selfconsistency loop of `solver` in batches, and write the solution to
`result.json` in `outpath` after every batch
(the result of the previous batch is kept as `previous_result.json`).
If `outpath` already contains a compatible result (see [`detectresult`](@ref)),
the run continues from it; otherwise it starts from a random solution, which goes
through `nwarmup` iterations first.
The run ends when the largest change of the amplitudes `ρ` and `t` over a batch
is smaller than `tolerance`, or after `nbatch` batches.

# Arguments
* `solver ::HFBSolver`

# Optional Arguments
* `outpath ::AbstractString="out"`: directory for the result files. Created if missing.
* `nwarmup ::Integer=200`: number of warm-up iterations of a fresh run
* `nbunch ::Integer=100`: number of iterations in a batch
* `nbatch ::Integer=500`: maximum number of batches
* `tolerance ::Real=sqrt(eps(Float64))`: convergence criterion
* `noise ::Real=0`: amplitude of random noise added to a solution read from `outpath`
* `verbose ::Bool=false`: log the progress
* `update ::Function=simpleupdate`: update function passed to `loop`
* `loop ::Function=HFB.loop`: looper, e.g. `HFB.loop` or `HFB.loop_threaded`,
  called as `loop(solver, hfbfield, run; update=update, callback=callback)`

# Returns
`(hfbamplitude, hfbfield)` of the last batch, which is the solution written to
`result.json`.
"""
function runloop(solver ::HFBSolver;
                 outpath ::AbstractString="out",
                 nwarmup ::Integer=200,
                 nbunch  ::Integer=100,
                 nbatch  ::Integer=500,
                 tolerance ::Real=sqrt(eps(Float64)),
                 noise ::Real=0,
                 verbose ::Bool=false,
                 update ::Function=simpleupdate,
                 loop ::Function=HFB.loop)

    verbose && @info "Entering runloop"
    progressbar = verbose && haskey(ENV, "TERM") && (ENV["TERM"] != "dumb")

    if nwarmup < 0
        throw(ArgumentError("nwarmup must be non-negative"))
    elseif nbunch <= 0
        throw(ArgumentError("nbunch must be positive"))
    elseif nbatch <= 0
        throw(ArgumentError("nbatch must be positive"))
    end

    verbose && @info "Making path $(outpath)"
    mkpath(outpath)

    hamspec = solver.hamiltonian
    uc = hamspec.unitcell

    verbose && @info "Making solution"
    current_hfbfield = make_hfbfield(solver)
    current_hfbamplitude = make_hfbamplitude(solver)

    verbose && @info "Detecting result"
    batchrun_offset, last_hfbamplitude, last_hfbfield = detectresult(outpath)

    if last_hfbfield != nothing
        if iscompatible(current_hfbamplitude, last_hfbamplitude) && iscompatible(current_hfbfield, last_hfbfield)
            verbose && @info "Using previous solution."
            current_hfbfield = last_hfbfield
            current_hfbamplitude = last_hfbamplitude
            verbose && @info "Successfully read."

            if verbose
                !isempty(current_hfbamplitude.ρ) && @info("  |ρ| : $(minimum(abs.(current_hfbamplitude.ρ))) -- $(maximum(abs.(current_hfbamplitude.ρ)))")
                !isempty(current_hfbamplitude.t) && @info("  |t| : $(minimum(abs.(current_hfbamplitude.t))) -- $(maximum(abs.(current_hfbamplitude.t)))")
                !isempty(current_hfbfield.Γ) && @info("  |Γ| : $(minimum(abs.(current_hfbfield.Γ))) -- $(maximum(abs.(current_hfbfield.Γ)))")
                !isempty(current_hfbfield.Δ) && @info("  |Δ| : $(minimum(abs.(current_hfbfield.Δ))) -- $(maximum(abs.(current_hfbfield.Δ)))")
            end

            if abs(noise) > 0
                verbose && @info("Adding noise to the values")
                current_hfbfield.Γ[:] += noise * (2 .* rand(Float64, size(current_hfbfield.Γ)) .- 1)
                current_hfbfield.Δ[:] += noise * (2 .* rand(ComplexF64, size(current_hfbfield.Δ)) .- (1 + 1im))
            end
        else
            @warn "Previous solution has wrong size. Using new random solution."
            batchrun_offset = 0
            randomize!(solver, current_hfbamplitude)
            current_hfbfield = make_hfbfield(solver, current_hfbamplitude)
        end
    else
        verbose && @info "Result not found"
        batchrun_offset = 0
        randomize!(solver, current_hfbamplitude)
        current_hfbfield = make_hfbfield(solver, current_hfbamplitude)
        fill!(current_hfbfield.Γ, 0)
    end

    callback = if progressbar
        p = Progress(nbunch)
        (i, n) -> next!(p)
    else
        (i, n) -> nothing
    end

    if batchrun_offset == 0  # no warm-up when resuming a previous run
        verbose && @info "Warming up"
        (current_hfbamplitude, current_hfbfield) = loop(solver, current_hfbfield, nwarmup;
                                                        update=update, callback=callback)
    end

    for batchrun in 1:nbatch
        verbose && @info("BATCH $(batchrun + batchrun_offset)")

        starttime = now()

        previous_hfbamplitude = deepcopy(current_hfbamplitude)
        previous_hfbfield = deepcopy(current_hfbfield)

        (current_hfbamplitude, current_hfbfield) = loop(solver, current_hfbfield, nbunch;
                                                        update=update, callback=callback)
        endtime = now()
        verbose && @info("Duration: $(endtime - starttime)")

        maxdiff_ρ = isempty(current_hfbamplitude.ρ) ? 0.0 : maximum(abs.(current_hfbamplitude.ρ - previous_hfbamplitude.ρ))
        maxdiff_t = isempty(current_hfbamplitude.t) ? 0.0 : maximum(abs.(current_hfbamplitude.t - previous_hfbamplitude.t))
        maxdiff_Γ = isempty(current_hfbfield.Γ) ? 0.0 : maximum(abs.(current_hfbfield.Γ - previous_hfbfield.Γ))
        maxdiff_Δ = isempty(current_hfbfield.Δ) ? 0.0 : maximum(abs.(current_hfbfield.Δ - previous_hfbfield.Δ))
        maxdiff = max(maxdiff_ρ, maxdiff_t)

        (E, S, Ω) = hfbfreeenergy(solver, current_hfbfield; update=update)
        if verbose
            max_ρ = isempty(current_hfbamplitude.ρ) ? 0.0 : maximum(abs.(current_hfbamplitude.ρ))
            max_t = isempty(current_hfbamplitude.t) ? 0.0 : maximum(abs.(current_hfbamplitude.t))
            max_Γ = isempty(current_hfbfield.Γ) ? 0.0 : maximum(abs.(current_hfbfield.Γ))
            max_Δ = isempty(current_hfbfield.Δ) ? 0.0 : maximum(abs.(current_hfbfield.Δ))
            @info("Grand potential = $Ω")
            @info("max(|Δρ|) = $maxdiff_ρ")
            @info("max(|Δt|) = $maxdiff_t")
            @info("max(|ΔΓ|) = $maxdiff_Γ")
            @info("max(|ΔΔ|) = $maxdiff_Δ")
            @info("max(|ρ|) = $max_ρ")
            @info("max(|t|) = $max_t")
            @info("max(|Γ|) = $max_Γ")
            @info("max(|Δ|) = $max_Δ")
        end

        if isfile(joinpath(outpath, "result.json"))
            mv(joinpath(outpath, "result.json"),
               joinpath(outpath, "previous_result.json"),
               force=true)
        end
        open(joinpath(outpath, "result.json"), "w") do file
            outdict = OrderedDict([
                                   ("BatchRun",    batchrun_offset+batchrun),
                                   ("rho",         current_hfbamplitude.ρ),
                                   ("t",           current_hfbamplitude.t),
                                   ("Gamma",       current_hfbfield.Γ),
                                   ("Delta",       current_hfbfield.Δ),
                                   ("GrandPotential", Ω),
                                   ("MaxDiff_rho", maxdiff_ρ),
                                   ("MaxDiff_t",   maxdiff_t),
                                   ("StartTime",   Dates.format(starttime, "yyyy-mm-ddTHH:MM:SS.s")),
                                   ("EndTime",     Dates.format(endtime, "yyyy-mm-ddTHH:MM:SS.s")),
                                  ])
            JSON.print(file, outdict)
        end

        if maxdiff < tolerance
            break
        end

    end
    return (current_hfbamplitude, current_hfbfield)
end



end #module HFBLooper
