#Ground states of the interacting gas on the cylinder (steps E7, E8, E10 and ablations of docs/06).
#
#  julia --project=notebooks notebooks/cylinder/runs.jl <series> [args...]
#
#Every state appends one JSON line to runs/cylinder/runs.jsonl with all its parameters, the
#observables of `wMixedBasisMPS.measure` and the references that need no MPS (Gross-Pitaevskii and
#Bogoliubov of the projected model, Mora-Castin, Lieb-Liniger at the 1D coupling of the cylinder).
#Energies are those of the certified MPO (residual ≤ 1e-12, checked at construction).
using wMixedBasisMPS
using MPSKit, TensorKit
using LinearAlgebra, Random
include(joinpath(@__DIR__, "..", "runlib.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "runs", "cylinder", "runs.jsonl")

#bond dimension of the cut between two slices: the one that the targets χ refer to
maxdim(ψ) = dim(left_virtualspace(ψ, 1))
symmetry_name(::Type{U1Irrep}) = "Ky"
symmetry_name(::Type{Trivial}) = "none"

#references for the gas, none of which uses an MPS
function references(gas)
    cyl = gas.cyl
    gp, bog = gross_pitaevskii(gas), bogoliubov(gas)
    c1d = coupling_1d(gas.c; cyl.r, cyl.M, cyl.Ly, gas.wavelet)
    ll = lieb_liniger(gas.μ, c1d)
    mc = isnan(gas.a) ? (; Ω = NaN, n = NaN) : mora_castin(gas.μ, gas.a)
    return (; Omega_gp = gp.Ω, n_gp = gp.n, Omega_bog = bog.Ω, n_bog = bog.n, c1d, Omega_ll = ll.ω / cyl.Ly,
            n_ll = ll.n / cyl.Ly, Omega_mc = mc.Ω, n_mc = mc.n)
end

function save(series, ψ, H, envs, gas, walltime; α = 0.0, tol, note = "")
    cyl, obs = gas.cyl, measure(ψ, H, envs, gas; α)
    ks = sort(collect(keys(obs.PK)))
    rec = merge((; series, model = "bose", mu = gas.μ, a = gas.a, Ly = cyl.Ly, M = cyl.M, r = cyl.r,
                 wavelet = gas.wavelet, recipe = gas.recipe, kappa = gas.κ, c = gas.c, d0 = cyl.d0, dk = cyl.dk,
                 symmetry = symmetry_name(sectortype(ψ)), alpha = α, chi = maximum(obs.χ), tol,
                 E = obs.E, Omega = obs.Ω, n = obs.n, n0 = obs.n0, a0 = obs.a0, xi = obs.ξ, S_slice = obs.S[end],
                 S_max = maximum(obs.S), K2 = obs.K2, walltime, note,
                 occ = obs.occ, S = obs.S, chis = obs.χ, PK_keys = ks, PK = [obs.PK[k] for k in ks],
                 g1 = g1(ψ, cyl, round(Int, 10 / lattice_spacing(cyl)); α),   #⟨a⁺ₙ aₙ₊ₛ⟩ of k = 0 up to 10 ξ
                 eta = cutoffs(cyl).η), references(gas))
    return record(OUT, rec)
end

"""
    optimise(series, gas; χs, ψ=nothing, symmetry=U1Irrep, α=0.0, tol=1e-5, V0=ky_space(4, 2, 1))

Ground state of `gas` at growing bond dimension, one record per entry of `χs`: from `ψ` (a random
state of virtual space `V0` by default), VUMPS, then towards each target rounds of "expand the
bonds by half, VUMPS again", and L-BFGS only once the target is reached. Returns the last state,
or with `keep_first` the state at the first target, to start another truncation from.
"""
function optimise(series, gas; χs, ψ = nothing, symmetry = U1Irrep, α = 0.0, tol = 1.0e-5,
                  V0 = symmetry === Trivial ? ℂ^8 : ky_space(4, 2, 1), note = "", keep_first = false)
    H = bose_cylinder(symmetry, gas; α)
    smallest = ψ
    isnothing(ψ) && (ψ = random_mps(gas.cyl, symmetry, V0))
    t = @elapsed ((ψ, envs) = groundstate(ψ, H; tol, finish = false))
    for χ in χs
        while maxdim(ψ) < χ
            step = min(χ - maxdim(ψ), max(4, maxdim(ψ) ÷ 2))
            t += @elapsed ((ψ, envs) = groundstate(ψ, H; expansions = 1, expand_by = step, tol, vumps_maxiter = 30, finish = false))
        end
        t += @elapsed ((ψ, envs) = groundstate(ψ, H; tol, vumps_maxiter = 30, maxiter = 600))
        save(series, ψ, H, envs, gas, t; α, tol, note)
        χ == first(χs) && (smallest = ψ)
    end
    return keep_first ? smallest : ψ
end

#cut the bonds of a state back to χ (wMPS.trunc_bonds, which works with any symmetry)
wMPS_trunc(ψ, χ) = maxdim(ψ) > χ ? wMixedBasisMPS.wMPS.trunc_bonds(ψ, χ) : ψ

cylinder(; Ly, M, r, d0 = 6, dk = 3) = Cylinder(; Ly, M, r, d0, dk)

const SERIES = Dict{String, Function}()

#E7: narrow cylinder, μ Ly² ≪ (2π)². With R1′ the grand potential per unit length does not depend
#on M and is that of Lieb-Liniger at c_1D; at the bare coupling of M = 1 it drifts with H_M.
#args: Ms...
SERIES["narrow"] = function (args)
    μ, a, Ly, r = 1.0, 0.0173, 1.5, 2
    for M in (isempty(args) ? (0, 1, 2) : parse.(Int, args))
        cyl = cylinder(; Ly, M, r, d0 = 6, dk = 3)
        optimise("narrow_R1p", BoseGas(cyl; μ, a); χs = (16, 24, 32), V0 = M == 0 ? ky_space(6) : ky_space(4, 2, 1))
    end
end
SERIES["narrow_fixed"] = function (args)
    μ, a, Ly, r = 1.0, 0.0173, 1.5, 2
    c = calibrate(a; r, M = 1, Ly)
    for M in (isempty(args) ? (0, 2) : parse.(Int, args))
        cyl = cylinder(; Ly, M, r, d0 = 6, dk = 3)
        optimise("narrow_fixed", BoseGas(cyl; μ, c); χs = (16, 24, 32), V0 = M == 0 ? ky_space(6) : ky_space(4, 2, 1))
    end
end

#A1: the three calibrations against the cutoffs, at Ly = 2ξ. args: recipe M r [M r ...]
SERIES["cutoffs"] = function (args)
    μ, a, Ly = 1.0, 0.0173, 2.0
    recipe = Symbol(args[1])
    cfixed = calibrate(a; r = 1, M = 1, Ly)   #the R1′ coupling of the coarsest truncation
    for (M, r) in Iterators.partition(parse.(Int, args[2:end]), 2)
        cyl = cylinder(; Ly, M, r, d0 = r == 1 ? 6 : 5, dk = 3)
        gas = recipe === :fixed ? BoseGas(cyl; μ, c = cfixed) : BoseGas(cyl; μ, a, recipe)
        optimise("cutoffs_$recipe", gas; χs = (16, 24, 32), V0 = M == 0 ? ky_space(6) : ky_space(4, 2, 1))
    end
end

#bond dimension at one truncation. args: Ly M r χ...
SERIES["chi"] = function (args)
    Ly, M, r = parse(Float64, args[1]), parse(Int, args[2]), parse(Int, args[3])
    χs = Tuple(parse.(Int, args[4:end]))
    gas = BoseGas(cylinder(; Ly, M, r, d0 = 6, dk = 3); μ = 1.0, a = 0.0173)
    optimise("chi", gas; χs)
end

#A7: without the K_y symmetry. args: Ly M r χ...
SERIES["dense"] = function (args)
    Ly, M, r = parse(Float64, args[1]), parse(Int, args[2]), parse(Int, args[3])
    gas = BoseGas(cylinder(; Ly, M, r, d0 = 6, dk = 3); μ = 1.0, a = 0.0173)
    optimise("dense", gas; χs = Tuple(parse.(Int, args[4:end])), symmetry = Trivial)
end

#A6: local dimensions. args: Ly M r χ d0 dk [d0 dk ...]
SERIES["fock"] = function (args)
    Ly, M, r, χ = parse(Float64, args[1]), parse(Int, args[2]), parse(Int, args[3]), parse(Int, args[4])
    for (d0, dk) in Iterators.partition(parse.(Int, args[5:end]), 2)
        gas = BoseGas(cylinder(; Ly, M, r, d0, dk); μ = 1.0, a = 0.0173)
        optimise("fock", gas; χs = (χ,))
    end
end

#E8/A5: weak coupling, where the k = 0 site holds many bosons: unshifted Fock basis against the
#basis shifted by α, recentred on ⟨a⟩. args: c d0 mode(fock|frozen|recentred) [χ...]
SERIES["shifted"] = function (args)
    c, d0, mode = parse(Float64, args[1]), parse(Int, args[2]), args[3]
    χs = length(args) > 3 ? Tuple(parse.(Int, args[4:end])) : (8, 16)
    gas = BoseGas(cylinder(; Ly = 2.0, M = 1, r = 1, d0, dk = 3); μ = 1.0, c)
    if mode == "fock"
        optimise("shifted_fock", gas; χs)
        return
    end
    α = gross_pitaevskii(gas).α
    ψ = optimise("shifted_$mode", gas; χs = χs[1:1], α, note = "round 0")
    mode == "frozen" && (optimise("shifted_frozen", gas; χs = χs[2:end], ψ, α); return)
    for round in 1:6   #α ← ⟨a⟩ = α + ⟨b⟩ until the fluctuation field has no mean
        a0 = condensate_amplitude(ψ, gas.cyl; α)
        abs(a0 - α) < 1.0e-4 && break
        α = a0
        ψ = optimise("shifted_recentred", gas; χs = χs[1:1], ψ, α, note = "round $round")
    end
    optimise("shifted_recentred", gas; χs = χs[2:end], ψ, α, note = "converged α")
end

#E9/A10: the path of docs/04 to a truncation (Ly, M, r): ground state at M = 0 and r - 1, refined
#in x, then one pair of transverse modes at a time, the coupling being recalibrated at every step.
#To compare with the direct optimisation of the series "cutoffs" or "chi". args: Ly M r χ
SERIES["climb"] = function (args)
    Ly, M, r, χ = parse(Float64, args[1]), parse(Int, args[2]), parse(Int, args[3]), parse(Int, args[4])
    μ, a = 1.0, 0.0173
    χ0 = max(8, χ ÷ 2)
    cyl = cylinder(; Ly, M = 0, r = r - 1, d0 = 6, dk = 3)
    gas = BoseGas(cyl; μ, a)
    ψ = optimise("climb", gas; χs = (χ0,), V0 = ky_space(6), note = "start")
    ψ, cyl = refine_x(ψ, gas; χ = χ0)
    gas = recalibrate(gas, cyl)
    ψ = optimise("climb", gas; χs = (χ0,), ψ, note = "refined in x")
    for m in 1:M
        ψ, cyl = grow_modes(ψ, cyl)
        gas = recalibrate(gas, cyl)
        #the new modes start in the vacuum with no K_y sector of their own, and the optimisation
        #cannot open them between slices: seed every bond with the new momenta
        ψ = seed_sectors(ψ, U1Space(q => 2 for q in (-m):m if q != 0))
        ψ = optimise("climb", gas; χs = (χ0 + (χ - χ0) * m ÷ M,), ψ, note = "grown to M = $m")
    end
end

#E10: production for one (Ly, r), a = 0.0173 ξ, R1′. The ground state at M = 0 is grown one pair
#of transverse modes at a time (grow_modes, recalibration, seed_sectors), and at every M the bond
#dimension goes through the same targets, for the extrapolation in 1/ξ_χ². Each M starts from the
#smallest state of the previous one, cut back to χ = 16; M ≥ 3 stops at χ = 32. args: Ly r Mmax χ...
SERIES["production"] = function (args)
    Ly, r, Mmax = parse(Float64, args[1]), parse(Int, args[2]), parse(Int, args[3])
    χs = Tuple(parse.(Int, args[4:end]))
    μ, a = 1.0, 0.0173
    #n Ly Δx bosons on a k = 0 site: 0.17 to 0.67 here
    cyl = cylinder(; Ly, M = 0, r, d0 = Ly * 2.0^-r > 1.5 ? 8 : 6, dk = 3)
    gas = BoseGas(cyl; μ, a)
    seed = optimise("production", gas; χs = (16,), V0 = ky_space(6))
    for m in 1:Mmax
        ψ, cyl = grow_modes(wMPS_trunc(seed, 16), cyl)
        gas = recalibrate(gas, cyl)
        ψ = seed_sectors(ψ, U1Space(q => 1 for q in (-m):m if q != 0))
        #desktop budget: one step in χ from 32 to 48 costs 8 minutes at M = 1 and grows with M
        seed = optimise("production", gas; χs = m >= 3 ? filter(<=(32), χs) : χs, ψ, keep_first = true)
    end
end

Random.seed!(1)
isempty(ARGS) && error("usage: runs.jl <series> [args...]; series: $(join(sort(collect(keys(SERIES))), ", "))")
println("=== series $(ARGS[1]) $(join(ARGS[2:end], " ")) ===")
flush(stdout)
SERIES[ARGS[1]](ARGS[2:end])
