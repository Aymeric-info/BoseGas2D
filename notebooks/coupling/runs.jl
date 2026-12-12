#Step E1 of docs/06: 1D bench of the renormalised coupling, with wMPS only.
#
#  julia --project=notebooks notebooks/coupling/runs.jl [series [r ...]]
#
#The wavelet Lieb-Liniger model at bare coupling c simulates the continuum model at
#c_eff(r) = c + β c² 2⁻ʳ + … (docs/02, Result 2). Series "fixed" optimises at c = 8 for r = 2..5;
#series "renormalised" at the bare c₀(r) whose effective coupling is 8 (wMixedBasisMPS two-body
#calculator). Both are compared with the Bethe ansatz at c = 8. Every (r, χ) appends a line to
#runs/coupling/runs.jsonl.
using wMixedBasisMPS, wMPS
using MPSKit, TensorKit
using LinearAlgebra, Random
include(joinpath(@__DIR__, "..", "runlib.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "runs", "coupling", "runs.jsonl")
const μ, CTARGET = 1.0, 8.0
const BETHE = lieb_liniger(μ, CTARGET; nodes = 800)

#ground states of the wavelet Lieb-Liniger model at growing bond dimension, one record per χ.
#The model is gapless: the gradient norm `tol` = 1e-5 leaves an energy error far below the
#entanglement error, while 1e-7 costs ten times more L-BFGS iterations.
#Energies are evaluated with the MPO built term by term (`wMPS.exact_model`, docs/00)
function bench(series, r, c; cutoff, χs = (16, 32, 64), tol = 1.0e-5)
    H = LL_D6_minimal(Float64; μ, c, r, cutoff)
    Hexact = exact_model(LL_D6_minimal)(Float64; μ, c, r, cutoff)
    ψ = InfiniteMPS(randn, Float64, [ℂ^(cutoff + 1)], [ℂ^8])
    t = @elapsed ((ψ, envs) = groundstate(ψ, H; tol, vumps_maxiter = 200, maxiter = 2000))
    for χ in χs
        while dim(left_virtualspace(ψ, 1)) < χ
            step = min(χ - dim(left_virtualspace(ψ, 1)), max(4, dim(left_virtualspace(ψ, 1)) ÷ 2))
            t += @elapsed ((ψ, envs) = groundstate(ψ, H; expansions = 1, expand_by = step, tol, vumps_maxiter = 30, maxiter = 2000))
        end
        E = real(expectation_value(ψ, Hexact))
        n = only(occupations(ψ)) * 2.0^r
        ξ = correlation_length(ψ) / 2.0^r
        record(OUT, (; series, model = "LL_D6", mu = μ, c, c_target = CTARGET, c_eff = effective_coupling(c; r), r,
                     cutoff, chi = dim(left_virtualspace(ψ, 1)), E, E_opt = real(expectation_value(ψ, H, envs)),
                     E_bethe = BETHE.ω, err_rel = E / BETHE.ω - 1, n, n_bethe = BETHE.n, xi = ξ,
                     S = real(entropy(ψ, 1)), tol, walltime = t))
    end
    return ψ
end

cutoff_of(r) = r <= 3 ? 4 : 3
coupling_of(series, r) = series == "fixed" ? CTARGET : lieb_liniger_coupling(CTARGET; r)

Random.seed!(1)
series = isempty(ARGS) ? ["renormalised", "fixed", "fock"] : ARGS[1:1]
rs = length(ARGS) > 1 ? parse.(Int, ARGS[2:end]) : 2:5
for name in series, r in (name == "fock" ? (2,) : rs)
    println("=== series $name, r = $r ===")
    flush(stdout)
    reset_lines(OUT, field("series", name), field("r", r))
    if name == "fock"   #one more boson per site at the coarsest resolution, where the sites are the most occupied
        bench("fock", 2, coupling_of("renormalised", 2); cutoff = 5, χs = (16, 32))
    else
        bench(name, r, coupling_of(name, r); cutoff = cutoff_of(r))
    end
end
