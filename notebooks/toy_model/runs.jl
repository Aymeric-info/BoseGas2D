#MPS runs of the quadratic toy model for notebooks/toy_model.ipynb.
#
#  julia --project=notebooks notebooks/toy_model/runs.jl [series ...]
#
#Every run appends one JSON line to runs/toy_model/runs.jsonl (what the notebook reads) and
#prints one `RUNLOG key=value ...` line (what goes to runs/ledger.jsonl, see /log-run). Without
#arguments all the series run (about half an hour); a series whose name is given replaces its
#previous lines in the file.
using wMixedBasisMPS
using MPSKit, TensorKit
using Printf, Random

const OUT = joinpath(@__DIR__, "..", "..", "runs", "toy_model", "runs.jsonl")

################# Output ###################
json(x::AbstractString) = "\"" * x * "\""
json(x::Integer) = string(x)
json(x::Real) = isfinite(x) ? @sprintf("%.16g", x) : "null"
json(x::AbstractVector) = "[" * join(json.(x), ",") * "]"
json(x::AbstractDict) = "{" * join(("\"$k\":" * json(v) for (k, v) in x), ",") * "}"
json(x::NamedTuple) = json(Dict(string(k) => v for (k, v) in pairs(x)))

sector_dims(V) = Dict(string(Int(c.charge)) => dim(V, c) for c in sectors(V))

#everything the notebook needs from one state
function measure(series, ψ, H, envs, cyl; μ, λ, symmetry, round, walltime)
    W = cellsize(cyl)
    E, Eexact = expectation_value(ψ, H, envs), quad_energy(cyl; μ, λ)
    fock = map(1:W) do i   #occupation distribution of every site of the cell
        P = physicalspace(ψ, i)
        [real(expectation_value(ψ, i => TensorMap([Float64(a == b == m) for a in 1:dim(P), b in 1:dim(P)], P ← P)))
         for m in 1:dim(P)]
    end
    schmidt = symmetry == "Ky" ?   #Schmidt values of the cut between two slices, per K_y sector
        Dict(string(Int(c.charge)) => collect(s) for (c, s) in pairs(entanglement_spectrum(ψ, W))) :
        Dict("all" => collect(only(values(entanglement_spectrum(ψ, W)))))
    rec = (; series, mu = μ, lambda = λ, Ly = cyl.Ly, M = cyl.M, r = cyl.r, d0 = cyl.d0, dk = cyl.dk,
           symmetry, round, walltime, E, E_exact = Eexact, err = E - Eexact,
           chi = [dim(left_virtualspace(ψ, i)) for i in 1:W],
           spaces = symmetry == "Ky" ? [sector_dims(left_virtualspace(ψ, i)) for i in 1:W] : Dict{String, Int}[],
           occ = occupations(ψ), occ_exact = [quad_occupation(cyl, k; μ, λ) for k in modes(cyl)],
           S = entropy(ψ), fock, schmidt)
    open(io -> println(io, json(rec)), OUT, "a")
    @printf("RUNLOG series=%s model=quad mu=%g lambda=%g Ly=%g M=%d r=%d wavelet=D6 d0=%d dk=%d symmetry=%s round=%d chi=%d E=%.12f E_exact=%.12f err=%.3e S_slice=%.6f S_max=%.6f walltime=%.1f\n",
            series, μ, λ, cyl.Ly, cyl.M, cyl.r, cyl.d0, cyl.dk, symmetry, round, maximum(rec.chi), E,
            Eexact, rec.err, rec.S[end], maximum(rec.S), walltime)
    flush(stdout)
    return rec
end

#ground state at growing bond dimension: one record per round of expansion
function grow(series, cyl; μ, λ, rounds, V0 = ky_space(4, 2, 1), expand_by = 6)
    H = quad_cylinder(U1Irrep, cyl; μ, λ)
    t = @elapsed ((ψ, envs) = groundstate(random_mps(cyl, U1Irrep, V0), H))
    measure(series, ψ, H, envs, cyl; μ, λ, symmetry = "Ky", round = 0, walltime = t)
    for n in 1:rounds
        t += @elapsed ((ψ, envs) = groundstate(ψ, H; expansions = 1, expand_by))
        measure(series, ψ, H, envs, cyl; μ, λ, symmetry = "Ky", round = n, walltime = t)
    end
    return ψ
end

################# Series ###################
const SERIES = Dict{String, Function}()

#Fock truncation at M = 0, at a bond dimension large enough not to matter. The bonds are grown by
#expansions: a random state much wider than the ground state needs (Schmidt values at round-off)
#makes VUMPS and L-BFGS crawl
SERIES["fock"] = function ()
    for (μ, λ) in ((2.0, 0.5), (1.0, 0.4)), d0 in 3:12
        cyl = Cylinder(; Ly = 4.0, M = 0, r = 1, d0)
        H = quad_cylinder(U1Irrep, cyl; μ, λ)
        t = @elapsed ((ψ, envs) = groundstate(random_mps(cyl, U1Irrep, ky_space(3)), H; expansions = 4, expand_by = 2))
        measure("fock", ψ, H, envs, cyl; μ, λ, symmetry = "Ky", round = 4, walltime = t)
    end
end

#bond dimension at M = 0, with enough Fock states not to matter
SERIES["chi0"] = () -> grow("chi0", Cylinder(; Ly = 4.0, M = 0, r = 1, d0 = 12); μ = 2.0, λ = 0.5, rounds = 11,
                            V0 = ky_space(1), expand_by = 1)

#bond dimension and K_y sectors at M = 1
SERIES["chi1"] = () -> grow("chi1", Cylinder(; Ly = 4.0, M = 1, r = 1, d0 = 9, dk = 5); μ = 2.0, λ = 0.5, rounds = 9)

#the same hand-made space on every bond, instead of the expansions
SERIES["handmade"] = function ()
    μ, λ = 2.0, 0.5
    cyl = Cylinder(; Ly = 4.0, M = 1, r = 1, d0 = 9, dk = 5)
    H = quad_cylinder(U1Irrep, cyl; μ, λ)
    for V in (ky_space(6, 3, 1), ky_space(9, 5, 2), ky_space(12, 8, 4, 1))
        t = @elapsed ((ψ, envs) = groundstate(random_mps(cyl, U1Irrep, V), H))
        measure("handmade", ψ, H, envs, cyl; μ, λ, symmetry = "Ky", round = 0, walltime = t)
    end
end

#resolution r at M = 1: the MPS follows the exact dependence on Δx
SERIES["r"] = function ()
    for (r, d0) in ((0, 11), (2, 8))
        grow("r", Cylinder(; Ly = 4.0, M = 1, r, d0, dk = 5); μ = 2.0, λ = 0.5, rounds = 6)
    end
end

#two pairs of transverse modes
SERIES["M2"] = () -> grow("M2", Cylinder(; Ly = 4.0, M = 2, r = 1, d0 = 8, dk = 4); μ = 2.0, λ = 0.5, rounds = 9, expand_by = 8)

#a wider cylinder at the same M
SERIES["Ly8"] = () -> grow("Ly8", Cylinder(; Ly = 8.0, M = 1, r = 1, d0 = 9, dk = 5); μ = 2.0, λ = 0.5, rounds = 9)

#without the K_y symmetry, at the bond dimension the symmetric run reaches after 4 rounds
SERIES["dense"] = function ()
    μ, λ = 2.0, 0.5
    cyl = Cylinder(; Ly = 4.0, M = 1, r = 1, d0 = 9, dk = 5)
    H = quad_cylinder(Trivial, cyl; μ, λ)
    for χ in (16, 34)
        t = @elapsed ((ψ, envs) = groundstate(random_mps(cyl, Trivial, ℂ^χ), H))
        measure("dense", ψ, H, envs, cyl; μ, λ, symmetry = "none", round = 0, walltime = t)
    end
end

################# Main ###################
Random.seed!(1)
names = isempty(ARGS) ? ["fock", "chi0", "chi1", "handmade", "r", "M2", "Ly8", "dense"] : ARGS
mkpath(dirname(OUT))
if isfile(OUT)   #a series that runs again replaces its previous lines
    kept = filter(l -> !any(n -> occursin("\"series\":\"$n\"", l), names), readlines(OUT))
    write(OUT, isempty(kept) ? "" : join(kept, "\n") * "\n")
end
for name in names
    println("=== series $name ===")
    flush(stdout)
    SERIES[name]()
end
