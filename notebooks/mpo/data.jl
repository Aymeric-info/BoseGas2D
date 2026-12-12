#Structure of the cylinder MPO for notebooks/mpo.ipynb (steps E3 to E5 of docs/06).
#
#  julia --project=notebooks notebooks/mpo/data.jl
#
#Writes runs/mpo/data.json: term counts, bond dimensions of the slice-graded automaton and minimal
#ranks, its certificate, the singular values that decide the ranks, and timings.
using wMixedBasisMPS
using MPSKit, TensorKit
using LinearAlgebra, Random
include(joinpath(@__DIR__, "..", "runlib.jl"))
const MB = wMixedBasisMPS
const OUT = joinpath(@__DIR__, "..", "..", "runs", "mpo", "data.json")

function structure(M; wavelet = :D6, r = 2, c = 3.0, Ly = 4.0, minimal = M <= 2)
    cyl = Cylinder(; Ly, M, r, d0 = 6, dk = 3)
    t_terms = @elapsed terms = cylinder_terms(cyl; μ = 1.0, c, wavelet)
    t_aut = @elapsed aut = slice_automaton(terms)
    t_res = @elapsed residual = automaton_residual(aut, terms)
    rec = (; wavelet, M, r, c, Ly, W = terms.W, strings = length(terms), contributions = terms.ncontributions,
           dims = bond_dimensions(aut), states = [length.(aut.charges[b]) for b in 1:aut.W],
           minimal = minimal ? minimal_ranks(terms) : Int[], kept = aut.kept, dropped = aut.dropped, span = aut.span,
           residual, t_terms, t_aut, t_res,
           #charges (ΔN, ΔK) of the states on the bond between two slices, all grades together
           charges_dN = [q[1] for g in aut.charges[end] for q in g], charges_dK = [q[2] for g in aut.charges[end] for q in g])
    println("structure: $wavelet M=$M dims=$(rec.dims) residual=$residual ($(round(t_aut; digits = 1)) s)")
    flush(stdout)
    return rec
end

#relative singular values of every class of prefixes (columns and rows scaled to unit norm)
function singular_values(M; wavelet = :D6)
    terms = cylinder_terms(Cylinder(; Ly = 4.0, M, r = 2, d0 = 4, dk = 3); μ = 1.0, c = 3.0, wavelet)
    classes, = MB.prefix_classes(terms)
    values = Float64[]
    for ℓ in eachindex(classes), cl in Base.values(classes[ℓ])
        H = MB.dense_matrix(cl)
        H ./= [norm(col) for col in eachcol(H)]'
        S = svdvals(H ./ [norm(row) for row in eachrow(H)])
        append!(values, S ./ S[1])
    end
    return values
end

#the prefactors do not move the ranks: smallest kept direction against r and c
function robustness()
    map([(r, c, Ly) for r in (0, 2, 4, 6, 8) for (c, Ly) in ((3.0, 4.0), (0.05, 16.0))]) do (r, c, Ly)
        terms = cylinder_terms(Cylinder(; Ly, M = 1, r, d0 = 4, dk = 3); μ = 1.0, c)
        aut = slice_automaton(terms)
        (; r, c, Ly, dims = bond_dimensions(aut), kept = aut.kept, dropped = aut.dropped, residual = automaton_residual(aut, terms),
         spread = maximum(abs, Base.values(terms.coeffs)) / minimum(abs, Base.values(terms.coeffs)))
    end
end

#cost of the MPO in MPSKit: environments and one energy evaluation of a random state
function timing(M, χ)
    cyl = Cylinder(; Ly = 4.0, M, r = 2, d0 = 6, dk = 3)
    gas = BoseGas(cyl; μ = 1.0, a = 0.0173)
    t_build = @elapsed H = bose_cylinder(gas)
    V = M == 0 ? ky_space(χ) : ky_space(χ ÷ 2, χ ÷ 5, χ ÷ 20)
    ψ = random_mps(cyl, U1Irrep, V)
    environments(ψ, H)
    t_env = @elapsed envs = environments(ψ, H)
    χeff = dim(left_virtualspace(ψ, 1))
    println("timing: M=$M χ=$χeff build $(round(t_build; digits = 1)) s, environments $(round(t_env; digits = 2)) s")
    flush(stdout)
    return (; M, chi = χeff, t_build, t_env)
end

Random.seed!(1)
data = Dict{String, Any}()
data["structure"] = [[structure(M) for M in 0:4]; [structure(M; wavelet = :D8, minimal = false) for M in 0:1]]
data["singular_values"] = Dict("D6_M0" => singular_values(0), "D6_M1" => singular_values(1), "D8_M0" => singular_values(0; wavelet = :D8))
data["robustness"] = robustness()
data["timing"] = [timing(M, χ) for M in 0:2 for χ in (20, 40)]
mkpath(dirname(OUT))
write(OUT, json(data))
println("wrote $OUT")
