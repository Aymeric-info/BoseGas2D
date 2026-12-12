#Two-body data for notebooks/coupling.ipynb (steps E2 and E6 of docs/06): no MPS here.
#
#  julia --project=notebooks notebooks/coupling/twobody.jl
#
#Writes runs/coupling/twobody.json: the constants and curves of the two-body calculator, the
#couplings of the three calibration recipes against the truncation, and the exact two-particle
#spectrum of long finite cylinders (the "two-particle toy model").
using wMixedBasisMPS
using LinearAlgebra
include(joinpath(@__DIR__, "..", "runlib.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "runs", "coupling", "twobody.json")
const a, μ = 0.0173, 1.0
safe(f) = try f() catch; NaN end

data = Dict{String, Any}()
data["beta"] = Dict("D6" => contact_beta(:D6), "D8" => contact_beta(:D8), "limit" => 1 / π^2)

#Lieb-Liniger: effective coupling of the wavelet model, and the bare coupling that simulates c = 8
data["lieb_liniger"] = Dict(
    "r" => collect(0:8),
    "c_eff_at_8" => [effective_coupling(8.0; r) for r in 0:8],
    "c0_for_8" => [lieb_liniger_coupling(8.0; r) for r in 0:8],
    "c0_closed_form" => [1 / (1 / 8 + contact_beta() * 2.0^-r) for r in 0:8],
    "c0_for_8_D8" => [lieb_liniger_coupling(8.0; r, wavelet = :D8) for r in 0:8])

#balanced plane: C_η(c)
cs = 10 .^ range(-2, 8; length = 81)
data["plane"] = Dict("c" => cs, "eta" => [0.5, 1.0, 2.0],
                     "C" => [[plane_constant(c; η) for c in cs] for η in (0.5, 1.0, 2.0)],
                     "C_pole" => [plane_constant(1.0e13; η) for η in (0.5, 1.0, 2.0)],
                     "C_square_lattice" => -log(exp(-wMixedBasisMPS.EULER_GAMMA + 2 * 0.915965594177219 / π) / π))

#the recipes against M (at r = 2) and against r (at M ≈ Ly/2ξ), with the 1D coupling they really give
recipes = (:R1, :first_order, :R1p)
function recipe_table(points)
    Dict("Ly" => [p[1] for p in points], "M" => [p[2] for p in points], "r" => [p[3] for p in points],
         "target_c1d" => [cylinder_coupling_1d(a, p[1]) for p in points],
         "Mmax" => [max_modes(p[1], a) for p in points],
         "c" => Dict(string(rec) => [safe(() -> calibrate(a; r = p[3], M = p[2], Ly = p[1], recipe = rec)) for p in points] for rec in recipes),
         "c_kappa_mu" => [safe(() -> calibrate(a; r = p[3], M = p[2], Ly = p[1], κ = sqrt(μ))) for p in points],
         "c1d" => Dict(string(rec) => [safe(() -> coupling_1d(calibrate(a; r = p[3], M = p[2], Ly = p[1], recipe = rec); r = p[3], M = p[2], Ly = p[1]))
                                         for p in points] for rec in recipes))
end
data["recipes_vs_M"] = Dict(string(Ly) => recipe_table([(Ly, M, 2) for M in 0:16]) for Ly in (2.0, 4.0, 8.0))
data["recipes_vs_r"] = Dict(string(Ly) => recipe_table([(Ly, round(Int, Ly / 2), r) for r in 0:8]) for Ly in (2.0, 4.0, 8.0))
#fixed bare coupling: the 1D coupling it gives drifts with both cutoffs
data["fixed_c"] = Dict("c" => 3.0, "Ly" => 4.0, "M" => collect(0:16), "r" => collect(0:8),
                       "c1d_vs_M" => [coupling_1d(3.0; r = 2, M, Ly = 4.0) for M in 0:16],
                       "c1d_vs_r" => [coupling_1d(3.0; r, M = 2, Ly = 4.0) for r in 0:8])

#two particles in a long finite cylinder (μ = 0), exact diagonalisation of the projected model
function two_particles(gas, nslices)
    terms = cylinder_terms(gas)
    r = gas.cyl.r
    E1 = ed_groundstate(terms, gas.cyl, nslices; N = 1)[1][1] / 2.0^r
    E2 = ed_groundstate(terms, gas.cyl, nslices; N = 2)[1][1] / 2.0^r
    L = π / sqrt(E1)   #length of the box with hard walls that has the same one-body ground state
    bethe = lieb_liniger_box(L, cylinder_coupling_1d(a, gas.cyl.Ly)) - 2 * (π / L)^2
    println("two particles: Ly=$(gas.cyl.Ly) M=$(gas.cyl.M) r=$r recipe=$(gas.recipe) c=$(gas.c) shift=$(E2 - 2 * E1) bethe=$bethe")
    flush(stdout)
    return (; Ly = gas.cyl.Ly, M = gas.cyl.M, r, nslices, recipe = gas.recipe, wavelet = gas.wavelet, c = gas.c, E1, E2, shift = E2 - 2 * E1,
            L, bethe, c1d = coupling_1d(gas.c; r, M = gas.cyl.M, Ly = gas.cyl.Ly, gas.wavelet), c1d_target = cylinder_coupling_1d(a, gas.cyl.Ly))
end
Ly, length_box = 2.0, 20.0
cfixed = calibrate(a; r = 1, M = 0, Ly)
points = [(M, 1) for M in 0:3]
append!(points, [(1, 0), (1, 2), (0, 0), (0, 2), (0, 3)])
data["two_particles"] = [two_particles(recipe === :fixed ? BoseGas(Cylinder(; Ly, M, r, d0 = 3, dk = 3); μ = 0.0, c = cfixed) :
                                       BoseGas(Cylinder(; Ly, M, r, d0 = 3, dk = 3); μ = 0.0, a, recipe),
                                       round(Int, length_box * 2^r))
                         for (M, r) in points for recipe in (:R1p, :R1, :fixed)]
#A3 of docs/06: the same with D8 scaling functions, R1′
data["two_particles_D8"] = [two_particles(BoseGas(Cylinder(; Ly, M, r, d0 = 3, dk = 3); μ = 0.0, a, wavelet = :D8),
                                          round(Int, length_box * 2^r))
                            for (M, r) in ((0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1), (1, 2))]

mkpath(dirname(OUT))
write(OUT, json(data))
println("wrote $OUT")
