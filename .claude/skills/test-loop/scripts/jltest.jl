# Run a subset of a Julia package's test files, without Pkg.test's fresh-environment overhead.
#
#   julia --project=<pkg> .claude/skills/test-loop/scripts/jltest.jl <pkg> [pattern ...] [--list]
#
#   <pkg>      package root (wMPS, wMixedBasisMPS, ...), containing test/runtests.jl
#   pattern    substring of test file names (test_minimal, u1, ...); none = every test_*.jl
#   --list     print the test files and exit
#
# Everything in runtests.jl before its first top-level `@testset` (usings, shared helpers, seeds)
# is evaluated first, so the selected files see the same helpers as under Pkg.test. Files whose
# dependencies are not in the package environment (e.g. Aqua, a test-only extra) are skipped with a
# message unless named explicitly. Exit code is non-zero if anything fails or errors.
using Test, Printf

args = filter(a -> !startswith(a, "--"), ARGS)
isempty(args) && error("usage: jltest.jl <pkgdir> [pattern ...] [--list]")
pkgdir = abspath(args[1])
patterns = args[2:end]
testdir = joinpath(pkgdir, "test")
files = sort(filter(f -> startswith(f, "test_") && endswith(f, ".jl"), readdir(testdir)))

if "--list" in ARGS
    foreach(println, files)
    exit(0)
end

selected = isempty(patterns) ? files : filter(f -> any(p -> occursin(p, f), patterns), files)
isempty(selected) && error("no test file matches $(patterns); available: $(join(files, ", "))")

# test-only dependencies ([extras]) are not loadable from the package environment
function loadable(file)
    for m in eachmatch(r"^\s*using\s+([A-Za-z_][A-Za-z0-9_]*)"m, read(joinpath(testdir, file), String))
        name = m.captures[1]
        Base.identify_package(name) === nothing && return (false, name)
    end
    return (true, "")
end

runtests = read(joinpath(testdir, "runtests.jl"), String)
cut = findfirst(r"^@testset"m, runtests)
preamble = cut === nothing ? "" : runtests[1:prevind(runtests, first(cut))]

t0 = time()
cd(testdir)
include_string(Main, preamble, joinpath(testdir, "runtests.jl"))
@printf("preamble loaded in %.1f s\n", time() - t0)

timings = Pair{String, Float64}[]
ts = @testset "$(basename(pkgdir)) subset" begin
    for f in selected
        ok, missingdep = loadable(f)
        if !ok && isempty(patterns)
            println("skip $f (needs $missingdep, a test-only dependency; use Pkg.test for it)")
            continue
        end
        t = time()
        @testset "$f" begin
            include(joinpath(testdir, f))
        end
        push!(timings, f => time() - t)
    end
end
println()
for (f, t) in timings
    @printf("  %-28s %7.1f s\n", f, t)
end
@printf("total %.1f s\n", time() - t0)
