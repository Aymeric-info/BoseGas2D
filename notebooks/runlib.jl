#Shared by the run scripts of notebooks/<study>/: one JSON line per run in runs/<study>/runs.jsonl
#(what the notebooks read) and one `RUNLOG key=value ...` line on stdout (what /log-run takes).
using Printf, LinearAlgebra

#several runs at once: one BLAS thread each (JULIA_BLAS_THREADS), see gotchas
BLAS.set_num_threads(parse(Int, get(ENV, "BLAS_THREADS", "8")))
println("pid $(getpid()), $(BLAS.get_num_threads()) BLAS threads")
flush(stdout)

json(x::AbstractString) = "\"" * x * "\""
json(x::Symbol) = json(string(x))
json(x::Bool) = x ? "true" : "false"
json(x::Integer) = string(x)
json(x::Real) = isfinite(x) ? @sprintf("%.16g", x) : "null"
json(::Nothing) = "null"
json(x::Union{AbstractVector, Tuple}) = "[" * join(json.(x), ",") * "]"
json(x::AbstractDict) = "{" * join(("\"$k\":" * json(v) for (k, v) in x), ",") * "}"
json(x::NamedTuple) = "{" * join(("\"$k\":" * json(v) for (k, v) in pairs(x)), ",") * "}"

runlog_value(x::AbstractFloat) = @sprintf("%.12g", x)
runlog_value(x) = string(x)

"""
    record(file, rec; log=keys(rec))

Append the named tuple `rec` to the JSON-lines file `file` and print its scalar fields listed in
`log` as a RUNLOG line.
"""
function record(file::AbstractString, rec::NamedTuple; log = keys(rec))
    mkpath(dirname(file))
    open(io -> println(io, json(rec)), file, "a")
    fields = ["$k=$(runlog_value(rec[k]))" for k in log if rec[k] isa Union{Real, AbstractString, Symbol}]
    println("RUNLOG ", join(fields, " "))
    flush(stdout)
    return rec
end

#a run that is repeated replaces its previous lines: those that contain all the given fragments,
#e.g. reset_lines(file, "\"series\":\"fixed\"", "\"r\":3,")
function reset_lines(file::AbstractString, fragments::AbstractString...)
    isfile(file) || return
    kept = filter(l -> !all(f -> occursin(f, l), fragments), readlines(file))
    write(file, isempty(kept) ? "" : join(kept, "\n") * "\n")
    return
end
field(key, value) = "\"$key\":" * json(value) * ","
