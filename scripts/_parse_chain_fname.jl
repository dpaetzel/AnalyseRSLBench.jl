function _parse_chain_fname(fname::AbstractString)
    base = endswith(fname, ".jld2") ? fname[1:(end - 5)] : String(fname)
    parts = split(base, '_'; keepempty=false)

    # Pop genericum and metric name.
    @assert parts[1] == "chains"
    metric = parts[2]
    parts = parts[3:end]

    root = Dict{Symbol,Any}(:metric => metric)

    for p in parts
        if occursin('=', p)
            k, v = split(p, '='; limit=2)

            # special-case: gitcommit=...-dirty
            if k == "gitcommit"
                if endswith(v, "-dirty")
                    root[:dirty] = true
                    v = v[1:(end - 6)]
                else
                    root[:dirty] = false
                end
            end

            path = _key_to_path(k)  # Vector{Symbol}
            _set_nested!(root, path, _parse_value(v))
        else
            _set_nested!(root, [Symbol(_normalize_key(p))], true)
        end
    end

    get!(root, :dirty, false)
    return _dict_to_namedtuple(root)
end

_key_to_path(k::AbstractString) = Symbol.(_normalize_key.(split(k, '.')))

_normalize_key(s::AbstractString) = replace(s, "-" => "_")

function _set_nested!(d::Dict{Symbol,Any}, path::Vector{Symbol}, value)
    if length(path) == 1
        d[path[1]] = value
        return d
    end
    head = path[1]
    child = get!(d, head) do
        return Dict{Symbol,Any}()
    end
    child isa Dict{Symbol,Any} ||
        error("Key path conflict at $(head): non-dict value $(child).")
    _set_nested!(child, path[2:end], value)
    return d
end

function _dict_to_namedtuple(x)
    if x isa Dict{Symbol,Any}
        ks = sort!(collect(keys(x)); by=String)
        vs = map(k -> _dict_to_namedtuple(x[k]), ks)
        return NamedTuple{Tuple(ks)}(Tuple(vs))
    else
        return x
    end
end

function _parse_value(v::AbstractString)
    v == "true" && return true
    v == "false" && return false
    v == "none" && return :none
    (x = tryparse(Int, v)) !== nothing && return x
    (x = tryparse(Float64, v)) !== nothing && return x
    return v
end
