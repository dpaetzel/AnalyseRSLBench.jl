"""
Ugly, but works: If you pass a `Symbol` (`:nrules`, `:d0`, or `:mae`), the
default sample file is used, as configured in `_config`.
"""
function _preprocess_loc_scale(metric::Symbol; df=loadfinals())
    return _preprocess_loc_scale(_config(String(metric)).fpath; df)
end

"""
Get the location and scale stuff for the given chain (loaded from `fpath`). Used
by several other functions.
"""
function _preprocess_loc_scale(fpath; df=loadfinals())
    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-25 18:35.
    rng = Random.Xoshiro(7758215693143114149)

    fname = basename(fpath)
    dirname_out = splitext(fname)[1]

    cfg = _parse_chain_fname(fname)
    metric = cfg.metric

    kwargs = cfg
    kwargs = @delete kwargs.gitcommit
    kwargs = @delete kwargs.dirty
    kwargs = @delete kwargs.nchains
    kwargs = @delete kwargs.nsample
    kwargs = @delete kwargs.seed
    kwargs = @delete kwargs.seedtrain
    kwargs = @delete kwargs.metric
    kwargs = @delete kwargs.ensureminimum
    kwargs = @delete kwargs.altprior
    if hasproperty(kwargs, :randeffs)
        kwargs = @delete kwargs.randeffs
    end

    # Prepare a map from `idx_algvar` to `algvar` (the parameter numbering uses
    # `idx_algvar` and we need to map σ[i] to the correct algorithm).
    algvarmap = @chain unique(df, "params.idx_algvar") begin
        @rselect @astable begin
            $"params.idx_algvar" = $"params.idx_algvar"
            # $"algvar" = ($"params.algorithm", $"params.variant")
            $"algvar" = $"params.algorithm" * " " * $"params.variant"
            $"out" = $"params.idx_algvar" => $"algvar"
        end
        Dict((_.out)...)
    end

    @info "Loading chain from path $fpath …"
    chn = load_object(fpath)
    @info "Loaded chain."

    @info "Instantiating model …"
    modelfun = _config(metric).modelfun
    model = instantiate_model(modelfun, df; kwargs...)
    metric_longname = _config(metric).longname
    y = df[:, metric_longname]
    model_cond = condition_model(model, y; cfg.ensureminimum)

    # Size 2000×4.
    ret = returned(model_cond, chn)

    @info "Getting location distribution sample for each observation … "
    loc = _config(metric).location
    scale = _config(metric).scale
    nobs = length(getproperty(ret[1], loc))
    nsamples = length(ret)
    sample_loc = Matrix{Float64}(undef, nobs, nsamples)
    sample_scale = Matrix{Float64}(undef, 11, nsamples)
    for i in eachindex(ret)
        sample_loc[:, i] .= getproperty(ret[i], loc)
        sample_scale[:, i] = getproperty(ret[i], scale)
    end

    # Since the vectors are aligned, can simply add them to the DF.
    @transform! df :sample_loc = eachrow(sample_loc)
    @transform! df :transformed_obs =
        _config(metric).transform_obs.($metric_longname)

    # Since :sample_loc is per algvar×DGP (i.e. constant over the 10
    # repetitions), the following should work. (This uses `only` as a form of
    # poor man's assertion.) Since this works, we can simply continue as before
    # because the 10× repetition cancels in means.
    @by df Cols(groupby_dgp, groupby_algvar) :uiae =
        Ref(only(unique(:sample_loc)))

    # A `8000×11` DF that has alg names as columns and samples from that
    # algorithm's scale (σ or ν) as rows.
    df_scale = let algnames = [algvarmap[i] for i in 1:size(sample_scale, 1)]
        DataFrame(sample_scale', algnames)
    end

    return (; dirname_out, metric, df, df_scale)
end
