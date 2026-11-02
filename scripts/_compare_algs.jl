"""
Ugly, but works: If you pass a `Symbol` (`:nrules`, `:d0`, or `:mae`), the
default sample file is used, as configured in `_config`.
"""
function comparealgs(
    metric::Symbol;
    df=loadfinals(),
    reload=false,
    analysepredloc=true,
)
    return comparealgs(
        _config(String(metric)).fpath;
        df,
        reload,
        analysepredloc,
    )
end

function comparealgs(fpath; df=loadfinals(), reload=false, analysepredloc=true)
    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-23 15:42.
    rng = Random.Xoshiro(2113827501564185384)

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

    @info "Loading chain from path $fpath …"
    chn = load_object(fpath)
    @info "Loaded chain."

    @info "Instantiating model …"
    modelfun = _config(metric).modelfun
    model = instantiate_model(modelfun, df; kwargs...)

    _diagnostics(df, chn, metric; dirname_out)

    # Subsample a couple of rows from `df`, kinda stratified.
    nper = 10
    # Use this for faster prototyping.
    # nper = 2
    df_some = @chain df begin
        shuffle(rng, _)
        @groupby Cols(
            # "params.algorithm",
            groupby_algvar...,
            "params.dgp.DX",
            "params.dgp.K",
            "params.dgp.rate_coverage_min",
        )
        combine(_, x -> first(x, nper))
    end

    # For each row in the original data, get a distribution over `y`
    # according to the model.
    dir_chn_pred = datadir("20-algorithms", "comparealgs", dirname_out)
    mkpath(dir_chn_pred)
    fpath_chn_pred =
        dir_chn_pred * "/" * savename("chn_pred", (; metric, nper), "jld2")
    chn_pred = if !reload && isfile(fpath_chn_pred)
        @info "Deserializing existing chn_pred from $fpath_chn_pred …"
        load_object(fpath_chn_pred)
    else
        if reload
            @info "Reload requested."
        else
            @info "Serialized posterior predictive distribution sample " *
                  "not found."
        end

        @info "Sampling from posterior predictive distribution of $metric …" kwargs
        chn_pred = predict(
            rng,
            instantiate_model(modelfun, df_some; kwargs...),
            chn,
        )
        @info "Got sample from posterior predictive distribution."

        @info "Storing sample from posterior predictive distribution …"
        save_object(fpath_chn_pred, chn_pred)
        @info "Done."

        chn_pred
    end

    metric_longname = _config(metric).longname
    y = df[:, metric_longname]
    model_cond = condition_model(model, y; cfg.ensureminimum)

    # Size 2000×4.
    ret = returned(model_cond, chn)

    # Note that ordering of df is by artifact uri because it's the first field
    # and hence these indices are not contiguous.
    #
    # Get indices of runs that are rcm=0.5 and CART AE.
    idxAE05 = findall(eachrow(df)) do row
        return row.var"params.algorithm" == "CART" &&
               row.var"params.variant" == "AE" &&
               row.var"params.dgp.rate_coverage_min" == 0.5
    end
    @assert length(idxAE05) == 800

    # Get indices of runs that are rcm=0.5 and CART SE.
    idxSE05 = findall(eachrow(df)) do row
        return row.var"params.algorithm" == "CART" &&
               row.var"params.variant" == "SE" &&
               row.var"params.dgp.rate_coverage_min" == 0.5
    end
    @assert length(idxSE05) == 800

    # Each item of ret is a sample of all 17600 run resuts for `metric`.
    dist_ratio_of_means05 = []
    for s in ret
        push!(
            dist_ratio_of_means05,
            mean(s.μ_safe[idxAE05]) / mean(s.μ_safe[idxSE05]),
        )
    end

    # Note that ordering of df is by artifact uri because it's the first field
    # and hence these indices are not contiguous.
    #
    # Get indices of runs that are rcm=0.8 and CART AE.
    idxAE08 = findall(eachrow(df)) do row
        return row.var"params.algorithm" == "CART" &&
               row.var"params.variant" == "AE" &&
               row.var"params.dgp.rate_coverage_min" == 0.8
    end
    @assert length(idxAE08) == 800

    # Get indices of runs that are rcm=0.8 and CART SE.
    idxSE08 = findall(eachrow(df)) do row
        return row.var"params.algorithm" == "CART" &&
               row.var"params.variant" == "SE" &&
               row.var"params.dgp.rate_coverage_min" == 0.8
    end
    @assert length(idxSE08) == 800

    # Each item of ret is a sample of all 17600 run resuts for `metric`.
    dist_ratio_of_means08 = []
    for s in ret
        push!(
            dist_ratio_of_means08,
            mean(s.μ_safe[idxAE08]) / mean(s.μ_safe[idxSE08]),
        )
    end

    @show quantile(dist_ratio_of_means05, [0.025, 0.5, 0.975])
    @show quantile(dist_ratio_of_means08, [0.025, 0.5, 0.975])

    return nothing
end
