"""
Ugly, but works: If you pass a `Symbol` (`:nrules`, `:d0`, or `:mae`), the
default sample file is used, as configured in `_config`.
"""
function _preprocess_ranks(
    metric::Symbol;
    df=loadfinals(),
)
    return _preprocess_ranks(_config(String(metric)).fpath; df)
end

function _preprocess_ranks(fpath; df=loadfinals())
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

function _getranks(metric, df, df_scale, rowfilter)
    nsamples = length(df.sample_loc[1])

    # For each algorithm, get an 8000-sample from the posterior distribution of
    # the average metric-distribution-location across the DGPs considered: Align
    # by posterior sample, average over DGPs. Next step can then rank across
    # algorithms.
    df_ = @chain df begin
        filter(rowfilter, _)

        # Merge algvar into one column, so I can `unstack` on it later as well
        # as can access df_scale.
        @rtransform $"Algorithm" =
            $"params.algorithm" * " " * $"params.variant"
        @select Not("params.algorithm", "params.variant")

        @by Cols("Algorithm") begin
            # - reduce(hcat, :sample_loc) creates a nsamples×nrow(sdf) matrix.
            # - Take mean over sdf rows, to get (per algorithm) `nsamples` samples
            #   of the distribution of the algorithm's mean location of `metric`
            #   across the set of DGPs considered.
            :summary_loc = dropdims(
                mean(
                    # Some metrics were logged as log_… and need to get exp
                    # before taking means.
                    _config(
                        metric,
                    ).transform_loc.(reduce(hcat, (:sample_loc)));
                    dims=2,
                );
                dims=2,
            )
            # Stuff is aligned so far, let's keep note of the ordering.
            :idx_sample = 1:nsamples
        end

        # Create a matrix. The `:idx_sample` helps to make sure things are aligned.
        unstack(:idx_sample, "Algorithm", "summary_loc")

        # Remove the idx_sample column now, it served it's purpose.
        @select Not(:idx_sample)
    end

    # For some (actually, just one) of the models, the :summary_loc has to be
    # transformed to obtain proper means. (I.e. for the log-normal observation
    # model, :summary_locs are medians.)
    if _config(metric).must_transform_loc_mean
        for n in names(df_)
            df_[:, n] .*= exp.(df_scale[:, n] .^ 2 ./ 2)
        end
    end

    # Got our sample of ranks.
    mat = Matrix(df_)
    matranks = reduce(hcat, competerank.(eachrow(mat)))'
    dfranks = DataFrame(matranks, names(df_))

    dfranks_summary = summarize_cols(
        dfranks,
        [
            "q025" => v -> quantile(v, 0.025),
            "q25" => v -> quantile(v, 0.25),
            "med" => v -> median(v),
            "mean" => v -> mean(v),
            "q75" => v -> quantile(v, 0.75),
            "q975" => v -> quantile(v, 0.975),
        ],
    )

    @chain dfranks_summary begin
        @rtransform! begin
            $"params.algorithm" = split($"column", " ")[1]
            $"params.variant" = split($"column", " ")[2]
        end
        @select! Not("column")
    end

    return dfranks_summary
end

function analyse_ranks(metric::Symbol)
    set_mytheme!()

    # `metric` may be something different after preprocessing (e.g.
    # Symbol->String). Ugly, but no time to improve this rn.
    (; dirname_out, metric, df, df_scale) = _preprocess_ranks(metric)

    rowfilter=[
        L"All DGPs$$" => (row -> true),
        L"$K=1$" => (row -> row.var"params.dgp.K" == 1),
        L"$K=2$" => (row -> row.var"params.dgp.K" == 2),
        L"$K=4$" => (row -> row.var"params.dgp.K" == 4),
        L"$K=9$" => (row -> row.var"params.dgp.K" == 9),
        L"$D_\mathbb{X} = 2$" => (row -> row.var"params.dgp.DX" == 2),
        L"$D_\mathbb{X} = 11$" =>
            (row -> row.var"params.dgp.DX" == 11),
        L"$r_{\text{cov min}} = 0.5$" =>
            (row -> row.var"params.dgp.rate_coverage_min" == 0.5),
        L"$r_{\text{cov min}} = 0.8$" =>
            (row -> row.var"params.dgp.rate_coverage_min" == 0.8),
    ]

    # Construct a long-style DF for all rowfilters given.
    dfranks = DataFrame()
    for (labl, rfilt) in rowfilter
        let _dfranks = _getranks(metric, df, df_scale, rfilt)
            _dfranks[!, :label] .= labl
            append!(dfranks, _dfranks)
        end
    end

    quantile95_ranges =
        AOG.mapping(AOGalgvar, "q025", "q975") *
        AOG.visual(Rangebars; direction=:x)
    quantile50_ranges =
        AOG.mapping(AOGalgvar, "q25", "q75") *
        AOG.visual(Rangebars; direction=:x, linewidth=3)
    # quantile_ranges = quantile95_ranges + quantile50_ranges
    quantile_ranges = quantile95_ranges

    layers =
        AOG.data(dfranks) *
        AOG.mapping(; color="params.algorithm", layout="label") *
        (
            quantile_ranges +
            # AOG.mapping("med", AOGalgvar) *
            AOG.mapping("mean", AOGalgvar) *
            AOG.visual(Scatter; markersize=10, marker=:vline)
        )
    fig = AOG.draw(
        layers;
        axis=(; width=200, height=200, xticks=1:11),
        legend=(; show=false)
    )
    display(fig)
    println()
    fpath = plotsdir(
        "analyse_finals",
        "analyse_ranks",
        dirname_out,
        savename("RangebarsRanksPosteriors", (;), "pdf"),
    )
    safesave(fpath, fig)
    println("Wrote $metric coef posterior rangebars to $fpath .")

    return nothing
end
