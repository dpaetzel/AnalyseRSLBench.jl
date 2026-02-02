function _getranks(metric, df, df_scale, rowfilter)
    df_ = _summarize_across_dgps(metric, df, df_scale, rowfilter)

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

function analyse_ranks(metric_or_fpath::Union{Symbol,String})
    # `metric` may be something different after preprocessing (e.g.
    # Symbol->String). Ugly, but no time to improve this rn.
    (; dirname_out, metric, df, df_scale) =
        _preprocess_loc_scale(metric_or_fpath)

    return _analyse_ranks(dirname_out, metric, df, df_scale)
end

function _analyse_ranks(dirname_out, metric, df, df_scale)
    set_mytheme!()

    rowfilter = [
        L"All DGPs$$" => (row -> true),
        L"$K=1$" => (row -> row.var"params.dgp.K" == 1),
        L"$K=2$" => (row -> row.var"params.dgp.K" == 2),
        L"$K=4$" => (row -> row.var"params.dgp.K" == 4),
        L"$K=9$" => (row -> row.var"params.dgp.K" == 9),
        L"$D_\mathbb{X} = 2$" => (row -> row.var"params.dgp.DX" == 2),
        L"$D_\mathbb{X} = 11$" => (row -> row.var"params.dgp.DX" == 11),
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
        legend=(; show=false),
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

function analyse_ranks_altprior()
    for fpath in [
        "data/20-algorithms/sample_finals/chains_nrules_altprior=true_ensureminimum=0.0_gitcommit=e4d6dbdcd969fd4660ae878b0a696b874792a989-dirty_nchains=4_nsample=2000_prior.μ-α=3.0_prior.σ-α=3.0_prior.σ-σ=1.0_randeffs=none_seed=5070998078605649144_seedtrain=100.jld2",
        "data/20-algorithms/sample_finals/chains_d0_altprior=true_ensureminimum=1e-6_gitcommit=c93625a3e4a3666ea51656dc4609838d9c4c3e8d-dirty_nchains=4_nsample=2000_prior.μ-α=1.5_prior.μ-ν=3.0_prior.σ-α=3.0_prior.σ-ν=2.0_randeffs=none_seed=860965128475033195_seedtrain=100.jld2",
        "data/20-algorithms/sample_finals/chains_mae_altprior=true_ensureminimum=0.0_gitcommit=9c12a3f7ea29eb6ea2cb73402c7612d2244f78b6-dirty_nchains=4_nsample=2000_prior.μ-α=-1.0_prior.μ-ν=4.0_prior.σ-α=3.0_prior.σ-ν=2.0_randeffs=none_seed=4012497519168110872_seedtrain=100.jld2",
    ]
        analyse_ranks(fpath)
    end
end
