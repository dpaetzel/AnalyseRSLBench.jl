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

function analyse_ranks(metric::Symbol)
    set_mytheme!()

    # `metric` may be something different after preprocessing (e.g.
    # Symbol->String). Ugly, but no time to improve this rn.
    (; dirname_out, metric, df, df_scale) = _preprocess_loc_scale(metric)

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
