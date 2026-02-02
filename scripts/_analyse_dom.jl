"""
Analyse p(a doms b) for all pairs of algorithms.

Code is a bit ugly.
"""
function analyse_dom_pairwise(; rowfilter=row -> true)
    set_mytheme!()

    df_mae, df_scale_mae =
        let (; dirname_out, metric, df, df_scale) = _preprocess_loc_scale(:mae)
            # Summarize across the set of DGPs considered.
            _summarize_across_dgps(metric, df, df_scale, rowfilter), df_scale
        end

    df_nrules, df_scale_mae =
        let (; dirname_out, metric, df, df_scale) =
                _preprocess_loc_scale(:nrules)
            # Summarize across the set of DGPs considered.
            _summarize_across_dgps(metric, df, df_scale, rowfilter), df_scale
        end

    algs = sort(collect(filter(!startswith("XCSF"), names(df_mae))))

    # Uncomment to do shuffle test: Randomly permute one set of samples and
    # recompute domination probabilities. If results are nearly identical, the
    # pairing doesn't matter and your assumption is benign. If they differ
    # substantially, you'd need a joint model.
    df_mae = shuffle(df_mae)

    # How often alg1 dominates dom2.
    doms = Dict()
    for alg1 in algs
        for alg2 in algs
            doms[(alg1, alg2)] = 0
            doms[(alg2, alg1)] = 0
        end
    end

    nalgs = length(algs)

    for j in 1:(nalgs - 1)
        for k in (j + 1):nalgs
            # Leave diagonal 0.
            if j == k
                continue
            end

            alg1 = algs[j]
            alg2 = algs[k]

            mae1 = df_mae[:, alg1]
            mae2 = df_mae[:, alg2]
            nrules1 = df_nrules[:, alg1]
            nrules2 = df_nrules[:, alg2]

            for i in eachindex(mae1, mae2, nrules1, nrules2)
                a_dom_b = (
                    mae1[i] <= mae2[i] &&
                    nrules1[i] <= nrules2[i] &&
                    (mae1[i] < mae2[i] || nrules1[i] < nrules2[i])
                )
                b_dom_a = (
                    mae2[i] <= mae1[i] &&
                    nrules2[i] <= nrules1[i] &&
                    (mae2[i] < mae1[i] || nrules2[i] < nrules1[i])
                )

                if a_dom_b
                    doms[(alg1, alg2)] += 1
                elseif b_dom_a
                    doms[(alg2, alg1)] += 1
                end
            end
        end
    end

    mat = zeros(nalgs, nalgs)
    # Map algorithm name -> index once.
    idx = Dict(String(a) => i for (i, a) in enumerate(algs))

    for ((a, b), v) in doms
        # a dominates b.
        mat[idx[a], idx[b]] = v / length(df_mae[:, 1])
    end

    x, y = 1:nalgs, 1:nalgs
    fig = AOG.draw(AOG.mapping(x, y, mat) * AOG.visual(Heatmap))
    ax = content(fig.figure[1, 1])
    ax.xticks = (1:nalgs, algs)
    ax.yticks = (1:nalgs, algs)
    ax.xticklabelrotation = π / 4

    for i in 1:nalgs, j in 1:nalgs
        # if round(mat[i, j]; digits=2) == 0.0
        #     continue
        # end
        txtcolor = mat[i, j] < 0.5 ? :white : :black
        label = @sprintf("%.2f", round(mat[i, j], digits=2))
        text!(
            ax,
            "$label";
            position=(i, j),
            color=txtcolor,
            align=(:center, :center),
        )
    end

    vlines!(ax, 0.5:1:(nalgs + 0.5); color=:white, linewidth=0.5)
    hlines!(ax, 0.5:1:(nalgs + 0.5); color=:white, linewidth=0.5)

    fpath = plotsdir(
        "analyse_finals",
        "analyse_dom",
        savename("HeatmapPairwise", (;), "pdf"),
    )
    safesave(fpath, fig)
    println("Wrote pairwise domination heatmap to $fpath .")

    return nothing
end

"""
Analyse p(not dominated) for each algorithm.
"""
function _getpnondom(
    metric_mae,
    df_mae,
    df_scale_mae,
    metric_nrules,
    df_nrules,
    df_scale_nrules;
    rowfilter=row -> true,
)
    # Summarize across the set of DGPs considered.
    df_mae =
        _summarize_across_dgps(metric_mae, df_mae, df_scale_mae, rowfilter)
    df_nrules = _summarize_across_dgps(
        metric_nrules,
        df_nrules,
        df_scale_nrules,
        rowfilter,
    )

    # algs = sort(collect(filter(!startswith("XCSF"), names(df_mae))))
    algs = sort(collect(names(df_mae)))
    nalgs = length(algs)

    # Uncomment to do the permutation test to show it's fine without a joint
    # model of MAE and nrules.
    # df_mae = shuffle(df_mae)

    # For each algorithm: count instances where it's NOT dominated by anyone.
    nondom_count = Dict(alg => 0 for alg in algs)

    nsamples = nrow(df_mae)

    for i in 1:nsamples
        for alg in algs
            mae_a = df_mae[i, alg]
            nrules_a = df_nrules[i, alg]

            dominated = false
            for other in algs
                if other == alg
                    continue
                end

                mae_b = df_mae[i, other]
                nrules_b = df_nrules[i, other]

                if mae_b <= mae_a &&
                   nrules_b <= nrules_a &&
                   (mae_b < mae_a || nrules_b < nrules_a)
                    dominated = true
                    break
                end
            end

            if !dominated
                nondom_count[alg] += 1
            end
        end
    end

    p_nondominated = Dict(alg => nondom_count[alg] / nsamples for alg in algs)

    return p_nondominated, df_mae, df_nrules
end

function analyse_dom(; altprior=false)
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

    if !altprior
        (; dirname_out, metric, df, df_scale) = _preprocess_loc_scale(:mae)
        metric_mae, df_mae, df_scale_mae = metric, df, df_scale
        (; dirname_out, metric, df, df_scale) = _preprocess_loc_scale(:nrules)
        metric_nrules, df_nrules, df_scale_nrules = metric, df, df_scale
    else
        (; dirname_out, metric, df, df_scale) = _preprocess_loc_scale(
            "data/20-algorithms/sample_finals/chains_mae_altprior=true_ensureminimum=0.0_gitcommit=9c12a3f7ea29eb6ea2cb73402c7612d2244f78b6-dirty_nchains=4_nsample=2000_prior.μ-α=-1.0_prior.μ-ν=4.0_prior.σ-α=3.0_prior.σ-ν=2.0_randeffs=none_seed=4012497519168110872_seedtrain=100.jld2",
        )
        metric_mae, df_mae, df_scale_mae = metric, df, df_scale
        (; dirname_out, metric, df, df_scale) = _preprocess_loc_scale(
            "data/20-algorithms/sample_finals/chains_nrules_altprior=true_ensureminimum=0.0_gitcommit=e4d6dbdcd969fd4660ae878b0a696b874792a989-dirty_nchains=4_nsample=2000_prior.μ-α=3.0_prior.σ-α=3.0_prior.σ-σ=1.0_randeffs=none_seed=5070998078605649144_seedtrain=100.jld2",
        )
        metric_nrules, df_nrules, df_scale_nrules = metric, df, df_scale
    end

    dfnondom = DataFrame()
    df_mae_all = DataFrame()
    df_nrules_all = DataFrame()
    for (labl, rfilt) in rowfilter
        let (dictnondom, _df_mae, _df_nrules) = _getpnondom(
                metric_mae,
                df_mae,
                df_scale_mae,
                metric_nrules,
                df_nrules,
                df_scale_nrules;
                rowfilter=rfilt,
            )
            _dfnondom = DataFrame(dictnondom)
            _dfnondom[!, "label"] .= labl
            append!(dfnondom, _dfnondom)

            # Also log the samples for plotting XCSF's distance to the Pareto front.
            _df_mae[!, :idx_obs] .= 1:nrow(_df_mae)
            _df_nrules[!, :idx_obs] .= 1:nrow(_df_nrules)
            _df_mae[!, :label] .= labl
            _df_nrules[!, :label] .= labl
            append!(df_mae_all, _df_mae)
            append!(df_nrules_all, _df_nrules)
        end
    end

    dfnondom = stack(dfnondom; variable_name="Algorithm")

    AOGfamily = "Algorithm" => (n -> split(n, " ")[1]) => "Family"
    layers =
        AOG.data(dfnondom) *
        AOG.mapping(
            "Algorithm" => (x -> LaTeXString("$x\$\$")),
            "value" => L"p(\text{nondominated})";
            layout=:label,
            color=AOGfamily,
        ) *
        AOG.visual(BarPlot; direction=:x)
    fig =
        AOG.draw(layers; axis=(; width=200, height=200), legend=(; show=false))
    resize_to_layout!(fig)
    display(fig)
    println()
    fpath = plotsdir(
        "analyse_finals",
        "analyse_dom",
        savename("BarPlots", (; altprior), "pdf"),
    )
    safesave(fpath, fig)

    # Now compute a density estimate of the posterior.

    df_mae_all = stack(df_mae_all; variable_name="Algorithm")
    df_nrules_all = stack(df_nrules_all; variable_name="Algorithm")
    @rename! df_mae_all :mae = :value
    @rename! df_nrules_all :nrules = :value
    # Too much RAM.
    # df_all = innerjoin(df_mae_all, df_nrules_all; on=[:label, "Algorithm"])
    sort!(df_mae_all, [:idx_obs, :label, "Algorithm"])
    sort!(df_nrules_all, [:idx_obs, :label, "Algorithm"])
    df_all = copy(df_mae_all)
    df_all[!, :nrules] = copy(df_nrules_all.nrules)
    # let df_all_some = df_all[sample(1:nrow(df_all), 100000; replace=false), :]
    # If you want to plot all groups (but does not make much sense imho):
    # let df_all_some = @chain df_all begin
    #         @groupby Cols(:label, "Algorithm")
    #         combine(_) do sdf
    #             sdf[sample(1:nrow(sdf), 100), :]
    #         end
    #     end
    df_all_some = @rsubset df_all :label == "All DGPs\$\$"

    @rtransform! df_all_some :log_nrules = log10(:nrules)

    @rtransform! df_all_some :algother =
        replace(:Algorithm, r"^CART .*" => "CART", r"^MGARS .*" => "MGA")

    # Compute densities.
    disallowmissing!(df_all_some, [:mae, :log_nrules])
    # One KDE per algorithm.
    dict_density = @chain df_all_some begin
        # @groupby "Algorithm"
        @groupby :algother
        @combine :density = kde((:mae, :log_nrules))
        Dict(eachrow(_))
    end

    fig = Figure(; size=(500, 320), figure_padding=5)
    ax = Axis(fig[1, 1])
    colors = Makie.wong_colors()
    algnames = sort(collect(keys(dict_density)))
    algo_colors = Dict(name => colors[i] for (i, name) in enumerate(algnames))
    for (algname, v) in dict_density
        t975 = density_threshold(v, 0.975)
        t50 = density_threshold(v, 0.5)
        # contour!(ax, v, label=algname, levels=[t50, t975])
        # contour!(ax, v, label=algname, levels=[t50, t975], color=algo_colors[algname])
        contour!(
            ax,
            v;
            levels=[t50],
            color=algo_colors[algname],
            linestyle=:dot,
        )
        # contour!(ax, v, levels=[t975], color=algo_colors[algname], linestyle=:dash, label=LaTeXString(algname * raw"$$"))
        contour!(
            ax,
            v;
            levels=[t975],
            color=algo_colors[algname],
            linestyle=:solid,
        )
    end
    # Make space for text.
    ax.limits = ((nothing, 0.58), nothing)
    ax.xlabel = pretty("mae")
    ax.ylabel = LaTeXString("$(pretty_nolatex("nrules"))")
    resize_to_layout!(fig)
    text!(
        ax,
        0.495,
        4.4 / log(10);
        text=LaTeXString(raw"XCSF $K_{\max}=100$"),
        color=algo_colors[raw"XCSF $K_{\max}=100$"],
    )
    text!(
        ax,
        0.48,
        5.3 / log(10);
        text=LaTeXString(raw"XCSF $K_{\max}=200$"),
        color=algo_colors[raw"XCSF $K_{\max}=200$"],
    )
    text!(
        ax,
        0.436,
        5.77 / log(10);
        text=LaTeXString(raw"XCSF $K_{\max}=400$"),
        color=algo_colors[raw"XCSF $K_{\max}=400$"],
    )
    text!(
        ax,
        0.43,
        6.15 / log(10);
        text=LaTeXString(raw"XCSF $K_{\max}=800$"),
        color=algo_colors[raw"XCSF $K_{\max}=800$"],
    )
    text!(
        ax,
        0.2,
        3.5 / log(10);
        text=LaTeXString(raw"CART$$"),
        color=algo_colors["CART"],
    )
    text!(
        ax,
        0.22,
        1.25 / log(10);
        text=LaTeXString(raw"MGARS$$"),
        color=algo_colors["MGA"],
    )
    fpath = plotsdir(
        "analyse_finals",
        "analyse_dom",
        savename("Contour", (; altprior), "pdf"),
    )
    ax.yticks = (1:3, string.(10 .^ (1:3)))
    minor = vcat([k .+ log10.(2:9) for k in 1:2]...)
    ax.yminorticks = minor
    ax.yminorticksvisible = true
    safesave(fpath, fig)

    return nothing

    # Scatter is much less readable.
    # layers =
    #     AOG.data(df_all_some) *
    #     AOG.mapping(
    #         :mae => pretty("mae"),
    #         :nrules => log => LaTeXString("\\log($(pretty_nolatex("nrules")))");
    #         # layout=:label,
    #         color=AOGfamily,
    #         # marker="Algorithm",
    #     ) *
    #     # AOG.visual(Scatter; alpha=0.2)
    #     AOG.visual(Scatter; markersize=5)
    #     # AOG.contour()
    # fig = AOG.draw(layers; axis=(; width=200, height=200), facet=(; linkyaxes=:none, linkxaxes=:none))
    # legend = contents(fig.figure[:, end])
    # resize_to_layout!(fig)
    # display(fig)
    # println()
    # fpath = plotsdir(
    #     "analyse_finals",
    #     "analyse_dom",
    #     savename("Scatter", (;), "pdf"),
    # )
    # safesave(fpath, fig)
end

function density_threshold(k, prob)
    # Find density level containing `prob` of mass
    sorted = sort(vec(k.density); rev=true)
    cumsum_density = cumsum(sorted) / sum(sorted)
    idx = findfirst(>=(prob), cumsum_density)
    return sorted[idx]
end
