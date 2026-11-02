using Dictionaries: dictionary
function AOG.aesthetic_mapping(::Type{Hexbin}, ::AOG.Normal, ::AOG.Normal)
    return dictionary([1 => AOG.AesX, 2 => AOG.AesY])
end

# https://github.com/MakieOrg/Makie.jl/pull/4935
# this is not perfect because diagonal edges appear thinner than orthogonal ones
function with_scaled_hole(base::BezierPath, fraction=0.8; _scale=(1, -1))
    inner = Makie.rotate(Makie.scale(base, fraction .* _scale), pi)
    return BezierPath([base.commands; inner.commands])
end
# https://github.com/MakieOrg/Makie.jl/pull/4935
for marker in [
    :circle,
    :rect,
    :diamond,
    :utriangle,
    :rtriangle,
    :dtriangle,
    :ltriangle,
    :hexagon,
    :pentagon,
    :star4,
    :star5,
    :star6,
    :star8,
]
    funcname = Symbol("open_", marker)
    @eval begin
        """
            $($(funcname))(fraction = 0.8)
        Returns a `BezierPath` of an open $($(string(marker))) whose radius `r` is by default size-matched
        to the `:$($(string(marker)))` marker. The relative size of the hole is
        determined by `fraction`.
        """
        function $funcname(fraction=0.8)
            return with_scaled_hole(
                Makie.to_spritemarker($(QuoteNode(marker))),
                fraction;
                _scale=$(
                    marker in (:rtriangle, :ltriangle) ? (-1, 1) : (1, -1)
                ),
            )
        end
    end
end

function analyse_d0_parts(; df=loadfinals(), normalize=true)
    set_mytheme!()

    # Since K is shared by all algorithms, this is harmless and helps plotting a
    # lot.
    #
    # Getting everything on the same scale by dividing by the theoretical
    # maximum.
    @rtransform! df $"metrics.dissim.sum_min_dgp2model" =
        $"metrics.dissim.sum_min_dgp2model" / ($"params.dgp.K" + 1)

    if normalize
        # Getting everything on the same scale by dividing by the theoretical
        # maximum.
        @rtransform! df $"metrics.dissim.sum_min_model2dgp" =
            $"metrics.dissim.sum_min_model2dgp" / $"metrics.nrules_incldefault"
    end

    df_medians = @chain df begin
        @groupby Cols(groupby_algvar, "params.dgp.K")
        @combine begin
            $"metrics.dissim.sum_min_dgp2model.median" =
                median($"metrics.dissim.sum_min_dgp2model")
            $"metrics.dissim.sum_min_model2dgp.median" =
                median($"metrics.dissim.sum_min_model2dgp")
        end
    end

    layers =
    # AOG.data(@rsubset df $"params.dgp.K") *
        AOG.data(df) *
        AOG.mapping(
            "metrics.dissim.sum_min_dgp2model" => "",
            "metrics.dissim.sum_min_model2dgp" => "",
        ) *
        AOG.mapping(; layout=AOGalgvar) *
        # AOG.mapping(; layout="params.dgp.K" => AOG.nonnumeric) *
        AOG.mapping(; color="params.dgp.K" => AOG.nonnumeric) *
        # AOG.mapping(; color="params.dgp.DX" => AOG.nonnumeric) *
        AOG.visual(Scatter; alpha=0.4)
    # AOG.visual(Hexbin; threshold=0)
    AOG.draw(layers)

    # Plot groupwise (1→main, (2,3)→appendix).
    groups = [
        [
            ("XCSF", raw"$K_{\max}=100$"),
            ("XCSF", raw"$K_{\max}=200$"),
            ("XCSF", raw"$K_{\max}=400$"),
            ("XCSF", raw"$K_{\max}=800$"),
        ],
        [
            ("MGARS", "xc-mc"),
            ("MGARS", "x0-mw"),
            ("MGARS", "xs-mw"),
            ("MGARS", "xc-mw"),
        ],
        [("MGARS", "xs-mc"), ("CART", "AE"), ("CART", "SE")],
    ]

    for (igroup, group) in enumerate(groups)
        fig = Figure()
        # Store an ax here to gen the Legend.
        ax = nothing
        let (row, col) = (1, 1)
            for (alg, variant) in group
                if col > 2
                    row += 1
                    col = 1
                end

                layers =
                # AOG.data(@rsubset df $"params.dgp.K") *
                    AOG.data(
                        @rsubset df $"params.algorithm" == alg &&
                                    $"params.variant" == variant
                    ) *
                    AOG.mapping(
                        "metrics.dissim.sum_min_dgp2model" => "",
                        "metrics.dissim.sum_min_model2dgp" => "",
                    ) *
                    # AOG.mapping(; layout=AOGalgvar) *
                    AOG.mapping(; layout="params.dgp.K" => prettyval(:K)) *
                    # AOG.mapping(; color="params.dgp.K" => AOG.nonnumeric) *
                    # AOG.mapping(; color="params.dgp.DX" => prettyval(:DX)) *
                    AOG.mapping(; color="params.dgp.DX" => prettyval(:DX)) *
                    AOG.mapping(; marker="params.dgp.DX" => prettyval(:DX)) *
                    # AOG.mapping(;
                    #     markersize="metrics.nrules_incldefault" =>
                    #         (x -> min(5, x / 80)),
                    # ) *
                    AOG.visual(Scatter; alpha=0.4)
                layers2 =
                    AOG.data(
                        @rsubset df_medians $"params.algorithm" == alg &&
                                            $"params.variant" == variant
                    ) *
                    AOG.mapping(; layout="params.dgp.K" => prettyval(:K)) *
                    (
                        AOG.mapping(
                            "metrics.dissim.sum_min_dgp2model.median" => "",
                        ) * AOG.visual(VLines; color=:grey, alpha=0.6) +
                        AOG.mapping(
                            "metrics.dissim.sum_min_model2dgp.median" => "",
                        ) * AOG.visual(HLines; color=:grey, alpha=0.6) +
                        AOG.mapping(
                            "metrics.dissim.sum_min_dgp2model.median" => "",
                            "metrics.dissim.sum_min_model2dgp.median" => "",
                        ) * AOG.visual(
                            Scatter;
                            marker=:diamond,
                            color=:black,
                            markersize=7,
                        )
                    )
                _fig = fig[row, col]
                if normalize
                    limits = ((-0.05, 0.75), (-0.05, 0.7))
                else
                    limits = ((-0.05, 0.75), nothing)
                end
                axs = AOG.draw!(
                    _fig[2, :],
                    layers + layers2,
                    # AOG.scales(; Marker=(; palette=['x', 'o', Rect, '+']));
                    AOG.scales(;
                        Marker=(;
                            palette=[
                                # Hardcode so I can create legend later on.
                                prettyval(:DX)(2) => open_circle(),
                                prettyval(:DX)(5) => open_rect(),
                                prettyval(:DX)(8) => open_utriangle(),
                                prettyval(:DX)(11) => open_dtriangle(),
                            ]
                        ),
                    );
                    axis=merge(
                        (; width=100, height=100, xticks=0:0.2:0.8, limits),
                        normalize ? (; yticks=0:0.3:0.6,) : (;),
                    ),
                )
                Label(
                    _fig[1, :],
                    LaTeXString("\\textbf{$alg $variant}\$\$");
                    tellwidth=false,
                )

                if length(group) > 2
                    rowgap!(content(_fig[2, :]), 1, 10)
                end
                if length(group) > 1
                    colgap!(content(_fig[2, :]), 1, 10)
                end

                col += 1
            end
        end

        # Top right subgrid.
        if length(group) > 1 && normalize
            for i in 1:2, j in 1:2
                ax = content(fig[1, end][2, 1][i, j])
                ax.yticklabelsvisible = false
                ax.yticksvisible = false
            end
        end

        # Bottom right subgrid.
        if length(group) > 3 && normalize
            for i in 1:2, j in 1:2
                ax = content(fig[2, end][2, 1][i, j])
                ax.yticklabelsvisible = false
                ax.yticksvisible = false
            end
        end

        if length(group) > 2
            # Bottom left axis of bottom row gets labels.
            ax = content(fig[2, 1][2, 1][2, 1])
            # Plot above was: dgp2model, model2dgp
            ax.xlabel = L"d^{(\text{O}\!\rightarrow)}"
            ax.ylabel = L"d^{(\text{O}\!\leftarrow)}"
            ax.xlabelvisible = true
            ax.ylabelvisible = true
        end

        # Bottom left axis of top row gets labels.
        ax = content(fig[1, 1][2, 1][2, 1])
        # Plot above was: dgp2model, model2dgp
        ax.xlabel = L"d^{(\text{O}\!\rightarrow)}"
        ax.ylabel = L"d^{(\text{O}\!\leftarrow)}"
        ax.xlabelvisible = true
        ax.ylabelvisible = true

        # Hardcoded above.
        labels = [
            prettyval(:DX)(2),
            prettyval(:DX)(5),
            prettyval(:DX)(8),
            prettyval(:DX)(11),
        ]

        markers =
            [open_circle(), open_rect(), open_utriangle(), open_dtriangle()]

        # One “legend entry” per marker
        # elements = [MarkerElement(; marker=m) for m in markers]
        cols = Makie.wong_colors()[1:4]

        elements = [
            MarkerElement(;
                marker=m,
                color=c,
                # strokecolor=c,
                # markersize=18,
                # strokewidth=2,
            ) for (m, c) in zip(markers, cols)
        ]

        # Place legend below, if more than two plots (i.e. wide enough),
        # otherwise place legend at right.
        if length(group) > 1
            fig[end + 1, :] = Legend(
                fig,
                elements,
                labels;
                tellwidth=false,
                orientation=:horizontal,
            )
        else
            fig[1, 2] = Legend(
                fig,
                elements,
                labels;
                tellheight=false,
                orientation=:vertical,
            )
        end

        # Increase gaps for visual separation of algorithms.
        if length(group) > 1
            colgap!(fig.layout, 1, 30)
        end
        if length(group) > 2
            rowgap!(fig.layout, 1, 30)
        end

        resize_to_layout!(fig)
        display(fig)

        fpath = plotsdir(
            "analyse_finals",
            "analyse_d0_parts",
            savename("Scatter$igroup", (; normalize), "pdf"),
        )
        safesave(fpath, fig)
        @info "Stored figure in $fpath ."
    end

    # Legacy: All algorithms in one plot.
    fig = Figure(; size=(600, 800))
    row, col = 1, 1
    for alg in unique(df.var"params.algorithm")
        for variant in unique(
            (@rsubset df $"params.algorithm" == alg).var"params.variant",
        )
            if col > 3
                row += 1
                col = 1
            end

            layers =
            # AOG.data(@rsubset df $"params.dgp.K") *
                AOG.data(
                    @rsubset df $"params.algorithm" == alg &&
                                $"params.variant" == variant
                ) *
                AOG.mapping(
                    "metrics.dissim.sum_min_dgp2model" => "",
                    "metrics.dissim.sum_min_model2dgp" => "",
                ) *
                # AOG.mapping(; layout=AOGalgvar) *
                AOG.mapping(; layout="params.dgp.K" => AOG.nonnumeric) *
                # AOG.mapping(; color="params.dgp.K" => AOG.nonnumeric) *
                AOG.mapping(; color="params.dgp.DX" => AOG.nonnumeric) *
                AOG.visual(Scatter; alpha=0.4)
            # AOG.visual(Hexbin; threshold=0)
            axs = AOG.draw!(
                fig[row, col],
                layers;
                axis=(;
                    xticks=0:0.2:0.8,
                    yticks=0:0.2:0.6,
                    limits=((-0.05, 0.75), (-0.05, 0.6)),
                ),
            )
            # for ax in axs
            #     ax.axis.xlabelvisible = false
            #     ax.axis.ylabelvisible = false
            # end

            col += 1
        end
    end
    display(fig)
    println()

    return nothing
end

if false
    layer =
        AOG.data(@chain df begin
            @rsubset $"params.algorithm" == "XCSF"
        end) *
        AOG.mapping("params.dgp.K", "metrics.nrules_incldefault") *
        AOG.visual(
            Beeswarm;
            markersize=5,
            # algorithm=PseudorandomJitter(; gap=0.2),
            algorithm=UniformJitter(; gap=0.5, width=0.3),
            alpha=0.5,
        )
    fig = AOG.draw(layer)
    display(fig)
    println()

    @chain df begin
        @rsubset $"params.algorithm" == "XCSF"
        @by ["params.variant"] begin
            $"count_1" = count(==(1), $"metrics.nrules_incldefault")
            $"count_2" = count(==(2), $"metrics.nrules_incldefault")
            $"count_3" = count(==(2), $"metrics.nrules_incldefault")
        end
    end

    for n in 1:5
        (@chain df begin
            @rsubset $"params.algorithm" == "XCSF" &&
                     $"metrics.nrules_incldefault" == n
            @by ["params.variant"] begin
                $"count" = length($"params.variant")
                # $"over_mean" = mean($"metrics.rate_overlap")
                # $"over_median" = median($"metrics.rate_overlap")
                # $"over_min" = minimum($"metrics.rate_overlap")
                # $"over_max" = maximum($"metrics.rate_overlap")
                $"train_min" =
                    minimum($"metrics.train.abserr.y_pred_dgp.mean")
                $"train_mean" =
                    mean($"metrics.train.abserr.y_pred_dgp.mean")
                $"train_max" =
                    maximum($"metrics.train.abserr.y_pred_dgp.mean")
                $"test_min" =
                    minimum($"metrics.test.abserr.y_pred_dgp.mean.mean")
                $"test_mean" =
                    mean($"metrics.test.abserr.y_pred_dgp.mean.mean")
                $"test_max" =
                    maximum($"metrics.test.abserr.y_pred_dgp.mean.mean")
            end
        end) |> display
    end

    k1 = @chain df begin
        sort(_, Cols(r"params.dgp", r"params.run"))
        @rsubset $"params.algorithm" == "XCSF" &&
                 $"params.variant" == raw"$K_{\max}=100$"
        stack(_, "params.algorithm", "metrics.nrules_incldefault")
        getproperty("metrics.nrules_incldefault")
    end

    k2 = @chain df begin
        sort(_, Cols(r"params.dgp", r"params.run"))
        @rsubset $"params.algorithm" == "CART" && $"params.variant" == "AE"
        stack(_, "params.algorithm", "metrics.nrules_incldefault")
        getproperty("metrics.nrules_incldefault")
    end

    hist(k1 - k2; axis=(; xlabel="K^obs(XCSF K_max=100) - K^obs(CART AE)"))

    @chain df begin
        @rsubset $"params.algorithm" == "XCSF" &&
                 $"metrics.nrules_incldefault" == 3
        @by ["params.variant"] begin
            $"count" = length($"params.variant")
            $"over_mean" = mean($"metrics.rate_overlap")
            $"over_median" = median($"metrics.rate_overlap")
            $"over_min" = minimum($"metrics.rate_overlap")
            $"over_max" = maximum($"metrics.rate_overlap")
        end
    end

    let kmax = 1
        layer =
            AOG.data(@chain df begin
                @rsubset $"params.algorithm" == "XCSF"
                @rsubset $"metrics.nrules_incldefault" <= kmax
            end) *
            AOG.mapping("metrics.nrules_incldefault") *
            AOG.mapping(; layout="params.variant" => LaTeXString) *
            AOG.histogram(; bins=1:kmax)
        fig = AOG.draw(layer)
        display(fig)
        println()
    end

    let kmax = 801
        layer =
            AOG.data(@chain df begin
                @rsubset $"params.algorithm" == "XCSF"
                @rsubset $"metrics.nrules_incldefault" <= kmax
            end) *
            AOG.mapping("metrics.convscore") *
            # AOG.mapping("metrics.rate_overlap") *
            # AOG.mapping("metrics.rate_coverage_X") *
            # AOG.mapping("metrics.dissim.sum_min_model2dgp") *
            AOG.mapping(; layout="params.variant" => LaTeXString) *
            # AOG.visual(Scatter)
            AOG.histogram()
        fig = AOG.draw(layer)
        display(fig)
        println()
    end
end
