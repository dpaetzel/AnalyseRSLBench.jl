function analyse_d0_parts(; df=loadfinals())
    layers =
        AOG.data(df) *
        AOG.mapping("metrics.dissim.sum_min_dgp2model") *
        AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping("metrics.dissim.sum_min_dgp2model"; layout=AOGalgvar) *
        AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    @info summarystats(df.var"metrics.dissim.sum_min_dgp2model")

    display(
        @chain df begin
            @by Cols(groupby_algvar) $"Σdgp2model==0" =
                count(==(0), $"metrics.dissim.sum_min_dgp2model")
        end
    )

    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping(
            "metrics.dissim.sum_min_dgp2model";
            layout="params.dgp.K" => prettyval(:K),
        ) *
        AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    # Getting everything on the same scale by dividing by the theoretical
    # maximum.
    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping(
            ("metrics.dissim.sum_min_dgp2model", "params.dgp.K") =>
                (Σ1, K) -> Σ1 / K;
            layout="params.dgp.K" => prettyval(:K),
        ) *
        AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping(
            ("metrics.dissim.sum_min_dgp2model", "params.dgp.K") =>
                (Σ1, K) -> Σ1 / K;
            col="params.dgp.K" => prettyval(:K),
            row="params.algorithm",
        ) *
        AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping(
            "metrics.dissim.sum_min_model2dgp";
            layout="params.dgp.K" => prettyval(:K),
        ) *
        AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping(
            (
                "metrics.dissim.sum_min_model2dgp",
                "metrics.nrules_incldefault",
            ) => (Σ1, K) -> Σ1 / K;
            col="params.dgp.K" => prettyval(:K),
            row="params.algorithm",
        ) *
        AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(df) *
        AOG.mapping(
            (
                "metrics.dissim.sum_min_model2dgp",
                "metrics.nrules_incldefault",
            ) => ((Σ2, K) -> Σ2 / K) => "Σ2/K_obs",
            ("metrics.dissim.sum_min_dgp2model", "params.dgp.K") =>
                ((Σ1, K) -> Σ1 / K) => "Σ1/K";
            col="params.dgp.K" => prettyval(:K),
            row="params.algorithm",
            color="params.dgp.DX",
        ) *
        AOG.visual(Scatter; alpha=0.5)
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(df) *
        AOG.mapping(
            (
                "metrics.dissim.sum_min_model2dgp",
                "metrics.nrules_incldefault",
            ) => ((Σ2, K) -> Σ2 / K) => "Σ2/K_obs",
            "metrics.test.abserr.y_pred_dgp.mean.mean";
            col="params.dgp.K" => prettyval(:K),
            row="params.algorithm",
            color="params.dgp.DX",
        ) *
        AOG.visual(Scatter; alpha=0.5)
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(df) *
        AOG.mapping(
            ("metrics.dissim.sum_min_dgp2model", "params.dgp.K") =>
                ((Σ1, K) -> Σ1 / K) => "Σ1/K",
            "metrics.test.abserr.y_pred_dgp.mean.mean";
            col="params.dgp.K" => prettyval(:K),
            row="params.algorithm",
            color="params.dgp.DX",
        ) *
        AOG.visual(Scatter; alpha=0.5)
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(@chain df begin
            # @rsubset $"params.algorithm" == "XCSF"
            # @rsubset $"params.algorithm" == "MGA"
            @rsubset $"params.algorithm" == "DT"
        end) *
        AOG.mapping(
            ("metrics.dissim.sum_min_dgp2model", "params.dgp.K") =>
                ((Σ1, K) -> Σ1 / K) => "Σ1/K",
            "metrics.test.abserr.y_pred_dgp.mean.mean";
            col="params.dgp.K" => prettyval(:K),
            row=AOGalgvar,
            color="params.dgp.DX",
        ) *
        AOG.visual(Scatter; alpha=0.5)
    fig = AOG.draw(layers; figure=(; size=(450, 600)))
    display(fig)
    println()

    return nothing
end
