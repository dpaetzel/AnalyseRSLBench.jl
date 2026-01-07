"""
Ugly, but works: If you pass a `Symbol` (`:nrules`, `:d0`, or `:mae`), the
default sample file is used, as configured in `_config`.
"""
function checkmodelfit(metric::Symbol; df=loadfinals(), reload=false, analysepredloc=true)
    checkmodelfit(_config(String(metric)).fpath; df, reload, analysepredloc)
end

function checkmodelfit(fpath; df=loadfinals(), reload=false, analysepredloc=true)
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
    dir_chn_pred = datadir("20-algorithms", "checkmodelfit", dirname_out)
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

    if analysepredloc
        analyse_pred_dist_loc(df, metric, ret; dirname_out)
    end

    ppc(df_some, chn_pred, metric; dirname_out)

    # Sanity check whether slopes are nonzero.
    # let variant = "N800"
    # let variant = "fs-st-xc-mw"
    #     idx_algvar = @chain df begin
    #         @rsubset $"params.variant" == variant
    #         @select $"params.idx_algvar"
    #         unique("params.idx_algvar")
    #         only(_).var"params.idx_algvar"
    #     end
    #     @show mean(chn["β_DX[$idx_algvar]"])
    #     @show mean(chn["β_K[$idx_algvar]"])
    #     @show mean(chn["β_K2[$idx_algvar]"])
    #     @show mean(chn["β_rcm[$idx_algvar]"])
    # end

    return nothing
end

"""
`df` is the run data that the statistical model was conditioned on.

`chn` is the `Chains` object obtained from sampling the model.

`metric` is a label used in the file names.
"""
function _diagnostics(df, chn, metric; dirname_out, dotraceplot=false)
    set_mytheme!()

    _rhat = string(summarystats(summarystats(chn)[:, :rhat]))
    @info "rhat statistics for $metric\n" * _rhat
    ess_bulk = string(summarystats(summarystats(chn)[:, :ess_bulk]))
    @info "ess_bulk statistics for $metric\n" * ess_bulk
    ess_tail = string(summarystats(summarystats(chn)[:, :ess_tail]))
    @info "ess_tail statistics for $metric\n" * ess_tail
    fpath = datadir(
        "20-algorithms",
        "analyse_finals",
        "checkmodelfit",
        dirname_out,
        savename("diagnostics", (;), "txt"),
    )
    safesave(fpath, join([_rhat, ess_bulk, ess_tail], "\n\n"))
    println("Wrote rhat/ESS diagnostics to $fpath .")

    if dotraceplot
        params = MCMCChains.names(chn, :parameters)
        fig = _mytraceplot(chn, _sample_by_prefix(params, 3))
        display(fig)
        fpath = plotsdir(
            "analyse_finals",
            "checkmodelfit",
            dirname_out,
            savename("traceplot", (;), "pdf"),
        )
        safesave(fpath, fig)
        @info "Wrote traceplots to $fpath ."
        println()
    end

    return nothing
end

function _mytraceplot(
    chn,
    params=names(chn, :parameters)[1:min(6, length(names(chn, :parameters)))],
)
    n = length(params)
    fig = Figure(; size=(800, 150n))
    for (i, p) in enumerate(params)
        ax = Axis(fig[i, 1]; ylabel=string(p))
        for c in 1:size(chn, 3)
            lines!(ax, chn[:, p, c].data; linewidth=0.5)
        end
    end
    return fig
end

"""
    _sample_by_prefix(syms::Vector{Symbol}, k::Int) -> Vector{Symbol}

Sample `k` random entries from each prefix group in `syms`.

Symbols are grouped by their prefix (the part before `[`), then `k` elements
are sampled without replacement from each group. Returns a flattened vector.

# Examples
```julia
syms = [Symbol("α[1]"), Symbol("α[2]"), Symbol("β[1]"), Symbol("β[2]")]
sample_by_prefix(syms, 1)  # e.g., [Symbol("α[2]"), Symbol("β[1]")]
```
"""
function _sample_by_prefix(syms::Vector{Symbol}, k::Int)
    # Group by prefix (everything before the "[").
    groups = Dict{String,Vector{Symbol}}()
    for s in syms
        prefix = split(String(s), "[")[1]
        push!(get!(groups, prefix, Symbol[]), s)
    end

    # Sample k from each group
    return vcat(
        [
            sample(g, min(k, length(g)); replace=false) for g in values(groups)
        ]...,
    )
end

"""
Posterior predictive checks.
"""
function ppc(df_some, chn_pred, metric; dirname_out)
    set_mytheme!()

    longmetric = _config(metric).longname

    # Shape: (nsample*nchains) × nrow(df_some).
    y_pred = Array(chn_pred[:, ["y[$i]" for i in 1:nrow(df_some)], :])

    # Get the observed values that the model was conditioned on.
    y_obs = df_some[:, longmetric]

    # Compute posterior predictive intervals and compare.
    hdi = 90
    lhdi = (1 - hdi / 100) / 2
    uhdi = 1 - lhdi
    ncovered = 0
    for i in 1:nrow(df_some)
        q = quantile(y_pred[:, i], [lhdi, 0.5, uhdi])
        obs = y_obs[i]
        covered = q[1] ≤ obs ≤ q[3]
        ncovered += covered
        if !covered
            println(
                "Obs $i: y=$obs, 90% CI=[$(round(q[1], digits=3)), $(round(q[3], digits=3))], covered=$covered",
            )
        end
    end
    rate_covered = round(ncovered / nrow(df_some) * 100)
    strcoverage =
        "$ncovered/$(nrow(df_some)) ≈ $rate_covered % observations are " *
        "covered by their $(hdi)% posterior predictive interval."
    @info strcoverage
    fpath = datadir(
        "20-algorithms",
        "analyse_finals",
        "checkmodelfit",
        dirname_out,
        savename("Coverage", (;), "txt"),
    )
    safesave(fpath, strcoverage)

    # Use medians or means of the output distributions as predictors for the
    # next checks.
    y_pred_med = median.(eachcol(y_pred))
    y_pred_mean = mean.(eachcol(y_pred))
    # Compute residuals.
    @transform! df_some $"$longmetric.res" = $longmetric .- y_pred_mean

    # Just for the sake of plottin.
    @rtransform! df_some begin
        $"params.dgp.K_sq_orth_std" =
            round($"params.dgp.K_sq_orth_std"; digits=2)
        $"params.dgp.K_sq_orth" = round($"params.dgp.K_sq_orth"; digits=2)
    end

    fig = residualplots(
        df_some,
        "$longmetric.res",
        "$longmetric";
        colorby=AOGalgvar,
    )
    resize_to_layout!(fig)

    fpath = plotsdir(
        "analyse_finals",
        "checkmodelfit",
        dirname_out,
        savename("Residuals", (;), "pdf"),
    )
    safesave(fpath, fig)
    @info "Wrote residual plot to $fpath ."
    display(fig)
    println()

    for alg in unique(df_some.var"params.algorithm")
        fig = residualplots(
            (@rsubset df_some $"params.algorithm" == alg),
            "$longmetric.res",
            "$longmetric";
        )
        fpath = plotsdir(
            "analyse_finals",
            "checkmodelfit",
            dirname_out,
            savename("Residuals", (; alg), "pdf"),
        )
        safesave(fpath, fig)
        @info "Wrote residual plot to $fpath ."
        @info "Residuals for $alg alone:"
        display(fig)
        println()
    end

    # Residuals by algorithm: Box plots of residuals grouped by algorithm. If
    # one algorithm has systematically biased predictions, the model is missing
    # something algorithm-specific.
    let df = @chain df_some begin
            @orderby $"params.algorithm"
            @by Cols(groupby_algvar) begin
                # :mean = mean($"$longmetric.res")
                :median = median($"$longmetric.res")
                :q025 = quantile($"$longmetric.res", 0.025)
                :q25 = quantile($"$longmetric.res", 0.25)
                :q75 = quantile($"$longmetric.res", 0.75)
                :q975 = quantile($"$longmetric.res", 0.975)
            end
        end
        layers1 =
            AOG.data(df) * (
                AOG.mapping(AOGalgvar, :median) *
                AOG.visual(Scatter; color=:black) +
                AOG.mapping(AOGalgvar, :q25, :q75) *
                AOG.visual(Rangebars; whiskerwidth=10, color=:black)
            )
        layers2 =
            AOG.data(@orderby df_some $"params.algorithm") *
            AOG.mapping(AOGalgvar, "$longmetric.res") *
            # AOG.visual(Scatter; markersize=5)
            AOG.visual(
                Beeswarm;
                markersize=5,
                # algorithm=PseudorandomJitter(; gap=0.2),
                algorithm=UniformJitter(; gap=0.5, width=0.3),
                alpha=0.5,
            )
        fig = AOG.draw(
            layers2 + layers1;
            axis=(;
                xticklabelrotation=pi / 4,
                ylabel=L"\textbf{Residual} ($%$(pretty_nolatex(longmetric))$)",
                xlabel="Algorithm variant",
            ),
        )
        display(fig)
        fpath = plotsdir(
            "analyse_finals",
            "checkmodelfit",
            dirname_out,
            savename("ResidualsPerAlgorithm", (;), "pdf"),
        )
        safesave(fpath, fig)
        @info "Wrote per-algorithm residual plot to $fpath ."
        println()
    end

    # Tail behavior: The Gamma assumption implies a specific skewness. Check
    # whether extreme observations appear more/less often than predicted.
    #
    # Probability integral transform (PIT). For each observation, compute where
    # it falls in its posterior predictive CDF. If the model is correct, these
    # values should be Uniform(0,1).
    #
    # https://avehtari.github.io/BDA_R_demos/demos_ch6/demo6_4.html
    #
    # Tail area probabilities of marginal predictive distributions, aka
    # probability integral transformation (PIT).
    #
    # pit[i] = mean(y_pred[:, i] .≤ y_obs[i]) counts what fraction of posterior
    # predictive samples fall below the observation. That's an empirical
    # estimate of F_i(y_obs[i]).
    #
    # If Y is drawn from a distribution with CDF F, then F(Y) ~ Uniform(0,1).
    # let pit_values = [mean(y_pred[:, i] .≤ y_obs[i]) for i in 1:length(y_obs)]
    #     fig = Figure()
    #     ax = Axis(fig[1, 1]; xlabel="Predictive quantile", ylabel="Count")
    #     nbins = 10
    #     hist!(ax, pit_values; bins=nbins)
    #     hlines!(ax, length(pit_values) / nbins; linestyle=:dash, color=:black)
    #     display(fig)
    #     fpath = plotsdir(
    #         "analyse_finals",
    #         "checkmodelfit",
    #         dirname_out,
    #         savename("PITGlobal", (;), "pdf"),
    #     )
    #     safesave(fpath, fig)
    #     @info "Wrote global PIT plot to $fpath ."
    #     println()
    # end

    # Also compute PIT histograms per-algorithm to check whether there are
    # differences that would skew my results too much.
    df_some[!, :y_pred] = eachrow(y_pred')
    df_some = sort(df_some, ["params.algorithm", "params.variant"])
    let row = 1, col = 1
        fig = Figure(figure_padding=10)
        for sdf in (@groupby df_some ["params.algorithm", "params.variant"])
            # for (alg, var) in
            #     eachrow(unique(@select df_some $"params.algorithm" $"params.variant"))
            if col > 4
                col = 1
                row += 1
            end

            alg, var = sdf[1, "params.algorithm"], sdf[1, "params.variant"]

            # ax = Axis(fig[1, 1]; xlabel="Predictive quantile", ylabel="Count")
            ax = Axis(fig[row, col]; title=L"%$alg %$var$$")
            pit_values = [
                mean(sdf[i, :y_pred] .≤ sdf[i, longmetric]) for
                i in 1:nrow(sdf)
            ]
            # For discrete distributions, might want to use:
            # pit_values = [
            #     let F_below = mean(sdf[i, :y_pred] .< sdf[i, longmetric]),
            #         F_at = mean(sdf[i, :y_pred] .≤ sdf[i, longmetric])

            #         F_below + rand() * (F_at - F_below)
            #     end for i in 1:nrow(sdf)
            # ]
            hist!(ax, pit_values; bins=0:0.1:1)
            hlines!(
                ax,
                length(pit_values) / 10;
                linestyle=:dash,
                color=:black,
            )

            col += 1
        end

        # Add global PIT to the facet since there is room for one more.
        let pit_values = [mean(y_pred[:, i] .≤ y_obs[i]) for i in 1:length(y_obs)]
            ax = Axis(fig[end, end], title="All variants")
            hist!(ax, pit_values; bins=0:0.1:1)
            hlines!(ax, length(pit_values) / 10; linestyle=:dash, color=:black)
        end

        # Add axis labels.
        ax = content(fig[end, 1])
        ax.xlabel = "Predictive quantile"
        ax.ylabel = "Count"

        display(fig)
        fpath = plotsdir(
            "analyse_finals",
            "checkmodelfit",
            dirname_out,
            savename("PITPerAlgorithm", (;), "pdf"),
        )
        safesave(fpath, fig)
        @info "Wrote per-algorithm PIT plot to $fpath ."
        println()
    end

    return nothing
end

"""
Plots for each of the predictor the residuals which are stored in `df_some[:,
rescol]`.

Metric is the name to put in the parentheses of the y axis label (will go
through `pretty` before being displayed).

`kwargs` are passed through to the `Axis` consturctor.
"""
function residualplots(
    df_some,
    rescol,
    metric;
    colorby=nothing,
    height=150,
    width=150,
    kwargs...,
)
    fig = Figure()
    row, col = 1, 1
    plts = Matrix{Any}(undef, 2, 2)
    # Check whether there are trends in residuals for each regressor (e.g.
    # nonlinearity I'm missing).
    for dgpprop in [
        "params.dgp.K",
        "params.dgp.DX",
        "params.dgp.rate_coverage_min",
        "params.dgp.K_sq_orth",
    ]
        if col > 2
            row += 1
            col = 1
        end
        xticks = unique(df_some[:, dgpprop])
        ax = Axis(
            fig[row, col];
            xticks,
            xlabel=pretty(Symbol(dgpprop[12:end])),
            height,
            width,
            kwargs...,
        )

        # Point cloud.
        scale = maximum(df_some[:, dgpprop]) - minimum(df_some[:, dgpprop])
        layer1 =
            AOG.data(df_some) *
            # AOG.mapping(dgpprop => (x -> x + randn() * 0.01 * scale), rescol) *
            # AOG.visual(Scatter; markersize=5)
            AOG.mapping(dgpprop, rescol) *
            AOG.visual(
                Beeswarm;
                markersize=5,
                # algorithm=PseudorandomJitter(; gap=0.2),
                algorithm=UniformJitter(; gap=0.5),
                alpha=0.5,
            )
        if !isnothing(colorby)
            layer1 *= AOG.mapping(; color=colorby)
        end

        # Show overall trend.
        layer2 =
            AOG.data(df_some) *
            AOG.mapping(dgpprop, rescol) *
            AOG.linear(; interval=nothing)
        # Less easy to read than linear().
        # AOG.visual(Scatter; marker=:hline, markersize=(20, 12))

        layers = layer1 + layer2
        # Have to log the output of draw! to be able to later add a legend.
        plts[row, col] = if !isnothing(colorby)
            AOG.draw!(ax, layers, AOG.scales(; Color=(; palette=:tab20));)
        else
            AOG.draw!(ax, layers)
        end

        col += 1
    end

    ax = content(fig[2, 1])
    ax.ylabel = L"\textbf{Residual} ($%$(pretty_nolatex(metric))$)"

    if !isnothing(color)
        AOG.legend!(fig[:, 3], plts[2, 1]; tellheight=false)
    end

    resize_to_layout!(fig)

    return fig
end

function instantiate_model(modelfun, df; kwargs...)
    # Ugly that I hardcode this, but gotta move fast.
    n_algvars = 11
    n_dgps = 160

    return modelfun(
        n_algvars,
        n_dgps,
        df.var"params.idx_algvar",
        df.var"params.idx_dgp",
        disallowmissing(df.var"params.algorithm"),
        coalesce.(df.var"params.alg.fixed.pop_size", 999),
        df.var"params.dgp.DX_std",
        df.var"params.dgp.K_std",
        df.var"params.dgp.rcm_std",
        df.var"params.dgp.K_sq_orth_std";
        kwargs...,
    )
end

function condition_model(model, y; ensureminimum=zero(y[1]))
    y = max.(y, ensureminimum)
    return model | (; y)
end

"""
Given a `df = loadfinals()` and a sample of predictive distribution location
parameters (`ret = returned(model_cond, chn)`), analyse whether the predictive
distribution locations and the observations of the metric are correlated.
"""
function analyse_pred_dist_loc(df, metric, ret; dirname_out)
    metric_longname = _config(metric).longname

    # Size (nrow(df))×8000.
    #
    # For each data point in y, a 8000-sample from the distribution over
    # locations, transformed to the original scale.
    @info "Getting location distribution sample for each observation … "
    loc = _config(metric).location
    nobs = length(getproperty(ret[1], loc))
    nsamples = length(ret)
    sample_loc = Matrix{Float64}(undef, nobs, nsamples)
    for i in eachindex(ret)
        sample_loc[:, i] = getproperty(ret[i], loc)
    end
    @info "Got it!"
    # Location of each distribution over locations (mean or median depends on
    # underlying model).
    #
    # E.g. for nrules, `exp.(r.log_μ)` gives me the median of the log-normal,
    # not the mean.  The mean would be exp.(r.log_μ .+ σ[idx_algvar].^2 ./ 2).
    # For diagnostics, median is arguably better anyway, just make sure to doc.
    #
    # Size (nrow(df)).
    location_loc = dropdims(mean(sample_loc; dims=2); dims=2)
    # Since the vectors are aligned, can simply add them to the DF.
    @transform! df :location_loc = location_loc
    @transform! df :transformed_obs = _config(metric).transform_obs.($metric_longname)

    display(@chain df begin
        @orderby $"params.algorithm" $"params.variant"
        @by Cols(groupby_algvar) :cor =
            cor(:transformed_obs, :location_loc)
    end)

    # AOG's linear() does not let me change color. Do the linear by hand.
    dflinear = let (x, y) = (:transformed_obs, :location_loc)
        dflinear = @chain df begin
            @by Cols(groupby_algvar) @astable begin
                :slope = cov($x, $y) / var($x)
                :intercept = mean($y) - :slope * mean($x)
            end
        end
    end
    layers =
        AOG.mapping(; layout=AOGalgvar) * (
            AOG.data(df) *
            # AOG.mapping(:location_loc, metric_longname; layout=AOGalgvar) *
            AOG.mapping(
                :transformed_obs => L"$%$(pretty_nolatex(metric_longname))$ (model-internal scale)",
                :location_loc => "Location of predictive distribution";
            ) *
            AOG.visual(Scatter; alpha=0.2) +
            AOG.data(dflinear) *
            AOG.mapping(:intercept, :slope) *
            AOG.visual(ABLines; color=:black)
        ) +
        AOG.mapping(0, 1) * AOG.visual(ABLines; color=:red, linestyle=:dash)

    fig = AOG.draw(layers; facet=(; linkxaxes=:none, linkyaxes=:none))
    display(fig)
    println()
    let fpath = plotsdir(
            "analyse_finals",
            "checkmodelfit",
            dirname_out,
            savename("PredLocation", (;), "pdf"),
        )
        safesave(fpath, fig)
        @info "Wrote to $fpath ."
    end
end
