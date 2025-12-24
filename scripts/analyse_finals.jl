# Copyright (C) 2025 David Pätzel <david.paetzel@posteo.de>
# SPDX-License-Identifier: GPL-3.0-only
using Dates
using Distributions
using JLD2
using LinearAlgebra
using Random
using StatsBase
using Turing

using AlgebraOfGraphics: AlgebraOfGraphics
const AOG = AlgebraOfGraphics
using CairoMakie
using KittyTerminalImages
using LaTeXStrings
using PlotUtils

using AnalyseRSLBench

include("_sample_finals.jl")

groupby_grid =
    ["params.dgp.DX", "params.dgp.K", "params.dgp.rate_coverage_min"]

groupby_dgp = [
    # Keep these.
    "params.dgp.DX",
    "params.dgp.K",
    "params.dgp.rate_coverage_min",
    "params.dgp.rate_coverage",
    "params.dgp.rate_overlap",
    # Group by these.
    "params.dgp.sha_condset",
    "params.dgp.seeddgp",
]

groupby_algvar = ["params.algorithm", "params.variant"]

groupby_run = [
    "params.run.idx_rep"
    "params.run.seedtrain"
]

AOGalgvar = ("params.algorithm", "params.variant") => ((a, v) -> "$a $v")

function DrWatson._wsave(filename, fig::Figure, args...; kwargs...)
    return CairoMakie.save(filename, fig)
end

function DrWatson._wsave(filename, str::String, args...; kwargs...)
    return open(filename, "w") do io
        return write(io, str)
    end
end

"""
`df` is the run data that the statistical model was conditioned on.

`chn` is the `Chains` object obtained from sampling the model.

`metric` is a label used in the file names.
"""
function diagnostics(df, chn, metric)
    _rhat = string(summarystats(summarystats(chn)[:, :rhat]))
    @info "rhat statistics for $metric\n" * _rhat
    ess_bulk = string(summarystats(summarystats(chn)[:, :ess_bulk]))
    @info "ess_bulk statistics for $metric\n" * ess_bulk
    ess_tail = string(summarystats(summarystats(chn)[:, :ess_tail]))
    @info "ess_tail statistics for $metric\n" * ess_tail
    fpath = datadir(
        "analyse_finals",
        "checkmodelfit",
        savename("diagnostics", (; metric), "txt"),
    )
    safesave(fpath, join([_rhat, ess_bulk, ess_tail], "\n\n"))
    println("Wrote rhat/ESS diagnostics to $fpath .")

    params = MCMCChains.names(chn, :parameters)
    fig = _mytraceplot(chn, _sample_by_prefix(params, 3))
    display(fig)
    fpath = plotsdir(
        "analyse_finals",
        "checkmodelfit",
        savename("traceplot", (; metric), "pdf"),
    )
    safesave(fpath, fig)
    @info "Wrote traceplots to $fpath ."
    println()

    return nothing
end

function analyse_prior(metric; transform=identity, reload=false)
    set_mytheme!()

    df = loadfinals(; reload)

    @rtransform! df $metric = transform($metric)

    # Show an overview for rough prior range calibration.
    overview(df, metric)

    # Display total runtime.
    display(
        @chain df begin
            @rsubset string($"params.run.seedtrain") == "100"
            @rtransform $"d" = Dates.value($"duration")
            @combine $"Σ_seedtrain=100 duration" =
                Dates.canonicalize(Millisecond(div(sum($"d"), 45)))
        end
    )

    begin
        @info "How bad is it to not model the 160 per-DGP random effects?"
        # Variation in MAE between the 5 DGPs per grid cell.
        display(
            @chain df begin
                @by Cols(groupby_dgp) begin
                    :μ = mean($metric)
                end
                @by Cols(groupby_grid) begin
                    :σ_within_grid_point = std(:μ)
                end
                @combine :mean_σ_within_grid_point =
                    mean(:σ_within_grid_point)
            end
        )
        # Variation in MAE across all DGPs.
        display(@chain df begin
            @by Cols(groupby_dgp) begin
                :μ = mean($metric)
            end
            @combine begin
                :μ_global = mean(:μ)
                :σ_global = std(:μ)
            end
        end)
    end

    layers =
        AOG.data(@chain df begin
            @by Cols(groupby_algvar..., groupby_dgp...) begin
                :μ = mean($metric)
            end
        end) *
        AOG.mapping(:μ; layout=AOGalgvar) *
        # AOG.visual(Scatter)
        # AOG.density()
        AOG.histogram(; bins=15, datalimits=extrema)
    fig = AOG.draw(layers; facet=(; linkxaxes=:none, linkyaxes=:none))
    display(fig)
    println()

    return nothing
end

nrules_alternative_priors = [
    "chains_nrules_gitcommit=020f30379a4151ce0c19a298676500ab3b0b6e9f-dirty_lognormalmean=3_nchains=4_nsample=2000_randeffs=none_seed=5070998078605649144.jld2",
    "chains_nrules_gitcommit=020f30379a4151ce0c19a298676500ab3b0b6e9f-dirty_lognormalmean=4_nchains=4_nsample=2000_randeffs=none_seed=5070998078605649144.jld2",
]

function config(metric)
    return Dict(
        "mae" => (;
            fname_chain="chains_mae_" *
                        "gitcommit=75a4875d2c5d42e4503d3ecbe124308c860e7301-dirty_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=4012497519168110872.jld2",
            longname="metrics.test.abserr.y_pred_dgp.mean.mean",
            kwargs=(; randeffs=:none, prior=prior_mae),
            modelfun=genmodel,
        ),
        "nrules" => (;
            fname_chain="chains_nrules_" *
                        "gitcommit=020f30379a4151ce0c19a298676500ab3b0b6e9f-dirty_" *
                        "lognormalmean=2_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=5070998078605649144.jld2",
            longname="metrics.nrules_incldefault",
            kwargs=(; randeffs=:none, prior=prior_nrules),
            modelfun=nrules_model,
        ),
        "d0" => (;
            fname_chain="chains_d0_" *
                        "gitcommit=75a4875d2c5d42e4503d3ecbe124308c860e7301-dirty_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=860965128475033195.jld2",
            longname="metrics.dissim",
            kwargs=(; randeffs=:none, prior=prior_d0),
            modelfun=genmodel,
        ),
        "sum_min_dgp2model" => (;
            fname_chain="chains_sum_min_dgp2model_" *
                        "gitcommit=75a4875d2c5d42e4503d3ecbe124308c860e7301-dirty_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=2156050004313247595.jld2",
            longname="metrics.dissim.sum_min_dgp2model",
            kwargs=(; randeffs=:none, prior=prior_sum_min_dgp2model),
            modelfun=genmodel,
        ),
        "sum_min_model2dgp" => (;
            fname_chain="chains_sum_min_model2dgp_" *
                        "gitcommit=75a4875d2c5d42e4503d3ecbe124308c860e7301-dirty_" *
                        "nchains=4_" *
                        "nsample=2000_" *
                        "randeffs=none_" *
                        "seed=7982649321409081343.jld2",
            longname="metrics.dissim.sum_min_model2dgp",
            kwargs=(; randeffs=:none, prior=prior_sum_min_dgp2model),
            modelfun=genmodel,
        ),
    )[metric]
end

function checkmodelfit(df, metric)
    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-23 15:42.
    rng = Random.Xoshiro(2113827501564185384)

    cfg = config(metric)
    fpath = "data/20-algorithms/sample_finals/" * cfg.fname_chain
    chn = load_object(fpath)

    diagnostics(df, chn, metric)

    # Subsample a couple of rows from `df`, kinda stratified.
    df_some = @chain df begin
        shuffle(rng, _)
        @groupby Cols(
            # "params.algorithm",
            groupby_algvar...,
            "params.dgp.DX",
            "params.dgp.K",
        )
        combine(_, x -> first(x, 10))
        # Use this for faster prototyping.
        # combine(_, x -> first(x, 2))
    end

    n_algvars = length(unique(df.var"params.idx_algvar"))
    n_dgps = length(unique(df.var"params.idx_dgp"))

    # For each row in the original data, get a distribution over `y`
    # according to the model.
    @info "Sampling from posterior predictive distribution …"
    chn_pred = predict(
        rng,
        cfg.modelfun(
            n_algvars,
            n_dgps,
            df_some.var"params.idx_algvar",
            df_some.var"params.idx_dgp",
            df_some.var"params.dgp.DX_std",
            df_some.var"params.dgp.K_std",
            df_some.var"params.dgp.rcm_std",
            df_some.var"params.dgp.K_sq_orth_std";
            cfg.kwargs...,
        ),
        chn,
    )
    @info "Got sample from posterior predictive distribution."

    ppc(df_some, chn_pred, metric)

    return nothing
end

function checkmodelfit(df=loadfinals())
    set_mytheme!()

    for metric in ["nrules", "mae", "d0"]
        checkmodelfit(df, metric)
    end
end

function allananalyses(; reload=false)
    set_mytheme!()

    df = loadfinals(; reload)

    checkmodelfit(df)

    analyse_d0_parts(df)

    analyse_prior_sens(df)

    return nothing
end

function analyse_prior_sens(df)
    @warn "Prior sensitivity analysis not implemented yet!"
end

function _checkdispersion(df, metric="metrics.nrules_incldefault")
    @info "Distribution of CV values for each algvar×DGP combination for $metric:"
    let df = @chain df begin
            @by Cols(groupby_dgp, groupby_algvar) @astable begin
                :μ = mean($metric)
                :σ = std($metric)
                :CV = :σ ./ :μ
            end
        end

        # Plot with Poisson reference
        fig = Figure()
        ax = Axis(fig[1, 1]; xlabel="Cell mean", ylabel="CV")
        scatter!(ax, df.μ, df.CV; alpha=0.3)
        μ_range = LinRange(0, maximum(df.μ), 100)
        lines!(ax, μ_range, 1 ./ sqrt.(μ_range); color=:red, label="Poisson")
        axislegend(ax)
        display(fig)
        println()
    end
end

function overview(df, metric)
    println("Pooled statistics of $metric:")
    display(summarystats(df[:, metric]))
    println()

    display(@by df ["params.idx_algvar"] :metric_mean = mean($metric))
    println()

    println(
        "Mean SD per grid cell: ",
        mean(
            (@by df groupby_grid $"std_per_grid_cell" =
                std($metric)).std_per_grid_cell,
        ),
    )
    println()

    let incellcv =
            (@by df Cols(groupby_algvar, groupby_dgp) $"out" =
                std($metric) / mean($metric)).out
        println("Summary stats of CV of all DGP×Algvar combos")
        display(summarystats(incellcv))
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

function plot_coef(chn, prefix)
    params =
        filter(x -> startswith(string(x), prefix), names(chn, :parameters))
    fig = Figure(; size=(600, 400))
    ax = Axis(fig[1, 1]; xlabel="Coefficient", ylabel="Algorithm")
    for (i, p) in enumerate(params)
        samples = vec(chn[:, p, :].data)
        q = quantile(samples, [0.025, 0.5, 0.975])
        scatter!(ax, [q[2]], [i]; color=:black)
        rangebars!(ax, [i], [q[1]], [q[3]]; direction=:x)
    end
    ax.yticks = (1:length(params), string.(params))
    return fig
end

function analyse_d0_parts(df)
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

"""
A couple of things directly applied to the data to get a rough grip on what's
there.
"""
function empirical_stuff(df)

    # Do the K-slopes differ by DX? If not, then does not make sense to add K-DX
    # interactions to the model.
    layers =
        AOG.data(
            @chain df begin
                @by Cols(groupby_algvar..., ["params.dgp.DX", "params.dgp.K"]) begin
                    :μ = mean($"metrics.test.abserr.y_pred_dgp.mean.mean")
                end
            end
        ) *
        AOG.mapping(;
            layout="params.dgp.DX" => AOG.nonnumeric,
            # color="params.dgp.rate_coverage_min" => AOG.nonnumeric,
        ) *
        AOG.mapping("params.dgp.K", "μ") *
        (AOG.visual(Scatter) + AOG.linear())
    fig = AOG.draw(layers)
    display(fig)
    println()

    return nothing
end

# Analysis 1: Look at SD across algorithms. If meaningfully nonzero,
# there is variance.
function plot_sd_cross_algs(chn, coef)
    dfchn = DataFrame(chn)
    uiae = @chain dfchn begin
        @rselect begin
            :SD_coef = std(values(AsTable(Cols(Regex("$coef")))))
        end
    end
    return density(uiae.SD_coef)
end

"""
Posterior predictive checks.
"""
function ppc(df_some, chn_pred, metric)
    longmetric = config(metric).longname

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
    let config = Dict(pairs((; metric)))
        tag!(config)
        fpath = datadir(
            "analyse_finals",
            "checkmodelfit",
            savename("Coverage", config, "txt"),
        )
        safesave(fpath, strcoverage)
    end

    # Use medians of the output distributions as predictors for the next checks.
    y_pred_med = median.(eachcol(y_pred))
    # Compute residuals.
    @transform! df_some $"$longmetric.res" = y_pred_med .- $longmetric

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

    let config = Dict(pairs((; metric)))
        tag!(config)
        fpath = plotsdir(
            "analyse_finals",
            "checkmodelfit",
            savename("Residuals", config, "pdf"),
        )
        safesave(fpath, fig)
        @info "Wrote residual plot to $fpath ."
    end
    display(fig)
    println()

    for alg in unique(df_some.var"params.algorithm")
        fig = residualplots(
            (@rsubset df_some $"params.algorithm" == alg),
            "$longmetric.res",
            "$longmetric";
        )
        let config = Dict(pairs((; metric, alg)))
            tag!(config)
            fpath = plotsdir(
                "analyse_finals",
                "checkmodelfit",
                savename("Residuals", config, "pdf"),
            )
            safesave(fpath, fig)
            @info "Wrote residual plot to $fpath ."
        end
        @info "Residuals for $alg alone:"
        display(fig)
        println()
    end

    # Residuals by algorithm: Box plots of residuals grouped by algorithm. If
    # one algorithm has systematically biased predictions, the model is missing
    # something algorithm-specific.
    layers =
        AOG.data(@orderby df_some $"params.algorithm") *
        AOG.mapping(AOGalgvar, "$longmetric.res") *
        AOG.visual(BoxPlot)
    fig = AOG.draw(
        layers;
        axis=(;
            xticklabelrotation=pi / 4,
            ylabel=L"\textbf{Residual} ($%$(pretty_nolatex(longmetric))$)",
            xlabel="Algorithm variant",
        ),
    )
    display(fig)
    let config = Dict(pairs((; metric)))
        tag!(config)
        fpath = plotsdir(
            "analyse_finals",
            "checkmodelfit",
            savename("ResidualsPerAlgorithm", config, "pdf"),
        )
        safesave(fpath, fig)
        @info "Wrote per-algorithm residual plot to $fpath ."
    end
    println()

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
    let pit_values = [mean(y_pred[:, i] .≤ y_obs[i]) for i in 1:length(y_obs)]
        fig = Figure()
        ax = Axis(fig[1, 1]; xlabel="Predictive quantile", ylabel="Count")
        nbins = 10
        hist!(ax, pit_values; bins=nbins)
        hlines!(ax, length(pit_values) / nbins; linestyle=:dash, color=:black)
        display(fig)
        let config = Dict(pairs((; metric)))
            tag!(config)
            fpath = plotsdir(
                "analyse_finals",
                "checkmodelfit",
                savename("PITGlobal", config, "pdf"),
            )
            safesave(fpath, fig)
            @info "Wrote global PIT plot to $fpath ."
        end
        println()
    end

    # Also compute PIT histograms per-algorithm to check whether there are
    # differences that would skew my results too much.
    df_some[!, :y_pred] = eachrow(y_pred')
    df_some = sort(df_some, "params.algorithm")
    let row = 1, col = 1
        fig = Figure()
        for sdf in (@groupby df_some ["params.algorithm", "params.variant"])
            # for (alg, var) in
            #     eachrow(unique(@select df_some $"params.algorithm" $"params.variant"))
            if col > 4
                col = 1
                row += 1
            end

            alg, var = sdf[1, "params.algorithm"], sdf[1, "params.variant"]

            # ax = Axis(fig[1, 1]; xlabel="Predictive quantile", ylabel="Count")
            ax = Axis(fig[row, col]; title="$alg $var")
            pit_values = [
                mean(sdf[i, :y_pred] .≤ sdf[i, longmetric]) for
                i in 1:nrow(sdf)
            ]
            nbins = 10
            hist!(ax, pit_values; bins=nbins)
            hlines!(
                ax,
                length(pit_values) / nbins;
                linestyle=:dash,
                color=:black,
            )

            col += 1
        end
        display(fig)
        let config = Dict(pairs((; metric)))
            tag!(config)
            fpath = plotsdir(
                "analyse_finals",
                "checkmodelfit",
                savename("PITPerAlgorithm", config, "pdf"),
            )
            safesave(fpath, fig)
            @info "Wrote per-algorithm PIT plot to $fpath ."
        end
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
            AOG.mapping(dgpprop => (x -> x + randn() * 0.01 * scale), rescol) *
            AOG.visual(Scatter; markersize=5)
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
