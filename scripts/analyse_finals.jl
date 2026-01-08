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
using SwarmMakie

using AnalyseRSLBench

include("_sample_finals.jl")
include("_config.jl")
include("_parse_chain_fname.jl")
include("_checkmodelfit.jl")
include("_analyse_coefs.jl")
include("_analyse_ranks.jl")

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

AOGalgvar =
    ("params.algorithm", "params.variant") =>
    # Hack: Add a math open/close at the end to interpret the rest as
    # not-math-unless explicitly within $$.
        ((a, v) -> LaTeXString("$a $v\$\$"))

function allanalyses(; reload=false)
    set_mytheme!()

    df = loadfinals(; reload)

    @info "Convergence checks:"
    display(@chain df begin
        @rsubset $"params.algorithm" != "DT"
        @groupby ["params.algorithm", "params.variant"]
        @combine begin
            $"med" = median($"metrics.convscore")
            $"q08" = quantile($"metrics.convscore", 0.8)
            $"q09" = quantile($"metrics.convscore", 0.9)
        end
        sort
    end)

    # analyse_prior(…)

    if confirm("Run model checks?")
        checkmodelfit(df)
    end

    for metric in ["mae", "nrules", "d0"]
        analyse_coefs(df, metric)
    end

    for metric in ["mae", "nrules", "d0"]
        analyse_ranks(df, metric)
    end

    if confirm("Run d0 part analyses?")
        analyse_d0_parts(df)
    end

    if confirm("Perform prior sensitivity analysis?")
        analyse_prior_sens(df)
    end

    return nothing
end

function _implied_phi(n, μ, cv)
    cv² = cv^2
    a = 1 - μ / n
    return (a * n - cv² * μ) / (cv² * μ - a)
end

"""
A couple of helpers I used while constructing the models.
"""
function modelling(; reload=false)
    df = loadfinals(; reload)

    @info "Does XCSF hit its pop_size limit often enough to warrant explicit modelling?"
    (@chain df begin
        @rtransform begin
            :atcap =
                $"params.alg.fixed.pop_size" + 1 ==
                $"metrics.nrules_incldefault"
            :top20perc =
                $"metrics.nrules_incldefault" >
                $"params.alg.fixed.pop_size" * 0.8
        end
        @by ["params.variant"] begin
            :μatcap = mean(:atcap)
            :μtop20perc = mean(:top20perc)
        end
    end) |> display

    @info "How deterministic is CART? Look at per-DGP×variant SD:"
    (@chain df begin
        @rsubset $"params.algorithm" == "DT"
        @by Cols(groupby_dgp, groupby_algvar) begin
            :sd = std($"metrics.nrules_incldefault")
        end
        getproperty(:sd)
    end) |>
    summarystats |>
    display

    return nothing
end

"""
This was used to get roughly correct ranges for weakly informative priors.

Also to understand the impact of not modelling the 160 random effects.
"""
function analyse_prior(metric; transform=identity, reload=false)
    set_mytheme!()

    df = loadfinals(; reload)

    @rtransform! df $metric = transform($metric)

    # Show an overview for rough prior range calibration.
    _overview(df, metric)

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

function _overview(df, metric)
    println("Pooled statistics of $metric:")
    display(summarystats(df[:, metric]))
    println()

    display(@by df ["params.idx_algvar"] :metric_mean = mean($metric))
    println()

    display(
        summarystats(
            (@by df ["params.idx_algvar"] :metric_mean =
                mean($metric)).metric_mean,
        ),
    )
    println()

    println(
        "Mean SD per grid cell: ",
        mean(
            (@by df groupby_grid $"std_per_grid_cell" =
                std($metric)).std_per_grid_cell,
        ),
    )
    println()

    let incellcv = (@by df Cols(groupby_algvar, groupby_dgp) $"CV" =
            std($metric) / mean($metric))
        println("Summary stats of CV of all DGP×Algvar combos")
        display(summarystats(incellcv.CV))

        let df = @chain df begin
                @by Cols(groupby_algvar, groupby_dgp, "params.alg.fixed.pop_size") @astable begin
                    # Means are required for NegBin model.
                    $"mean" = mean($metric)
                    $"CV" = std($metric) / mean($metric)
                    # For NegBin model.
                    $"implied_r" = 1 / (($"CV")^2 - 1 / $"mean")
                    # For LogNormal model.
                    $"implied_σ" = std(log.($metric))
                end
                @rtransform begin
                    # For BetaBin model
                    $"implied_phi" = _implied_phi(
                        $"params.alg.fixed.pop_size",
                        $"mean",
                        $"CV",
                    )
                end
            end
            println(
                "Summary stats of CV per algvar (mean over algvar×DGP summaries)",
            )
            display(sort(@by df Cols(groupby_algvar) begin
                $"CV.median" = median($"CV")
                $"CV.mean" = mean($"CV")
                $"mean.median" = median($"mean")
                $"mean.mean" = mean($"mean")
                # $"implied_r.median" = median($"implied_r")
                # $"implied_r.mean" = mean($"implied_r")
                # $"implied_phi.median" = median($"implied_phi")
                # $"implied_phi.mean" = mean($"implied_phi")
                $"implied_σ.median" = median($"implied_σ")
                $"implied_σ.mean" = mean($"implied_σ")
            end))
        end
    end

    return nothing
end

function analyse_prior_sens(df)
    @warn "Prior sensitivity analysis not implemented yet!"
end

function analyse_d0(df)
    @rtransform! df $"metrics.dissim.alt" =
        (
            $"metrics.dissim.sum_min_dgp2model" / $"params.dgp.K" +
            $"metrics.dissim.sum_min_model2dgp" /
            $"metrics.nrules_incldefault"
        ) / 2

    @show count(==(0), df.var"metrics.dissim")
    @show count(==(0), df.var"metrics.dissim") / nrow(df)

    display(
        @chain df begin
            @by Cols(groupby_algvar) @astable begin
                $"metrics.dissim==0" = count(==(0), $"metrics.dissim")
                $"total" = length($"metrics.dissim")
                $"rate metrics.dissim==0" = $"metrics.dissim==0" ./ $"total"
            end
        end
    )

    # Did that in the model as well.
    @rtransform! df $"metrics.dissim" = max($"metrics.dissim", 1e-6)

    layers = AOG.data(df) * AOG.mapping("metrics.dissim") * AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping("metrics.dissim"; layout=AOGalgvar) *
        AOG.histogram(; bins=30)
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping("metrics.dissim.alt"; layout=AOGalgvar) *
        AOG.histogram()
    fig = AOG.draw(layers)
    display(fig)
    println()

    layers =
        AOG.data(sort(df, ["params.algorithm"])) *
        AOG.mapping("metrics.dissim" => log; layout=AOGalgvar) *
        AOG.histogram(; bins=30)
    fig = AOG.draw(layers)
    display(fig)
    println()

    return nothing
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

function summarize_cols(df, transforms::Vector{Pair{String,Function}})
    colnames = names(df)
    rows = [
        (;
            column=col,
            (Symbol(label) => f(df[:, col]) for (label, f) in transforms)...,
        ) for col in colnames
    ]
    return DataFrame(rows)
end
