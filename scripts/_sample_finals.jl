# Copyright (C) 2025 David Pätzel <david.paetzel@posteo.de>
# SPDX-License-Identifier: GPL-3.0-only
using Arrow
using JLD2
using Random
using ReverseDiff: ReverseDiff
using Turing

using AnalyseRSLBench

function DrWatson._wsave(filename, ch::Chains, args...; kwargs...)
    return save_object(filename, ch)
end

@model function mae_model(
    n_alg,
    n_dgp,
    idx_algvar,
    idx_dgp,
    DX_std,
    K_std,
    rcm_std,
    K_sq_std;
    obsmodel=:gamma,
    randeffs=:full,
)
    # Algorithm-specific parameters.
    #
    # See `overview(df, metric)` for why these are sensible and weakly
    # informative.
    #
    # Modelling α[i] ~ Normal(μ_family[i], σ_family[i]) was shortly
    # considered but dropped for simplicity.
    α ~ filldist(Normal(-1, 1.5), n_alg)
    β_DX ~ filldist(Normal(0, 1), n_alg)
    β_K ~ filldist(Normal(0, 1), n_alg)
    β_rcm ~ filldist(Normal(0, 1), n_alg)

    # Shared curvature, added because posterior predictive checks showed
    # structure in residuals.
    β_K2 ~ Normal(0, 1)

    # DGP random effects.
    if randeffs == :full
        # “Mathematically identical but much more difficult for the sampler.”
        # σ_u ~ Exponential(1)
        # u ~ filldist(Normal(0, σ_u), n_dgp)
        σ_u ~ Exponential(1)
        u_raw ~ filldist(Normal(0, 1), n_dgp)
        u = σ_u .* u_raw
    elseif randeffs == :none
        u = zeros(n_dgp)
    else
        error("nonexisting randeffs specified: $randeffs")
    end

    # Vectorized likelihood.
    log_μ =
        α[idx_algvar] .+ β_DX[idx_algvar] .* DX_std .+
        β_K[idx_algvar] .* K_std .+ β_K2 .* K_sq_std .+
        β_rcm[idx_algvar] .* rcm_std .+ u[idx_dgp]

    if obsmodel == :gamma
        μ = exp.(log_μ)
        μ_safe = max.(μ, 1e-10)

        # Algorithm-specific shape.
        ν ~ filldist(LogNormal(4, 1), n_alg)
        ν_safe = max.(ν, 1e-10)

        # Julia's Gamma is in shape+scale form: mean = shape × scale.
        # I first wrote this as:
        # y .~ Gamma.(ν_safe[idx_algvar], μ_safe ./ ν_safe[idx_algvar])
        # But since that is not supported any more, I should switch to
        # for i in eachindex(y, idx_algvar, μ_safe)
        #     ν_i = ν_safe[idx_algvar[i]]
        #     y[i] ~ Gamma(ν_i, μ_safe[i] / ν_i)
        # end
        # Or, even better since `product_distribution` may have better
        # gradients than a loop:
        ν_safe_idx = ν_safe[idx_algvar]
        y ~ product_distribution(Gamma.(ν_safe_idx, μ_safe ./ ν_safe_idx))
        return (; μ_safe, ν_safe)
    elseif obsmodel == :lognormal
        # Algorithm-specific shape.
        σ_obs ~ filldist(Exponential(1), n_alg)

        # May sample faster than Gamma.
        #
        # Equivalent to:
        # log_y = log.(y)
        # log_y .~ Normal.(log_μ, σ_obs[idx_algvar])
        y ~ product_distribution(LogNormal.(log_μ, σ_obs[idx_algvar]))
        return (; log_μ, σ_obs)
    else
        error("nonexisting obsmodel specified: $obsmodel")
    end
end

function _sample_mae(seedtrain, nsample, nchains, obsmodel, randeffs)
    # Obtained by a single call of `rand(Int)` on 2025-12-16 16:24.
    seed = 4012497519168110872

    metric = "metrics.test.abserr.y_pred_dgp.mean.mean"

    # Check whether the Gamma was parametrized correctly.
    @assert mean(Gamma(2.0, 3.0 / 2.0)) == 3.0

    return _sample_model(
        "mae",
        mae_model,
        seed,
        metric,
        seedtrain,
        nsample,
        nchains;
        obsmodel,
        randeffs,
    )
end

function _sample_model(
    label,
    modelfun,
    seed,
    metric,
    seedtrain,
    nsample,
    nchains;
    kwargs...,
)

    # Note down config at the start in case Git HEAD moves while this is
    # running.
    config = tag!(Dict(pairs((; seed, nsample, nchains, kwargs...))))

    df = loadfinals()

    @rsubset! df string($"params.run.seedtrain") == seedtrain

    n_algvars = length(unique(df.var"params.idx_algvar"))
    n_dgps = length(unique(df.var"params.idx_dgp"))

    @info "Model variant used for $metric:" kwargs...

    # Sometimes the type is Union{Missing,T} when it could and should be T,
    # presumably due to the MLflow/serialization steps.
    disallowmissing!(df, metric)

    # The conditioned model.
    model =
        modelfun(
            n_algvars,
            n_dgps,
            df.var"params.idx_algvar",
            df.var"params.idx_dgp",
            df.var"params.dgp.DX_std",
            df.var"params.dgp.K_std",
            df.var"params.dgp.rcm_std",
            df.var"params.dgp.K_sq_std";
            kwargs...,
        ) | (; y=df[:, metric],)

    chain = sample(
        Random.Xoshiro(seed),
        model,
        # NUTS() means NUTS(-1, 0.65; kwargs...)
        #
        # NUTS default n_adapts (used when -1) (i.e. number of warmup samples)
        # is: min(1000, N ÷ 2). However, preliminary testing showed that I
        # should be fine with warmup as short as 250.
        #
        # NUTS default δ (i.e. target acceptance rate) is: 0.65.
        NUTS(
            min(300, nsample ÷ 2),
            0.65;
            # “Pre-recorded tapes should only be used if you are absolutely
            # certain that the sequence of operations performed in your code
            # does not change between different executions of your model.” I AM
            # absolutely certain, look at my model.
            adtype=AutoReverseDiff(true),
        ),
        MCMCThreads(),
        nsample,
        nchains,
    )

    fpath = datadir(
        "20-algorithms",
        "sample_finals",
        savename("chains_$label", config, "jld2"),
    )
    safesave(fpath, chain)
    @info "Wrote chains to $fpath."

    if false
        @info "Performing MAP estimate …"
        map_est = maximum_a_posteriori(model)
        @info "Completed MAP estimate."

        fpath = datadir(
            "20-algorithms",
            "sample_finals",
            savename("map_$label", config, "jld2"),
        )
        safesave(fpath, map_est)
        @info "Wrote MAP estimate to $fpath."
    end

    return nothing
end

@model function nrules_model(
    n_alg,
    n_dgp,
    idx_algvar,
    idx_dgp,
    DX_std,
    K_std,
    rcm_std,
    K_sq_std;
    randeffs=:none,
    lognormalmean=2,
)
    # Algorithm-specific parameters.
    #
    # See `overview(df, metric)` for why these are sensible and weakly
    # informative.
    #
    # Modelling α[i] ~ Normal(μ_family[i], σ_family[i]) was shortly
    # considered but dropped for simplicity.
    #
    # The per-algorithm means of the observed Ks are in ~[5, 60] with a median
    # of 20. Since this is on the log scale, α=3 means a median of exp(3)≈21.
    # To confirm:
    # julia> quantile.(Ref(exp.(rand(Normal(3, 1.5), 10000))), [0.05, 0.25, 0.5, 0.75, 0.95])
    # 5-element Vector{Float64}:
    #    1.7402432147191829
    #    7.173325591741652
    #   20.353693067468747
    #   56.69364095431408
    #  225.0173001864069
    α ~ filldist(Normal(3, 1.5), n_alg)
    β_DX ~ filldist(Normal(0, 1), n_alg)
    β_K ~ filldist(Normal(0, 1), n_alg)
    β_rcm ~ filldist(Normal(0, 1), n_alg)

    # Shared curvature, added because posterior predictive checks (of the MAE
    # model) showed structure in residuals.
    β_K2 ~ Normal(0, 1)

    # DGP random effects.
    if randeffs == :full
        # “Mathematically identical but much more difficult for the sampler.”
        # σ_u ~ Exponential(1)
        # u ~ filldist(Normal(0, σ_u), n_dgp)
        σ_u ~ Exponential(1)
        u_raw ~ filldist(Normal(0, 1), n_dgp)
        u = σ_u .* u_raw
    elseif randeffs == :none
        u = zeros(n_dgp)
    else
        error("nonexisting randeffs specified: $randeffs")
    end

    # Vectorized likelihood.
    log_μ =
        α[idx_algvar] .+ β_DX[idx_algvar] .* DX_std .+
        β_K[idx_algvar] .* K_std .+ β_K2 .* K_sq_std +
        β_rcm[idx_algvar] .* rcm_std .+ u[idx_dgp]
    μ = exp.(log_μ)
    μ_safe = max.(μ, 1e-10)

    # Algorithm-specific shape.
    r ~ filldist(LogNormal(lognormalmean, 1), n_alg)

    # Mean of NegativeBinomial is r(1-p)/p.
    # @assert mean(NegativeBinomial(3, 0.3)) == 3 * (1 - 0.3) / 0.3
    # Ergo to get mean μ given fixed r:
    # μ = r(1-p)/p
    # ⇒ μp = r(1-p)
    # ⇒ μp = r - pr
    # ⇒ μp + pr = r
    # ⇒ p (μ + r) = r
    # ⇒ p = r / (μ + r)
    p = r[idx_algvar] ./ (r[idx_algvar] .+ μ_safe)
    y ~ product_distribution(NegativeBinomial.(r[idx_algvar], p))

    return (; μ, r, p, α, u)
end

function _sample_nrules(
    seedtrain,
    nsample,
    nchains;
    randeffs=:none,
    lognormalmean=2,
)
    # Obtained by a single call of `rand(Int)` on 2025-12-21 12:42.
    seed = 5070998078605649144

    metric = "metrics.nrules_incldefault"

    return _sample_model(
        "nrules",
        nrules_model,
        seed,
        metric,
        seedtrain,
        nsample,
        nchains;
        randeffs,
        lognormalmean,
    )
end
