# Copyright (C) 2025 David Pätzel <david.paetzel@posteo.de>
# SPDX-License-Identifier: GPL-3.0-only
using Accessors
using Arrow
using JLD2
using Random
using Turing

using AnalyseRSLBench

function DrWatson._wsave(filename, ch::Chains, args...; kwargs...)
    return save_object(filename, ch)
end

@model function genmodel(
    n_alg,
    n_dgp,
    idx_algvar,
    idx_dgp,
    DX_std,
    K_std,
    rcm_std,
    K_sq_orth_std;
    randeffs=:none,
    prior,
)
    # Algorithm-specific parameters.
    #
    # Modelling α[i] ~ Normal(μ_family[i], σ_family[i]) was shortly
    # considered but dropped for simplicity.
    α ~ filldist(Normal(prior.μ_α, prior.σ_α), n_alg)
    β_DX ~ filldist(Normal(0, 1), n_alg)
    β_K ~ filldist(Normal(0, 1), n_alg)
    β_rcm ~ filldist(Normal(0, 1), n_alg)

    # Shared curvature, added because posterior predictive checks showed
    # structure in residuals.
    # β_K2 ~ Normal(0, 1)
    # Per-algorithm curvature.
    β_K2 ~ filldist(Normal(0, 1), n_alg)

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
        β_K[idx_algvar] .* K_std .+ β_K2[idx_algvar] .* K_sq_orth_std .+
        β_rcm[idx_algvar] .* rcm_std .+ u[idx_dgp]

    μ = exp.(log_μ)
    μ_safe = max.(μ, 1e-10)

    # Algorithm-specific shape.
    ν ~ filldist(LogNormal(prior.μ_ν, prior.σ_ν), n_alg)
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
end

# See `analyse_prior("metrics.…")` for why these are sensible and weakly
# informative.
prior_mae = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=-1.0,
    σ_α=1.5,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_ν=4.0,
    σ_ν=1.0,
)
prior_mae2 = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=-1.0,
    σ_α=3.0,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_ν=4.0,
    σ_ν=2.0,
)

function _sample_mae(
    seedtrain,
    nsample,
    nchains;
    randeffs=:none,
    altprior=false,
)
    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-16 16:24.
    seed = 4012497519168110872

    metric = "metrics.test.abserr.y_pred_dgp.mean.mean"

    # Check whether the Gamma was parametrized correctly.
    @assert mean(Gamma(2.0, 3.0 / 2.0)) == 3.0

    return sample_model(
        "mae",
        genmodel,
        seed,
        metric,
        seedtrain,
        nsample,
        nchains;
        randeffs,
        prior=altprior ? prior_mae2 : prior_mae,
        altprior,
    )
end

# See `analyse_prior("metrics.dissim")` for why these are sensible and weakly
# informative.
prior_d0 = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=1,
    σ_α=1.5,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_ν=3,
    σ_ν=1,
)
prior_d02 = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=1.0,
    σ_α=3.0,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_ν=3.0,
    σ_ν=2.0,
)

function _sample_d0(
    seedtrain,
    nsample,
    nchains;
    randeffs=:none,
    altprior=false,
)
    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-21 17:14.
    seed = 860965128475033195

    metric = "metrics.dissim"

    return sample_model(
        "d0",
        genmodel,
        seed,
        metric,
        seedtrain,
        nsample,
        nchains;
        # Since the next smallest value is 0.019…, this is still by far small
        # enough (and less extreme on the log scale than 1e-10 or something).
        ensureminimum=1e-6,
        randeffs,
        prior=altprior ? prior_d02 : prior_d0,
        altprior,
    )
end

prior_sum_min_dgp2model = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=0.5,
    σ_α=1.0,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_ν=5.5,
    σ_ν=2.0,
)

prior_sum_min_dgp2model2 = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=0.5,
    σ_α=2.0,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_ν=5.5,
    σ_ν=4.0,
)

function _sample_sum_min_dgp2model(
    seedtrain,
    nsample,
    nchains;
    randeffs=:none,
    altprior=false,
)
    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-21 20:30.
    seed = 2156050004313247595

    metric = "metrics.dissim.sum_min_dgp2model"

    return sample_model(
        "sum_min_dgp2model",
        genmodel,
        seed,
        metric,
        seedtrain,
        nsample,
        nchains;
        # Since the next smallest value is 0.019…, this is still by far small
        # enough (and less extreme on the log scale than 1e-10 or something).
        ensureminimum=1e-6,
        randeffs,
        prior=altprior ? prior_sum_min_dgp2model2 : prior_sum_min_dgp2model,
        altprior,
    )
end

prior_sum_min_model2dgp = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=1.5,
    σ_α=1.0,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_ν=3.0,
    σ_ν=1.0,
)
prior_sum_min_model2dgp2 = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=1.5,
    σ_α=2.0,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_ν=3.0,
    σ_ν=2.0,
)

function _sample_sum_min_model2dgp(
    seedtrain,
    nsample,
    nchains;
    randeffs=:none,
    altprior=false,
)
    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-21 20:51.
    seed = 7982649321409081343

    metric = "metrics.dissim.sum_min_model2dgp"

    return sample_model(
        "sum_min_model2dgp",
        genmodel,
        seed,
        metric,
        seedtrain,
        nsample,
        nchains;
        # Since the next smallest value is 0.019…, this is still by far small
        # enough (and less extreme on the log scale than 1e-10 or something).
        ensureminimum=1e-6,
        randeffs,
        prior=altprior ? prior_sum_min_model2dgp2 : prior_sum_min_model2dgp,
        altprior,
    )
end

prior_nrules = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=3.0,
    σ_α=1.5,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_r=2.0,
    σ_r=1.0,
)

prior_nrules2 = (;
    # Prior for intercept is Normal(μ_α, σ_α).
    μ_α=3.0,
    σ_α=3.0,
    # Prior for algorithm dispersion is LogNormal(μ, σ).
    μ_r=2.0,
    σ_r=2.0,
)

@model function nrules_model(
    n_alg,
    n_dgp,
    idx_algvar,
    idx_dgp,
    DX_std,
    K_std,
    rcm_std,
    K_sq_orth_std;
    randeffs=:none,
    prior,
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
    α ~ filldist(Normal(prior.μ_α, prior.σ_α), n_alg)
    β_DX ~ filldist(Normal(0, 1), n_alg)
    β_K ~ filldist(Normal(0, 1), n_alg)
    β_rcm ~ filldist(Normal(0, 1), n_alg)

    # Shared curvature, added because posterior predictive checks (of the MAE
    # model) showed structure in residuals.
    # β_K2 ~ Normal(0, 1)
    # Per-algorithm curvature.
    β_K2 ~ filldist(Normal(0, 1), n_alg)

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
        β_K[idx_algvar] .* K_std .+ β_K2[idx_algvar] .* K_sq_orth_std +
        β_rcm[idx_algvar] .* rcm_std .+ u[idx_dgp]
    μ = exp.(log_μ)
    μ_safe = max.(μ, 1e-10)

    # Algorithm-specific shape.
    r ~ filldist(LogNormal(prior.μ_r, prior.σ_r), n_alg)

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
    altprior=false,
)
    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-21 12:42.
    seed = 5070998078605649144

    metric = "metrics.nrules_incldefault"

    prior = altprior ? prior_nrules2 : prior_nrules
    @reset prior.μ_r = lognormalmean

    return sample_model(
        "nrules",
        nrules_model,
        seed,
        metric,
        seedtrain,
        nsample,
        nchains;
        randeffs,
        prior,
        altprior,
    )
end
