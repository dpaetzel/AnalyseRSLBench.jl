# Copyright (C) 2025 David Pätzel <david.paetzel@posteo.de>
# SPDX-License-Identifier: GPL-3.0-only

# Factor is how much to perturb (in SDs of the parameter's prior). Perturb
# enough to yield different starting points for chains but keep it small
# enough to stay within the high-probability region.
init_params = [
    perturb(
        seed + i,
        map_est.values.array,
        scales_model_mae(n_algvars, n_dgps);
        factor=0.2,
    ) for i in 1:nchains
]

chain = sample(
    model,
    NUTS(10, 0.65; adtype=AutoReverseDiff(true)),
    MCMCThreads(),
    10,
    4;
    init_params,
)

# Obtained by `rand(Int)` on 2025-12-16 12:41.
# seed = 710742859211811692
# If you want to init the chains using the init params directly:
# init_params = [make_init(seed + i, n_algvars, n_dgps) for i in 1:nchains]
# initial_params = make_init(seed, n_algvars, n_dgps)

"""
Rough scales for perturbing `model_mae` parameter vectors (e.g. perturb MAP
estimates for initializing chains).
"""
scales_model_mae(n_algvars, n_dgps) = vcat(
    fill(1.5, n_algvars),   # α
    fill(1.0, n_algvars),   # β_DX
    fill(1.0, n_algvars),   # β_K
    fill(1.0, n_algvars),   # β_rcm
    1.0,                    # σ_u
    fill(1.0, n_dgps),      # u_raw
    fill(20.0, n_algvars),  # ν (LogNormal(4,1) has wide spread)
)

"""
Perturb parameter vector `param` by adding `Normal.(0, scales)`.
"""
function perturb(seed, params, scales; factor=0.2)
    rng = Random.Xoshiro(seed)
    return params .+ rand.(rng, Normal.(0, scales .* factor))
end

# For a single chain, this may be reasonable.
init_params_single = vcat(
    fill(-1.0, n_algvars),     # α
    fill(0.0, n_algvars),      # β_DX
    fill(0.0, n_algvars),      # β_K
    fill(0.0, n_algvars),      # β_rcm
    1.0,                   # σ_u
    fill(0.0, n_dgps),      # u_raw
    fill(50.0, n_algvars),     # ν
)

function make_init(seed, n_algvars, n_dgps)
    rng = Random.Xoshiro(seed)
    return vcat(
        randn(rng, n_algvars) .* 0.5 .- 1,  # α near -1
        randn(rng, n_algvars) .* 0.3,       # β_DX near 0
        randn(rng, n_algvars) .* 0.3,       # β_K as well
        randn(rng, n_algvars) .* 0.3,       # β_rcm as well
        1.0,                                # σ_u
        randn(rng, n_dgps) .* 0.1,          # u_raw
        rand(rng, n_algvars) .* 40 .+ 10,   # ν in [10, 50]
    )
end

"""
Analyse chains that I only have as a DataFrame.
"""
function analyse_legacy(df)
    Main.@infiltrate
    error("Infiltrated")

    # Pivot to 3D array: iterations × params × chains
    param_cols = names(df, Not("chain", "iteration"))
    n_iter = 600
    n_chains = 4
    n_params = length(param_cols)
    arr = Array{Float64}(undef, n_iter, n_params, n_chains)
    for c in 1:n_chains
        sub = @rsubset df $"chain" == c
        arr[:, :, c] .= Matrix(sub[:, param_cols])
    end
    chn = Chains(arr, param_cols)

    chn[:, :, 1]

    return nothing
end

@model function K_model(
    y,
    idx_algvar,
    idx_dgp,
    DX_std,
    K_std,
    rcm_std,
    n_alg,
    n_dgp;
    prioronly=false,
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

    # DGP random effects.
    # “Mathematically identical but much more difficult for the sampler.”
    # σ_u ~ Exponential(1)
    # u ~ filldist(Normal(0, σ_u), n_dgp)
    σ_u ~ Exponential(1)
    u_raw ~ filldist(Normal(0, 1), n_dgp)
    u = σ_u .* u_raw

    # Vectorized likelihood.
    log_μ =
        α[idx_algvar] .+ β_DX[idx_algvar] .* DX_std[idx_dgp] .+
        β_K[idx_algvar] .* K_std[idx_dgp] .+
        β_rcm[idx_algvar] .* rcm_std[idx_dgp] .+ u[idx_dgp]
    μ = exp.(log_μ)

    # Algorithm-specific shape.
    r ~ filldist(LogNormal(2, 1), n_alg)

    # Need to deactivate the y-line if I don't want to pass y.
    if !prioronly
        p = r[idx_algvar] ./ (r[idx_algvar] .+ μ)
        y .~ NegativeBinomial.(r[idx_algvar], p)
    end

    return (; μ, r, α, u)
end

function _sample_K(seedtrain, nsample, nchains)
    df = loadfinals()

    @rsubset! df string($"params.run.seedtrain") == seedtrain

    # >0.
    metric = "metrics.nrules_incldefault"

    n_algvars = length(unique(df.var"params.idx_algvar"))
    n_dgps = length(unique(df.var"params.idx_dgp"))

    # Look at the prior.
    prior = mae_model(
        missing,
        df.var"params.idx_algvar",
        df.var"params.idx_dgp",
        df.var"params.dgp.DX_std",
        df.var"params.dgp.K_std",
        df.var"params.dgp.rcm_std",
        n_algvars,
        n_dgps;
        prioronly=true,
    )
    # One draw from the joint prior.
    # prior()
    # Many draws from the prior.
    chains_prior = sample(prior, Prior(), 1000)
    # μ is only in the gq.
    gq = generated_quantities(prior, chains_prior)
    println("Prior predictive check:")
    display(summarystats([μ for q in gq for μ in q.μ_safe]))

    # The conditioned model.
    model = mae_model(
        df[:, metric],
        df.var"params.idx_algvar",
        df.var"params.idx_dgp",
        df.var"params.dgp.DX_std",
        df.var"params.dgp.K_std",
        df.var"params.dgp.rcm_std",
        n_algvars,
        n_dgps,
    )

    Main.@infiltrate
    error("Infiltrated")

    # Obtained by `rand(Int)` on 2025-12-16 16:24.
    seed = 4012497519168110872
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

    config = tag!(Dict(pairs((; seed, nsample, nchains))))
    fpath = datadir(
        "20-algorithms",
        "sample_finals",
        savename("chains_mae", config, "jld2"),
    )
    safesave(fpath, chain)
    @info "Wrote chains to $fpath."

    @info "Performing MAP estimate …"
    map_est = maximum_a_posteriori(model)
    @info "Completed MAP estimate."

    fpath = datadir(
        "20-algorithms",
        "sample_finals",
        savename("map_mae", config, "jld2"),
    )
    safesave(fpath, map_est)
    @info "Wrote MAP estimate to $fpath."

    return nothing
end
