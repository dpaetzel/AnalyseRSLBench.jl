function _config(metric)
    return Dict(
        "mae" => (;
            fpath="data/20-algorithms/sample_finals/chains_mae_altprior=false_ensureminimum=0.0_gitcommit=9c12a3f7ea29eb6ea2cb73402c7612d2244f78b6-dirty_nchains=4_nsample=2000_prior.μ-α=-1.0_prior.μ-ν=4.0_prior.σ-α=1.5_prior.σ-ν=1.0_randeffs=none_seed=4012497519168110872_seedtrain=100.jld2",
            longname="metrics.test.abserr.y_pred_dgp.mean.mean",
            modelfun=genmodel,
            location=:μ_safe,
            scale=:ν_safe,
            transform_obs=identity,
            transform_loc=identity,
            must_transform_loc_mean=false,
        ),
        "nrules" => (;
            fpath="data/20-algorithms/sample_finals/chains_nrules_altprior=false_ensureminimum=0.0_gitcommit=e4d6dbdcd969fd4660ae878b0a696b874792a989-dirty_nchains=4_nsample=2000_prior.μ-α=3.0_prior.σ-α=1.5_prior.σ-σ=0.5_randeffs=none_seed=5070998078605649144_seedtrain=100.jld2",
            longname="metrics.nrules_incldefault",
            modelfun=nrules_model,
            location=:log_μ,
            scale=:σ,
            transform_obs=log,
            transform_loc=exp,
            must_transform_loc_mean=true,
        ),
        "d0" => (;
            fpath="data/20-algorithms/sample_finals/chains_d0_altprior=false_ensureminimum=1e-6_gitcommit=9596f4ddd5dafeb2e0c9d0d9c86901e3b70665c1-dirty_nchains=4_nsample=2000_prior.μ-α=1.5_prior.μ-ν=3.0_prior.σ-α=1.5_prior.σ-ν=1.0_randeffs=none_seed=860965128475033195_seedtrain=100.jld2",
            longname="metrics.dissim",
            modelfun=genmodel,
            location=:μ_safe,
            scale=:ν_safe,
            transform_obs=identity,
            transform_loc=identity,
            must_transform_loc_mean=false,
        ),
    )[metric]
end
