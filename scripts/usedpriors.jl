# MAE model.
begin
    # MAE nu_a.
    let prior = LogNormal(4, 1)
        @show mean(prior)
        @show median(prior)
        @show quantile(prior, 0.025)
        @show quantile(prior, 0.975)
        # Actual CV values implied.
        @show inv(sqrt(mean(prior)))
        @show inv(sqrt(median(prior)))
        @show inv(sqrt(quantile(prior, 0.025)))
        @show inv(sqrt(quantile(prior, 0.975)))
    end

    # MAE intercept. Use LogNormal for proper var transform.
    let prior = LogNormal(-1, 1.5)
        @show mean(prior)
        @show median(prior)
        @show quantile(prior, 0.025)
        @show quantile(prior, 0.975)
    end
end

# d0 model.
begin
    # d0 xi_a
    let prior = LogNormal(3, 1)
        @show mean(prior)
        @show median(prior)
        @show quantile(prior, 0.025)
        @show quantile(prior, 0.975)
        # Actual CV values implied.
        @show inv(sqrt(mean(prior)))
        @show inv(sqrt(median(prior)))
        @show inv(sqrt(quantile(prior, 0.025)))
        @show inv(sqrt(quantile(prior, 0.975)))
    end

    # d0 intercept. Have to use LogNormal for proper var transform.
    let prior = LogNormal(1.5, 1.5)
        @show mean(prior)
        @show median(prior)
        @show quantile(prior, 0.025)
        @show quantile(prior, 0.975)
    end
end

# Kobs model.
begin
    # Kobs r_a (old NegBin form)
    let prior = LogNormal(2, 1)
        @show mean(prior)
        @show median(prior)
        @show quantile(prior, 0.025)
        @show quantile(prior, 0.975)
    end

    # Kobs r_a (new BetaBin form)
    let prior = LogNormal(1.9, 0.7)
        @show mean(prior)
        @show median(prior)
        @show quantile(prior, 0.025)
        @show quantile(prior, 0.975)
    end

    # Kobs σ_a (new nondiscrete LogNormal form)
    let prior = truncated(Normal(0, 0.5); lower=0)
        @show mean(prior)
        @show median(prior)
        @show quantile(prior, 0.025)
        @show quantile(prior, 0.975)
    end

    # Kobs intercept. Have to use LogNormal for proper var transform.
    let prior = LogNormal(3, 1.5)
        @show mean(prior)
        @show median(prior)
        @show quantile(prior, 0.025)
        @show quantile(prior, 0.975)
    end
end
