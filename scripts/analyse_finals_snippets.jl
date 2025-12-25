chain = sample(model, NUTS(; adtype=AutoMooncake(; config=nothing)), 500)
chain = sample(model, NUTS(), MCMCSerial(), 500, 1)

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
