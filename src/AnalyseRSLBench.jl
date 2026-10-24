"""
Some of this code had to be copied from `RunRSLBench.Experiments` (depending on
that would have been nontrivial because of different Julia versions being used).
"""
module AnalyseRSLBench

using Reexport

@reexport using Accessors
@reexport using CairoMakie
@reexport using DataFrames
@reexport using DataFramesMeta
@reexport using DrWatson
@reexport using ProgressMeter

using AlgebraOfGraphics: AlgebraOfGraphics
const AOG = AlgebraOfGraphics
using Arrow
using CSV
using Dates
using JLD2
using Latexify
using LibPQ
using LinearAlgebra
using Random
using ReverseDiff: ReverseDiff
using StatsBase
using Turing

export @showall,
    LaTeXTable,
    MDTable,
    condition_model,
    confirm,
    hpo_dgps,
    instantiate_model,
    loadfinals,
    pretty,
    pretty_nolatex,
    prettyval,
    sample_model,
    set_mytheme!

# Copied from MLFlowUtils.jl for simplicity.
macro showall(arg)
    return quote
        show(stdout, "text/plain", $(esc(arg)))
    end
end

"""
Wrapper to be able to define `_wsave`.
"""
struct LaTeXTable
    df::DataFrame
end

struct MDTable
    df::DataFrame
end

function DrWatson._wsave(filename, tab::LaTeXTable, args...; kwargs...)
    return open(filename, "w") do io
        return println(io, latexify(string.(tab.df); env=:table))
    end
end

function DrWatson._wsave(filename, tab::MDTable, args...; kwargs...)
    return open(filename, "w") do io
        return println(
            io,
            latexify(string.(tab.df); env=:mdtable, latex=false),
        )
    end
end

function DrWatson._wsave(filename, fig::Figure, args...; kwargs...)
    return CairoMakie.save(filename, fig)
end

function DrWatson._wsave(filename, str::String, args...; kwargs...)
    return open(filename, "w") do io
        return write(io, str)
    end
end

# Copied from RunRSLBench.jl for simplicity.
function confirm(prompt::String="Continue?"; default::Bool=true)
    options = default ? "Y/n" : "y/N"

    while true
        print("$prompt [$options]: ")
        response = chomp(readline())

        if isempty(response)
            return default
        end

        first_char = lowercase(first(response))
        if first_char == 'y'
            return true
        elseif first_char == 'n'
            return false
        else
            println("Please enter 'y' or 'n'")
        end
    end
end

# Copied from MLFlowUtils.jl for simplicity.
"""
Better types, almost automatedly. Apply as `mapcols!(parseth, df)` to your
`DataFrame`.

Unlikely to yield strange things but always check, e.g. by `show(stdout,
"text/plain", describe(df))`!
"""
function parseth(col)
    T = nonmissingtype(eltype(col))
    if T != String
        return col
    end
    try
        passmissing(x -> parse(Int, x)).(col)
    catch
        try
            passmissing(x -> parse(Float64, x)).(col)
        catch
            return col
        end
    end
end

# Copied from RunRSLBench/Experiments.jl for simplicity.
function set_mytheme!()
    # https://github.com/MakieOrg/AlgebraOfGraphics.jl/issues/245
    AOG.set_aog_theme!()
    update_theme!(theme_latexfonts())
    update_theme!(
        Theme(;
            Axis=(;
                xticklabelfont=:regular,
                yticklabelfont=:regular,
                titlefont=:bold,
                xlabelfont=:bold,
                ylabelfont=:bold,
            ),
            Legend=(; labelfont=:regular, titlefont=:bold),
            Colorbar=(; labelfont=:regular, ticklabelfont=:regular),
        ),
    )
    return update_theme!(;
        size=(600, 400),
        figure_padding=5,
        # palette=(; colors=:seaborn_colorblind),
        # https://docs.makie.org/stable/explanations/figure#Matching-figure-and-font-sizes-to-documents
        pt_per_unit=1,
        fontsize=12,
    )
end

# Copied from RunRSLBench/Plots.jl for simplicity.
prettydict = Dict(
    :DX => raw"D_\mathbb{X}",
    :rate_coverage_min => raw"r_{\text{cov min}}",
    :K => raw"K",
    # :spread_min => raw"s_{\text{min}}",
    :mean_beta => raw"\mu_s",
    :rate_var_beta => raw"\sigma_s^2",
    :rate_overlap => raw"r_{\text{over}}",
    :a => raw"\alpha_s",
    :b => raw"\beta_s",
    # :mean_spread => raw"s_{\text{min}} + \mu_s",
    :volume_mean => raw"\overline{V}",
    :rate_coverage => raw"r_{\text{cov}}",
    :spread_d => raw"\sigma_{d}",
    # XCSF parameters.
    :nu => raw"\nu",
    :e0 => raw"\epsilon_0",
    :beta => raw"\beta",
    :factor_theta_sub => raw"c_{\theta_\text{sub}}",
    :condition_spread_min => raw"s_{0}",
    :fastprune_threshold_factor => raw"c_{\text{prune}}",
    # DT parameters.
    :min_samples_leaf => raw"n_\text{min samples leaf}",
    :min_samples_split => raw"n_\text{min samples split}",
    :max_leaf_nodes => raw"n_\text{max leaves}",
    :ext_rate_ccp_alpha => raw"r_\text{ccp \alpha}",
    :ext_logq_min_impurity_decrease => raw"q_\text{min impurity decrease}",
    :ext_min_samples_split_above_minimum =>
        raw"n_\text{min samples split > min}",
    # MGA parameters.
    :recomb_rate => raw"p_\text{X}",
    :mutate_p_struct => raw"p_\mu^{(\text{struct})}",
    :mutate_rate_std_wiggles => raw"r_{\sigma \text{wiggle}}",
    :mutate_p_copy => raw"p_\mu^{(\text{copy})}",
    :mutate_ncopies => raw"n_\mu^{(\text{copy})}",
    :fiteval => "Fitness Function",
    "NegAIC" => "AICc",
    "WeightedSum" => "MAE with Soft-capped Rule Penalty",
    "metrics.test.abserr.y_pred_dgp.mean.mean" =>
        raw"\text{MAE}^{(\text{O})}",
    "metrics.nrules_incldefault" => raw"K^{(\text{obs})}",
    "metrics.dissim" => raw"d^{(\text{O})}",
    "metrics.dissim.sum_min_dgp2model" => raw"Σ^{(\text{D}\to\text{M})}",
    "metrics.dissim.sum_min_model2dgp" => raw"Σ^{(\text{M}\to\text{D})}",
    :K_sq_orth_std => raw"K^2_{(\text{orth std})}",
    "params.dgp.K" => raw"K",
    "params.dgp.DX" => raw"D_\mathbb{X}",
    "params.dgp.rate_coverage_min" => raw"r_{\text{cov min}}",
    "params.dgp.K_sq_orth_std" => raw"K^2_{\text{orth std}}",
    "params.dgp.K_sq_orth" => raw"K^2_{\text{orth}}",
    :K_sq_orth => raw"K^2_{\text{orth}}",
    "params.dgp.K_sq" => raw"K^2",
    :K_sq => raw"K^2",
    "ν" => raw"\nu",
    "σ_raw" => raw"\sigma",
    "β_K" => raw"β^{(K)}",
    "β_K2" => raw"β^{(K^2)}",
    "β_rcm" => raw"β^{(\text{rcm})}",
    "β_DX" => raw"β^{(D_\mathbb{X})}",
    "nrules" => raw"\textit{K}^{(\text{obs})}",
    "d0" => raw"d^{(\text{O})}",
    "mae" => raw"\text{MAE}^{(\text{O})}",
    "nrules+1" => raw"K^{(\text{obs})} + 1",
)
pretty_nolatex(var) = prettydict[var]
pretty(var) = L"%$(prettydict[var])"
prettyval(var, val) = L"%$(prettydict[var]) = %$val"
prettyval(var) = val -> L"%$(prettydict[var]) = %$val"

"""
Note that this will raise warnings because the present package does not depend
on RSLModels.jl, but we can ignore that because we will not use the affected
objects for now.
"""
function hpo_dgps()
    return load_object(datadir("hpo_dgps.jld2"))
end

# Interactively asks for password.
getconn() = LibPQ.Connection(
    "dbname=hoffmadamlflow host=localhost user=hoffmada port=5432",
)

"""
MLflow is OK for a couple of runs but querying gets. So. Unbearably. Slow. Even
my cache-based workflow has become unbearable recently. Since I have database
access, let's fetch directly from the database.
"""
function loadruns(run_ids; conn=getconn())
    #! format: off
    # Mimick MLflow which only selects these columns from the `runs` table.
    # "artifact_uri"
    # "end_time"
    # "experiment_id"
    # "lifecycle_stage"
    # "run_id"
    # "run_name"
    # "start_time"
    # "status"
    runs = DataFrame(execute(conn, """
        SELECT
            r.artifact_uri,
            r.end_time,
            r.experiment_id,
            e.name AS experiment_name,
            r.lifecycle_stage,
            r.run_uuid AS run_id,
            r.name AS run_name,
            r.start_time,
            r.status
        FROM runs r
        JOIN experiments e ON r.experiment_id = e.experiment_id
        WHERE r.run_uuid = ANY(\$1)
    """, [run_ids]))

    params = DataFrame(execute(conn, """
        SELECT run_uuid AS run_id, key, value
        FROM params
        WHERE run_uuid = ANY(\$1)
    """, [run_ids]))
    params_wide = unstack(params, :run_id, :key, :value; renamecols=k -> "params.$k")

    metrics = DataFrame(execute(conn, """
        SELECT run_uuid AS run_id, key, value
        FROM latest_metrics
        WHERE run_uuid = ANY(\$1)
    """, [run_ids]))
    metrics_wide = unstack(metrics, :run_id, :key, :value; renamecols=k -> "metrics.$k")

    tags = DataFrame(execute(conn, """
        SELECT run_uuid AS run_id, key, value
        FROM tags
        WHERE run_uuid = ANY(\$1)
    """, [run_ids]))
    tags_wide = unstack(tags, :run_id, :key, :value; renamecols=k -> "tags.$k")
    #! format: on

    df = leftjoin(runs, params_wide; on=:run_id)
    df = leftjoin(df, metrics_wide; on=:run_id)
    df = leftjoin(df, tags_wide; on=:run_id)

    return df
end

function loadmetrics(run_ids; conn=getconn())
    #! format: off
    df = DataFrame(execute(conn, """
        SELECT
        m.run_uuid,
        m.key,
        m.value,
        m.timestamp,
        m.step
        FROM metrics AS m
        WHERE m.key = 'alg.internal.train'
        AND m.run_uuid = ANY (\$1);
    """, [run_ids]))
    #! format: on

    return df
end

function _loadmetrics(conn=getconn())
    #! format: off
    run_ids = DataFrame(execute(conn, """
        SELECT r.run_uuid
        FROM runs r
        JOIN experiments e ON r.experiment_id = e.experiment_id
        JOIN tags t ON
            r.run_uuid = t.run_uuid AND
            t.key = 'status' AND
            t.value = 'usable'
        WHERE e.name IN ('finals') AND
            r.lifecycle_stage = 'active';
    """))
    #! format: on

    return loadmetrics(run_ids.run_uuid; conn)
end

function _todatetime(mlflowtime)
    return Dates.unix2datetime(round(mlflowtime / 1000)) +
           Millisecond(mlflowtime % 1000) +
           # TODO Consider to use TimeZones.jl
           # Add my timezone.
           Hour(2)
end

function _loadfinals(conn=getconn())
    #! format: off
    run_ids = DataFrame(execute(conn, """
        SELECT r.run_uuid
        FROM runs r
        JOIN experiments e ON r.experiment_id = e.experiment_id
        JOIN tags t ON
            r.run_uuid = t.run_uuid AND
            t.key = 'status' AND
            t.value = 'usable'
        WHERE e.name IN ('finals') AND
            r.lifecycle_stage = 'active';
    """))
    #! format: on

    return loadruns(run_ids.run_uuid; conn)
end

function loadfinals(; reload=false)
    dir_df = datadir("20-algorithms", "loadfinals")
    mkpath(dir_df)
    fpath_df = dir_df * "/" * savename("df", (;), "arrow")

    df = if !reload && isfile(fpath_df)
        @info "Deserializing existing DataFrame from $fpath_df …"
        DataFrame(Arrow.Table(fpath_df))
    else
        if reload
            @info "Reload requested, loading afresh from MLflow DB …"
        else
            @info "Serialized DataFrame not found, loading afresh from " *
                  "MLflow DB …"
        end

        df = _loadfinals()

        @info "Loaded $(nrow(df)) finals runs."
        Arrow.write(fpath_df, df)
        @info "Wrote DataFrame to $fpath_df."
        df
    end

    # Un-Arrow.
    @info "Loading into RAM …"
    df = copy(df)

    @info "Parsing numeric columns …"
    mapcols!(parseth, df)

    @info "Parsing date columns …"
    df[!, "start_time"] .= _todatetime.(df.start_time)
    df[!, "end_time"] .= passmissing(_todatetime).(df.end_time)

    @info "Adding helpful additional columns …"
    df[!, "duration"] = df.end_time .- df.start_time
    df[!, "duration_min"] =
        Missings.replace(df.end_time, now()) .- df.start_time

    # Just in case.
    dfdgps, git_dgps = hpo_dgps()
    @assert nrow(df) == nrow(
        innerjoin(
            df,
            dfdgps;
            on=[
                "params.dgp.seeddgp" => "seeddgp",
                "params.dgp.sha_condset" => "sha",
            ],
        ),
    )

    # Just in case.
    dfvariants = DataFrame(CSV.File("data/finals.csv"))
    @assert nrow(df) == nrow(
        innerjoin(
            df,
            dfvariants;
            on=[
                "params.algorithm" => "algorithm",
                "params.variant" => "variant",
            ],
        ),
    )

    # Join MAEs of the (three) test sets. Since they have the same size, the
    # results equals a test set of 3× the size.
    @rtransform! df $"metrics.test.abserr.y.mean.mean" =
        mean(values(AsTable(Cols(r"^metrics\.test\.abserr\.y\.mean\..*$"))))

    @rtransform! df $"metrics.test.abserr.y_pred_dgp.mean.mean" = mean(
        values(
            AsTable(Cols(r"^metrics\.test\.abserr\.y_pred_dgp\.mean\..*$")),
        ),
    )

    # Next, add DGP and algvar indices so that the Turing model can properly
    # index into Arrays of parameters.
    #
    # Get DGPs in the canonical order and add those indices to the data.
    dfdgps, _ = hpo_dgps()
    @chain dfdgps begin
        @transform! $"params.idx_dgp" = 1:(nrow(dfdgps))
        @select! Cols(:sha, :seeddgp, "params.idx_dgp")
    end
    # Add index column by joining.
    df = innerjoin(
        df,
        dfdgps;
        on=[
            "params.dgp.sha_condset" => "sha",
            "params.dgp.seeddgp" => "seeddgp",
        ],
    )

    # Define a canonical algvar order.
    @rtransform! df $"params.algvar" =
        $"params.algorithm" * " " * string($"params.variant")
    algvars = @chain df begin
        getproperty("params.algvar")
        unique
        sort
    end
    algvars_inv = Dict(algvars .=> 1:length(algvars))
    @rtransform! df $"params.idx_algvar" = algvars_inv[$"params.algvar"]

    # Center and scale stuff that we'll regress on later.
    @transform! df @astable begin
        $"params.dgp.DX_std" =
            ($"params.dgp.DX" .- mean($"params.dgp.DX")) ./
            std($"params.dgp.DX")
        $"params.dgp.K_std" =
            ($"params.dgp.K" .- mean($"params.dgp.K")) ./ std($"params.dgp.K")
        # Not quite std but nevermind.
        $"params.dgp.rcm_std" =
            $"params.dgp.rate_coverage_min" .-
            mean($"params.dgp.rate_coverage_min")
        $"params.dgp.K_sq" = $"params.dgp.K" .^ 2
        $"params.dgp.K_std_sq" = $"params.dgp.K_std" .^ 2
        $"params.dgp.K_sq_orth" =
            $"params.dgp.K_std_sq" .-
            (
                dot($"params.dgp.K_std_sq", $"params.dgp.K_std") /
                dot($"params.dgp.K_std", $"params.dgp.K_std")
            ) .* $"params.dgp.K_std"
        $"params.dgp.K_sq_orth_std" =
            $"params.dgp.K_sq_orth" ./ std($"params.dgp.K_sq_orth")
    end

    @assert abs(cor(df."params.dgp.K_std", df."params.dgp.K_sq_orth_std")) <
            1e-10

    @rtransform! df $"params.variant" = replace(
        $"params.variant",
        r"^N(...)$" => s"$K_{\\max}=\1$",
        r"^.e$" => (x -> "$(uppercase(x))"),
        r"^fs-st-(..)-(..)$" => s"\1-\2",
    )

    @rtransform! df $"params.algorithm" =
        replace($"params.algorithm", r"^DT$" => "CART", r"^MGA$" => "MGARS")

    return df
end

function prefixdict(dict, prefix)
    return Dict("$prefix$k" => v for (k, v) in pairs(dict))
end

"""
`AutoReverseDiff(true)` is the fastest. However, the pre-recorded tape does not
work for the nrules model due to the clamping, so I expose it as a parameter.
adtype=AutoReverseDiff(true),
adtype=AutoReverseDiff(false),
adtype=AutoForwardDiff(),
"""
function sample_model(
    label,
    modelfun,
    seed,
    metric,
    seedtrain,
    nsample,
    nchains;
    altprior=false,
    ensureminimum=0.0,
    adtype=AutoReverseDiff(true),
    kwargs...,
)
    # Note down config at the start in case Git HEAD moves while this is
    # running.
    config = tag!(
        Dict(
            pairs((;
                seed,
                seedtrain,
                nsample,
                nchains,
                ensureminimum,
                altprior,
            )),
        ),
    )
    for (k, v) in pairs(kwargs)
        if v isa NamedTuple
            config = merge(config, prefixdict(Dict(pairs(v)), "$k."))
        else
            config[k] = v
        end
    end
    config =
        Dict(replace(string(k), "_" => "-") => v for (k, v) in pairs(config))

    df = loadfinals()

    @rsubset! df string($"params.run.seedtrain") == seedtrain

    n_algvars = length(unique(df.var"params.idx_algvar"))
    n_dgps = length(unique(df.var"params.idx_dgp"))

    @info "Model variant used for $metric:" kwargs...

    # Sometimes the type is Union{Missing,T} when it could and should be T,
    # presumably due to the MLflow/serialization steps.
    disallowmissing!(df, metric)

    # Epsilon hack b/c some (very few) runs achieve 0.
    y = df[:, metric]
    y = max.(y, ensureminimum)

    # The conditioned model.
    model =
        modelfun(
            n_algvars,
            n_dgps,
            df.var"params.idx_algvar",
            df.var"params.idx_dgp",
            disallowmissing(df.var"params.algorithm"),
            # `missing`s are non-XCSF rows, and non-XCSF model parameters do not
            # use rulesetsizelimit, so I can use whatever value. `missing`
            # itself might still hurt the AD stuff (it may be accessed during
            # tape compilation maybe)?
            coalesce.(df.var"params.alg.fixed.pop_size", 999),
            df.var"params.dgp.DX_std",
            df.var"params.dgp.K_std",
            df.var"params.dgp.rcm_std",
            df.var"params.dgp.K_sq_orth_std";
            kwargs...,
        ) | (; y)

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
            #
            # `AutoReverseDiff(true)` is the fastest. However, the pre-recorded
            # tape does not work for the nrules model due to the clamping, so I
            # expose it as a parameter.
            # adtype=AutoReverseDiff(true),
            # adtype=AutoReverseDiff(false),
            # adtype=AutoForwardDiff(),
            adtype,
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

end # module AnalyseRSLBench
