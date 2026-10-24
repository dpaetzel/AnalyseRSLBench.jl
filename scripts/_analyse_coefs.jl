"""
Ugly, but works: If you pass a `Symbol` (`:nrules`, `:d0`, or `:mae`), the
default sample file is used, as configured in `_config`.
"""
function analyse_coefs(metric::Symbol; df=loadfinals())
    return analyse_coefs(_config(String(metric)).fpath; df)
end

function analyse_coefs(fpath; df=loadfinals())
    set_mytheme!()

    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-25 18:35.
    rng = Random.Xoshiro(7758215693143114149)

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

    # Prepare a map from `idx_algvar` to `algvar` (the parameter numbering uses
    # `idx_algvar`).
    algvarmap = @chain unique(df, "params.idx_algvar") begin
        @rselect @astable begin
            $"params.idx_algvar" = $"params.idx_algvar"
            $"algvar" = ($"params.algorithm", $"params.variant")
            $"out" = $"params.idx_algvar" => $"algvar"
        end
        Dict((_.out)...)
    end

    # Preps for plotting are easier using DFs.
    dfchn = DataFrame(chn)

    dfchnstats = summarize_cols(
        dfchn,
        [
            "q025" => v -> quantile(v, 0.025),
            "q25" => v -> quantile(v, 0.25),
            "med" => v -> median(v),
            "q75" => v -> quantile(v, 0.75),
            "q975" => v -> quantile(v, 0.975),
        ],
    )

    quantile95_ranges =
        AOG.mapping("Algorithm", "q025", "q975") *
        AOG.visual(Rangebars; direction=:x)
    quantile50_ranges =
        AOG.mapping("Algorithm", "q25", "q75") *
        AOG.visual(Rangebars; direction=:x, linewidth=3)
    quantile_ranges = quantile95_ranges + quantile50_ranges

    # [1] = Parameter group name (e.g. β_K).
    # [2] = Algorithm index (e.g. 1).
    rx = Regex("^([^[]+)\\[(\\d+)\\]\$")
    dfchnstats = @chain dfchnstats begin
        # Only keep parameter columns, throw away the bookkeeping stuff.
        @rsubset occursin(rx, $"column")
        # Map β_DX[1] to β_DX.
        @rtransform $"param" = match(rx, $"column")[1]
        # Map β_DX[1] to "XCSF N100" etc.
        @rtransform $"idx_algvar" = parse(Int, match(rx, $"column")[2])
        @rtransform $"Algorithm" =
            LaTeXString(join(algvarmap[$"idx_algvar"], " ") * raw"$$")

        # Family for coloring.
        @rtransform $"alg" = algvarmap[$"idx_algvar"][1]
    end

    layers =
        AOG.data(@chain dfchnstats begin
            @rsubset $"param" ∈ ["β_DX", "β_K", "β_rcm", "β_K2"]
            @rtransform $"param" = LaTeXString(pretty($"param"))
            @orderby $"param"
        end) *
        AOG.mapping(;
            # Ugly af but works with LaTeXString, while => AOG.presorted does not.
            layout="param" => AOG.sorter([
                LaTeXString(pretty("β_DX")),
                LaTeXString(pretty("β_rcm")),
                LaTeXString(pretty("β_K")),
                LaTeXString(pretty("β_K2")),
            ]),
        ) *
        AOG.mapping(; color="alg") *
        (
            quantile_ranges +
            # Does not work, sadly (weird b/c for layout it seems to work).
            # sortalgs = sort(unique(dfchnstats.Algorithm))
            # AOG.mapping("med", "Algorithm" => AOG.sorter(sortalgs)) *
            AOG.mapping("med", "Algorithm") *
            AOG.visual(Scatter; markersize=10, marker=:vline)
        ) + AOG.mapping(0) * AOG.visual(VLines; linestyle=:dash)
    fig = AOG.draw(
        layers;
        facet=(; linkxaxes=:none),
        legend=(; show=false),
        axis=(; height=200, width=200),
    )
    resize_to_layout!(fig)
    display(fig)
    println()
    fpath = plotsdir(
        "analyse_finals",
        "analyse_coefs",
        dirname_out,
        savename("RangebarsCoefPosteriors", (;), "pdf"),
    )
    safesave(fpath, fig)
    println("Wrote $metric coef posterior rangebars to $fpath .")

    return nothing
end

function analyse_coefs_altprior(df=loadfinals())
    for fpath in [
        "data/20-algorithms/sample_finals/chains_nrules_altprior=true_ensureminimum=0.0_gitcommit=e4d6dbdcd969fd4660ae878b0a696b874792a989-dirty_nchains=4_nsample=2000_prior.μ-α=3.0_prior.σ-α=3.0_prior.σ-σ=1.0_randeffs=none_seed=5070998078605649144_seedtrain=100.jld2",
        "data/20-algorithms/sample_finals/chains_d0_altprior=true_ensureminimum=1e-6_gitcommit=c93625a3e4a3666ea51656dc4609838d9c4c3e8d-dirty_nchains=4_nsample=2000_prior.μ-α=1.5_prior.μ-ν=3.0_prior.σ-α=3.0_prior.σ-ν=2.0_randeffs=none_seed=860965128475033195_seedtrain=100.jld2",
        "data/20-algorithms/sample_finals/chains_mae_altprior=true_ensureminimum=0.0_gitcommit=9c12a3f7ea29eb6ea2cb73402c7612d2244f78b6-dirty_nchains=4_nsample=2000_prior.μ-α=-1.0_prior.μ-ν=4.0_prior.σ-α=3.0_prior.σ-ν=2.0_randeffs=none_seed=4012497519168110872_seedtrain=100.jld2",
    ]
        analyse_coefs(fpath; df=loadfinals())
    end
end

function analyse_sigma(metric::Symbol; df=loadfinals())
    return analyse_sigma(_config(String(metric)).fpath; df)
end

function analyse_sigma(fpath; df=loadfinals())
    set_mytheme!()

    # Obtained by a single call of
    # ```
    # while (seed = rand(Int)) < 0; end; println(seed)
    # ```
    # on 2025-12-25 18:35.
    rng = Random.Xoshiro(7758215693143114149)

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

    # Prepare a map from `idx_algvar` to `algvar` (the parameter numbering uses
    # `idx_algvar`).
    algvarmap = @chain unique(df, "params.idx_algvar") begin
        @rselect @astable begin
            $"params.idx_algvar" = $"params.idx_algvar"
            $"algvar" = ($"params.algorithm", $"params.variant")
            $"out" = $"params.idx_algvar" => $"algvar"
        end
        Dict((_.out)...)
    end

    # Preps for plotting are easier using DFs.
    dfchn = DataFrame(chn)

    dfchnstats = summarize_cols(
        dfchn,
        [
            "q025" => v -> quantile(v, 0.025),
            "q25" => v -> quantile(v, 0.25),
            "med" => v -> median(v),
            "q75" => v -> quantile(v, 0.75),
            "q975" => v -> quantile(v, 0.975),
        ],
    )

    quantile95_ranges =
        AOG.mapping("Algorithm", "q025", "q975") *
        AOG.visual(Rangebars; direction=:x)
    quantile50_ranges =
        AOG.mapping("Algorithm", "q25", "q75") *
        AOG.visual(Rangebars; direction=:x, linewidth=3)
    quantile_ranges = quantile95_ranges + quantile50_ranges

    # [1] = Parameter group name (e.g. β_K).
    # [2] = Algorithm index (e.g. 1).
    rx = Regex("^([^[]+)\\[(\\d+)\\]\$")
    dfchnstats = @chain dfchnstats begin
        # Only keep parameter columns, throw away the bookkeeping stuff.
        @rsubset occursin(rx, $"column")
        # Map β_DX[1] to β_DX.

        @rtransform $"param" = match(rx, $"column")[1]
        # Map β_DX[1] to "XCSF N100" etc.
        @rtransform $"idx_algvar" = parse(Int, match(rx, $"column")[2])
        @rtransform $"Algorithm" =
            LaTeXString(join(algvarmap[$"idx_algvar"], " ") * raw"$$")

        # Family for coloring.
        @rtransform $"alg" = algvarmap[$"idx_algvar"][1]
    end

    # Side track.

    Kstd = Dict(
        eachrow(sort(unique(@select df $"params.dgp.K" $"params.dgp.K_std"))),
    )
    K2std = Dict(
        eachrow(
            sort(
                unique(@select df $"params.dgp.K" $"params.dgp.K_sq_orth_std"),
            ),
        ),
    )
    rcmstd = Dict(
        eachrow(
            sort(
                unique(
                    @select df $"params.dgp.rate_coverage_min" $"params.dgp.rcm_std"
                ),
            ),
        ),
    )

    Kstart = 1
    Kend = 9
    # CART AE is 1 acc to algvarmap. 4 is MGARS xc-mc.
    for alg in [1, 4]
        βK = "β_K[$alg]"
        βK2 = "β_K2[$alg]"
        dist = @chain dfchn begin
            @select :dist =
                exp.(
                    $βK .* (Kstd[Kend] - Kstd[Kstart]) .+
                    $βK2 .* (K2std[Kend] - K2std[Kstart])
                )
            getproperty(:dist)
        end
        @show algvarmap[alg]
        @show quantile(dist, [0.025, 0.5, 0.975])
    end

    for alg in [1, 2]
        βrcm = "β_rcm[$alg]"
        dist = @chain dfchn begin
            @select :dist = exp.($βrcm .* (rcmstd[0.8] - rcmstd[0.5]))
            getproperty(:dist)
        end
        @show algvarmap[alg]
        @show quantile(dist, [0.025, 0.5, 0.975])
    end

    # Sanity check.
    metric = "metrics.test.abserr.y_pred_dgp.mean.mean"
    display(@chain df begin
        @rsubset $"params.algorithm" == "CART"
        @by Cols(groupby_algvar, "params.dgp.rate_coverage_min") begin
            :m = mean($metric)
            :med = median($metric)
            :max = maximum($metric)
            :q25 = (quantile(disallowmissing($metric), [0.25, 0.75]),)
        end
        sort
    end)

    @chain dfchn begin
    end

    Main.@infiltrate
    error("Infiltrated")

    # End side track.

    layers =
        AOG.data(@chain dfchnstats begin
            @rsubset $"param" == (
                if metric == "nrules"
                    "σ_raw"
                else
                    "ν"
                end
            )
            # @rtransform $"param" = LaTeXString(pretty($"param"))
            # @orderby $"param"
        end) *
        AOG.mapping(;
        # Ugly af but works with LaTeXString, while => AOG.presorted does not.
        # layout="param" => AOG.sorter([
        #     LaTeXString(pretty("β_DX")),
        #     LaTeXString(pretty("β_rcm")),
        #     LaTeXString(pretty("β_K")),
        #     LaTeXString(pretty("β_K2")),
        # ]),
        ) *
        AOG.mapping(; color="alg") *
        (
            quantile_ranges +
            # Does not work, sadly (weird b/c for layout it seems to work).
            # sortalgs = sort(unique(dfchnstats.Algorithm))
            # AOG.mapping("med", "Algorithm" => AOG.sorter(sortalgs)) *
            AOG.mapping("med", "Algorithm") *
            AOG.visual(Scatter; markersize=10, marker=:vline)
        ) + AOG.mapping(0) * AOG.visual(VLines; linestyle=:dash)
    fig = AOG.draw(
        layers;
        facet=(; linkxaxes=:none),
        legend=(; show=false),
        axis=(; height=200, width=200),
    )
    resize_to_layout!(fig)
    display(fig)
    println()
    fpath = plotsdir(
        "analyse_finals",
        "analyse_coefs",
        dirname_out,
        savename("RangebarsNuPosteriors", (;), "pdf"),
    )
    safesave(fpath, fig)
    println("Wrote $metric coef posterior rangebars to $fpath .")

    return nothing
end
