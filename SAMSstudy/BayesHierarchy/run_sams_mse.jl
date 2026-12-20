####################################################################
# run_sams_mse.jl
#
# Reproducible repeated-subsampling analysis for the SAMS study.
# Produces the manuscript table for the interaction between SAMS
# status and fish-oil supplementation.
#
# Usage:
#   julia --project=. run_sams_mse.jl       # R = 100
#   julia --project=. run_sams_mse.jl 1     # quick test
####################################################################

using Pkg
Pkg.activate(@__DIR__)

using CSV
using DataFrames
using Printf

include(joinpath(@__DIR__, "gibbs_src", "construct_sams_matrices.jl"))
include(joinpath(@__DIR__, "gibbs_src", "fit_matrixlm.jl"))
include(joinpath(@__DIR__, "gibbs_src", "fit_limma.jl"))
include(joinpath(@__DIR__, "gibbs_src", "gibbs_sampler.jl"))
include(joinpath(@__DIR__, "gibbs_src", "fit_all_covariates.jl"))
include(joinpath(@__DIR__, "gibbs_src", "subsampling_analysis.jl"))

const TRAIN_SIZES = [20, 25, 30, 35, 40]
const DEFAULT_REPETITIONS = 100  # Number of outer reference splits.
# One training draw per size in each outer split gives R repetitions per size.
const N_TRAIN_REPETITIONS = 1
const REFERENCE_FRACTION = 0.50
const OUTER_SEED = 2026
const TRAINING_SEED = 32026
const GIBBS_SEED = 1000
const MATRIXLM_SHRINK_VARIANCE = true
const FOCAL_COVARIATE = "Interaction SAMS-Fish Oil"
const BAYES_SETTINGS = (
    mu0 = 0.0, s0 = 1.0, halfcauchy_scale = 1.0,
    n_iter = 5000, burnin = 1000, thin = 1,
)

function parse_repetitions(args)
    R = isempty(args) ? DEFAULT_REPETITIONS : parse(Int, first(args))
    @assert R > 0 "Number of repetitions must be positive"
    return R
end

function latex_booktabs_table(df::DataFrame, method::String)
    @assert method in ("limma_moderated", "matrixlm_shrunk")
    selected = sort(subset(df, :method => ByRow(==(method))), :n_train)
    @assert nrow(selected) == length(TRAIN_SIZES)
    method_name = method == "limma_moderated" ? raw"\limma" : raw"\MatrixLM"
    io = IOBuffer()
    println(io, raw"\begin{tabular}{rrrrrr}")
    println(io, raw"\toprule")
    println(io, "Training Size & Reference Size & " *
                "RMR ($method_name/Bayes) & " *
                "RMR ($method_name/BayesGlobal) & " *
                raw"Error Reduction (Bayes, \%) & " *
                raw"Error Reduction (BayesGlobal, \%) " *
                repeat(string(Char(92)), 2))
    println(io, raw"\midrule")
    for row in eachrow(selected)
        @printf(io, "%d & %d & %.3f & %.3f & %.1f & %.1f %s\n",
                row.n_train, row.n_reference, row.ratio_grouped,
                row.ratio_global, row.error_reduction_grouped,
                row.error_reduction_global, repeat(string(Char(92)), 2))
    end
    println(io, raw"\bottomrule")
    println(io, raw"\end{tabular}")
    return String(take!(io))
end

R = parse_repetitions(ARGS)
suffix = R == DEFAULT_REPETITIONS ? "" : "_R$(R)"
table_dir = joinpath(@__DIR__, "results", "tables")
mkpath(table_dir)

println("Constructing SAMS matrices...")
obj = construct_sams_matrices()

outer_splits = make_fixed_reference_splits(
    size(obj.X, 1);
    reference_fraction = REFERENCE_FRACTION,
    repetitions = R,
    seed = OUTER_SEED,
)
n_training_pool = length(first(outer_splits).training_pool_idx)
@assert maximum(TRAIN_SIZES) <= n_training_pool
@assert minimum(TRAIN_SIZES) > size(obj.X, 2)
@assert all(isempty(intersect(s.reference_idx, s.training_pool_idx)) for s in outer_splits)

repetition_metrics = run_fixed_reference_comparison(
    outer_splits, obj.X, obj.Y, obj.coef_names, obj.subclass_of_met, obj.H;
    train_sizes = TRAIN_SIZES,
    n_training_repetitions = N_TRAIN_REPETITIONS,
    training_seed = TRAINING_SEED,
    gibbs_seed = GIBBS_SEED,
    settings = BAYES_SETTINGS,
    shrink_variance = MATRIXLM_SHRINK_VARIANCE,
)

summary = summarize_reference_mses(repetition_metrics)
@assert FOCAL_COVARIATE in summary.covariate "Missing focal covariate: $FOCAL_COVARIATE"
interaction_summary = subset(
    summary, :covariate => ByRow(==(FOCAL_COVARIATE))
)

all_reps_path = joinpath(table_dir, "sams_fixed_reference_all_reps$(suffix).csv")
summary_path = joinpath(table_dir, "sams_fixed_reference_summary$(suffix).csv")
interaction_path = joinpath(table_dir, "sams_fixed_reference_interaction_fish_oil$(suffix).csv")

CSV.write(all_reps_path, repetition_metrics)
CSV.write(summary_path, summary)
CSV.write(interaction_path, interaction_summary)

limma_latex = latex_booktabs_table(interaction_summary, "limma_moderated")
matrixlm_latex = latex_booktabs_table(interaction_summary, "matrixlm_shrunk")

limma_tex_path = joinpath(table_dir, "sams_rmr_limma_moderated$(suffix).tex")
matrixlm_tex_path = joinpath(table_dir, "sams_rmr_matrixlm_shrunk$(suffix).tex")
write(limma_tex_path, limma_latex)
write(matrixlm_tex_path, matrixlm_latex)

println("SAMS interaction: limma (main manuscript)\n", limma_latex)
println("SAMS interaction: MatrixLM (appendix)\n", matrixlm_latex)

println("Saved:")
println(all_reps_path)
println(summary_path)
println(interaction_path)
println(limma_tex_path)
println(matrixlm_tex_path)
println("Done.")
