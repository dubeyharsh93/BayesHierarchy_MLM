############################################################
# run_copd_mse.jl
# Fixed-reference metabolite estimation, R = 100 by default.
# Usage: julia --project=. run_copd_mse.jl [repetitions]
############################################################

# Number of outer reference splits; override with the first command-line argument.
const DEFAULT_REPETITIONS = 100

using Pkg
Pkg.activate(@__DIR__)

using CSV
using DataFrames

include(joinpath(@__DIR__, "gibbs_src", "construct_matrices.jl"))
include(joinpath(@__DIR__, "gibbs_src", "fit_matrixlm.jl"))
include(joinpath(@__DIR__, "gibbs_src", "fit_limma.jl"))
include(joinpath(@__DIR__, "gibbs_src", "gibbs_sampler.jl"))
include(joinpath(@__DIR__, "gibbs_src", "fit_all_covariates.jl"))
include(joinpath(@__DIR__, "gibbs_src", "subsampling_analysis.jl"))

const GROUPING = :superclass  # Change to :subclass for subclass estimates.
const TRAIN_SIZES = [40, 60, 80, 100, 125, 150, 200, 250, 300]
# Training draws per size within each outer split. Total per size = R * 1.
const N_TRAIN_REPETITIONS = 1
const REFERENCE_FRACTION = 0.50
const OUTER_SEED = 2026
const TRAINING_SEED = 32026
const GIBBS_SEED = 1000
const MATRIXLM_SHRINK_VARIANCE = true
const COVARIATES_OF_INTEREST = ["Age", "BMI", "Sex: Female"]
const BAYES_SETTINGS = (
    mu0 = 0.0, s0 = 1.0, halfcauchy_scale = 1.0,
    n_iter = 5000, burnin = 1000, thin = 1,
)

function parse_repetitions(args)
    R = isempty(args) ? DEFAULT_REPETITIONS : parse(Int, first(args))
    @assert R > 0 "Number of repetitions must be positive"
    return R
end

R = parse_repetitions(ARGS)
@assert GROUPING in (:subclass, :superclass)
suffix = R == DEFAULT_REPETITIONS ? "" : "_R$(R)"
group_suffix = String(GROUPING)
table_dir = joinpath(@__DIR__, "results", "tables")
mkpath(table_dir)

println("Constructing COPDGene matrices...")
obj = construct_copdgene_matrices()
@assert isempty(setdiff(COVARIATES_OF_INTEREST, obj.coef_names))
active_grouping = GROUPING == :subclass ?
    (labels = obj.subclass_of_met, H = obj.H) :
    (labels = obj.superclass_of_met, H = obj.G)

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
    outer_splits, obj.X, obj.Y, obj.coef_names,
    active_grouping.labels, active_grouping.H;
    train_sizes = TRAIN_SIZES,
    n_training_repetitions = N_TRAIN_REPETITIONS,
    training_seed = TRAINING_SEED,
    gibbs_seed = GIBBS_SEED,
    settings = BAYES_SETTINGS,
    shrink_variance = MATRIXLM_SHRINK_VARIANCE,
    grouping = GROUPING,
)
summary = summarize_reference_mses(repetition_metrics)
selected_covariates = subset(
    summary, :covariate => ByRow(in(COVARIATES_OF_INTEREST))
)

all_reps_path = joinpath(table_dir, "copdgene_fixed_reference_$(group_suffix)_all_reps$(suffix).csv")
summary_path = joinpath(table_dir, "copdgene_fixed_reference_$(group_suffix)_summary$(suffix).csv")
selected_path = joinpath(table_dir, "copdgene_fixed_reference_$(group_suffix)_selected$(suffix).csv")

CSV.write(all_reps_path, repetition_metrics)
CSV.write(summary_path, summary)
CSV.write(selected_path, selected_covariates)
println("Saved:")
println(all_reps_path)
println(summary_path)
println(selected_path)
