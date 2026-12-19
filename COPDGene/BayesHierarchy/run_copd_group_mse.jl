############################################################
# run_copd_group_mse.jl
# Fixed-reference biological-group means, R = 300 by default.
# Usage: julia --project=. run_copd_group_mse.jl [repetitions]
############################################################

# Number of outer reference splits; override with the first command-line argument.
const DEFAULT_REPETITIONS = 300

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

include(joinpath(@__DIR__, "gibbs_src", "group_mean_analysis.jl"))

println("Constructing COPDGene matrices...")
# The group-mean notebook uses standardized Y without centering it again.
obj = construct_copdgene_matrices(center_y = false)
@assert isempty(setdiff(COVARIATES_OF_INTEREST, obj.coef_names))
group = GROUPING == :subclass ?
    (labels = obj.subclass_of_met, Z = obj.Z_sub, H = obj.H) :
    (labels = obj.superclass_of_met, Z = obj.Z_super, H = obj.G)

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

rows = NamedTuple[]
for outer in outer_splits
    println("Outer reference split $(outer.repetition)/$(length(outer_splits))")
    references = fit_group_references(obj, group, outer.reference_idx)
    rng = MersenneTwister(TRAINING_SEED + outer.repetition)
    for n_train in TRAIN_SIZES, training_rep in 1:N_TRAIN_REPETITIONS
        # A fresh draw for each training size; subsets are not nested.
        train_idx = shuffle(rng, outer.training_pool_idx)[1:n_train]
        gibbs_seed = GIBBS_SEED + 100_000 * outer.repetition +
                     1_000 * n_train + 10 * training_rep
        for row in run_one_group_training(
            train_idx, obj, group, references; gibbs_seed = gibbs_seed,
        )
            push!(rows, merge((
                outer_repetition = outer.repetition,
                training_repetition = training_rep,
                n_train = n_train,
                n_reference = length(outer.reference_idx),
            ), row))
        end
    end
end
group_results = DataFrame(rows)
group_summary = combine(
    groupby(group_results, [:grouping, :pipeline, :covariate,
                            :n_train, :n_reference]),
    :mse_baseline => mean => :mean_mse_baseline,
    :mse_bayes => mean => :mean_mse_bayes,
    nrow => :n_fits,
)
group_summary.ratio_of_mean_mses =
    group_summary.mean_mse_baseline ./ group_summary.mean_mse_bayes
sort!(group_summary, [:pipeline, :covariate, :n_train])

all_reps_path = joinpath(table_dir, "copdgene_$(group_suffix)_mean_all_reps$(suffix).csv")
summary_path = joinpath(table_dir, "copdgene_$(group_suffix)_mean_summary$(suffix).csv")
CSV.write(all_reps_path, group_results)
CSV.write(summary_path, group_summary)
println("Saved:")
println(all_reps_path)
println(summary_path)
