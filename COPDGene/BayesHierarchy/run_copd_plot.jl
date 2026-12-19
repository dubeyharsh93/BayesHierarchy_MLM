############################################################
# run_copd_plot.jl
# Plot saved metabolite or biological-group MSE summaries.
# Usage: julia --project=. run_copd_plot.jl [metabolite|group] [repetitions]
############################################################

using Pkg
Pkg.activate(@__DIR__)

using CSV
using DataFrames

include(joinpath(@__DIR__, "gibbs_src", "make_plots.jl"))

const GROUPING = :superclass  # Match the grouping in the analysis script.
@assert GROUPING in (:subclass, :superclass)
analysis = isempty(ARGS) ? "metabolite" : ARGS[1]
@assert analysis in ("metabolite", "group")
default_repetitions = analysis == "metabolite" ? 100 : 300
R = length(ARGS) < 2 ? default_repetitions : parse(Int, ARGS[2])
@assert R > 0
suffix = R == default_repetitions ? "" : "_R$(R)"
group_suffix = String(GROUPING)

table_dir = joinpath(@__DIR__, "results", "tables")
figure_dir = joinpath(@__DIR__, "results", "figures")
mkpath(figure_dir)

if analysis == "metabolite"
    table_path = joinpath(table_dir, "copdgene_fixed_reference_$(group_suffix)_selected$(suffix).csv")
    summary = CSV.read(table_path, DataFrame)
    @assert only(unique(summary.grouping)) == group_suffix
    for method in ["limma_moderated", "matrixlm_shrunk"]
        figure_path = joinpath(figure_dir, "copdgene_reference_mse_ratio_$(group_suffix)_$(method)$(suffix).pdf")
        make_copdgene_reference_plot(summary, method, figure_path)
        println("Saved: ", figure_path)
    end
else
    table_path = joinpath(table_dir, "copdgene_$(group_suffix)_mean_summary$(suffix).csv")
    summary = CSV.read(table_path, DataFrame)
    @assert only(unique(summary.grouping)) == group_suffix
    for (pipeline, method, label) in [
        ("limma moderated SE", "limma_moderated", "limma"),
        ("MatrixLM shrunk SE", "matrixlm_shrunk", "MatrixLM"),
    ]
        figure_path = joinpath(figure_dir, "copdgene_$(group_suffix)_mean_reference_mse_ratio_$(method)$(suffix).pdf")
        make_group_mean_reference_plot(summary, pipeline, label, figure_path)
        println("Saved: ", figure_path)
    end
end
