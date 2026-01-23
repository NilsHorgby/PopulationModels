#this script is meant to be run with "run-one-model.sh", though it can be run on its own as long as the results are already created.

using LambdaFn
using JLD2
using Plots
using LaTeXStrings


include("PlottingBackend.jl")
using .PlottingBackend
cd("/home/gadus/programming-projects/julia-projects/PopulationModels/")
dir = "StageStructuredModel/test_results/raw_output/"

file = readdir(dir)[1]
means_and_confs =
    PlottingBackend.calculate_mean_and_confs(dir, file, "adults", "freq"; invert = false)
pythonplot()
p = PlottingBackend.plot_params(
    means_and_confs,
    "Allele Frequencies Across a Cline";
    xlims = (40.5, 60.5),
    xticks = (40.5:2:60.5, collect(40.5:2:60.5) .- 50.5),
    do_legend = true,
    label1 = "Summer",
    label2 = "Winter",
    xlabel = "Spatial Location"
)
p = plot(p, size = (1000, 1000/sqrt(2)))
savefig(p, "example_plot.png")
println("")
println("If no plot is shown, the plot can be viewed by opening \"example_plot.png\"")
println("")
display(p)
sleep(100)

