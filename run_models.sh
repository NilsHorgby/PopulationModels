#!/usr/bin/env bash

n_threads=12
config=Config.jl #change this to Config.jl to run the full model. Doing this will increase the run time significantly

# Ask the user if they want to install dependencies
read -p "Do you want to install dependencies (ADTypes.jl, CSV.jl, DataFrames.jl, Distributions.jl, ForwardDiff.jl, IterTools.jl, JLD2.jl, LambdaFn.jl, LaTeXStrings.jl, Measures.jl, Optim.jl, Plots.jl, ProgressBars.jl, and StatsBase.jl)? (Y/N): " confirm && [[ $confirm == [yY] || $confirm == [yY][eE][sS] ]] && 
    julia -e "using Pkg; Pkg.add([\"JLD2\", \"Distributions\", \"LambdaFn\", \"StatsBase\", \"ProgressBars\", \"DataFrames\", \"CSV\", \"IterTools\", \"Plots\", \"Measures\", \"LaTeXStrings\", \"Optim\", \"ForwardDiff\", \"ADTypes\"])"
printf '\n'

# Create directories to store the results if they do not exist
mkdir -p SingleStagedModels/results/raw_output
mkdir -p StageStructuredModel/results/raw_output

julia -t $n_threads SingleStagedModels/Model/Main.jl $config || exit 1 
printf '\n \n'
julia -t $n_threads StageStructuredModel/Model/Main.jl $config || exit 1 
printf '\n \n'

mkdir -p StageStructuredModel/results/fitted_data
mkdir -p SingleStagedModels/results/fitted_data

# Different sampling densities are analysed in the stage structured model,
# the different sampling densties are stored in StageStructuredModel/results/cline_samplings
mkdir -p StageStructuredModel/results/cline_samplings 

# The cline fitting is currently set up to only fit clines where s = 0.2
julia fitting_scripts/SampleClines.jl || exit 1 # create csv files of the model results with different sampling densities
printf '\n \n'
julia -t $n_threads fitting_scripts/BinomModelFitting.jl

