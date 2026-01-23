#!/usr/bin/env bash

n_threads=12
config=TestConfig.jl #change this to Config.jl to run the full model. Doing this will increase the run time significantly

# Ask the user if they want to install dependencies
read -p "Do you want to install dependencies (DataFrames.jl, Distributions.jl, JLD2.jl, LambdaFn.jl, LaTeXStrings.jl, Measures.jl,Plots.jl, ProgressBars.jl, and StatsBase.jl)? (Y/N): " confirm && [[ $confirm == [yY] || $confirm == [yY][eE][sS] ]] && 
    julia -e "using Pkg; Pkg.add([\"JLD2\", \"Distributions\", \"LambdaFn\", \"StatsBase\", \"ProgressBars\", \"DataFrames\", \"Plots\", \"Measures\", \"LaTeXStrings\"])"
printf '\n'

# Create directories to store the results if they do not exist
mkdir -p StageStructuredModel/test_results/raw_output

julia -t $n_threads StageStructuredModel/Model/Main.jl $config || exit 1 
printf '\n \n'


julia StageStructuredModel/analysis_and_plotting/test_plots.jl

