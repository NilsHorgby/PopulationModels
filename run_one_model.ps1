# Number of threads
$n_threads = 12
$config = "TestConfig.jl"  # Change to Config.jl to run the full model (longer runtime)

# Ask the user if they want to install dependencies
$confirm = Read-Host "Do you want to install dependencies (DataFrames.jl, Distributions.jl, JLD2.jl, LambdaFn.jl, LaTeXStrings.jl, Measures.jl, Plots.jl, ProgressBars.jl, and StatsBase.jl)? (Y/N)"

if ($confirm -match '^(y|yes)$') {
    julia -e "using Pkg; Pkg.add([\"JLD2\", \"Distributions\", \"LambdaFn\", \"StatsBase\", \"ProgressBars\", \"DataFrames\", \"Plots\", \"Measures\", \"LaTeXStrings\"])"
}

Write-Host ""

# Create directories to store the results if they do not exist
$dir = "StageStructuredModel\test_results\raw_output"
if (-not (Test-Path $dir)) {
    New-Item -ItemType Directory -Path $dir -Force | Out-Null
}

# Run the main Julia model
julia -t $n_threads StageStructuredModel/Model/Main.jl $config
if ($LASTEXITCODE -ne 0) {
    exit 1
}

Write-Host "`n`n"

# Run analysis and plotting
julia StageStructuredModel/analysis_and_plotting/test_plots.jl
