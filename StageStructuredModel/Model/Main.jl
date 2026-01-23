
###################################
#             HEADER              #   
###################################
using Pkg
@assert all(
    haskey.(
        [Pkg.project().dependencies],
        ["JLD2", "Distributions", "LambdaFn", "StatsBase", "ProgressBars"],
    ),
) """
This project depends on JLD2, Distributions, LambdaFn, StatsBase and ProgressBars. Please install these in the julia REPL using:
julia> using Pkg
julia> Pkg.add("JLD2", "Distributions", "LambdaFn", "StatsBase", "ProgressBars")
"""
@assert length(ARGS) == 1 "There must be exactly one command line argument"

using JLD2, Distributions, LambdaFn, StatsBase

include("Misc.jl")
using .Misc

include("Initialisation.jl")
include("Mating.jl")
include("Migration.jl")
include("Simulation.jl")
include(ARGS[1])

using .Initialisation, .Mating, .Migration, .Simulation, .Config


###################################
#          INITIALISATION         #   
###################################


#=
A config file is input as the first and only argument 
Edit the existing config file to easily modify behavior
=#

if Config.is_test
    println("Test mode speciefied, nothing will be saved.")
end

###################################
#              MAIN               #   
###################################

#= 
Main function:
Takes a directory (dir) to place the output data into, absolute path or relative path (relative to the working directory).
Most details of the operation of the model are located in the modules Simulation, Migration and Mating, with this function mostly handeling IO.
Go to the Simulation module first for a more detailed look at the operation of the model.

* Calculates time taken to run the model and prints this to the terminal/console
* Copies the Main.jl file to the output directory (dir) as a refrence for future use
* Runs the model $Config.n_runs times for $Config.time_span time steps for each combination of parameters
* Prints when starts running a parameter set, and when it finishes the parameter set and writes the results to a file
* Writes a file for each combination of parameters
* Skips running the model when a file already exists that it would otherwise overwrite, prints "skipping $file" if this is the case 


=#

function main(dir::String)::Nothing
    @assert isdir(dir) "Input Directory not Found"

    parameter_combinations = (
        length(Config.selection_coefficients) *
        length(Config.viability_proportions) *
        length(Config.dispersal_distances) *
        length(Config.dominances) *
        length(Config.viability_selection_ages)
    )

    start_time = time()
    times_taken = fill(NaN, parameter_combinations)

    index = 0
    tracked_time_points = filter(Config.time_point_is_tracked, 1:Config.time_span)
    number_of_samples::Int64 = length(tracked_time_points)
    genotype_counts_cache::Array{UInt16,5} =
        zeros(Config.n_runs, number_of_samples, Config.number_of_patches, 5, 3)

    for selection_coefficient in Config.selection_coefficients,
        viability_proportion in Config.viability_proportions,
        dispersal_distance in Config.dispersal_distances,
        (dominance_winter, dominance_summer) in Config.dominances,
        viability_selection_ages in Config.viability_selection_ages

        index += 1
        loop_start_time = time()

        viability_selection_ages_label = if length(viability_selection_ages) == 0
            0
        elseif length(viability_selection_ages) == 1
            viability_selection_ages[1]
        else
            viability_selection_ages
        end

        reproductive_fitnesses, viabilility_fitnesses = Misc.calculate_fitnesses(
            selection_coefficient,
            dominance_winter,
            dominance_summer,
            viability_proportion,
        )

        max_fitness = maximum(maximum.(viabilility_fitnesses))
        right_aa_survival = (viabilility_fitnesses[2][3] + viabilility_fitnesses[4][3])/2

        max_survival = Config.right_aa_survival .* max_fitness / right_aa_survival
        @assert 0 < max_survival < 1 "Max Survival rate outside [0,1]"
        @assert all(
            0 .<= max_survival .* Base.Flatten(viabilility_fitnesses) ./ max_fitness .<= 1,
        ) "Survival Rates outside [0,1]"

        file::String = joinpath(
            dir,
            "genotype_counts_\
            s_$(selection_coefficient)_\
            l_$(dispersal_distance)_\
            r_$(Config.reproductive_rate)_\
            has_$(dominance_summer)_\
            haw_$(dominance_winter)_\
            vp_$(viability_proportion)_\
            vsa_$(viability_selection_ages_label)_\
            rev_$(Config.is_reversed)_\
            maxw_$(round(max_fitness,digits=2))_\
            maxs_$(round(max_survival,digits=2)).jld2",
        )
        if isfile(file) && ~Config.is_test #skip if the file exists
            println("Skipping $file")
            continue
        end
        try
            if length(viability_selection_ages) == 0
                viability_proportion = 0.0
            end

            println("Doing $file")
            Simulation.repeated_simulation!(
                genotype_counts_cache, #Modifies genotype counts inplace, overwriting the previous version
                Config.n_runs,
                Config.Config.number_of_patches,
                Config.individuals_per_patch,
                Config.carring_capacity,
                dispersal_distance,
                Config.reproductive_rate,
                Config.time_span,
                reproductive_fitnesses,
                viabilility_fitnesses,
                viability_selection_ages,
                right_aa_survival,
                Config.right_aa_survival,
                Config.time_point_is_tracked,
            )
            println("Done\n")
            if ~Config.is_test
                println("Saving")
                JLD2.save_object(file, genotype_counts_cache; compress = true)
            else
                print("test model speciefied, not saving, ")
            end
            #Crash if error is not recoverable, otherwise print the error and continue
        catch error
            if Config.is_test
                println("error in $file")
                throw(error)
            end
            if isa(error, InterruptException) | isa(error, SystemError) |
               isa(error, OutOfMemoryError)
                throw(error)
            else
                error_msg = sprint(showerror, error)
                st = sprint(
                    (io, v) -> show(io, "text/plain", v),
                    stacktrace(catch_backtrace()),
                )
                @warn "Error in $file:\n$(error_msg)\n$(st)"
                continue
            end
        end

        times_taken[index] = time() - loop_start_time
        print("took " * format_time(times_taken[index]))
        if index > 1
            estimated_time_left =
                sum(filter((x -> ~isnan(x)), times_taken[2:index]))/(index-1) *
                (parameter_combinations - index)
            print(", estimated time left: $(format_time(estimated_time_left)) ")
        end
        println("")
    end
    print("total time taken $(format_time(time() - start_time))")
    return nothing
end

main(Config.output_dir)

