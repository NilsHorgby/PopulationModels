using Distributions
include("Initialisation.jl")
include("Mating.jl")
include("Migration.jl")
include("Utils.jl")
@assert length(ARGS) == 1 "The model takes only one argument"
include(ARGS[1])
using .Initialisation, .Mating, .Migration, .Utils, .Config
using Statistics: median, mean, std
using Base.Threads
using Dates
using JLD2
using LambdaFn

function calc_genotype_counts!(population, arr::Array{UInt16,3}, index::Int64)::Nothing
    arr[index, :, 1] .=
        (x->sum(sum.(x.males) .== 0) + sum(sum.(x.females) .== 0)).(population)
    arr[index, :, 2] .=
        (x->sum(sum.(x.males) .== 1) + sum(sum.(x.females) .== 1)).(population)
    arr[index, :, 3] .=
        (x->sum(sum.(x.males) .== 2) + sum(sum.(x.females) .== 2)).(population)
    return nothing
end

function run_simulation(
    dispersal_distance::Real,
    gamete_producing_function::Function,
    generations::Int64,
    number_of_patches::Int64,
    individuals_per_patch::Int64,
)::Array{UInt16,3}

    genotype_counts =
        Array{UInt16}(undef, ceil(Int, generations / 10), number_of_patches, 3)

    population = create_population(number_of_patches, individuals_per_patch, 0.5)

    index = 0
    for gen = 1:generations
        population = migration(population, dispersal_distance)
        population = global_mating(population, gamete_producing_function)
        if gen%10 == 0
            index += 1
            calc_genotype_counts!(population, genotype_counts, index)
        end
    end
    return genotype_counts
end


function format_time(time::Float64)::String
    t = time |> @λ Second(round(Int, _))
    hours = floor(t, Hour)

    minutes = floor(t - Second(hours), Minute)

    seconds = t - Second(hours) - Second(minutes)

    return "$hours:$minutes:$seconds"
end

function main(dir::String)::Nothing
    t00::Float64 = time()
    n_param_combinations =
        length(Config.selection_coefficients) *
        length(Config.dispersal_distances) *
        length(Config.mating_types)
    times_taken = fill(NaN, n_param_combinations)
    i = 0
    for selection_coefficient in Config.selection_coefficients,
        dispersal_distance in Config.dispersal_distances,
        mating_type in Config.mating_types

        i += 1
        t0 = time()

        @assert isdir(dir) "output directory not found, $(pwd()), $dir"
        file = "genotype_counts_s_$(selection_coefficient)_l_$(dispersal_distance)_r_$(Config.reproductive_rate)_mating_type_$mating_type.jld2"
        if isfile(joinpath(dir, file))
            println("Skipping $file")
            continue
        end
        println(
            "Running s = $selection_coefficient, l = $dispersal_distance, type of mating = $mating_type",
        )

        fittnesses_by_genotype_first_half::Tuple{Float64,Float64,Float64} =
            (1+selection_coefficient, 1, 1-selection_coefficient)

        curried_mating::Function = if mating_type == "Poisson"
            curry_gamete_production(
                poisson_mating,
                fittnesses_by_genotype_first_half,
                Config.number_of_patches,
                Config.carring_capacity,
                Config.reproductive_rate,
            )
        elseif mating_type == "ConstPop"
            curry_gamete_production(
                multinomial_mating,
                fittnesses_by_genotype_first_half,
                Config.number_of_patches,
                Config.individuals_per_patch,
            )
        else
            throw(ErrorException("Unreachable State"))
        end
        genotype_counts::Array{UInt16,4} = zeros(
            UInt16,
            Config.n_runs,
            ceil(Int, Config.generations/10),
            Config.number_of_patches,
            3,
        )
        @threads for run = 1:Config.n_runs
            genotype_counts[run, :, :, :] .= run_simulation(
                dispersal_distance,
                curried_mating,
                Config.generations,
                Config.number_of_patches,
                Config.individuals_per_patch,
            )
        end

        save_object(joinpath(dir, file), genotype_counts)

        times_taken[i] = time() - t0
        mean_time = filter((x -> ~isnan(x)), times_taken) |> mean
        n_left = n_param_combinations - i
        println(
            "Done, took $(times_taken[i] |> format_time), expected time left $((n_left * mean_time) |> format_time)",
        )
    end
    return
end

main(Config.output_dir)

