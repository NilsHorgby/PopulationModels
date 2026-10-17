using JLD2
using CSV, DataFrames
using StatsBase
using Optim
using Plots
using LambdaFn
using Distributions
using LinearAlgebra
using ForwardDiff
include("BinomFittingBackend.jl")
using .Backend

let #test
    dir = joinpath("StageStructuredModel", "results", "cline_samplings")
    df = CSV.read(joinpath(dir, "sparse_sampling_2_df_all_clines.csv"),
                  DataFrame
                 )
    CSV.write(joinpath(dir, "testfile.csv"),
              df[1:10, :]
             )


    Backend.fit_file(dir, "testfile.csv", 4)

    df = CSV.read(joinpath(dir, "allele_freqs_all_clines.csv"), DataFrame)
    df_pops = CSV.read(joinpath(dir,"pop_sizes_all_clines.csv"), DataFrame)
    df_pops[:, 8:end] .= 2 .* df_pops[:, 8:end]
    CSV.write(joinpath(dir, "testfile2.csv"),  df[1:10, :])

    Backend.fit_file(dir, "testfile2.csv", df_pops[1:10, :])
end

#=
fit the results from the single stage model
=#
#=
let
    dir = "/home/gadus/programing-projects/julia-projects/ComplexModel/results/"
    df_pops = CSV.read(joinpath(dir, "single_stage_pop_sizes.csv"), DataFrame)
    Backend.fit_file(dir, "single_stage_allele_freqs.csv", df_pops)

    out_file_csv = "fitted_binom_single_stage_allele_freqs.csv"
    out_file_jld = "fitted_binom_single_stage_allele_freqs.jld2"
    Backend.write_to_csv(joinpath(dir, out_file_csv), joinpath(dir, out_file_jld))
end
=#

function fit_single_staged_models() 
    genotype_counts_const, genotype_counts_poisson = let 
        dir =  joinpath("SingleStagedModels","results","raw_output")

        files = readdir(dir) |> 
            @λ filter((@λ .~(isnothing.(match.(r"genotype_counts_s_0.2", _)))), _)

        load_object.(joinpath.(dir,files))
    end

    @assert all(sum(eachslice(genotype_counts_const, dims = 4)) .== 200)

    calc_population_size(arr) = sum(eachslice(arr[:, end, :,:], dims = 3))
    calc_allele_freqs(arr) = (arr[:, end, :, 3] .+ .5arr[:, end, :, 2]) ./ calc_population_size(arr)

    let #fit the data to calculate e.g. width and Center 
        dir =  joinpath("SingleStagedModels", "results", "fitted_data")
        allele_freqs_const = DataFrame(
            calc_allele_freqs(genotype_counts_const),
            :auto
        )
        allele_freqs_poisson = DataFrame(
            calc_allele_freqs(genotype_counts_poisson),
            :auto
        )
        population_sizes_poisson = DataFrame(
            2 .* calc_population_size(genotype_counts_poisson),
            :auto
        )
        [insertcols!(
                df,
                1,
                :run => 1:100,
                :s => repeat([.2],100),
                :l => 1.,
                :r => 1.1,
                :has => 1.,
                :haw => 1.,
                :T => "NA"
            )
            for df in [allele_freqs_const, allele_freqs_poisson, population_sizes_poisson]
        ]

        if ~isfile(joinpath(dir, "fitted_binom_const.csv"))
            Backend.fit_dataframe(allele_freqs_const, 400) |> 
                @λ Backend.write_to_csv(
                    joinpath(dir,"fitted_binom_const.csv"),
                    _
                )
        end
        if ~isfile(joinpath(dir,"fitted_binom_poisson.csv"))
            Backend.fit_dataframe(allele_freqs_poisson, population_sizes_poisson) |> 
                @λ Backend.write_to_csv(
                    joinpath(dir, "fitted_binom_poisson.csv"),
                    _
                )
        end
    end
    return 
end

function fit_stage_structured_model()
    dir = joinpath("StageStructuredModel", "results", "cline_samplings")
    
    for (file, N) in zip(["sparse_sampling_2_df_all_clines.csv",
                          "sparse_sampling_5_df_all_clines.csv",
                          "sparse_sampling_10_df_all_clines.csv",
                          "sparse_sampling_20_df_all_clines.csv"
                        ],
                        [2,5,10,20])
        out_file_csv = joinpath(dir, "fitted_binom_"*file)
        out_file_jld = joinpath(dir, "fitted_binom_"*file[1:(end-3)]*"jld2")
        
        if isfile(out_file_csv) #if the final file already exists, skip this iteration
            println("skipping $out_file_csv")
            continue
        end
        Backend.fit_file(dir, file, 2N)
        Backend.write_to_csv(out_file_csv, out_file_jld)
    end

    file = "allele_freqs_all_clines.csv"
    popsizes_file = "pop_sizes_all_clines.csv"
    out_file_csv = joinpath(dir, "fitted_binom_"*file)
    out_file_jld = joinpath(dir, "fitted_binom_"*file[1:(end-3)]*"jld2")

    if isfile(out_file_csv)
        println("skipping $out_file_csv")
    else
        df = CSV.read(
                joinpath(dir,file), 
                DataFrame
            ) #read allele freqs from complete sampling
        N = CSV.read(
                joinpath(dir, popsizes_file),
                DataFrame
            ) #read pop sizes
        N[:,8:end] = 2 .* N[:,8:end] #double N to get the number of total alleles
        @assert all(Array(round.(Int,df[:,8:end] .* N[:,8:end]) .- df[:,8:end] .* N[:,8:end]) .< 0.01) "The allele freqs don't match N" # check that the allele freqs match N

        Backend.fit_file(dir, file, N)
        Backend.write_to_csv(out_file_csv, out_file_jld)
    end  
end


function main()
    fit_single_staged_models()
    fit_stage_structured_model()
    return
end

main()
