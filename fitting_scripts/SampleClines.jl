using Distributions, DataFrames, JLD2, CSV, IterTools, LambdaFn
include(
    joinpath("..", "StageStructuredModel", "analysis_and_plotting", "PlottingBackend.jl"),
    #becomes "../analysis_and_plotting/PlottingBackend.jl" or "..\\analysis_and_plotting\\PlottingBackend.jl" depending on OS
    #this is done to make the script runnable on any OS
)
using .PlottingBackend

###
function sample_cline!(genotype_counts, n_samples, tag) #samples inplace, replaces the input with a sampled version
    n_i, n_j, n_k = size(genotype_counts)[1:3]
    sampled_patch_cache = zeros(UInt16, (5, 3))
    for (i, j, k) in product(1:n_i, 1:n_j, 1:n_k)
        sampled_patch_cache .= UInt16(0)
        #we only sample adults
        for _ = 1:n_samples
            total_adults = sum(genotype_counts[i, j, k, 3:5, :])

            if total_adults == 0
                break
            end

            # sampling probabilities
            ps = vec(genotype_counts[i, j, k, 3:5, :]) ./ total_adults

            # draw one individual proportional to ps
            rand_index = rand(Categorical(ps))  # from Distributions.jl

            idx = CartesianIndices((3, 3))[rand_index]
            @assert genotype_counts[i, j, k, 2+idx.I[1], idx.I[2]] != UInt16(0) "Trying to sample a non-existing individual"
            genotype_counts[i, j, k, 2+idx.I[1], idx.I[2]] -= UInt16(1)
            sampled_patch_cache[2+idx.I[1], idx.I[2]] += UInt16(1)
        end
        genotype_counts[i, j, k, :, :] .= sampled_patch_cache
    end
    if ~all(Int64.(sum(eachslice(genotype_counts, dims = (4, 5)))) .== n_samples)
        @warn "not all patches could be sampled fully $tag"
    end

end


function make_df(allele_freqs, file)::DataFrame
    allele_freqs_df_winter = DataFrame(allele_freqs[:, end, :], :auto)
    allele_freqs_df_summer = DataFrame(allele_freqs[:, end-1, :], :auto)

    s, l, r, has, haw, vp = PlottingBackend.match_args_from_filename(file)

    insertcols!(
        allele_freqs_df_winter,
        1,
        :run => collect(1:100),
        :s => repeat([s], 100),
        :l => repeat([l], 100),
        :r => repeat([r], 100),
        :has => repeat([has], 100),
        :haw => repeat([haw], 100),
        :T => "Winter",
    )
    insertcols!(
        allele_freqs_df_summer,
        1,
        :run => collect(1:100),
        :s => repeat([s], 100),
        :l => repeat([l], 100),
        :r => repeat([r], 100),
        :has => repeat([has], 100),
        :haw => repeat([haw], 100),
        :T => "Summer",
    )
    return vcat(allele_freqs_df_winter, allele_freqs_df_summer)
end

function sample_files(dir, files, n_samples)
    dfs = DataFrame[]
    for file in files
        genotype_counts = load_object(joinpath(dir, file))[:, (end-1):end, :, :, :]
        sample_cline!(genotype_counts, n_samples, file)

        allele_freqs =
            let adults_counts = sum(eachslice(genotype_counts[:, :, :, 3:5, :], dims = (4)))
                (adults_counts[:, :, :, 3] .+ 0.5adults_counts[:, :, :, 2]) ./
                sum(eachslice(adults_counts, dims = 4))
            end

        push!(dfs, make_df(allele_freqs, file))
    end
    return vcat(dfs...)
end


function load_file_and_make_df_allele_freqs(dir::String, file::String)::DataFrame
    genotype_counts = load_object(joinpath(dir, file))
    allele_freqs =
        let adults_counts = sum(eachslice(genotype_counts[:, :, :, 3:5, :], dims = (4)))
            (adults_counts[:, :, :, 3] .+ 0.5adults_counts[:, :, :, 2]) ./
            sum(eachslice(adults_counts, dims = 4))
        end

    allele_freqs_df_winter = DataFrame(allele_freqs[:, end, :], :auto)
    allele_freqs_df_summer = DataFrame(allele_freqs[:, end-1, :], :auto)

    s, l, r, has, haw, vp = PlottingBackend.match_args_from_filename(file)

    insertcols!(
        allele_freqs_df_winter,
        1,
        :run => collect(1:100),
        :s => repeat([s], 100),
        :l => repeat([l], 100),
        :r => repeat([r], 100),
        :has => repeat([has], 100),
        :haw => repeat([haw], 100),
        :T => "Winter",
    )
    insertcols!(
        allele_freqs_df_summer,
        1,
        :run => collect(1:100),
        :s => repeat([s], 100),
        :l => repeat([l], 100),
        :r => repeat([r], 100),
        :has => repeat([has], 100),
        :haw => repeat([haw], 100),
        :T => "Summer",
    )
    return vcat(allele_freqs_df_winter, allele_freqs_df_summer)
end


function load_file_and_make_df_pop_sizes(dir::String, file::String)::DataFrame
    genotype_counts = load_object(joinpath(dir, file))
    pop_sizes = sum(eachslice(genotype_counts[:, :, :, 3:5, :], dims = (4, 5)))

    pop_sizes_df_winter = DataFrame(pop_sizes[:, end, :], :auto)
    pop_sizes_df_summer = DataFrame(pop_sizes[:, end-1, :], :auto)

    s, l, r, has, haw, vp = PlottingBackend.match_args_from_filename(file)

    insertcols!(
        pop_sizes_df_winter,
        1,
        :run => collect(1:100),
        :s => repeat([s], 100),
        :l => repeat([l], 100),
        :r => repeat([r], 100),
        :has => repeat([has], 100),
        :haw => repeat([haw], 100),
        :T => "Winter",
    )
    insertcols!(
        pop_sizes_df_summer,
        1,
        :run => collect(1:100),
        :s => repeat([s], 100),
        :l => repeat([l], 100),
        :r => repeat([r], 100),
        :has => repeat([has], 100),
        :haw => repeat([haw], 100),
        :T => "Summer",
    )
    return vcat(pop_sizes_df_winter, pop_sizes_df_summer)
end

function main()
    input_dir = joinpath("StageStructuredModel", "results", "raw_output")
    output_dir = joinpath("StageStructuredModel", "results", "cline_samplings")

    files = readdir(input_dir) |> @λ filter((@λ endswith(_, r".jld2|.JLD2")), _)

    files = files[(PlottingBackend.match_args_from_filename.(files) .|> @λ _[1]) .== 0.2]

    vcat(load_file_and_make_df_allele_freqs.(input_dir, files)...) |>
    @λ CSV.write(joinpath(output_dir, "allele_freqs_all_clines.csv"), _)

    vcat(load_file_and_make_df_pop_sizes.(input_dir, files)...) |>
    @λ CSV.write(joinpath(output_dir, "pop_sizes_all_clines.csv"), _)

    f = (
        file -> minimum(
            Int64.(
                sum(
                    eachslice(
                        load_object(joinpath(input_dir, file))[:, (end-1):end, :, 3:5, :],
                        dims = (4, 5),
                    ),
                ),
            ),
        )
    )
    min_population_per_patch = mapreduce(f, min, files)
    print("The minimum population per patch is $min_population_per_patch")

    for n_samples in [1, 2, 5, 10, 20]
        CSV.write(
            joinpath(output_dir, "sparse_sampling_$(n_samples)_df_all_clines.csv"),
            sample_files(input_dir, files, n_samples),
        )
    end
    return
end
main()
