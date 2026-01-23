This thesis project included the use of three models, two single staged models (i.e., models with non-overlapping generations) and one stage strutured model with overlapping generations.  
To run the models julia must be installed, instructions can be found here: https://julialang.org/downloads/ .

The results from my thesis can be replicated by running the bash script in this directory "run_models.sh", though I do warn that this will take several hours even when multi-proccessed. 
This script "run_models.sh" installs the necessary dependencies, runs the models, creates maximum likleyhood estimates of the cline parameters (cline width, center, etc.) and creates figures of these parameters.
The input parameters¹ can be changed by modifying the files "Config.jl" located in the two model directories "SingleStagedModel" and "StagedStructuredModel". 

To simply run an example model and view the result, run the script "run-one-model.sh". This runs the stage structured model with a somewhat arbitrary parameter set, and for a shorter duration than was used in the thesis, and shows a figure of the allele frequencies and population sizes across the cline.

¹ Note that cline parameters are fitted estimates of values describing the shapes of the clines, and input parameters are values such as the selection pressure and migration rates in the models. 