# Introduction
As most people reading this are likely to be unfamiliar with Julia, I will give a brief introduction, assuming the reader is familiar with R or Python.
If you just want to run the model, the next section. 

## Broadcasting

Broadcasting means applying a function to each element of an iterator (ex. a vector or matrix).
As opposed to R (or the Python library numpy), broadcasting in Julia is not implicit. It is instead done using a dot appended after the function name, ex.:

    julia> function f(x)
    julia>    return x+1
    julia> end

    julia> f([1,2,3])
    ERROR...
    julia> f.([1,2,3])
    [2,3,4]

A quirk to know is that binary operators, such as "+, *, -, ^", are broadcasted by placing a "." before the operator, instead of after.

How the function is broadcasted, i.e. over what dimensions it broadcasted over, can be controlled using the functions "eachrow", "eachcol" and "eachslice". These functions divide up an array into "slices", and the broadcasted function is then applied across each slice. 
For example, if one wants to take the sum of each row in a matrix, we can do:

    julia> A = rand(1:10, 10,20) #create a 10x20 (rows x columns) matrix with random numbers in 1:10
    10×20 Matrix{Float64}:
    ...
    julia> sum.(eachrow(A))
    10-element Vector{Float64}:
    ...

One confusing thing to note with the funtions "sum" and "mean"¹ is that they are defined to work on a large number of different types, meaning that broadcasting is actually not required to take the sums of each row or column or slice. Avoiding broadcasting here does give slightly better performance. However, the sum is taken over the opposite dimension compared to when it is broadcasted. F.ex

    julia> sum(eachrow(A))
    20-element Vector{Float64}:
    ...
    julia> sum(eachcol(A))
    10-element Vector{Float64}:
    ...
    julia> sum(eachcol(A)) == sum.(eachrow(A))
    true


¹ Note that mean is not in base and StatsBase needs to be imported to use it.

Further reading: https://blog.glcs.io/broadcasting
Reference: https://docs.julialang.org/en/v1/manual/arrays/#Broadcasting

## Types

Julia has a much more strict behavior around types then R or Python. If a function is not defined for a type passed to it, it will immediately error, allowing for more rapid identification of problems. If you know that a function will only work for certain types you can specify what types the function can except. This both gives clear (and short) error messages and helps with the readability of the code. For example, we can make a function "g" that adds one to the input, and specify that we expect numbers as inputs:

    julia> function g(x::Number) #define g to accept any type of number
    julia>      return x + 1
    julia> end

    julia> g(2)
    3
    julia> g("hi")
    ERROR: MethodError: no method matching g(::String)
    The function `g` exists, but no method is defined for this combination of argument types.

    Closest candidates are:
        g(::Number)
Here Julia errors since no method for "g" is defined were the first (and only) argument is of type "String".

Refrence: https://docs.julialang.org/en/v1/manual/types/

## Function Polymorphism 

Julia has no classes, instead favoring the use of structs to create custom types. 
To implement type-specific functionality function can instead be interpreted by the compliler based on the type passed to it.
In Julia we refer to a function with multiple type specific definitions as one function with multiple methods. For example:

    julia> function f(x::Int64) #define the function f for 64 bit interger inputs
    julia>    return x+1
    julia> end 

    julia> function f(x::Float64) #define the function f for 64 bit float inputs
    julia>    return x+2
    julia> end
    julia> f(2) 
    3
    julia> f(2.3)
    4.3

This is helpful seldom (in my experience) helpful directly to developers. I have used it maybe once in my code. It is however helpful when base functions, such as "+, *, -, ^", have polymorphism as it allows them to work on a large number of types, and for libraries to define methods that use these functions in a way that works for the custom data type they have defined.
For example the function "vcat" (vertical concatenation) is originally intended for vectors, matrices and arrays. However, the library "DataFrames" have defined a new method for it that works on dataframes and combines them row-wise. The same is true for "hcat".

(for anyone interested this definition is in https://github.com/JuliaData/DataFrames.jl/blob/main/src/abstractdataframe/abstractdataframe.jl, a file that will also exist locally if DataFrames is installed.)

Reference: https://docs.julialang.org/en/v1/manual/methods/

## Structs

Julia uses structs for a similar purpose to Python or R's classes. They allow for custom data structures to be treated in a custom way. One creates a struct with the "struct" keyword, ex.:

    julia> struct my_struct
    julia>     x
    julia>     y
    julia> end

One can then make an instance of the struct by calling the struct as if it was a function:

    julia> a = my_struct(10, 5)
    my_struct(10,5)

The fields of a struct is accessed using a ".":

    julia> a.a 
    10
    julia> a.b
    5

One can then define custom methods that work on the struct type (each new struct is interpreted as a different data type). Using function polymorphism we can define a new method for the "sum" function that can take the sum of this new struct:

    julia> function Base.sum(x::my_struct)
    julia>    return x.a + x.b
    julia> end
    julia> sum(a)
    15
Note that we need to, in this case, specify that we want to add a new method to the base function named "sum", and not create a new local function that overwrites "Base.sum", as the "sum" function comes from a module. If the function we want to add a method comes is first defined in the same script, we don't need to specify where it is from. Note that the "sum" function still works as intended for other types, f.ex. vectors and arrays.
In this project I have not defined any methods for the structs I have defined, and have really only used them as named tuples (I should just have used named tuples).

Reference: https://docs.julialang.org/en/v1/manual/types/#Composite-Types

## Plotting

I've now made most of the plots used in my master's project in Julia, specifically in Plot.jl with the GR backend. However, I must admit though a though making simple plots look good is easy, making more complex plots quickly becomes hard and unintuitive. 
Plots.jl is very poorly documented, and you end up relying on community threads to understand simple things like what keywords are available for a given function. Adding elements to plots also tend to have unintuitive consecevenses, with new elements changing previous elements in unexpected ways. 

Julia has many different solutions for plotting, with multiple libraries dedicated to plotting. I have tried Plots.jl, and advice against it, as learning it is very hard due to the limited documentation and there is little to gain from using it instead of libraries in other languages such as matplotlib or ggplot. This does not mean that you shouldn't try yourself. Plots.jl is great for simple plots, and for more complex plots there are definitely solutions, such as other Julia libraries or running other languages plotting libraries through Julia, using RCall or PyCall or PythonCall. I have used RCall some for hypothesis testing, specifically calculating q-values, this works well. I have not tried using PyCall or PythonCall. 

## Conventions

Functions that have a "!" at the end of their name are "inplace" functions, i.e. modify the input (usually only the first argument of the input). 

# Model

The model's parameters can be changed by modifying the values in the config file. The model can be run single-threaded using:

    bash> julia Main.jl Config.jl

You can change what file is used for configuration by changing the second argument, i.e. changing Config.jl to some other julia file with the same constants defined. For example, to test that the model works correctly, without making a large time investment, you can run:

    bash> julia Main.jl TestConfig.jl

Where the file "TestConfig.jl" contains the same constants as "Config.jl", but defines the time-span and population size to smaller values. This will quickly test that the model works correctly. As the output will be of little use, this is set to not be saved. 
The model can be run multi-threaded by using:

    bash> julia -t n Main.jl Config.jl

Where the "n" is replaced with the number of threads you wish to use. This should less than the number of threads your CPU has. I usually set it to 3/4 of the number of cores available. 
To find out how many cores, threads, etc. you have, if you are on Linux (this might work on macOS as well) you can run:
    
    bash> lscpu | grep -E '^Thread|^Core|^Socket|^CPU\('

If you are on Windows, read Microsoft's instructions: https://support.microsoft.com/en-us/windows/find-out-how-many-cores-a-processor-on-a-windows-device-has-3126ef99-0247-33b3-81fc-065e9fb0c35b
