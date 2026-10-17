os_agnostic_path(str::String) =  
    if str[1] == '/'
        joinpath("/", split(str, "/")...)
    else
        joinpath(split(str, "/")...)
    end

os_agnostic_path("/dev/random")
