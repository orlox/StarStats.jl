using DataFrames, CSV

export mesa_dataframe_loader

"""
    SimulationData

A single stellar evolution model: the loaded data table together with its
Equivalent Evolutionary Points (EEPs) and input parameters.

# Fields
- `df::DataFrame`: the loaded simulation data table.
- `EEPs::Vector{Int}`: indices of equivalent evolutionary points set by the user.
- `EEP_names::Vector{Symbol}`: names of the equivalent evolutionary points.
- `input_params`: the input parameter values (`Vector{String}`).
- `input_names`: names of the input parameters (`Vector{Symbol}`).

"""
mutable struct SimulationData{A,B}
    df::DataFrame
    EEPs::Vector{Int}
    EEP_names::Vector{Symbol}
    input_params::A
    input_names::B
end

"""
    SimulationData(input_strings, input_names, path_constructor,
                   dataframe_loader, EEP_and_distance_calculator!)

Load a single stellar evolution model and compute its Equivalent Evolutionary Points.

# Arguments
- `input_strings`: the input parameter values (strings).
- `input_names`: names of the input parameters.
- `path_constructor`: function providing path of the data file.
- `dataframe_loader`: function loading the data file into a `DataFrame`.
- `EEP_and_distance_calculator!`: function computing EEPs and distances along the
  track from the loaded `DataFrame`.

# Returns
A `SimulationData` that has the loaded `DataFrame`, the EEP indices and names,
and the input parameters used to identify the model.

"""
function SimulationData(input_strings, input_names, path_constructor, dataframe_loader, EEP_and_distance_calculator!;)

    path = path_constructor(input_strings)
    if !(isfile(path) || isdir(path))
        error("Constructed path $(path) does not exist")
    end
    df = dataframe_loader(path)
    EEPs, EEP_names = EEP_and_distance_calculator!(df)
    return SimulationData(df, EEPs, EEP_names, input_strings, input_names)
   
end


"""
    mesa_dataframe_loader(path)

An example of DataFrame loader.

Load a MESA `history.data` file from `path` into a `DataFrame`.

# Arguments
- `path`: path to a MESA history file.

# Returns
A `DataFrame` with the original MESA columns plus the four columns.
"""
function mesa_dataframe_loader(path)
    df = DataFrame(CSV.File(path, delim=" ", ignorerepeated=true, skipto=7, header=6))
    df[!,:c_h1] = copy(df.center_h1)
    df[!,:c_he4] = copy(df.center_he4)
    df[!,:logTeff] = copy(df.log_Teff)
    df[!,:logL] = copy(df.log_L)
    return df
end