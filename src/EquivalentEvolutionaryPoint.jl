export get_EEPs, get_secondary_EEP, compute_distance_and_EEPs!

using DataFrames

"""
    get_EEPs(track, Xc_TAMS)

An example of how to set EEPs.

Compute the indices of Equivalent Evolutionary Points (EEPs) for a single
stellar track.

# Arguments
- `track`: a data table (e.g. `DataFrame`) with columns `c_h1` (central hydrogen)
  and `c_he4` (central helium).
- `Xc_TAMS`: central hydrogen mass fraction defining the Terminal Age Main
  Sequence (TAMS) point.

# Returns
A tuple `(EEPs, EEP_names)`:
- `EEPs::Vector{Int}` — row indices of the six EEPs (`ZAMS`, `IAMS`, `TAMS`,
  `RGBTip`, `ZACHeB`, `TACHeB`); missing EEPs are `0`.
- `EEP_names::Vector{Symbol}` — names of the EEPs..
"""
function get_EEPs(track, Xc_TAMS)
    return get_EEPs_internal(track.c_h1, track.c_he4, size(track,1), Xc_TAMS)
end

"""
    names_of_EEPs_single_star!()

An example of names of EEPs.

Return the list of EEP names for a single star track:
`[:ZAMS, :IAMS, :TAMS, :RGBTip, :ZACHeB, :TACHeB]`.
"""
function names_of_EEPs_single_star!()
    names = [:ZAMS,
             :IAMS,
             :TAMS,
             :RGBTip,
             :ZACHeB,
             :TACHe]
    return names
end

"""
    get_EEPs_internal(central_h1, central_he4, nrows, Xc_TAMS)
An example of set of EEPs.

EEP finder for single star evolution.

Scans `central_h1` and `central_he4` and returns the indices of the six EEPs
(`ZAMS`, `IAMS`, `TAMS`, `RGBTip`, `ZACHeB`, `TACHeB`). If any EEP is not
found, returns a vector of zeros together with the standard EEP names.

# Returns
A tuple `(EEPs, EEP_names)`.
"""
function get_EEPs_internal(central_h1, central_he4, nrows, Xc_TAMS)
    ZAMS_EEP = 0
    IAMS_EEP = 0
    TAMS_EEP = 0
    RGBTip_EEP = 0
    ZACHeB_EEP = 0
    TACHeB_EEP = 0

    EEPs = [0,0,0,0,0,0]

    # ZAMS_EEP
    for i in 1:nrows
        if central_h1[i] < central_h1[1] - 0.0015
            ZAMS_EEP = i
            break
        end
    end
    if ZAMS_EEP == 0
        return EEPs, names_of_EEPs_single_star!()
    end
    EEPs[1] = ZAMS_EEP
    # IAMS_EEP
    for i in ZAMS_EEP+1:nrows
        if central_h1[i] < 0.3
            IAMS_EEP = i
            break
        end
    end
    if IAMS_EEP == 0
        return EEPs, names_of_EEPs_single_star!()
    end
    EEPs[2] = IAMS_EEP
    # TAMS_EEP
    for i in IAMS_EEP+1:nrows
        if central_h1[i] < Xc_TAMS
            TAMS_EEP = i
            break
        end
    end
    if TAMS_EEP == 0
        return EEPs, names_of_EEPs_single_star!()
    end
    EEPs[3] = TAMS_EEP
    # RGBTip_EEP
    for i in TAMS_EEP+1:nrows
        if central_he4[i] < central_he4[TAMS_EEP] - 0.01
            RGBTip_EEP = i
            break
        end
    end
    if RGBTip_EEP == 0
        return EEPs, names_of_EEPs_single_star!()
    end
    EEPs[4] = RGBTip_EEP
    # ZACHeB_EEP
    for i in RGBTip_EEP+1:nrows
        if central_he4[i] < central_he4[RGBTip_EEP] - 0.03
            ZACHeB_EEP = i
            break
        end
    end
    if ZACHeB_EEP == 0
        return EEPs, names_of_EEPs_single_star!()
    end
    EEPs[5] = ZACHeB_EEP
    # TACHeB_EEP
    for i in ZACHeB_EEP+1:nrows
        if central_he4[i] < 1e-4
            TACHeB_EEP = i
            break
        end
    end
    EEPs[6] = TACHeB_EEP
    return EEPs, names_of_EEPs_single_star!()
end


"""
    compute_distance_and_EEPs!(df::DataFrame; Xc_TAMS = 1e-10)

An example of [compute_distance_and_EEPs] function.

Compute EEPs, distances along the track, normalised disctance between EEPs `x`, and
`dtdx` for a single model, and store them as columns of `df`.

Mutates `df` in place, adding or overwriting:
- `:distance` — cumulative Euclidean distance in the `(logTeff, logL)` space,
- `:x` — normalised disctance between EEPs,
- `:dtdx` — derivative of stellar age with respect to `x`.

# Arguments
- `df`: the model's data table with columns.
- `Xc_TAMS`: central hydrogen mass fraction defining the TAMS point (default `1e-10`).

# Returns
A tuple `(EEPs, EEP_names)`.
"""
function compute_distance_and_EEPs!(df::DataFrame; Xc_TAMS=1e-10)

    EEPs, EEP_names = get_EEPs(df, Xc_TAMS)

    distance = zeros(size(df,1))
    delta_log_Teff = 0
    delta_log_L = 0

    for i in 2:size(df,1)
        delta_log_Teff = df.logTeff[i]-df.logTeff[i-1]
        delta_log_L = df.logL[i]-df.logL[i-1]

        distance[i] = distance[i-1] + sqrt(delta_log_Teff^2 + delta_log_L^2)
    end
    df[!,:distance] = distance

    x = zeros(size(df,1))
    for j in 1:(length(EEPs)-1)
        start_EEP = EEPs[j]
        end_EEP = EEPs[j+1]
        if start_EEP==0 || end_EEP==0
            break
        end
        start_distance = df.distance[start_EEP]
        end_distance = df.distance[end_EEP]
        for i in start_EEP:end_EEP
            x[i] = (df.distance[i]-start_distance)/(end_distance-start_distance) + (j-1)
        end
    end
    for i in size(df,1):-1:1
        if x[i] > 0
            x[i:end] .= x[i]
            break
        end
    end
    df[!,:x] = x

    dtdx = zeros(size(df,1))
    for i in 2:size(df,1)
        if (df.x[i]-df.x[i-1])<=0
            continue
        end
        dtdx[i] = (df.star_age[i]-df.star_age[i-1])/(df.x[i]-df.x[i-1])
    end
    df[!,:dtdx] = dtdx

    return EEPs, EEP_names
end

function get_secondary_EEP(x::T, track, interpolated_quantity)::T where{T}
    get_secondary_EEP_internal(x, track.x, getproperty(track, interpolated_quantity))
end
function get_secondary_EEP_internal(x::T, trackx, interp_values)::T where{T}
    #dirty check to not overflow at edge
    lower_i = min(searchsorted(trackx,x).stop, length(trackx)-1)
    return interp_values[lower_i] + (x-trackx[lower_i])/(trackx[lower_i+1]-trackx[lower_i])*(interp_values[lower_i+1]-interp_values[lower_i]) # interpolate in x
end

"""
    check_names_of_EEPs(simplex, models)

Check whether all vertices of `simplex` have compatible EEPs.

Two models are considered incompatible if they have a different number of EEPs
or their `EEP_names` differ at any position.

# Returns
`1` if all vertices are compatible, `0` otherwise.
"""
function check_names_of_EEPs(simplex, models)

    all_good = 1
    model_test1 = models[simplex.point_indeces[1]].EEP_names
    length_test1 = length(model_test1)
    for s in 2:length(simplex.point_indeces)
        model_test2 = models[simplex.point_indeces[s]].EEP_names
        length_test2 = length(model_test2)

        if length_test1 == length_test2
            for k in 1:length_test1
                if model_test1[k] == model_test2[k]
                    continue
                else    
                    all_good = 0
                    break
                end
            end
        else
            all_good = 0
            break
        end
    end
    return all_good
end