# abstract metric
"""
    AbstractMetric

Abstract type for metrics used to compute distances along evolutionary tracks in the `(logTeff, logL)` plane.

Concrete subtypes must implement [`dist`]:

    dist(sim1, sim2, index1, index2, metric)
"""
abstract type AbstractMetric end

"""
    EuclideanMetric <: AbstractMetric

Euclidean distance metric in the `(logTeff, logL)` plane:
``\\sqrt(\\Delta logTeff^{2} + \\Delta logL^{2})``.

This is the default metric used by [`distance_along_curve!`].
"""
struct EuclideanMetric <: AbstractMetric
end

"""
    dist(sim1::SimulationData, sim2::SimulationData, index1, index2,
         metric::EuclideanMetric)

Distance between two points on evolutionary tracks using the given `metric`.

# Arguments
- `sim1`, `sim2`: two [`SimulationData`] objects.
- `index1`, `index2`: row indices into `sim1.df` and `sim2.df` respectively.
- `metric`: an [`AbstractMetric`] instance (`EuclideanMetric`).

# Returns
A `Float64` distance.
"""
function dist(sim1::SimulationData, sim2::SimulationData, index1, index2, metric::EuclideanMetric)
    return _dist_internal(sim1.df.logTeff, sim2.df.logTeff,
                            sim1.df.logL, sim2.df.logL,
                            index1, index2, metric)
end
# internal "barrier" function to make things type stable
function _dist_internal(logTeffs1, logTeffs2,
                        logLs1, logLs2,
                        index1, index2, metric::EuclideanMetric)
    logTeff1 = logTeffs1[index1]
    logTeff2 = logTeffs2[index2]
    logL1 = logLs1[index1]
    logL2 = logLs2[index2]

    return sqrt((logTeff1-logTeff2)^2 + (logL1-logL2)^2)
end

"""
    distance_along_curve!(model::SimulationData, metric::AbstractMetric)

Compute the cumulative distance along a single evolutionary track using
`metric`, and store it as column `:distance` of `model.df`.

Also computes the normalized distance`:x` — a linear coordinate stored as column `:x` of `model.df`.

# Arguments
- `model::SimulationData`: the model.
- `metric::AbstractMetric`: the metric used to compute distances.

# Returns
`nothing`. Result is written into `model.df`.
"""
function distance_along_curve!(model::SimulationData, metric::METRIC) where{METRIC<:AbstractMetric}
    distance = zeros(size(model.df,1))

    for i in 2:size(model.df,1)
        distance[i] = distance[i-1] + dist(model, model, i, i-1, metric)
    end
    model.df[!,:distance] = distance

    x = zeros(size(model.df,1))
    for j in 1:(length(model.EEPs)-1)
        start_EEP = model.EEPs[j]
        end_EEP = model.EEPs[j+1]
        if start_EEP==0 || end_EEP==0
            break
        end
        start_distance = model.df.distance[start_EEP]
        end_distance = model.df.distance[end_EEP]
        _set_normalized_dist_between_EEPs!(x,model.df.distance,
                                            start_EEP, end_EEP, j,
                                            start_distance, end_distance)
    end
    for i in size(model.df,1):-1:1
        if x[i] > 0
            x[i:end] .= x[i]
            break
        end
    end
    model.df[!,:x] = x   
end
function _set_normalized_dist_between_EEPs!(x, distance,
                                                start_EEP, end_EEP, j,
                                                start_distance, end_distance)
    for i in start_EEP:end_EEP
        x[i] = (distance[i]-start_distance)/(end_distance-start_distance) + (j-1)
    end
end