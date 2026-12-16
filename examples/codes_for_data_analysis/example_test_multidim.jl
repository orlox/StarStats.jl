
function particle_in_box(x_0, y_0, z_0, vx_0, vy_0, vz_0; max_steps=5_000, max_dt=0.1, min_dt =1e-4,friction_coeff=0.95, stop_velocity=0.1)
    x = zeros(max_steps)
    y = zeros(max_steps)
    z = zeros(max_steps)
    vx = zeros(max_steps)
    vy = zeros(max_steps)
    vz = zeros(max_steps)
    time = zeros(max_steps)
    bounces = zeros(Int, max_steps)

    x[1] = x_0
    y[1] = y_0
    z[1] = z_0
    vx[1] = vx_0
    vy[1] = vy_0
    vz[1] = vz_0

    stop_index = max_steps
    for i in 2:max_steps
        dt = max_dt

        #find time it would take to bounce of edges
        if vx[i-1]>0
            dt_bouncex = (1-x[i-1])/vx[i-1]
        else
            dt_bouncex = -x[i-1]/vx[i-1]
        end
        if vy[i-1]>0
            dt_bouncey = (1-y[i-1])/vy[i-1]
        else
            dt_bouncey = -y[i-1]/vy[i-1]
        end

        if vz[i-1]>0
            dt_bouncez = (1-z[i-1])/vz[i-1]
        else
            dt_bouncez = -z[i-1]/vz[i-1]
        end
        #find time it will take to stop
        #simple friction proportional to v^2
        velocity = sqrt(vx[i-1]^2 + vy[i-1]^2 + vz[i-1]^2)
        # acceleration is -\vec{v}/|v|*(|v|^2*friction_coeff)
        friction = velocity^2*friction_coeff
        dt_stop = (velocity-stop_velocity)/friction
        dt_stop = max(dt_stop, min_dt)

        bouncex = false
        bouncey = false
        bouncez = false
        stop = false
        if dt_bouncex <= dt_bouncey && dt_bouncex <= dt_bouncez && dt_bouncex <= dt_stop && dt_bouncex <= dt
            bouncex = true
            dt = dt_bouncex
        elseif dt_bouncey <= dt_bouncex && dt_bouncey <= dt_bouncez && dt_bouncey <= dt_stop && dt_bouncey <= dt
            bouncey = true
            dt = dt_bouncey
        elseif dt_bouncez <= dt_bouncex && dt_bouncez <= dt_bouncey && dt_bouncez <= dt_stop && dt_bouncez <= dt
            bouncez = true
            dt = dt_bouncez
        elseif dt_stop <= dt_bouncex && dt_stop <= dt_bouncey && dt_stop <= dt_bouncez && dt_stop <= dt
            stop = true
            dt = dt_stop
        end

        time[i] = time[i-1] + dt

        if bouncex || bouncey || bouncez
            bounces[i] = bounces[i-1] + 1
        else
            bounces[i] = bounces[i-1]
        end

        # update position
        x[i] = x[i-1] + dt*vx[i-1]
        y[i] = y[i-1] + dt*vy[i-1]
        z[i] = z[i-1] + dt*vz[i-1]

        # update velocity
        friction_x = -vx[i-1]*velocity*friction_coeff
        friction_y = -vy[i-1]*velocity*friction_coeff
        friction_z = -vz[i-1]*velocity*friction_coeff
        if !stop
            vx[i] = vx[i-1] + friction_x*dt
            vy[i] = vy[i-1] + friction_y*dt
            vz[i] = vz[i-1] + friction_z*dt
        else
            vx[i] = stop_velocity*sign(vx[i])
            vy[i] = stop_velocity*sign(vy[i])
            vz[i] = stop_velocity*sign(vz[i])
            stop_index=i
            break
        end

        if bouncex
            vx[i] = -vx[i]
        elseif bouncey
            vy[i] = -vy[i]
        elseif bouncez
            vz[i] = -vz[i]
        end
    end

    #truncate vectors to stop point if needed
    if stop_index < max_steps
        x = x[1:stop_index]
        y = y[1:stop_index]
        z = z[1:stop_index]
        vx = vx[1:stop_index]
        vy = vy[1:stop_index]
        vz = vz[1:stop_index]
        time = time[1:stop_index]
        bounces = bounces[1:stop_index]
    end

    return x,y,z,vx,vy,vz,time, bounces
end

##

function ball_path_constructor(strings::Vector{String})
    try
        mkdir("sims")
    catch e
    end
    mkdir("sims/$(strings[1])_$(strings[2])_$(strings[3])")
    return "sims/$(strings[1])_$(strings[2])_$(strings[3])"
end

function ball_dataframe_loader(path)
    #extract parameters from path and run simulation
    vals = split(path[6:end],'_') # remove 'sims' from name
    vx_0 = parse(Float64, vals[1])
    vy_0 = parse(Float64,vals[2])
    vz_0 = parse(Float64,vals[3])
    x_0 = 0.5
    y_0 = 0.5
    z_0 = 0.5
    x,y,z,vx,vy,vz,time, bounces = particle_in_box(x_0, y_0, z_0, vx_0, vy_0, vz_0)
    return DataFrame(xpos=x,ypos=y,zpos=z,vx=vx,vy=vy,vz=vz,time=time,bounces=bounces) # use xpos since x is reserved for the interpolating variable
end

# EEP loader, each bounce is an EEP in addition to start and stopping points
function get_EEPs_ball(track)
    return get_EEPs_ball_internal(track.bounces)
end
function get_EEPs_ball_internal(bounces)
    if bounces[end] == bounces[end-1]
        EEPs = zeros(Int,maximum(bounces)+2) # we need to have two more EEPs for start and finish
    else
        #unlikely case where simulation finishes at the same time there is a bounce
        EEPs = zeros(Int,maximum(bounces)+1)
    end
    names = Vector{Symbol}(undef, length(EEPs))
    EEPs[1] = 1
    names[1] = :start
    num_EEP = 2
    for i in 2:length(bounces)
        if bounces[i] > bounces[i-1]
            EEPs[num_EEP] = i
            names[num_EEP] = :bounce
            num_EEP += 1
        end
    end
    if bounces[end] == bounces[end-1]
        EEPs[end] = length(bounces)
        names[end] = :stop
    end
    return EEPs, names
end
function compute_distance_and_EEPs_ball!(df::DataFrame)

    EEPs, EEP_names = get_EEPs_ball(df)

    distance = zeros(size(df,1))
    delta_x = 0
    delta_y = 0
    delta_z = 0

    for i in 2:size(df,1)
        delta_x = df.xpos[i]-df.xpos[i-1]
        delta_y = df.ypos[i]-df.ypos[i-1]
        delta_z = df.zpos[i]-df.zpos[i-1]

        distance[i] = distance[i-1] + sqrt(delta_x^2 + delta_y^2 + delta_z^2)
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
        dtdx[i] = (df.time[i]-df.time[i-1])/(df.x[i]-df.x[i-1])
    end
    df[!,:dtdx] = dtdx

    return EEPs, EEP_names
end



struct BallMetric <: StarStats.AbstractMetric
end

function StarStats.dist(sim1::StarStats.SimulationData, sim2::StarStats.SimulationData, index1, index2, metric::BallMetric)
    x1 = sim1.df.xpos[index1]
    x2 = sim2.df.xpos[index2]
    y1 = sim1.df.ypos[index1]
    y2 = sim2.df.ypos[index2]
    z1 = sim1.df.ypos[index1]
    z2 = sim2.df.ypos[index2]

    return sqrt((x1-x2)^2 + (y1-y2)^2 + (z1-z2)^2)
end

#maybe this one can be faster

function remove_duplicate_pairs_simple(mat; eps=1e-10)
    digits = max(1, Int(round(log10(1/eps))))
    n_rows = size(mat, 1)
    
    # Собираем уникальные индексы
    unique_indices = Int[]
    seen = Set{NTuple{n_rows, Float64}}()
    
    for i in 1:size(mat, 2)
        key = ntuple(j -> round(mat[j, i], digits=digits), n_rows)
        if !in(key, seen)  
            push!(unique_indices, i)
            push!(seen, key)
        end
    end
    
    return mat[:, unique_indices]
end
########DIDNT CHECK FROM HERE

function make_inputs3D(input_values,suggest_ref_failed_ball,suggest_extra_ref_ball)
    n_failed = length(suggest_ref_failed_ball[:vx_i])
    n_extra = length(suggest_extra_ref_ball[:vx_i])
    nsims = n_failed + n_extra

    new_data = zeros(3, nsims)

    for i in 1:n_failed
        new_data[1, i] = suggest_ref_failed_ball[:vx_i][i]
        new_data[2, i] = suggest_ref_failed_ball[:vy_i][i]
        new_data[3, i] = suggest_ref_failed_ball[:vz_i][i]
    end

    for k in 1:n_extra
        col_index = n_failed + k
        new_data[1, col_index] = suggest_extra_ref_ball[:vx_i][k]
        new_data[2, col_index] = suggest_extra_ref_ball[:vy_i][k]
        new_data[3, col_index] = suggest_extra_ref_ball[:vz_i][k]
    end
    input_values_total = hcat(input_values, new_data)
    input_values_new = remove_duplicate_pairs_simple(input_values_total; eps=1e-10)
 
    return input_values_new
end

function make_inputs_only_bad_interp3D(input_values,suggest_ref_failed_ball)
    n_failed = length(suggest_ref_failed_ball[:vx_i])
    nsims = n_failed 

    new_data = zeros(2, nsims)

    for i in 1:n_failed
        new_data[1, i] = suggest_ref_failed_ball[:vx_i][i]
        new_data[2, i] = suggest_ref_failed_ball[:vy_i][i]
        new_data[3, i] = suggest_ref_failed_ball[:vz_i][i]
    end

  
    input_values_total = hcat(input_values, new_data)
    input_values_new = remove_duplicate_pairs_simple(input_values_total; eps=1e-10)
 
    return input_values_new
end

function make_new_data_only_bad_interp(model_set_new)
    
    suggest_ref_failed_new= StarStats.refine_model_set_failed_interpolation(model_set_new)
 
    df_new,evol_colors_new= array_of_colors(model_set_new)
   

    return suggest_ref_failed_new, df_new,evol_colors_new

end

function make_random_inputs3D(input_values_old,input_values_new)
    
    number_to_append =  size(input_values_new,2) - size(input_values_old,2)
    new_data = rand(3,number_to_append)
    input_values_total = hcat(input_values_old, new_data)
    input_values_new = remove_duplicate_pairs_simple(input_values_total; eps=1e-10)
    return input_values_new
end

#makes new  modelset with new data 
function make_new_modelset3D(input_values)
    nsims = length(input_values[1,:])
    inputs = Matrix{String}(undef,3,nsims)
    input_names = [:vx_i, :vy_i, :vz_i]
    inputs = string.(input_values) 
    model_set_new = StarStats.StellarModelSet(inputs,input_names, ball_path_constructor, ball_dataframe_loader, compute_distance_and_EEPs_ball!, BallMetric());
    rm("sims", recursive=true)

    return model_set_new
end


#makes new data and returns dataframes with points for refinment and colors for the plot
function make_new_data(model_set_new)
    
    suggest_ref_failed_new= StarStats.refine_model_set_failed_interpolation(model_set_new)
 
    df_new,evol_colors_new= array_of_colors(model_set_new)
   
    suggest_extra_ref_new = suggested_refinment_after_IQR(model_set_new)

    return suggest_ref_failed_new, df_new,evol_colors_new, suggest_extra_ref_new

end

function find_kth_largest(arr, k)
    if k > length(arr) || k < 1
        error("k должно быть между 1 и длиной массива")
    end
    
    n = length(arr)
    return partialsort!(copy(arr), n - k + 1)  # копируем, чтобы не менять исходный
end

function calculate_probability(lengths,simplex_ids)
    total_length = sum(lengths)
    P = lengths ./total_length
    indexes_100 = zeros(Int64,0)

    if length(P) > 100
        indexes_sorted = sortperm(P)
        P = reverse(P[indexes_sorted])
        simplex_ids = reverse(simplex_ids[indexes_sorted])
        P_cum_sum = cumsum(P)
        random_points = sort(rand(100))

        #make a cumulative summ and sort it from biggest to lowest
        #then take random points for 0,1 and see where they lye on that line 
        #then take simplex indexes that we have
        for i in 1:length(random_points)
            for k in 1:length(P_cum_sum)
               if random_points[i] < P_cum_sum[k] 
                   append!(indexes_100, k)    
                   break           
               end
            end
        end
    end
    simplex_ids = simplex_ids[indexes_100]
    return simplex_ids 
end

#probably will work only in 2d
function calculate_simplex_volume(model_set)

    good_volume = 0
    bad_volume = 0
    dim = length(model_set.input_names)
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        points = simplex.points
        #Volume in Nd 1/N!(det(M))
        v1 = points[:, 1]
        M = hcat([points[:, j] - v1 for j in 2:dim+1]...) #matrix 
        volume = abs(det(M)) / factorial(dim)
        
        if volume > 0
            if model_set.can_interpolate_simplex[i] == 1
                good_volume += volume
            else
                bad_volume += volume
            end
        end
    end
    return good_volume, bad_volume

end

function calculate_simplex_area_with_lengths(model_set)

    number_of_bad_simplexes = sum(model_set.can_interpolate_simplex .!= 1)
    number_of_dimensoins = length(model_set.input_names)
    suggested_sims = Dict()
    for input_param in model_set.input_names
        suggested_sims[input_param] = zeros(Float64, 0)
    end
    suggested_sims[:simplex_id] = zeros(Int, 0)

    good_area = 0
    bad_area = 0
    sch = 0
    lengths = Vector{Float64}(undef, number_of_bad_simplexes)
    simplex_ids = Vector{Int64}(undef, number_of_bad_simplexes)

    sides_of_simplex = zeros(Float64,0)
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        for k in 1:length(simplex.point_indeces)
            for m in k+1:length(simplex.point_indeces)
                k_th_model = simplex.point_indeces[k]
                m_th_model = simplex.point_indeces[m]
                dist = 0
                for l in 1: length(model_set.models[k_th_model].input_params)
                    dist = dist+ (parse(Float64,model_set.models[k_th_model].input_params[l])-parse(Float64,model_set.models[m_th_model].input_params[l]))^2
                end
                append!(sides_of_simplex, sqrt(dist))
            end
        end
        #we assume simplex has 3 sides?
        p = sum(sides_of_simplex)/2
        area = p*(p-sides_of_simplex[1])*(p-sides_of_simplex[2])*(p-sides_of_simplex[3])  
        if area > 0
            area = sqrt(area)
            if model_set.can_interpolate_simplex[i] == 1
                good_area = good_area+area
            else
                sch = sch+1
                bad_area = bad_area+area
                #CAREFUL HERE ITS ONLY FOR 2D
                lengths[sch] = (area)^(number_of_dimensoins-1)/(number_of_dimensoins) 
                simplex_ids[sch] = simplex.id
            end
        end
        sides_of_simplex = zeros(Float64,0)  
    end

    #Here we have the 100 ids of simpexes which we want to refine
    simplex_ids = calculate_probability(lengths,simplex_ids)
    for i in 1:length(simplex_ids)
        append!(suggested_sims[:simplex_id], simplex_ids[i])
        simplex =model_set.simplex_interpolant.simplexes[simplex_ids[i]]

        
        #The idea is to devide this edge into half and provide new parameters to calculated models  
        for s in 1:length(model_set.input_names)
            barycenter_coord =simplex.barycenter[s]
            append!(suggested_sims[model_set.input_names[s]], barycenter_coord)  
        end
    end
    #HAVE ONLY UNIQUES BARYCENTERS
    unique_filter = unique(i -> suggested_sims[:simplex_id][i], 1:length(suggested_sims[:simplex_id]))
    for input_param in model_set.input_names
        suggested_sims[input_param] = suggested_sims[input_param][unique_filter]
    end
    suggested_sims[:simplex_id] = suggested_sims[:simplex_id][unique_filter]

    return good_area, bad_area, suggested_sims
end

function make_inputs_lengths(input_values,suggest_ref_failed_ball)
    n_failed = length(suggest_ref_failed_ball[:vx_i])
    a =length(input_values[1,:])
    println("old_inputs_number: $a")
    nsims = n_failed 

    new_data = zeros(2, nsims)

    for i in 1:n_failed
        new_data[1, i] = suggest_ref_failed_ball[:vx_i][i]
        new_data[2, i] = suggest_ref_failed_ball[:vy_i][i]
    end


    input_values_total = hcat(input_values, new_data)
    #println("new inputs_number before duplicates:",length(input_values_total[1,:]))
    input_values_new = remove_duplicate_pairs_simple(input_values_total; eps=1e-10)
    #println("new inputs_number after duplicates:",length(input_values_new[1,:]))

    return input_values_new
end

##
using GLMakie

function visualize_simplex_interpolant3D(ax::Axis3, model_set, si, suggest_ref_failed, suggest_extra_ref, df)
    # Проверяем, что симплексы действительно трёхмерные
    ndims = size(si.points, 1)
    if ndims != 3
        error("Функция ожидает 3D-симплексы, а получила $ndims измерений")
    end

    # Рисуем каждый симплекс (тетраэдр) по его рёбрам
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        pts = simplex.points   # матрица 3×4 (три координаты, 4 вершины)
        
        # Определяем цвет: зелёный (можно интерполировать) или чёрный
        color = model_set.can_interpolate_simplex[i] ? :green : :black
        
        # Рёбра тетраэдра: все возможные пары вершин (6 рёбер)
        edges = [(1,2), (1,3), (1,4), (2,3), (2,4), (3,4)]
        for (a,b) in edges
            lines!(ax,
                [pts[1,a], pts[1,b]],
                [pts[2,a], pts[2,b]],
                [pts[3,a], pts[3,b]],
                color = color, linewidth = 2)
        end
    end

    # Дополнительно: точки для дообучения (синие и розовые)
    if haskey(suggest_ref_failed, model_set.input_names[1])
        xs = suggest_ref_failed[model_set.input_names[1]]
        ys = suggest_ref_failed[model_set.input_names[2]]
        zs = suggest_ref_failed[model_set.input_names[3]]
        scatter!(ax, xs, ys, zs, color = :blue, markersize = 6)
    end
    if haskey(suggest_extra_ref, model_set.input_names[1])
        xs = suggest_extra_ref[model_set.input_names[1]]
        ys = suggest_extra_ref[model_set.input_names[2]]
        zs = suggest_extra_ref[model_set.input_names[3]]
        scatter!(ax, xs, ys, zs, color = :hotpink, markersize = 6)
    end
end


##
nsims = 100
input_values = rand(3,nsims)
input_values = hcat(input_values, [0.00001, 0.00001, 0.00001])
input_values = hcat(input_values, [0.00001, 0.99999, 0.00001])
input_values = hcat(input_values, [0.00001, 0.00001, 0.99999])
input_values = hcat(input_values, [0.00001, 0.99999, 0.99999])
input_values = hcat(input_values, [0.99999, 0.00001, 0.00001])
input_values = hcat(input_values, [0.99999, 0.99999, 0.00001])
input_values = hcat(input_values, [0.99999, 0.00001, 0.99999])
input_values = hcat(input_values, [0.99999, 0.99999, 0.99999])   

inputs = string.(input_values)   # 3×108 матрица строк
input_names = [:vx_i, :vy_i, :vz_i]
##

good_volume_arr = zeros(Float64,0)
bad_volume_arr = zeros(Float64,0)
good_volume_arr_random = zeros(Float64,0)
bad_volume_arr_random = zeros(Float64,0)
number_of_input_values = zeros(0)

model_set_ball = StarStats.StellarModelSet(inputs,input_names, ball_path_constructor, ball_dataframe_loader, compute_distance_and_EEPs_ball!, BallMetric());
rm("sims", recursive=true)
suggest_ref_failed_ball = StarStats.refine_model_set_failed_interpolation(model_set_ball)
suggest_ref_failed_diff_evol_ball = StarStats.refine_model_set_failed_interpolation_diff_evol(model_set_ball)
df_ball,evol_colors_ball = array_of_colors(model_set_ball)
suggest_extra_ref_ball = suggested_refinment_after_IQR(model_set_ball)
good_volume, bad_volume = calculate_simplex_volume(model_set_ball)
append!(good_volume_arr, good_volume)
append!(bad_volume_arr, bad_volume)
append!(number_of_input_values, length(input_values[1,:]))

suggest_ref_failed_old = suggest_ref_failed_ball
suggest_extra_ref_old = suggest_extra_ref_ball
input_values_old = input_values


input_values_old_random = input_values


append!(good_volume_arr_random, good_volume)
append!(bad_volume_arr_random, bad_volume)

step = 1
##

while length(input_values_old) <=1000000
    step = step+1
    number_of_simulations_now = length(input_values_old)
    println("number of sims this step $number_of_simulations_now")
    println("this step is number $step")
    input_values_new = make_inputs3D(input_values_old,suggest_ref_failed_old,suggest_extra_ref_old)
    model_set_new = make_new_modelset3D(input_values_new)
    good_volume, bad_volume = calculate_simplex_volume(model_set_new)
    append!(good_volume_arr, good_volume)
    append!(bad_volume_arr, bad_volume)
    append!(number_of_input_values, length(input_values_new[1,:]))

    suggest_ref_failed_new, df_new,evol_colors_new, suggest_extra_ref_new = make_new_data(model_set_new)
    suggest_ref_failed_old = suggest_ref_failed_new
    suggest_extra_ref_old = suggest_extra_ref_new
    input_values_old = input_values_new

    input_values_new_random = make_random_inputs3D(input_values_old_random, input_values_new) #never change input_values_old_random so the points will always be random
    model_set_random = make_new_modelset3D(input_values_new_random)
    good_volume_random, bad_volume_random = calculate_simplex_volume(model_set_random)
    input_values_old_random = input_values_new_random
    append!(good_volume_arr_random, good_volume_random)
    append!(bad_volume_arr_random, bad_volume_random)


end
##
 #THIS IS VISUALISATION
 fig = Figure()
    ax = Axis3(fig[1,1],
        xlabel = "vx_i",
        ylabel = "vy_i",
        zlabel = "vz_i",
        title = "3D симплексы (зелёные — хорошие, чёрные — плохие)",
        aspect = :data   # сохраняет пропорции
    )

    visualize_simplex_interpolant3D(ax, model_set_new,
        model_set_new.simplex_interpolant,
        suggest_ref_failed_new,
        suggest_extra_ref_new,
        df_new)
    save("simplex_3d_$(step).png", fig)
    #fig 
##
number_of_input_values = log10.(number_of_input_values)
bad_volume_arr = log10.(bad_volume_arr)
bad_volume_arr_random = log10.(bad_volume_arr_random)
##
k = (bad_volume_arr[end]-bad_volume_arr[end-1])/(number_of_input_values[end]-number_of_input_values[end-1])
b = bad_volume_arr[end] - number_of_input_values[end]*k

k_random = (bad_volume_arr_random[end]-bad_volume_arr_random[end-1])/(number_of_input_values[end]-number_of_input_values[end-1])
b_random = bad_volume_arr_random[end] - number_of_input_values[end]*k_random
k_random = round(k_random, digits=2)
k = round(k, digits=2)
y = k.*number_of_input_values.+b
y_random = k_random.*number_of_input_values.+b_random
##
fig = Figure()
    
    ax = Axis(fig[1,1], xlabel="Nsims", ylabel="volume")
    lines!( number_of_input_values, bad_volume_arr,  color="red")
    lines!( number_of_input_values, bad_volume_arr_random,  color="magenta")
    lines!( number_of_input_values, y_random,  color="magenta",linestyle = :dash)
    lines!( number_of_input_values, y,  color="red",linestyle = :dash)
    labels = ["random dots", "middle of longest edge",  "k = $k_random", "k = $k"]
    my_colors = ["magenta", "red", "magenta","red"]


    leg = Legend(fig[1, 2],
        [PolyElement(color=color) for color in my_colors],
        labels,
        valign=:center,  # вертикальное выравнивание по центру
        patchsize=(30, 20),
        labelsize=12
    )
fig
name = "sim_pics/3D_n_low_criteria_w_lines_more.png"
#save(name, fig)

##
fig = Figure()
     ax = Axis3(fig[1,1],xlabel = "x_i",ylabel = "y_i", zlabel = "z_i",title = "trajectory", aspect = :data  )
     xs = model_set_ball.models[1].df.xpos
     ys = model_set_ball.models[1].df.ypos
     zs = model_set_ball.models[1].df.zpos
    scatter!(ax, xs, ys, zs, color = :blue, markersize = 6)
fig

##
array_of_eeps_number = []
model_number = []
for i in 1:length(model_set_ball.models)
    append!(array_of_eeps_number, length(model_set_ball.models[i].EEP_names))
    append!(model_number, i)
end

fig = Figure()
    ax = Axis(fig[1,1], xlabel="model number", ylabel="number of EEPs")
    scatter!(model_number, array_of_eeps_number)
display(fig)


##
