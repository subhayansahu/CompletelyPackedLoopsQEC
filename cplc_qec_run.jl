include("cplc_qec.jl")

using Random
using Statistics
using DataFrames, CSV
using Printf

# we have to think about this together to forbid the seed overlap
function init_rng(core::Int)
    job_id = haskey(ENV, "SLURM_JOB_ID") ? parse(Int, ENV["SLURM_JOB_ID"]) : 0
    seed = job_id * 100 + core
    Random.seed!(seed)
    println("Initialized RNG with seed = $seed")
end

function run_coherent_info(core::Int, Data_dir::String)
    
    init_rng(core)
    
    pList = 0.00:0.01:1.0
    qList = 0.00:0.01:1.0
    L, R, num_samples = 101, 51, 1000
    bdy_cond = "SurfaceCode"

    μ_coherent_info_list = zeros(Float64, length(pList), length(qList))
    μ_punctured_coherent_info_list = zeros(Float64, length(pList), length(qList))

    for (ip, p) in enumerate(pList)
        for (iq, q) in enumerate(qList)
            μ_coherent_info_list[ip, iq], _, μ_punctured_coherent_info_list[ip, iq], _ = cplc_qec.sample_monitored_surface_code_coherent_info(L, R, p, q, num_samples; bdy_cond=bdy_cond)
        end
    end
    
    df_Ic = DataFrame(μ_coherent_info_list, :auto) 
    df_Icp = DataFrame(μ_punctured_coherent_info_list, :auto) 

    out_dir = joinpath(Data_dir, "cplc_qec_runs_L$(L)_R$(R)_ns$(num_samples)")

    # Ensure a directory exists
    function _ensure_dir(dir::AbstractString)
        isdir(dir) || mkpath(dir)
        return dir
    end

    _ensure_dir(out_dir)

    path = @sprintf("%s/CoherentInfo_core_%03d.csv", out_dir, core)
    CSV.write(path, df_Ic)

    path = @sprintf("%s/CoherentInfoPunctured_core_%03d.csv", out_dir, core)

    CSV.write(path, df_Icp)
    
end

# @time run_coherent_info(1, "cplc_runs")

function run_coherent_info_scale_p(core::Int, Data_dir::String; q = 0.0, num_samples = 100000)
    
    init_rng(core)
    bdy_cond = "SurfaceCode"
    if q == 0.0
        R_list = 10:5:80
    
    
        pList = 0.5:0.025:1.0
        out_dir = joinpath(Data_dir, "cplc_qec_runs_scale_p_left_bdy_moredata_ns$(num_samples)")
    elseif q == 0.1
        # R_list = 10:5:80
        # pList = 0.4:0.025:0.8
        # out_dir = joinpath(Data_dir, "cplc_qec_runs_scale_p_transition_ns$(num_samples)")
        # R_list = 10:5:80
        # pList = 0.5:0.005:0.6
        # out_dir = joinpath(Data_dir, "cplc_qec_runs_scale_p_transition_finer_resolution_ns$(num_samples)")
        
        R_list = 60:20:120
        pList = 0.5:0.005:0.6
        out_dir = joinpath(Data_dir, "cplc_qec_runs_scale_p_transition_finer2_resolution_ns$(num_samples)")
    end
    
    
    

    μ_coherent_info_list = zeros(Float64, length(pList), length(R_list))
    μ_punctured_coherent_info_list = zeros(Float64, length(pList), length(R_list))
    
    for (iR, R) in enumerate(R_list)
        L = 2*R + 1
        for (ip, p) in enumerate(pList)
            μ_coherent_info_list[ip, iR], _, μ_punctured_coherent_info_list[ip, iR], _ = cplc_qec.sample_monitored_surface_code_coherent_info(L, R, p, q, num_samples; bdy_cond=bdy_cond)
        end
    end
    
    df_Ic = DataFrame(μ_coherent_info_list, :auto) 
    df_Icp = DataFrame(μ_punctured_coherent_info_list, :auto) 
       

    # Ensure a directory exists
    function _ensure_dir(dir::AbstractString)
        isdir(dir) || mkpath(dir)
        return dir
    end

    _ensure_dir(out_dir)

    path = @sprintf("%s/CoherentInfo_core_%03d.csv", out_dir, core)
    CSV.write(path, df_Ic)

    path = @sprintf("%s/CoherentInfoPunctured_core_%03d.csv", out_dir, core)

    CSV.write(path, df_Icp)
    
end

function run_coherent_info_scale_q(core::Int, Data_dir::String; p = 0.0, num_samples = 10000)
    
    init_rng(core)
    
    qList = 0.4:0.01:0.6
    out_dir = joinpath(Data_dir, "cplc_qec_runs_scale_q_bottom_bdy_ns$(num_samples)")
    
    R_list = 10:5:80
    
    bdy_cond = "SurfaceCode"

    μ_coherent_info_list = zeros(Float64, length(qList), length(R_list))
    μ_punctured_coherent_info_list = zeros(Float64, length(qList), length(R_list))
    
    for (iR, R) in enumerate(R_list)
        L = 2*R + 1
        for (iq, q) in enumerate(qList)
            μ_coherent_info_list[iq, iR], _, μ_punctured_coherent_info_list[iq, iR], _ = cplc_qec.sample_monitored_surface_code_coherent_info(L, R, p, q, num_samples; bdy_cond=bdy_cond)
        end
    end
    
    df_Ic = DataFrame(μ_coherent_info_list, :auto) 
    df_Icp = DataFrame(μ_punctured_coherent_info_list, :auto) 
       

    # Ensure a directory exists
    function _ensure_dir(dir::AbstractString)
        isdir(dir) || mkpath(dir)
        return dir
    end

    _ensure_dir(out_dir)

    path = @sprintf("%s/CoherentInfo_core_%03d.csv", out_dir, core)
    CSV.write(path, df_Ic)

    path = @sprintf("%s/CoherentInfoPunctured_core_%03d.csv", out_dir, core)

    CSV.write(path, df_Icp)
    
end

function run_coherent_info_scale_p_fixedR(core::Int, Data_dir::String; q = 0.1, num_samples = 10000)
    
    init_rng(core)
    
    if q == 0.0
        pList = 0.5:0.025:1.0
        out_dir = joinpath(Data_dir, "cplc_qec_runs_scale_p_fixedR_left_bdy_moredata_ns$(num_samples)")
    elseif q == 0.1
        pList = 0.4:0.025:0.8
        out_dir = joinpath(Data_dir, "cplc_qec_runs_scale_p_fixedR_transition_ns$(num_samples)")
    end
    
    
    R_list = 10:5:80
    Rfix = 10
    
    bdy_cond = "SurfaceCode"

    μ_coherent_info_list = zeros(Float64, length(pList), length(R_list))
    μ_punctured_coherent_info_list = zeros(Float64, length(pList), length(R_list))
    
    for (iR, R) in enumerate(R_list)
        L = 2*R + 1
        for (ip, p) in enumerate(pList)
            μ_coherent_info_list[ip, iR], _, μ_punctured_coherent_info_list[ip, iR], _ = cplc_qec.sample_monitored_surface_code_coherent_info(L, Rfix, p, q, num_samples; bdy_cond=bdy_cond)
        end
    end
    
    df_Ic = DataFrame(μ_coherent_info_list, :auto) 
    df_Icp = DataFrame(μ_punctured_coherent_info_list, :auto) 
       

    # Ensure a directory exists
    function _ensure_dir(dir::AbstractString)
        isdir(dir) || mkpath(dir)
        return dir
    end

    _ensure_dir(out_dir)

    path = @sprintf("%s/CoherentInfo_Rfix_core_%03d.csv", out_dir, core)
    CSV.write(path, df_Ic)

    path = @sprintf("%s/CoherentInfo_Rfix_Punctured_core_%03d.csv", out_dir, core)

    CSV.write(path, df_Icp)
    
end