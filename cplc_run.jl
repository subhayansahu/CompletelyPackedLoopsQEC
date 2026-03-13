include("cplc_opt.jl")

using Random
using LinearAlgebra
using DataFrames, CSV
using Printf


function run(R_list, p, q, num_samples)
    
    bdy_cond = "SurfaceCodeLogicalZ"
                   # folder to store raw lists

    # 1) Run and save raw lists per L
    @time df = cplc_opt.run_and_save(p, q, R_list, num_samples; bdy_cond=bdy_cond, hasglobal = true)

    # out_dir = "cplc_runs"
    curdir = pwd()                # current working directory
    out_dir = joinpath(curdir, "cplc_runs/cplc_cmi_scales")

    # Ensure a directory exists
    function _ensure_dir(dir::AbstractString)
        isdir(dir) || mkpath(dir)
        return dir
    end

    # Canonical filename for a (p,q,num_samples,bdy_cond)
    function _run_filename(p::Real, q::Real, num_samples::Int, bdy_cond::AbstractString;
                           out_dir="cplc_runs")
        _ensure_dir(out_dir)
        @sprintf("%s/run_p%.6f_q%.6f_ns%d_%s.csv",
                 out_dir, float(p), float(q), num_samples, bdy_cond)
    end

    mkpath(out_dir)

    path = _run_filename(p, q, num_samples, bdy_cond; out_dir=out_dir)
    CSV.write(path, df)

    println("Saved:"); println(path)
end

# ### Topo Insulator
# R_list = 3:1:16                          
# num_samples = 1_0000_000
# p, q = 0.15, 0.15

# ### Critical Point
# R_list = 4:4:84                           
# num_samples = 1_00_000
# p, q = 0.0, 0.5

# ### Goldstone
# R_list = 4:4:84                           
# num_samples = 1_00_000
# p, q = 0.33333, 0.5

# ### Insulator
# R_list = 3:1:16                           
# num_samples = 1_0000_000
# p, q = 0.15, 0.85 

############# Scale from q = 0.1
q = 0.1
R_list = 3:2:52

pList = 0.45:0.01:0.65
pList1 = pList[1:7]
pList2 = pList[8:14]
pList3 = pList[15:21]

num_samples = 50000

for p in pList1
    run(R_list, p, q, num_samples)
end

# for p in pList2
#     run(R_list, p, q, num_samples)
# end

# for p in pList3
#     run(R_list, p, q, num_samples)
# end

# ############# Scale from q = 0.0
# q = 0.0
# R_list = 3:2:52

# pList = 0.5:0.025:0.93
# pList1 = pList[1:6]
# pList2 = pList[7:12]
# pList3 = pList[13:18]

# num_samples = 50000

# for p in pList1
#     run(R_list, p, q, num_samples)
# end

# for p in pList2
#     run(R_list, p, q, num_samples)
# end

# for p in pList3
#     run(R_list, p, q, num_samples)
# end
