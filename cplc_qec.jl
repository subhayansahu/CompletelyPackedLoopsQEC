module cplc_qec

using Random
using Random
using Statistics
using DataFrames, CSV


# =========================
# Direction encoding
# =========================
const N = 0; const E = 1; const S = 2; const W = 3
@inline opp(d::Int) = (d + 2) & 0x3  # 0..3, faster than mod
@inline dirchar(d::Int)::Char = (d==N ? 'N' : d==E ? 'E' : d==S ? 'S' : 'W')
@inline chardir(c::Char)::Int = (c=='N' ? N : c=='E' ? E : c=='S' ? S : W)

# For node type t ∈ {0,1,2}, paired_dir[t+1, d+1] = partner of direction d at that node
# t=0: N<->S, E<->W; t=1: N<->W, E<->S; t=2: N<->E, W<->S
const paired_dir = Int[
    # d:  N  E  S  W
        S  W  N  E;   # t=0
        W  S  E  N;   # t=1
        E  N  W  S;   # t=2
]

# =========================
# Config generator (n=1)
# =========================
struct CPLCGeneratorOpen
    L::Int
    p::Float64
    q::Float64
    prob_cross::Float64
    prob_q::Float64
    prob_1minus_q::Float64
end

function CPLCGeneratorOpen(L::Int, p::Real, q::Real)
    p = float(p); q = float(q)
    tw = p + (1 - p) * q + (1 - p) * (1 - q)
    CPLCGeneratorOpen(L, p, q, p/tw, ((1-p)*q)/tw, ((1-p)*(1-q))/tw)
end

"Return L×L matrix of node types (UInt8 in {0,1,2})."
function generate_configuration(gen::CPLCGeneratorOpen)
    L = gen.L
    config = Matrix{UInt8}(undef, L, L)
    @inbounds for i in 1:L, j in 1:L
        is_A = ((i-1 + j-1) & 1) == 0
        r = rand()
        if r < gen.prob_cross
            config[i,j] = 0x00
        elseif r < gen.prob_cross + gen.prob_q
            config[i,j] = is_A ? 0x01 : 0x02
        else
            config[i,j] = is_A ? 0x02 : 0x01
        end
    end
    return config
end



# =========================
# SurfaceCode neighbor (fast, ints)
# =========================
@inline function neighbor_surfacecode(i::Int, j::Int, d::Int, L::Int)
    # Bulk
    if 0 < i < L-1 && 0 < j < L-1
        if d==W; return (i-1, j, E)
        elseif d==E; return (i+1, j, W)
        elseif d==N; return (i, j+1, S)
        else        ; return (i, j-1, N)
        end
    end
    # Corners
    if i==0 && j==0
        return d==W ? (-1,-1,-1) :
               d==N ? (0,1,S)    :
               d==S ? (1,0,S)    :
                       (1,0,W)    # E
    elseif i==L-1 && j==0
        return d==S ? (-1,-1,-1) :
               d==N ? (L-1,1,S)  :
               d==W ? (L-2,0,E)  :
                       (L-1,1,E)  # E
    elseif i==0 && j==L-1
        return d==N ? (-1,-1,-1) :
               d==E ? (1,L-1,W)  :
               d==W ? (0,L-2,W)  :
                       (0,L-2,N)  # S
    elseif i==L-1 && j==L-1
        return d==E ? (-1,-1,-1) :
               d==N ? (L-2,L-1,N) :
               d==S ? (L-1,L-2,N) :
                       (L-2,L-1,E) # W
    end
    # Edges
    if i==0
        return d==E ? (1,j,W) :
               d==N ? (0,j+1,S) :
               d==S ? (0,j-1,N) :
                       (0, (j & 1)==1 ? j+1 : j-1, W)  # W along boundary
    elseif i==L-1
        return d==W ? (L-2,j,E) :
               d==N ? (L-1,j+1,S) :
               d==S ? (L-1,j-1,N) :
                       (L-1, (j & 1)==1 ? j-1 : j+1, E)  # E along boundary
    elseif j==0
        return d==W ? (i-1,0,E) :
               d==N ? (i,1,S)   :
               d==E ? (i+1,0,W) :
                       (i + ((i & 1)==0 ? 1 : -1), 0, S) # S along boundary
    else # j==L-1
        return d==W ? (i-1,L-1,E) :
               d==E ? (i+1,L-1,W) :
               d==S ? (i,L-2,N)   :
                       (i + ((i & 1)==0 ? -1 : 1), L-1, N) # N along boundary
    end
end

# Map a corner to its boundary label char
@inline function corner_label(i::Int, j::Int, L::Int)::Char
    return (i==0 && j==0)      ? 'W' :
           (i==0 && j==L-1)    ? 'N' :
           (i==L-1 && j==L-1)  ? 'E' :
           (i==L-1 && j==0)    ? 'S' : 'X'
end

# =========================
# Central block edge check (no alloc)
# =========================
@inline function touches_central_edge(i::Int, j::Int, L::Int, R::Int)::Bool
    center = (L - 1) >>> 1                # ÷2
    halfR  = R >>> 1
    imin = center - halfR; imax = center + halfR
    jmin = imin;           jmax = imax
    return ((i>=imin && i<=imax) && (j==jmin || j==jmax)) ||
           ((j>=jmin && j<=jmax) && (i==imin || i==imax))
end

# =========================
# Fast single-strand tracer:
# - start at corner (i0,j0) with boundary label bchar ('W','N','E','S')
# - follow until outside or another corner
# - report (touches_edge, end_label)
# =========================
function trace_surfacecode_touch_and_end!(config::AbstractMatrix{<:Integer},
                                          L::Int, R::Int,
                                          i0::Int, j0::Int, bchar::Char)
    t = Int(config[i0+1, j0+1])          # node type (0,1,2)
    d = paired_dir[t+1, chardir(bchar)+1] # first interior direction
    i, j, rdir = neighbor_surfacecode(i0, j0, d, L)
    touched = false

    @inbounds while i != -1
        # mark touch on current node
        if !touched && touches_central_edge(i, j, L, R)
            touched = true
        end
        # step
        t = Int(config[i+1, j+1])
        d = paired_dir[t+1, rdir+1]
        i, j, rdir = neighbor_surfacecode(i, j, d, L)
    end

    # last valid node before exit is the boundary/corner we've reached
    # neighbor_surfacecode returned (-1,-1,*) after stepping past it;
    # recover it by one reverse step:
    # (i,j) is now -1,-1; previous was at (ip,jp) = (i',j') in the loop.
    # Easiest: we compute end label from rdir and last corner passed.
    # However, to keep it simple and branch-free, we do a cheap local search:
    # Walk one reverse step from the exit:
    # rdir is the returndir at the (invalid) step; opposite of that points to the last node.
    # We can't recompute it without (ip,jp). Instead, we infer end label as:
    # If we exited on the left boundary: (0, j) → could be W or N/S corners handled inside neighbor.
    # Simpler robust approach: recompute one more time from the start, but stop when next step is invalid.
    # (This is still O(path) but we already traced; paths are short from corners.)

    # Re-trace quickly to get final corner label (minimal overhead)
    t = Int(config[i0+1, j0+1])
    d = paired_dir[t+1, chardir(bchar)+1]
    i, j, rdir = neighbor_surfacecode(i0, j0, d, L)
    ip, jp = i0, j0
    @inbounds while i != -1
        ip, jp = i, j
        t = Int(config[i+1, j+1])
        d = paired_dir[t+1, rdir+1]
        i, j, rdir = neighbor_surfacecode(ip, jp, d, L)
    end
    endlbl = corner_label(ip, jp, L)  # 'W','N','E','S' or 'X'

    return touched, endlbl
end

"Compute mean and standard error of a vector of numbers. Returns (μ, se). Handles empty -> (NaN, NaN)."
function _mean_se(v)
    n = length(v)
    n == 0 && return (NaN, NaN)
    μ  = mean(v)
    se = std(v) / sqrt(n)
    return (μ, se)
end

# =========================
# Public sampler (optimized)
# =========================
"""
    sample_monitored_surface_code_extensiveMIE_CMI(L, R, p, q, num_samples; bdy_cond="SurfaceCode")

Optimized version:
- no strand/edge Sets
- traces 4 corner strands on-the-fly
- returns (MIE_center::Vector{Int}, Connection_center::Vector{Int})
"""
function sample_monitored_surface_code_coherent_info(L::Int, R::Int, p::Real, q::Real,
                                                        num_samples::Int; bdy_cond::String="SurfaceCode")
    @assert bdy_cond == "SurfaceCode" "Optimized sampler currently targets bdy_cond='SurfaceCode'"
    @assert L % 2 == 1 "SurfaceCode requires odd L."

    gen = CPLCGeneratorOpen(L, p, q)
    
    coherent_info = Vector{Float64}(undef, num_samples)
    punctured_coherent_info = Vector{Float64}(undef, num_samples)
    
    μ_coherent_info = 0.0
    se_coherent_info = 0.0
    
    μ_punctured_coherent_info = 0.0
    se_punctured_coherent_info = 0.0

    @inbounds for s in 1:num_samples
        cfg = generate_configuration(gen)

        # 4 starts: (corner, label)
        starts = ((0,0,'W'), (0,L-1,'N'), (L-1,L-1,'E'), (L-1,0,'S'))

        all_touch = true
        seen_WS = false
        seen_WE = false
        
        all_bdy = true

        for (i0, j0, b) in starts
            touched, endlbl = trace_surfacecode_touch_and_end!(cfg, L, R, i0, j0, b)
            all_touch &= touched
            all_bdy &= !touched
            if b=='W' && endlbl=='S'
                seen_WS = true
            elseif b=='W' && endlbl=='E'
                seen_WE = true
            end
        end

        MIE_bdy = all_bdy ? 1 : 0
        Connection_logical = seen_WS ? 0 : (seen_WE ? 1 : 2)
        
        coherent_info[s] = Connection_logical==0 ? 1.0 : 0.0
        punctured_coherent_info[s] = (Connection_logical==0 && MIE_bdy == 1) ? 1.0 : 0.0

    end 
    μ_coherent_info, se_coherent_info = _mean_se(coherent_info)
    μ_punctured_coherent_info, se_punctured_coherent_info = _mean_se(punctured_coherent_info)
    return μ_coherent_info, se_coherent_info, μ_punctured_coherent_info, se_punctured_coherent_info
end

end