module cplc_opt

using Random
using OffsetArrays
using Statistics
using DataFrames, CSV
using Printf

# ============================== Utilities ==============================

# count occurrences of lattice sites
function occurrences(path::Vector{Tuple{Int,Int}})
    d = Dict{Tuple{Int,Int},Int}()
    @inbounds for s in path
        d[s] = get(d, s, 0) + 1
    end
    return d
end

# ================== CPLC Configuration Generator (n = 1) =================

struct CPLCGeneratorOpen
    L::Int
    p::Float64
    q::Float64
    prob_cross::Float64
    prob_q::Float64
    prob_1minus_q::Float64
end

function CPLCGeneratorOpen(L::Int, p::Real, q::Real)
    p64 = float(p)
    q64 = float(q)
    total_weight = p64 + (1 - p64)*q64 + (1 - p64)*(1 - q64)
    prob_cross     = p64 / total_weight
    prob_q         = (1 - p64) * q64 / total_weight
    prob_1minus_q  = (1 - p64) * (1 - q64) / total_weight
    return CPLCGeneratorOpen(L, p64, q64, prob_cross, prob_q, prob_1minus_q)
end

"""
Generate config as a 0-based L×L OffsetArray{Int} with values:
  0: crossing (N-S, E-W)
  1: curved NW-SE
  2: curved NE-SW
"""
function generate_configuration(gen::CPLCGeneratorOpen)
    L = gen.L
    A = zeros(Int, L, L)
    config = OffsetArray(A, 0:(L-1), 0:(L-1))  # 0-based axes

    pc  = gen.prob_cross
    pq  = gen.prob_q

    # iterate column-major for cache friendliness
    @inbounds for j in 0:(L-1), i in 0:(L-1)
        is_A = ((i + j) % 2) == 0
        r = rand()
        if r < pc
            config[i,j] = 0
        elseif r < pc + pq
            config[i,j] = is_A ? 1 : 2
        else
            config[i,j] = is_A ? 2 : 1
        end
    end
    return config
end

# ======================== Local wiring & neighbors =======================

# directions as Chars to mirror Python single-character strings
const N = 'N'
const S = 'S'
const E = 'E'
const W = 'W'
const X = 'X'

"Return connection pairs for given node_type."
@inline function get_connections(::Int, ::Int, node_type::Int)
    if node_type == 0
        return ((N,S), (E,W))
    elseif node_type == 1
        return ((N,W), (E,S))
    else
        return ((N,E), (W,S))
    end
end

"""
Neighbor with boundary conditions.
Return (ni, nj, ret_dir::Char). Invalid neighbor is (-1,-1,'X').
All coordinates are 0..L-1 (0-based), matching Python.
"""
@inline function get_neighbor(i::Int, j::Int, direction::Char, L::Int; bdy_cond::String="OBC")
    if bdy_cond == "OBC"
        if direction == W; return i > 0      ? (i-1, j, E) : (-1, -1, X) end
        if direction == E; return i < L-1    ? (i+1, j, W) : (-1, -1, X) end
        if direction == N; return j < L-1    ? (i, j+1, S) : (-1, -1, X) end
        if direction == S; return j > 0      ? (i, j-1, N) : (-1, -1, X) end

    elseif bdy_cond == "PBC"
        if direction == W; return ((i-1) % L), j, E end
        if direction == E; return ((i+1) % L), j, W end
        if direction == N; return i, ((j+1) % L), S end
        if direction == S; return i, ((j-1) % L), N end

    elseif bdy_cond == "SurfaceCode"
        @assert isodd(L)

        # Bulk
        if (i > 0 && i < L-1 && j > 0 && j < L-1)
            if direction == W; return i-1, j, E end
            if direction == E; return i+1, j, W end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end

        # Corners
        elseif i == 0 && j == 0
            if direction == W; return -1, -1, E end
            if direction == N; return 0, 1, S end
            if direction == S; return 1, 0, S end
            if direction == E; return 1, 0, W end

        elseif i == L-1 && j == 0
            if direction == S; return -1, -1, N end
            if direction == N; return L-1, 1, S end
            if direction == W; return L-2, 0, E end
            if direction == E; return L-1, 1, E end

        elseif i == 0 && j == L-1
            if direction == N; return -1, -1, S end
            if direction == E; return 1, L-1, W end
            if direction == W; return 0, L-2, W end
            if direction == S; return 0, L-2, N end

        elseif i == L-1 && j == L-1
            if direction == E; return -1, -1, W end
            if direction == N; return L-2, L-1, N end
            if direction == S; return L-1, L-2, N end
            if direction == W; return L-2, L-1, E end

        # Edges
        elseif i == 0
            if direction == E; return i+1, j, W end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end
            if direction == W; return i, (j % 2 == 1 ? j+1 : j-1), W end

        elseif i == L-1
            if direction == W; return i-1, j, E end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end
            if direction == E; return i, (j % 2 == 1 ? j-1 : j+1), E end

        elseif j == 0
            if direction == W; return i-1, j, E end
            if direction == N; return i, j+1, S end
            if direction == E; return i+1, j, W end
            if direction == S; return (i % 2 == 0 ? i+1 : i-1), j, S end

        elseif j == L-1
            if direction == W; return i-1, j, E end
            if direction == E; return i+1, j, W end
            if direction == S; return i, j-1, N end
            if direction == N; return (i % 2 == 0 ? i-1 : i+1), j, N end
        end

    elseif bdy_cond == "SurfaceCodeLogicalX"
        @assert isodd(L)

        # Bulk
        if (i > 0 && i < L-1 && j > 0 && j < L-1)
            if direction == W; return i-1, j, E end
            if direction == E; return i+1, j, W end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end

        # Corners
        elseif i == 0 && j == 0
            if direction == W; return 0, L-1, N end
            if direction == N; return 0, 1, S end
            if direction == S; return 1, 0, S end
            if direction == E; return 1, 0, W end

        elseif i == L-1 && j == 0
            if direction == S; return L-1, L-1, E end
            if direction == N; return L-1, 1, S end
            if direction == W; return L-2, 0, E end
            if direction == E; return L-1, 1, E end

        elseif i == 0 && j == L-1
            if direction == N; return 0, 0, W end
            if direction == E; return 1, L-1, W end
            if direction == W; return 0, L-2, W end
            if direction == S; return 0, L-2, N end

        elseif i == L-1 && j == L-1
            if direction == E; return L-1, 0, S end
            if direction == N; return L-2, L-1, N end
            if direction == S; return L-1, L-2, N end
            if direction == W; return L-2, L-1, E end

        # Edges
        elseif i == 0
            if direction == E; return i+1, j, W end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end
            if direction == W; return i, (j % 2 == 1 ? j+1 : j-1), W end

        elseif i == L-1
            if direction == W; return i-1, j, E end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end
            if direction == E; return i, (j % 2 == 1 ? j-1 : j+1), E end

        elseif j == 0
            if direction == W; return i-1, j, E end
            if direction == N; return i, j+1, S end
            if direction == E; return i+1, j, W end
            if direction == S; return (i % 2 == 0 ? i+1 : i-1), j, S end

        elseif j == L-1
            if direction == W; return i-1, j, E end
            if direction == E; return i+1, j, W end
            if direction == S; return i, j-1, N end
            if direction == N; return (i % 2 == 0 ? i-1 : i+1), j, N end
        end

    elseif bdy_cond == "SurfaceCodeLogicalZ"
        @assert isodd(L)

        # Bulk
        if (i > 0 && i < L-1 && j > 0 && j < L-1)
            if direction == W; return i-1, j, E end
            if direction == E; return i+1, j, W end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end

        # Corners
        elseif i == 0 && j == 0
            if direction == W; return L-1, 0, S end
            if direction == N; return 0, 1, S end
            if direction == S; return 1, 0, S end
            if direction == E; return 1, 0, W end

        elseif i == L-1 && j == 0
            if direction == S; return 0, 0, W end
            if direction == N; return L-1, 1, S end
            if direction == W; return L-2, 0, E end
            if direction == E; return L-1, 1, E end

        elseif i == 0 && j == L-1
            if direction == N; return L-1, L-1, E end
            if direction == E; return 1, L-1, W end
            if direction == W; return 0, L-2, W end
            if direction == S; return 0, L-2, N end

        elseif i == L-1 && j == L-1
            if direction == E; return 0, L-1, N end
            if direction == N; return L-2, L-1, N end
            if direction == S; return L-1, L-2, N end
            if direction == W; return L-2, L-1, E end

        # Edges
        elseif i == 0
            if direction == E; return i+1, j, W end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end
            if direction == W; return i, (j % 2 == 1 ? j+1 : j-1), W end

        elseif i == L-1
            if direction == W; return i-1, j, E end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end
            if direction == E; return i, (j % 2 == 1 ? j-1 : j+1), E end

        elseif j == 0
            if direction == W; return i-1, j, E end
            if direction == N; return i, j+1, S end
            if direction == E; return i+1, j, W end
            if direction == S; return (i % 2 == 0 ? i+1 : i-1), j, S end

        elseif j == L-1
            if direction == W; return i-1, j, E end
            if direction == E; return i+1, j, W end
            if direction == S; return i, j-1, N end
            if direction == N; return (i % 2 == 0 ? i-1 : i+1), j, N end
        end

    elseif bdy_cond == "SurfaceCodeNoLogical"
        @assert isodd(L)

        # Bulk
        if (i > 0 && i < L-1 && j > 0 && j < L-1)
            if direction == W; return i-1, j, E end
            if direction == E; return i+1, j, W end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end

        # Corners
        elseif i == 0 && j == 0
            if direction == W; return 0, 1, W end
            if direction == N; return 0, 1, S end
            if direction == S; return 1, 0, S end
            if direction == E; return 1, 0, W end

        elseif i == L-1 && j == 0
            if direction == S; return i, j, E end
            if direction == N; return L-1, 1, S end
            if direction == W; return L-2, 0, E end
            if direction == E; return i, j, S end

        elseif i == 0 && j == L-1
            if direction == N; return i, j, W end
            if direction == E; return 1, L-1, W end
            if direction == W; return i, j, N end
            if direction == S; return 0, L-2, N end

        elseif i == L-1 && j == L-1
            if direction == E; return i, j-1, E end
            if direction == N; return L-2, L-1, N end
            if direction == S; return L-1, L-2, N end
            if direction == W; return L-2, L-1, E end

        # Edges
        elseif i == 0
            if direction == E; return i+1, j, W end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end
            if direction == W; return i, (j % 2 == 1 ? j-1 : j+1), W end

        elseif i == L-1
            if direction == W; return i-1, j, E end
            if direction == N; return i, j+1, S end
            if direction == S; return i, j-1, N end
            if direction == E; return i, (j % 2 == 1 ? j+1 : j-1), E end

        elseif j == 0
            if direction == W; return i-1, j, E end
            if direction == N; return i, j+1, S end
            if direction == E; return i+1, j, W end
            if direction == S; return (i % 2 == 0 ? i+1 : i-1), j, S end

        elseif j == L-1
            if direction == W; return i-1, j, E end
            if direction == E; return i+1, j, W end
            if direction == S; return i, j-1, N end
            if direction == N; return (i % 2 == 0 ? i-1 : i+1), j, N end
        end
    end

    return -1, -1, X
end

# ============================ Surface helpers ============================

"0-based center (c,c) with c=(L-1)//2, identical to Python."
@inline lattice_center(L::Int) = ((L - 1) ÷ 2, (L - 1) ÷ 2)

"Chebyshev shell of radius R about 0-based center, clipped to [0..L-1]^2."
function square_shell_coords(L::Int, R::Int)
    R < 0 && error("R must be >= 0")
    cx, cy = lattice_center(L)
    shell = Set{Tuple{Int,Int}}()
    if R == 0
        (0 <= cx <= L-1 && 0 <= cy <= L-1) && push!(shell, (cx,cy))
        return shell
    end
    imin, imax = max(0, cx - R), min(L-1, cx + R)
    jmin, jmax = max(0, cy - R), min(L-1, cy + R)

    @inbounds for i in imin:imax
        (0 <= jmin <= L-1) && push!(shell, (i, jmin))
        (0 <= jmax <= L-1) && push!(shell, (i, jmax))
    end
    @inbounds for j in jmin:jmax
        (0 <= imin <= L-1) && push!(shell, (imin, j))
        (0 <= imax <= L-1) && push!(shell, (imax, j))
    end
    return shell
end

"""
Circular shell (Euclidean) of radius R about 0-based center,
clipped to [0..L-1]^2.

`thickness` controls the radial thickness of the shell (default 1.0).

If `fill_diagonals` is true, also include points just inside the shell
along diagonals so that the shell forms a continuous closed shape,
without adding lots of deep interior points.
"""
function circular_shell_coords(L::Int, R::Real; thickness::Real = 1.0,
                               fill_diagonals::Bool = true)
    R < 0       && error("R must be ≥ 0")
    thickness <= 0 && error("thickness must be > 0")

    cx, cy = lattice_center(L)
    shell = Set{Tuple{Int,Int}}()

    if R == 0
        (0 <= cx <= L-1 && 0 <= cy <= L-1) && push!(shell, (cx, cy))
        return shell
    end

    # main shell band [rmin, rmax)
    rmin = max(0.0, R - thickness/2)
    rmax = R + thickness/2
    rmin2 = rmin*rmin
    rmax2 = rmax*rmax

    # bounding box for candidate points
    imin = max(0, floor(Int, cx - rmax))
    imax = min(L-1, ceil(Int, cx + rmax))
    jmin = max(0, floor(Int, cy - rmax))
    jmax = min(L-1, ceil(Int, cy + rmax))

    # --- First pass: standard circular band ---
    @inbounds for i in imin:imax, j in jmin:jmax
        dx = i - cx
        dy = j - cy
        d2 = dx*dx + dy*dy
        if rmin2 <= d2 < rmax2
            push!(shell, (i, j))
        end
    end

    # --- Second pass: fill diagonal gaps with "just inside" points ---
    if fill_diagonals
        current = collect(shell)

        # diagonal directions
        diag_dirs = ((1, 1), (1, -1), (-1, 1), (-1, -1))

        inner_extra_r = max(0.0, R - thickness)
        inner_extra_r2 = inner_extra_r*inner_extra_r

        @inbounds for (x, y) in current
            for (dx, dy) in diag_dirs
                nx, ny = x + dx, y + dy
                if 0 <= nx < L && 0 <= ny < L && (nx, ny) in shell
                    for (mx, my) in ((x + dx, y), (x, y + dy))
                        0 <= mx < L && 0 <= my < L || continue
                        (mx, my) in shell && continue

                        ddx = mx - cx
                        ddy = my - cy
                        d2 = ddx*ddx + ddy*ddy
                        if inner_extra_r2 < d2 < rmax2
                            push!(shell, (mx, my))
                        end
                    end
                end
            end
        end
    end

    return shell
end

@inline _node_touches_edge(i::Int, j::Int, L::Int) =
    (i == 0) || (i == L-1) || (j == 0) || (j == L-1)

"Rotate loop so it starts at anchor if present."
function _normalize_loop_start(loop::Vector{Tuple{Int,Int}}, anchor::Tuple{Int,Int})
    isempty(loop) && return loop
    idx = findfirst(==(anchor), loop)
    idx === nothing && return loop
    return vcat(loop[idx:end], loop[1:idx-1])
end

# =============== Oriented-edge tracer (crossing-safe closure) ============

"""
Follow local wiring from oriented edge (start_i,start_j) --start_dir--> ...
Return loop (list of sites) iff we close by returning to SAME oriented edge.
If an invalid neighbor occurs only with avoid_boundaries=true do we abort early.
"""
function _trace_loop_from(config, L::Int,
                          start_i::Int, start_j::Int, start_dir::Char;
                          bdy_cond::String="OBC", cutoff::Int=200_000, cutoff_ctr::Int=200_000)

    ni0, nj0, ret = get_neighbor(start_i, start_j, start_dir, L; bdy_cond=bdy_cond)
    if (ni0 == -1 && nj0 == -1)
        return nothing
    end

    current = ((start_i, start_j), (ni0, nj0))
    loop = Tuple{Int,Int}[(start_i, start_j)]
    ctr = 0
    cutoff2 = cutoff*cutoff

    while true
        ctr += 1

        ci, cj = current[2]
        push!(loop, (ci, cj))

        @inbounds conns = get_connections(ci, cj, config[ci, cj])
        new_dir::Union{Nothing,Char} = nothing
        @inbounds for pair in conns
            if ret == pair[1] || ret == pair[2]
                new_dir = (ret == pair[1]) ? pair[2] : pair[1]
                break
            end
        end
        new_dir === nothing && return nothing

        nni, nnj, new_ret = get_neighbor(ci, cj, new_dir, L; bdy_cond=bdy_cond)
        if (nni == -1 && nnj == -1)
            return nothing
        end

        # oriented closure condition exactly as Python
        if (ci == start_i && cj == start_j) && (new_dir == start_dir)
            return loop
        end

        dci = ci - start_i
        dcj = cj - start_j
        d2  = dci*dci + dcj*dcj
        d2 > cutoff2 && return nothing
        ctr > cutoff_ctr && return nothing

        current = ((ci, cj), (nni, nnj))
        ret = new_ret
    end
end

# One outgoing direction per local pair; if any fails → return nothing
function find_internal_loop_through_points(config, L::Int, pt1::Tuple{Int,Int};
                                           bdy_cond::String="SurfaceCodeNoLogical",
                                           cutoff::Int=200_000)

    i1, j1 = pt1
    @inbounds conns = get_connections(i1, j1, config[i1, j1])

    candidate_dirs = Char[pair[1] for pair in conns]
    candidate_dirs = unique(candidate_dirs)

    loops = Vector{Vector{Tuple{Int,Int}}}()

    for d0 in candidate_dirs
        loop = _trace_loop_from(config, L, i1, j1, d0; bdy_cond=bdy_cond,
                                cutoff=cutoff)
        loop === nothing && return nothing
        occ = occurrences(loop)
        push!(loops, _normalize_loop_start(loop, pt1))
        if get(occ, pt1, 0) > 2
            break
        end
    end

    for lp in loops
        !isempty(lp) && pop!(lp)
    end
    return loops
end

const ABA_PATTERN = ['A','B','A','B','A']

function track_pathABA(path, A, B)
    track = Char['A']
    ctr   = 1
    len   = length(path)

    @inbounds while ctr < len
        ctr += 1
        path[ctr] === A && push!(track, 'A')
        path[ctr] === B && push!(track, 'B')
    end

    push!(track, 'A')
    return track == ABA_PATTERN
end

function track_pathABAcoll(path, A, Bcoll)
    track = Char['A']
    ctr   = 1
    len   = length(path)

    @inbounds while ctr < len
        ctr += 1
        if path[ctr] == A && track[end] != 'A'
            push!(track, 'A')
        end
        if path[ctr] in Bcoll && track[end] != 'B'
            push!(track, 'B')
        end
    end

    push!(track, 'A')
    return track == ABA_PATTERN
end

# ============================== Local CMI/MIE ============================

function compute_just_pairwise_cmi_mie(config, center_pt, pt, loops, L::Int, R::Int;
                                       bdy_cond::String="SurfaceCodeNoLogical",
                                       cutoff::Int=200_000)

    loops === nothing && return (0.0, 0.0)

    @assert length(loops) == 1 || length(loops) == 2

    cmi_pairwise = 0.0
    mie_pairwise = 0.0

    loop = length(loops) == 1 ? loops[1] : [loops[1]; loops[2]]

    if track_pathABA(loop, center_pt, pt)
        cmi_pairwise = (length(loops) == 2) ? 1.0 : 0.0
        mie_pairwise = 1.0
    end
    return (cmi_pairwise, mie_pairwise)
end

function compute_just_local_cmi_mie(config, center_pt, shell_pts, loops, L::Int, R::Int;
                                    bdy_cond::String="SurfaceCodeNoLogical",
                                    cutoff::Int=200_000)

    @assert length(loops) == 1 || length(loops) == 2

    cmi_local = 0.0
    mie_local = 0.0

    loop = length(loops) == 1 ? loops[1] : [loops[1]; loops[2]]

    if track_pathABAcoll(loop, center_pt, shell_pts)
        cmi_local = (length(loops) == 2) ? 1.0 : 0.0
        mie_local = 1.0
    end

    return (cmi_local, mie_local)
end

function compute_local_cmi_mie(config, L::Int, R::Int;
                               bdy_cond::String="SurfaceCodeNoLogical",
                               cutoff::Int=200_000)
    center_pt = lattice_center(L)
    shell_pts = circular_shell_coords(L, R)

    left_center = (max(0, center_pt[1]-R), center_pt[2])

    loops = find_internal_loop_through_points(config, L, center_pt;
                                              bdy_cond=bdy_cond, cutoff=cutoff)
    loops === nothing && return (0.0, 0.0, 0.0, 0.0)

    cmi_pairwise, mie_pairwise =
        compute_just_pairwise_cmi_mie(config, center_pt, left_center, loops, L, R;
                                      bdy_cond=bdy_cond, cutoff=cutoff)
    cmi_local, mie_local =
        compute_just_local_cmi_mie(config, center_pt, shell_pts, loops, L, R;
                                   bdy_cond=bdy_cond, cutoff=cutoff)

    return (cmi_pairwise, mie_pairwise, cmi_local, mie_local)
end

function compute_local_cmi_mie_smoothed(config, L::Int, R::Int;
                                        bdy_cond::String="SurfaceCodeNoLogical",
                                        cutoff::Int=200_000)
    center_pt = lattice_center(L)
    shell_pts = circular_shell_coords(L, R)

    loops = find_internal_loop_through_points(config, L, center_pt;
                                              bdy_cond=bdy_cond, cutoff=cutoff)
    loops === nothing && return (0.0, 0.0, 0.0, 0.0)

    cmi_local, mie_local =
        compute_just_local_cmi_mie(config, center_pt, shell_pts, loops, L, R;
                                   bdy_cond=bdy_cond, cutoff=cutoff)

    len_shell = length(shell_pts)
    len_shell == 0 && return (0.0, 0.0, cmi_local, mie_local)
    inv_len = 1.0 / len_shell

    cmi_pairwise = 0.0
    mie_pairwise = 0.0
    @inbounds for pt in shell_pts
        c, m = compute_just_pairwise_cmi_mie(config, center_pt, pt, loops, L, R;
                                             bdy_cond=bdy_cond, cutoff=cutoff)
        cmi_pairwise += c * inv_len
        mie_pairwise += m * inv_len
    end
    return (cmi_pairwise, mie_pairwise, cmi_local, mie_local)
end

################ Global CMI and MIE ########################

### Code for independent strands

# build A x = 0 (mod 2) from 0-based constraints
function build_matrix(constraints::Vector{Vector{Int}}, n::Int)
    m = length(constraints)
    A = falses(m, n)  # BitMatrix
    @inbounds for (r, cset) in enumerate(constraints)
        for idx in cset
            A[r, idx+1] = !A[r, idx+1]     # toggle (input is 0-based)
        end
    end
    keep = [any(@view A[r, :]) for r in 1:m]
    return A[keep, :]
end

# RREF over GF(2), in-place, returns pivot columns
function rref_gf2!(A::AbstractMatrix{Bool})
    m, n = size(A)
    pivots = Int[]
    row = 1
    for col in 1:n
        pivot = 0
        @inbounds for r in row:m
            if A[r, col]
                pivot = r
                break
            end
        end
        pivot == 0 && continue

        if pivot != row
            tmp = copy(@view A[row, :])
            A[row, :] .= @view A[pivot, :]
            A[pivot, :] .= tmp
        end

        push!(pivots, col)

        @inbounds for r in 1:m
            if r != row && A[r, col]
                A[r, :] .⊻= @view A[row, :]
            end
        end

        row += 1
        row > m && break
    end
    return pivots
end

# basis of nullspace(A) over GF(2)
function nullspace_gf2(A::AbstractMatrix{Bool})
    m, n = size(A)
    if m == 0
        return [BitVector(j == i for j in 1:n) for i in 1:n]
    end
    B = copy(A)
    pivots = rref_gf2!(B)
    pivotset = Set(pivots)
    free = [j for j in 1:n if j ∉ pivotset]
    basis = Vector{BitVector}()
    for f in free
        v = falses(n)
        row = 1
        @inbounds begin
            v[f] = true
            for p in pivots
                if B[row, f]
                    v[p] = !v[p]
                end
                row += 1
            end
        end
        push!(basis, v)
    end
    return basis
end

# rank over GF(2)
function rank_gf2(M::AbstractMatrix{Bool})
    A = copy(M)
    m, n = size(A)
    row  = 1
    rank = 0
    for col in 1:n
        pivot = 0
        @inbounds for r in row:m
            if A[r, col]
                pivot = r
                break
            end
        end
        pivot == 0 && continue

        if pivot != row
            tmp = copy(@view A[row, :])
            A[row, :] .= @view A[pivot, :]
            A[pivot, :] .= tmp
        end

        @inbounds for r in 1:m
            if r != row && A[r, col]
                A[r, :] .⊻= @view A[row, :]
            end
        end

        row  += 1
        rank += 1
        row > m && break
    end
    return rank
end

# rank of projection of solution space onto a set of coords (1-based)
function projection_rank(basis::Vector{BitVector}, subset::Vector{Int})
    k = length(basis)
    (k == 0 || isempty(subset)) && return 0
    M = falses(length(subset), k)
    @inbounds for (i, idx) in enumerate(subset)
        for (j, b) in enumerate(basis)
            M[i, j] = b[idx]
        end
    end
    return rank_gf2(M)
end

# MI between subset (0-based) and its complement
function mutual_information_bits(n::Int, constraints::Vector{Vector{Int}}, subset0::Vector{Int})
    A = build_matrix(constraints, n)
    basis = nullspace_gf2(A)
    k = length(basis)                           # dim of whole solution space
    subset = [i+1 for i in subset0]             # to 1-based
    comp   = [i for i in 1:n if i ∉ subset]
    rS = projection_rank(basis, subset)
    rC = projection_rank(basis, comp)
    return rS + rC - k
end

### Code for global cmi and mie

# undirected edge canonicalization (for marking visited edges)
const Edge = Tuple{Tuple{Int,Int},Tuple{Int,Int}}

@inline function undirected_edge(a::Tuple{Int,Int}, b::Tuple{Int,Int})::Edge
    return a <= b ? (a,b) : (b,a)
end

function _trace_loop_exclude(config, L::Int,
                             start_i::Int, start_j::Int, start_dir::Char,
                             visited_edges::Set{Edge};
                             bdy_cond::String="OBC",
                             bdy_edges::Set{Edge},
                             cutoff_ctr::Int=200_000)

    edge_set = Edge[]

    ni0, nj0, ret = get_neighbor(start_i, start_j, start_dir, L; bdy_cond=bdy_cond)
    current = ((start_i, start_j), (ni0, nj0))
    edge = undirected_edge(current[1], current[2])

    if edge in visited_edges && edge ∉ bdy_edges
        return nothing, visited_edges
    end

    loop = Tuple{Int,Int}[(start_i, start_j)]
    ctr  = 0

    while true
        ctr += 1
        edge = undirected_edge(current[1], current[2])

        if edge in visited_edges && edge ∉ bdy_edges
            return nothing, visited_edges
        end
        push!(edge_set, edge)

        ci, cj = current[2]
        push!(loop, (ci, cj))

        @inbounds conns = get_connections(ci, cj, config[ci, cj])
        new_dir::Union{Nothing,Char} = nothing
        @inbounds for pair in conns
            if ret == pair[1] || ret == pair[2]
                new_dir = (ret == pair[1]) ? pair[2] : pair[1]
                break
            end
        end

        if new_dir === nothing
            @inbounds for e in edge_set
                push!(visited_edges, e)
            end
            return nothing, visited_edges
        end

        nni, nnj, new_ret = get_neighbor(ci, cj, new_dir, L; bdy_cond=bdy_cond)

        if (ci == start_i && cj == start_j) && (new_dir == start_dir)
            @inbounds for e in edge_set
                push!(visited_edges, e)
            end
            return loop, visited_edges
        end

        current = ((ci, cj), (nni, nnj))
        ret = new_ret

        if ctr > cutoff_ctr
            return nothing, visited_edges
        end
    end
end

function find_internal_loop_through_points_exclude(config, L::Int, pt1::Tuple{Int,Int},
                                                   visited_edges::Set{Edge};
                                                   bdy_cond::String="SurfaceCodeNoLogical",
                                                   bdy_edges::Set{Edge},
                                                   cutoff_ctr::Int=200_000)

    i1, j1 = pt1
    @inbounds conns = get_connections(i1, j1, config[i1, j1])

    candidate_dirs = Char[pair[1] for pair in conns]
    candidate_dirs = unique(candidate_dirs)

    loops = Vector{Vector{Tuple{Int,Int}}}()

    for d0 in candidate_dirs
        loop, visited_edges =
            _trace_loop_exclude(config, L, i1, j1, d0, visited_edges;
                                bdy_cond=bdy_cond,
                                bdy_edges=bdy_edges,
                                cutoff_ctr=cutoff_ctr)
        if loop !== nothing
            push!(loops, _normalize_loop_start(loop, pt1))
            occ = occurrences(loop)
            if get(occ, pt1, 0) > 2
                break
            end
        end
    end

    for lp in loops
        !isempty(lp) && pop!(lp)
    end
    return loops, visited_edges
end

function compute_global_cmi_mie(config, L::Int;
                                bdy_cond::String="SurfaceCodeNoLogical",
                                cutoff_ctr::Int=200_000)

    bdy_edges = Set{Edge}()
    @inbounds for x in 0:L-2
        push!(bdy_edges, undirected_edge((x,0), (x+1,0)))
        push!(bdy_edges, undirected_edge((x,L-1), (x+1,L-1)))
    end
    @inbounds for x in 0:L-2
        push!(bdy_edges, undirected_edge((0,x), (0,x+1)))
        push!(bdy_edges, undirected_edge((L-1,x), (L-1,x+1)))
    end

    bottom_bdy_pts = [(x,0)   for x in 0:L-1]
    top_bdy_pts    = [(x,L-1) for x in 0:L-1]

    visited_edges = Set{Edge}()

    strand     = 0
    constraint = Vector{Int}[]

    # bottom boundary
    for pts in bottom_bdy_pts
        loops, visited_edges =
            find_internal_loop_through_points_exclude(config, L, pts, visited_edges;
                                                      bdy_cond=bdy_cond,
                                                      bdy_edges=bdy_edges,
                                                      cutoff_ctr=cutoff_ctr)

        if !isempty(loops)
            for loop in loops
                constraint_loop = Int[]
                n_pt   = length(loop)
                ticker = 0  # 0: bottom, 1: top
                @inbounds for i_pt in 1:n_pt
                    follow = loop[i_pt]
                    if follow[2] == L-1
                        push!(constraint_loop, follow[1] + L)
                        if ticker == 0
                            strand += 1
                            ticker = 1
                        end
                    elseif follow[2] == 0
                        push!(constraint_loop, follow[1])
                        if ticker == 1
                            strand += 1
                            ticker = 0
                        end
                    end
                end
                if ticker == 1
                    strand += 1
                end
                push!(constraint, constraint_loop)
            end
        end
    end

    # top boundary
    for pts in top_bdy_pts
        loops, visited_edges =
            find_internal_loop_through_points_exclude(config, L, pts, visited_edges;
                                                      bdy_cond=bdy_cond,
                                                      bdy_edges=bdy_edges,
                                                      cutoff_ctr=cutoff_ctr)
        if !isempty(loops)
            for loop in loops
                constraint_loop = Int[]
                n_pt   = length(loop)
                ticker = 1  # 0: bottom, 1: top
                @inbounds for i_pt in 1:n_pt
                    follow = loop[i_pt]
                    if follow[2] == L-1
                        push!(constraint_loop, follow[1] + L)
                        if ticker == 0
                            strand += 1
                            ticker = 1
                        end
                    elseif follow[2] == 0
                        push!(constraint_loop, follow[1])
                        if ticker == 1
                            strand += 1
                            ticker = 0
                        end
                    end
                end
                if ticker == 0
                    strand += 1
                end
                push!(constraint, constraint_loop)
            end
        end
    end

    first_half = collect(0:L-1)
    cmi_int = mutual_information_bits(2L, constraint, first_half)
    mie_int = if strand > 1
        (strand - 2) ÷ 2
    else
        0
    end

    return float(cmi_int), float(mie_int)
end

# ====================== Sampling and aggregation =========================

function sample_cmi_mie(num_samp::Int, p::Real, q::Real, L::Int, R::Int;
                        bdy_cond::String="SurfaceCodeNoLogical",
                        cutoff::Int=1000,
                        hasglobal::Bool=false,
                        cutoff_ctr::Int=200_000)

    gen = CPLCGeneratorOpen(L, p, q)

    cmi_local_list     = Float64[]
    mie_local_list     = Float64[]
    cmi_pairwise_list  = Float64[]
    mie_pairwise_list  = Float64[]
    cmi_global_list    = Float64[]
    mie_global_list    = Float64[]

    @inbounds for _ in 1:num_samp
        config = generate_configuration(gen)

        cmi_pairwise, mie_pairwise, cmi_local, mie_local =
            compute_local_cmi_mie_smoothed(config, L, R;
                                           bdy_cond=bdy_cond, cutoff=cutoff)

        if !isnan(cmi_pairwise)
            push!(cmi_local_list,    cmi_local)
            push!(mie_local_list,    mie_local)
            push!(cmi_pairwise_list, cmi_pairwise)
            push!(mie_pairwise_list, mie_pairwise)
        end

        if hasglobal
            cmi_global, mie_global =
                compute_global_cmi_mie(config, L;
                                       bdy_cond=bdy_cond,
                                       cutoff_ctr=cutoff_ctr)
            if !isnan(cmi_global)
                push!(cmi_global_list, cmi_global)
                push!(mie_global_list, mie_global)
            end
        end
    end

    return (cmi_local_list, mie_local_list,
            cmi_pairwise_list, mie_pairwise_list,
            cmi_global_list, mie_global_list)
end

"Compute mean and standard error of a vector of numbers. Returns (μ, se). Handles empty -> (NaN, NaN)."
function _mean_se(v)
    n = length(v)
    n == 0 && return (NaN, NaN)
    μ  = mean(v)
    se = std(v) / sqrt(n)
    return (μ, se)
end



function run_and_save(p::Real, q::Real, R_list::AbstractVector{<:Integer}, num_samples::Int;
                      bdy_cond::AbstractString="SurfaceCodeLogicalX",
                      hasglobal::Bool=false)

    μ_cmi_local   = Float64[]; se_cmi_local   = Float64[]
    μ_mie_local   = Float64[]; se_mie_local   = Float64[]
    μ_cmi_pair    = Float64[]; se_cmi_pair    = Float64[]
    μ_mie_pair    = Float64[]; se_mie_pair    = Float64[]
    μ_cmi_global  = Float64[]; se_cmi_global  = Float64[]
    μ_mie_global  = Float64[]; se_mie_global  = Float64[]
    L_list        = Int[]

    for R in R_list
        cutoff = 2R + 5
        L      = 2R + 1
        push!(L_list, L)

        cmi_local, mie_local,
        cmi_pairwise, mie_pairwise,
        cmi_global, mie_global =
            sample_cmi_mie(num_samples, p, q, L, R;
                           bdy_cond=bdy_cond,
                           cutoff=cutoff,
                           hasglobal=hasglobal)

        μ,se = _mean_se(cmi_local);    push!(μ_cmi_local,   μ); push!(se_cmi_local,   se)
        μ,se = _mean_se(mie_local);    push!(μ_mie_local,   μ); push!(se_mie_local,   se)
        μ,se = _mean_se(cmi_pairwise); push!(μ_cmi_pair,    μ); push!(se_cmi_pair,    se)
        μ,se = _mean_se(mie_pairwise); push!(μ_mie_pair,    μ); push!(se_mie_pair,    se)
        μ,se = _mean_se(cmi_global);   push!(μ_cmi_global,  μ); push!(se_cmi_global,  se)
        μ,se = _mean_se(mie_global);   push!(μ_mie_global,  μ); push!(se_mie_global,  se)
    end

    df = DataFrame(
        R_list        = R_list,
        L_list        = L_list,
        μ_cmi_local   = μ_cmi_local,   se_cmi_local   = se_cmi_local,
        μ_mie_local   = μ_mie_local,   se_mie_local   = se_mie_local,
        μ_cmi_pair    = μ_cmi_pair,    se_cmi_pair    = se_cmi_pair,
        μ_mie_pair    = μ_mie_pair,    se_mie_pair    = se_mie_pair,
        μ_cmi_global  = μ_cmi_global,  se_cmi_global  = se_cmi_global,
        μ_mie_global  = μ_mie_global,  se_mie_global  = se_mie_global
    )

    return df
end


end # module cplc
