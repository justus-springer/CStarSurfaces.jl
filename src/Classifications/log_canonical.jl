# Classification of the non-toric, 1/k-log canonical del Pezzo C*-surfaces, following
# Algorithm 12.8 of [HaHaSp25]: every such surface contracts, column by column and through
# 1/k-log canonical del Pezzo surfaces, onto a combinatorially minimal one (Propositions 10.14
# to 10.16). Conversely, we build up all surfaces from a starting class by extensions.
#
# Sources. From [HaHaSp25]:
#  - the extensions of Construction 6.18: (E1) inserting a column into an arm, (E2) adding v⁺
#    or v⁻ and (E3) adding a new arm, i.e. a redundant extension followed by a proper one,
#  - the starting class: the non-toric combinatorially minimal surfaces together with toric
#    surfaces with r = 1 extended by a new arm (Proposition 12.4, Construction 12.5),
#  - the bound l ≤ 2k²/α for all entries (Theorem 12.7 via Lemma 11.2), where α is a lower
#    bound for min(𝒹⁺, -𝒹⁻), and 0 < 𝒹⁺ ≤ k, -k ≤ 𝒹⁻ < 0 (Theorem 9.17),
#  - the del Pezzo criterion of Proposition 9.4.
# Our own changes (own):
#  - Construction 12.5 only takes B_v, i.e. B with v removed if v is a vertex. We also take B
#    itself, where v becomes a column v^±. Without it, contractions onto toric surfaces having
#    v^± as a vertex are missed, e.g. for l = ((1,1),2,2), d = ((-1,-2),1,1) of case PE.
#  - Instead of one α for the whole starting class, we use α(X) of the surface X being
#    extended, which is valid since extensions only increase α by Proposition 10.15.
#  - Proposition 9.4 is checked directly on the defining data, and before building a
#    candidate only where the chains there change.
#  - Redundant surfaces are discarded: (E3) adds the redundant arm and the new column at once.


defining_data(X :: CStarSurface) =
([[ray(X, i, j)[1] for j = 1 : block_sizes(X, i)] for i = 0 : number_of_blocks(X) - 1],
 [[ray(X, i, j)[2] for j = 1 : block_sizes(X, i)] for i = 0 : number_of_blocks(X) - 1])

# α = min(𝒹⁺, -𝒹⁻), where a parabolic fixed point curve counts as 1, since then v^± = (0, ±1)
# is a vertex of the anticanonical complex.
anticanonical_alpha(X :: CStarSurface) =
min(has_elliptic_fixed_point_plus(X) ? d_plus(X) : 1, has_elliptic_fixed_point_minus(X) ? -d_minus(X) : 1)

# The value q^± = 𝓁^± / 𝓂^± at the ends of the chains of Proposition 9.4, or ±1 for a parabolic
# fixed point curve, or nothing if the cone, platonicity or del Pezzo condition there fails.
function chain_end(elliptic :: Bool, ℓ, m, sgn :: Int)
    if elliptic
        sgn * m > 0 && ℓ > 0 || return nothing
        return ℓ / m
    else
        ℓ > sgn * m || return nothing
        return sgn // 1
    end
end

# The value 𝓁_ij 𝓂_ij of Proposition 9.4 for two adjacent rays of an arm.
chain_value(l1, m1, l2, m2) = (1 // l1 - 1 // l2) / (m1 - m2)

# Proposition 9.4 together with the cone conditions and platonicity: along every arm,
# 𝓁_ij 𝓂_ij decreases strictly from 𝓁⁺/𝓂⁺ (or 1 for D⁺) to 𝓁⁻/𝓂⁻ (or -1 for D⁻).
function is_log_terminal_del_pezzo_data(C, l, d)
    r = length(l) - 1
    m = [d[i] .// l[i] for i in eachindex(l)]
    qp = chain_end(C == EE || C == EP, sum(1 // li[1] for li in l) - r + 1, sum(mi[1] for mi in m), 1)
    qm = chain_end(C == EE || C == PE, sum(1 // li[end] for li in l) - r + 1, sum(mi[end] for mi in m), -1)
    (qp === nothing || qm === nothing) && return false
    for i in eachindex(l)
        q = qp
        for j = 1 : length(l[i]) - 1
            w = chain_value(l[i][j], m[i][j], l[i][j+1], m[i][j+1])
            q > w || return false
            q = w
        end
        q > qm || return false
    end
    return true
end

function add_if_log_canonical!(res, k :: Int, C, l, d)
    length(l) ≥ 3 && all(li -> length(li) ≥ 2 || li[1] ≥ 2, l) || return
    all(i -> all(j -> gcd(l[i][j], d[i][j]) == 1, eachindex(l[i])), eachindex(l)) || return
    all(i -> allunique(d[i] .// l[i]), eachindex(l)) || return
    perms = [sortperm(d[i] .// l[i], rev = true) for i in eachindex(l)]
    l, d = [l[i][perms[i]] for i in eachindex(l)], [d[i][perms[i]] for i in eachindex(l)]
    is_log_terminal_del_pezzo_data(C, l, d) || return
    X = CStarSurface{Int,C}([permutedims([li di]) for (li, di) in zip(l, d)]...)
    log_canonicity(X) ≥ 1 // k || return
    push!(res, normal_form(X))
end

const ADD_PLUS = Dict(EE => PE, EP => PP)
const ADD_MINUS = Dict(EE => EP, PE => PP)

# All 1/k-log canonical del Pezzo surfaces arising from X by one extension (E1), (E2) or (E3),
# with new entries l ≤ Λ, or only by (E3) if `only_new_arm` is set. The bounds on the new d
# come from 0 < 𝒹⁺ ≤ k and -k ≤ 𝒹⁻ < 0, or from the del Pezzo condition 𝓁^± > ±𝓂^± for a
# parabolic fixed point curve, and from slope orderedness.
function log_canonical_extensions(X :: CStarSurface, k :: Int, Λ :: Int; only_new_arm = false)
    res = Set{CStarSurface{Int}}()
    C = case(X)
    l, d = defining_data(X)
    r = length(l) - 1
    m = [d[i] .// l[i] for i in eachindex(l)]
    mp, mm = sum_of_maximal_slopes(X), sum_of_minimal_slopes(X)
    ℓp, ℓm = l_plus(X), l_minus(X)
    ep, em = has_elliptic_fixed_point_plus(X), has_elliptic_fixed_point_minus(X)
    qp, qm = chain_end(ep, ℓp, mp, 1), chain_end(em, ℓm, mm, -1)
    # The chains of Proposition 9.4 and their neighbours of q⁺ and q⁻ in every arm.
    w = [[chain_value(l[i][t], m[i][t], l[i][t+1], m[i][t+1]) for t = 1 : length(l[i]) - 1] for i in eachindex(l)]
    F = [isempty(w[i]) ? qm : w[i][1] for i in eachindex(l)]
    G = [isempty(w[i]) ? qp : w[i][end] for i in eachindex(l)]
    maxF_except = [maximum((F[j] for j in eachindex(l) if j != i); init = qm) for i in eachindex(l)]
    minG_except = [minimum((G[j] for j in eachindex(l) if j != i); init = qp) for i in eachindex(l)]

    for i = 0 : r, L = 1 : Λ
        only_new_arm && break
        li, di, mi = l[i+1], d[i+1], m[i+1]
        top, bottom = mi[1], mi[end]
        # (E1) at the top of arm i: the new 𝓂⁺ is mp - top + D/L, the new 𝓁⁺ is ℓp - 1/li1 + 1/L.
        ℓp2 = ℓp - 1 // li[1] + 1 // L
        for D in fraction_range(L, top, ep ? k * ℓp2 - mp + top : ℓp2 - mp + top; lo_strict = true, hi_strict = !ep)
            gcd(L, D) == 1 || continue
            qp2 = chain_end(ep, ℓp2, mp - top + D // L, 1)
            qp2 === nothing && continue
            wn = chain_value(L, D // L, li[1], top)
            qp2 > maxF_except[i+1] && qp2 > wn > F[i+1] || continue
            add_if_log_canonical!(res, k, C, [j == i ? [L ; li] : l[j+1] for j = 0 : r], [j == i ? [D ; di] : d[j+1] for j = 0 : r])
        end
        # (E1) at the bottom of arm i.
        ℓm2 = ℓm - 1 // li[end] + 1 // L
        for D in fraction_range(L, em ? -k * ℓm2 - mm + bottom : -ℓm2 - mm + bottom, bottom; hi_strict = true, lo_strict = !em)
            gcd(L, D) == 1 || continue
            qm2 = chain_end(em, ℓm2, mm - bottom + D // L, -1)
            qm2 === nothing && continue
            wn = chain_value(li[end], bottom, L, D // L)
            minG_except[i+1] > qm2 && G[i+1] > wn > qm2 || continue
            add_if_log_canonical!(res, k, C, [j == i ? [li ; L] : l[j+1] for j = 0 : r], [j == i ? [di ; D] : d[j+1] for j = 0 : r])
        end
        # (E1) between the rays p and p + 1 of arm i.
        for p = 1 : length(li) - 1
            U = p == 1 ? qp : w[i+1][p-1]
            V = p + 1 == length(li) ? qm : w[i+1][p+1]
            for D in fraction_range(L, mi[p+1], mi[p]; lo_strict = true, hi_strict = true)
                gcd(L, D) == 1 || continue
                U > chain_value(li[p], mi[p], L, D // L) > chain_value(L, D // L, li[p+1], mi[p+1]) > V || continue
                add_if_log_canonical!(res, k, C, [j == i ? [li[1:p] ; L ; li[p+1:end]] : l[j+1] for j = 0 : r],
                                                 [j == i ? [di[1:p] ; D ; di[p+1:end]] : d[j+1] for j = 0 : r])
            end
        end
    end

    # (E2) adding v⁺ or v⁻.
    if !only_new_arm
        haskey(ADD_PLUS, C) && add_if_log_canonical!(res, k, ADD_PLUS[C], l, d)
        haskey(ADD_MINUS, C) && add_if_log_canonical!(res, k, ADD_MINUS[C], l, d)
    end

    # (E3) a new arm with the columns (1, 0) and (L, D), where we may assume the entry 0 by an
    # addition. For D > 0, (L, D) is the top ray, the new 𝓂⁺ is mp + D/L and the new 𝓁⁺ is
    # ℓp + 1/L - 1, while 𝓂⁻ and 𝓁⁻ stay. For D < 0 symmetrically.
    maxF, minG = maximum(F), minimum(G)
    for L = 1 : Λ
        hp = ℓp + 1 // L - 1
        for D in fraction_range(L, 0, ep ? k * hp - mp : hp - mp; lo_strict = true, hi_strict = !ep)
            gcd(L, D) == 1 && qm !== nothing || continue
            qp2 = chain_end(ep, hp, mp + D // L, 1)
            qp2 === nothing && continue
            wn = chain_value(L, D // L, 1, 0 // 1)
            qp2 > maxF && qp2 > wn > qm || continue
            add_if_log_canonical!(res, k, C, [l ; [[L, 1]]], [d ; [[D, 0]]])
        end
        hm = ℓm + 1 // L - 1
        for D in fraction_range(L, em ? -k * hm - mm : -hm - mm, 0; hi_strict = true, lo_strict = !em)
            gcd(L, D) == 1 && qp !== nothing || continue
            qm2 = chain_end(em, hm, mm + D // L, -1)
            qm2 === nothing && continue
            wn = chain_value(1, 0 // 1, L, D // L)
            minG > qm2 && qp > wn > qm2 || continue
            add_if_log_canonical!(res, k, C, [l ; [[1, L]]], [d ; [[0, D]]])
        end
    end
    return res
end

# A unimodular matrix M with det M = s and M v = (0, s), for primitive v and s = ±1.
function to_axis(v, s)
    _, c, e = gcdx(v[1], v[2])
    N = [v[2] -v[1] ; c e]
    return s == 1 ? N : [1 0 ; 0 -1] * N
end

# The lattice points of the convex lattice polygon with the vertices B in counterclockwise order.
function lattice_points(B :: Matrix{Int})
    q = size(B, 2)
    edges = [(B[:, i], B[:, mod1(i + 1, q)] - B[:, i]) for i = 1 : q]
    return [[x, y] for x = minimum(B[1, :]) : maximum(B[1, :]), y = minimum(B[2, :]) : maximum(B[2, :])
            if all(((p, e),) -> e[1] * (y - p[2]) - e[2] * (x - p[1]) ≥ 0, edges)]
end

is_ldp_lattice_polygon(vs) =
(P = convex_hull([LatticePoint(v...) for v in vs]); number_of_vertices(P) == length(vs) && contains_in_interior(LatticePoint(0, 0), P))

# The toric surfaces with r = 1 of Construction 12.5, as (case, l, d): for each almost k-hollow
# LDP polygon B with at most five vertices and each primitive v ∈ B, the polygon B_v, i.e. B
# with v removed if v is a vertex, and (own) B itself, with v moved to the axis.
function toric_starting_matrices(k :: Int)
    res = Set{Tuple{CStarSurfaceCase,Vector{Vector{Int}},Vector{Vector{Int}}}}()
    for P in classify_polygons_genus_one(k; primitive = true)
        q = number_of_vertices(P)
        q ≤ 5 || continue
        B = Matrix{Int}(vertex_matrix(P))
        verts = [B[:, i] for i = 1 : q]
        for v in lattice_points(B)
            v != [0, 0] && gcd(v...) == 1 || continue
            As = [verts]
            v ∈ verts && is_ldp_lattice_polygon(filter(≠(v), verts)) && push!(As, filter(≠(v), verts))
            for A in As, s in (1, -1)
                ws = [to_axis(v, s) * w for w in A]
                plus, minus = [0, 1] ∈ ws, [0, -1] ∈ ws
                C = plus ? (minus ? PP : PE) : (minus ? EP : EE)
                arm0 = sort([(w[2] // -w[1], -w[1], w[2]) for w in ws if w[1] < 0], rev = true)
                arm1 = sort([(w[2] // w[1], w[1], w[2]) for w in ws if w[1] > 0], rev = true)
                (isempty(arm0) || isempty(arm1)) && continue
                push!(res, (C, [[a[2] for a in arm0], [a[2] for a in arm1]], [[a[3] for a in arm0], [a[3] for a in arm1]]))
            end
        end
    end
    return res
end


@doc raw"""
    classify_log_canonical(k :: Int; verbose = false)

Return all non-toric, ``1/k``-log canonical del Pezzo ``\mathbb{C}^*``-surfaces, in normal
form, following Algorithm 12.8 of [HaHaSp25](@cite). The toric ones are the almost
``k``-hollow LDP polygons, see `classify_polygons_genus_one` from `RationalPolygons.jl`.
The classification runs on all available threads.

# Example:

```jldoctest
julia> length.(classify_log_canonical.(1 : 2))
2-element Vector{Int64}:
   34
 1237
```

"""
function classify_log_canonical(k :: Int; verbose = false)
    minimal = classify_combinatorially_minimal(k)
    # Extensions of equivalent defining data are equivalent, so one representative per class suffices.
    matrices = collect(toric_starting_matrices(k))
    representatives = Vector{CStarSurface{Int}}(undef, length(matrices))
    Threads.@threads for n in eachindex(matrices)
        C, l, d = matrices[n]
        representatives[n] = normal_form(CStarSurface{Int,C}([permutedims([li di]) for (li, di) in zip(l, d)]...))
    end
    toric = collect(Set(representatives))
    Λ = floor(Int, 2k^2 / minimum(anticanonical_alpha, [minimal ; toric]))
    bound(X) = min(Λ, floor(Int, 2k^2 / anticanonical_alpha(X)))

    found = Set{CStarSurface{Int}}(minimal)
    parts = Vector{Set{CStarSurface{Int}}}(undef, length(toric))
    Threads.@threads :greedy for n in eachindex(toric)
        parts[n] = log_canonical_extensions(toric[n], k, bound(toric[n]); only_new_arm = true)
    end
    foreach(p -> union!(found, p), parts)
    verbose && @info "Starting class: $(length(found)) surfaces"

    level = collect(found)
    while !isempty(level)
        parts = Vector{Set{CStarSurface{Int}}}(undef, length(level))
        Threads.@threads :greedy for n in eachindex(level)
            parts[n] = log_canonical_extensions(level[n], k, bound(level[n]))
        end
        new = Set{CStarSurface{Int}}()
        for p in parts, Y in p
            Y ∈ found || push!(new, Y)
        end
        union!(found, new)
        level = collect(new)
        verbose && @info "Next level: $(length(new)) new, $(length(found)) in total"
    end
    return collect(found)
end
