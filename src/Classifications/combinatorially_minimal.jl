# Classification of the non-toric, combinatorially minimal, 1/k-log canonical
# del Pezzo C*-surfaces, following Section 11 of [HaHaSp25].
#
# Sources of the bounds. From [HaHaSp25]:
#  - the possible formats (n_0, ..., n_r; m) of minimal surfaces, listed in the proof of
#    Theorem 11.1: (1,1,1;1), (2,1,1;0), (2,1,1,1;0), (2,2,1;0), (2,2,1,1;0), (2,2,1,1,1;0),
#  - 0 < 𝒹⁺ ≤ k and -k ≤ 𝒹⁻ < 0 for 1/k-log canonical surfaces (Theorem 9.17),
#  - Lemma 11.2: if the anticanonical complex contains the triangle with vertices (0, ±α)
#    and (l, d) in one arm, then l ≤ 2k²/α,
#  - the criteria for contractible columns (Remark 10.10) and del Pezzo surfaces
#    (Proposition 9.4),
#  - the shear and triangle argument for format (2,1,1;0) with a = a' = 1 and 𝒹⁺ < 1/2.
# Our own derivations, marked "(own)" below, replace the bounds of Theorem 11.1, which are
# not all proven in [HaHaSp25] and differ as follows:
#  - (1,1,1;1): l0 ≤ max(2k², 5), l1 ≤ 3, l2 = 2 after sorting, instead of l01 ≤ max(2k², 5),
#    l11 ≤ max(4k², 5), l21 ≤ 5.
#  - (2,1,1;0): l0j ≤ max(2k², 5) instead of l0j ≤ 2k², which misses E6, E7, E8 points, and
#    l11 ≤ max(8k², 2c(k) - 2) instead of max(6, 4k², c(k)), as the triangle argument only
#    gives b ≤ 2c(k) - c.
#  - (2,2,1;0): all l ≤ 15k² instead of l0j, l1j ≤ 6k², k³ + 3k², with the bottom rays
#    determined by the top ones.
#  - (2,2,1,1;0): block 0 is (1, 1) and all l ≤ 2k², instead of l02 ≤ 5 and l ≤ max(2k², 5).
#  - (2,2,1,1,1;0) is empty, which Theorem 11.1 states without proof.
# The bounds on the d_ij are replaced by the intervals coming from 𝒹^±, see `fraction_range`.
#
# Notation: in a format with two blocks of two rays, l = ((a, a'), (b, b'), ...), and
# Δ_i = m_i1 - m_i2. In all formats, α = min(𝒹⁺, -𝒹⁻).
#
# (F1) (own) If two blocks have two rays, then μ := 𝓂⁺ = -𝓂⁻ = Δ0 = Δ1: we have
#      𝓂⁺ - 𝓂⁻ = Δ0 + Δ1, while by Remark 10.10, minimality means Δ_i ≥ max(𝓂⁺, -𝓂⁻).
#      Hence the bottom slopes are m02 = -(m11 + s) and m12 = -(m01 + s), where s is the sum
#      of the slopes of the blocks with one ray.
# (F2) (own) With Δ_i = μ, Proposition 9.4 for the blocks with two rays becomes
#      𝓁⁺ > 1/l_i1 - 1/l_i2 > -𝓁⁻, i.e. also the tuples with a and a' exchanged are platonic.
# (F3) (own) If the tuple at x⁺ consists of three entries ≥ 2, i.e. is of type D or E, then
#      𝒹⁺ = 𝓂⁺ abc / (abc 𝓁⁺) ≥ 1/4, since abc 𝓁⁺ ∈ {1, 2, 3, 4} is an integer. Likewise for x⁻.


# The integers d with lo ≤ d / l ≤ hi, strict where indicated.
function fraction_range(l :: Int, lo, hi; lo_strict = false, hi_strict = false)
    dmin = lo_strict ? floor(Int, l * lo) + 1 : ceil(Int, l * lo)
    dmax = hi_strict ? ceil(Int, l * hi) - 1 : floor(Int, l * hi)
    return dmin : dmax
end

# Whether a tuple at an elliptic fixed point is platonic, i.e. 𝓁 > 0.
is_platonic_tuple(ls :: Int...) = sum(1 .// ls) > length(ls) - 2

# The maximal area of almost k-hollow LDP triangles, see Theorem 4.11 of [HaHaSp25].
max_area_of_almost_hollow_triangles(k :: Int) =
maximum(euclidean_area(P) for P in classify_polygons_genus_one(k; primitive = true) if number_of_vertices(P) == 3) * k^2

function add_if_minimal_log_canonical!(res, k :: Int, C, l, d)
    all(i -> all(j -> gcd(l[i][j], d[i][j]) == 1, eachindex(l[i])), eachindex(l)) || return
    all(i -> allunique(d[i] .// l[i]), eachindex(l)) || return
    X = CStarSurface{Int,C}([permutedims([li di]) for (li, di) in zip(l, d)]...)
    has_elliptic_fixed_point_plus(X) && (sum_of_maximal_slopes(X) > 0 || return)
    has_elliptic_fixed_point_minus(X) && (sum_of_minimal_slopes(X) < 0 || return)
    is_del_pezzo(X) && log_canonicity(X) ≥ 1 // k && is_combinatorially_minimal(X) || return
    push!(res, normal_form(X))
end


@doc raw"""
    classify_combinatorially_minimal(k :: Int)

Return all non-toric, combinatorially minimal, ``1/k``-log canonical del Pezzo
``\mathbb{C}^*``-surfaces, in normal form, see Section 11 of [HaHaSp25](@cite).

# Example:

```jldoctest
julia> length.(classify_combinatorially_minimal.(1 : 2))
2-element Vector{Int64}:
 15
 67
```

"""
function classify_combinatorially_minimal(k :: Int)
    res = Set{CStarSurface{Int}}()

    # (1,1,1;1): l = (l0, l1, l2) with D⁺ and x⁻.
    # (own) The blocks can be permuted, so let l0 ≥ l1 ≥ l2 ≥ 2. Platonicity leaves (q, 2, 2)
    # and E6, E7, E8, so l1 ≤ 3, l2 = 2, and l0 ≤ 5 unless (q, 2, 2). In that case d1 = d2 = 1
    # and 𝒹⁻ = d0 + q is an integer ≤ -1, while v⁺ = (0, 1) is a vertex of the anticanonical
    # complex. So Lemma 11.2 applies with α = 1 and gives q ≤ 2k².
    for l0 = 2 : max(2k^2, 5), l1 = 2 : min(l0, 3), l2 = 2 : 2
        ℓ = 1 // l0 + 1 // l1 + 1 // l2 - 1
        ℓ > 0 || continue
        for d1 = 1 : l1 - 1, d2 = 1 : l2 - 1
            s = d1 // l1 + d2 // l2
            for d0 in fraction_range(l0, -k * ℓ - s, -s; hi_strict = true)
                add_if_minimal_log_canonical!(res, k, PE, [[l0], [l1], [l2]], [[d0], [d1], [d2]])
            end
        end
    end

    # (2,1,1;0): l = ((a, a'), b, c) with b ≥ c ≥ 2, permuting the blocks 1 and 2.
    # (own) a, a' ≤ max(2k², 5): if a ≥ 6, platonicity forces b = c = 2, so 𝒹⁺ = d01 + a and
    # 𝒹⁻ = d02 + a' are integers, α ≥ 1 and Lemma 11.2 gives a ≤ 2k². Likewise for a'.
    # (own) If a, a' ≥ 2, then α ≥ 1/4 by (F3), so b ≤ 8k².
    # (own) If a = 1 and a' ≥ 2 and b > max(5, 2k), then (a', b, c) = (2, b, 2). Now -𝒹⁻ ≤ k forces
    # d02 = -2 and d11 ≥ b/2 - k, and 𝓂⁺ > 0 forces d01 ≥ 0. Hence 𝒹⁺ ≥ 1/2, -𝒹⁻ ≥ 1/2 and
    # b ≤ 4k². The case a ≥ 2, a' = 1 follows by inversion.
    # (own) If a = a' = 1, then 𝒹⁺ - 𝒹⁻ = (d01 - d02) bc / (b + c) ≤ 2k gives c ≤ 4k, and b ≤ 4k²
    # if α ≥ 1/2. If 𝒹⁺ < 1/2, then d01 = -1 as in [HaHaSp25]. The shear (x, y) ↦ (x, y - x) on
    # arm 1 turns the triangles of arms 1 and 2 into the triangle with vertices (-c, d21),
    # (b, d11 - b), (0, 𝒹⁻), with (0, 𝒹⁺) on its upper edge, whose interior contains no point
    # of kℤ² except 0. If 𝒹⁻ > -1, then bc / (b + c) < 3/2 forces b ≤ 5. Otherwise it contains
    # the almost k-hollow LDP triangle with vertices (-c, d21), (b, d11 - b), (0, -1), of area
    # (b + c)(𝒹⁺ + 1) / 2 ≥ (b + c) / 2, so b ≤ 2c(k) - 2. The case -𝒹⁻ < 1/2 follows by inversion.
    ck = max_area_of_almost_hollow_triangles(k)
    for a = 1 : max(2k^2, 5), a2 = 1 : max(2k^2, 5)
        Bb = a ≥ 2 && a2 ≥ 2 ? 8k^2 : a == 1 && a2 == 1 ? max(4k^2, floor(Int, 2ck) - 2, 5) : max(4k^2, 5)
        Bc = a == 1 && a2 == 1 ? 4k : Bb
        for b = 2 : Bb, c = 2 : min(b, Bc)
            ℓp, ℓm = 1 // a + 1 // b + 1 // c - 1, 1 // a2 + 1 // b + 1 // c - 1
            ℓp > 0 && ℓm > 0 || continue
            for d11 = 1 : b - 1, d21 = 1 : c - 1
                gcd(b, d11) == 1 && gcd(c, d21) == 1 || continue
                s = d11 // b + d21 // c
                for d01 in fraction_range(a, -s, k * ℓp - s; lo_strict = true),
                    d02 in fraction_range(a2, -k * ℓm - s, -s; hi_strict = true)
                    add_if_minimal_log_canonical!(res, k, EE, [[a, a2], [b], [c]], [[d01, d02], [d11], [d21]])
                end
            end
        end
    end

    # (2,1,1,1;0): l = ((a, a'), b, c, e) with b ≥ c ≥ e ≥ 2.
    # (own) Platonicity of (a, b, c, e) forces a = 1 and (b, c, e) of type D or E, likewise
    # a' = 1, so c ≤ 3 and e = 2. For (q, 2, 2), 𝒹⁺ = q d01 + d11 + q and 𝒹⁻ = q d02 + d11 + q
    # are integers, so α ≥ 1 and Lemma 11.2 gives q ≤ 2k². Hence b ≤ max(2k², 5).
    for b = 2 : max(2k^2, 5), c = 2 : min(b, 3)
        ℓ = 1 // b + 1 // c + 1 // 2 - 1
        ℓ > 0 || continue
        for d11 = 1 : b - 1, d21 = 1 : c - 1
            gcd(b, d11) == 1 && gcd(c, d21) == 1 || continue
            s = d11 // b + d21 // c + 1 // 2
            for d01 in fraction_range(1, -s, k * ℓ - s; lo_strict = true),
                d02 in fraction_range(1, -k * ℓ - s, -s; hi_strict = true)
                add_if_minimal_log_canonical!(res, k, EE, [[1, 1], [b], [c], [2]], [[d01, d02], [d11], [d21], [1]])
            end
        end
    end

    # (2,2,1;0): l = ((a, a'), (b, b'), c) with c ≥ 2.
    # (own) By (F1), a' and b' are the denominators of m02 = -(m11 + m21), m12 = -(m01 + m21).
    # By (F2), all four triples (x, y, c) with x ∈ {a, a'}, y ∈ {b, b'} are platonic. If a, b ≥ 2,
    # then 𝒹⁺ ≥ 1/4 by (F3). Otherwise 𝓁⁺ ≤ 3/2 and μ ≥ 1 / min(aa', bb') ≥ 1/5, since
    # Δ0 = det / aa' and Δ1 = det / bb' with integral determinants, and if say a = 1 and a' ≥ 6,
    # then platonicity of (a', b, c), (a', b', c) forces b, b' ≤ 2. So 𝒹⁺ ≥ 2/15, likewise
    # -𝒹⁻ ≥ 2/15, and Lemma 11.2 gives l ≤ 15k² for all entries.
    B = 15k^2
    for a = 1 : B, b = 1 : B, c = 2 : B
        ℓp = 1 // a + 1 // b + 1 // c - 1
        ℓp > 0 || continue
        for d11 = 0 : b - 1, d21 = 1 : c - 1
            gcd(b, d11) == 1 && gcd(c, d21) == 1 || continue
            m11, m21 = d11 // b, d21 // c
            for d01 in fraction_range(a, -m11 - m21, k * ℓp - m11 - m21; lo_strict = true)
                gcd(a, d01) == 1 || continue
                m01 = d01 // a
                μ = m01 + m11 + m21
                m02, m12 = -(m11 + m21), -(m01 + m21)
                a2, b2 = denominator(m02), denominator(m12)
                a2 ≤ B && b2 ≤ B || continue
                ℓm = 1 // a2 + 1 // b2 + 1 // c - 1
                ℓm > 0 && is_platonic_tuple(a2, b, c) && is_platonic_tuple(a, b2, c) && μ ≤ k * ℓm || continue
                add_if_minimal_log_canonical!(res, k, EE, [[a, a2], [b, b2], [c]], [[d01, numerator(m02)], [d11, numerator(m12)], [d21]])
            end
        end
    end

    # (2,2,1,1;0): l = ((a, a'), (b, b'), c1, c2) with c1 ≥ c2 ≥ 2.
    # (own) By (F1) and (F2), all four tuples (x, y, c1, c2) with x ∈ {a, a'}, y ∈ {b, b'} are
    # platonic, i.e. x = 1 or y = 1. This forces a = a' = 1 or b = b' = 1, and permuting blocks
    # 0 and 1, we let a = a' = 1. Then μ = d01 - d02 ≥ 1 and 𝓁^± ≤ 1, so α ≥ 1 and Lemma 11.2
    # gives l ≤ 2k² for all entries.
    for b = 1 : 2k^2, c1 = 2 : 2k^2, c2 = 2 : c1
        ℓp = 1 // b + 1 // c1 + 1 // c2 - 1
        ℓp > 0 || continue
        for d11 = 0 : b - 1, e1 = 1 : c1 - 1, e2 = 1 : c2 - 1
            gcd(b, d11) == 1 && gcd(c1, e1) == 1 && gcd(c2, e2) == 1 || continue
            m11, s = d11 // b, e1 // c1 + e2 // c2
            m02 = -(m11 + s)
            isinteger(m02) || continue
            for d01 in fraction_range(1, -m11 - s, k * ℓp - m11 - s; lo_strict = true)
                μ = d01 + m11 + s
                m12 = -(d01 + s)
                b2 = denominator(m12)
                b2 ≤ 2k^2 || continue
                ℓm = 1 // b2 + 1 // c1 + 1 // c2 - 1
                ℓm > 0 && μ ≤ k * ℓm || continue
                add_if_minimal_log_canonical!(res, k, EE, [[1, 1], [b, b2], [c1], [c2]], [[d01, Int(m02)], [d11, numerator(m12)], [e1], [e2]])
            end
        end
    end

    # (2,2,1,1,1;0) is empty (own): platonicity forces l = ((1,1), (1,1), c1, c2, c3) with
    # (c1, c2, c3) of type D or E, and (F1) gives m02 = -(d11 + e1/c1 + e2/c2 + e3/c3) ∈ ℤ.
    # This is impossible for 0 < e_i < c_i: for (q, 2, 2) the sum is e1/q + 1, and for (3,3,2),
    # (4,3,2), (5,3,2) its numerator over 6, 12, 30 is odd.

    return collect(res)
end
