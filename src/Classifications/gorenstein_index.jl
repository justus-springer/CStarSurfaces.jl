function divisors(n :: T) where {T <: Integer}
    ds = T[]
    for d = one(T) : isqrt(n)
        n % d == 0 || continue
        push!(ds, d)
        d * d == n || push!(ds, n ÷ d)
    end
    return ds
end

signed_divisors(n :: Integer) = (ds = divisors(n); [ds ; -ds])

# All 2 ≤ l1 ≤ l2 with 1/ι = (1/a1 + 1/a2)(1/l1 + 1/l2) for some integers
# 1 ≤ a1 ≤ a2, see Proposition 6.8 of [HaHaHaSp25]. These satisfy
# ι < a1 l1 ≤ 4ι and with α = a1 l1 - ι, the equation becomes
# (α a2 - ι a1)(α l2 - ι l1) = ι a1² l1².
function unit_fraction_pairs(ι :: T) where {T <: Integer}
    res = Set{Tuple{T,T}}()
    for l1 = 2 : 4ι, a1 = 1 : 4ι ÷ l1
        α = a1 * l1 - ι
        α > 0 || continue
        N = ι * a1^2 * l1^2
        for D in signed_divisors(N)
            a2, ra = divrem(D + ι * a1, α)
            l2, rl = divrem(N ÷ D + ι * l1, α)
            ra == 0 && rl == 0 && a2 ≥ a1 && l2 ≥ l1 && push!(res, (l1, l2))
        end
    end
    return res
end


@doc raw"""
    classify_by_gorenstein_index(ι :: T, ::Val{eAeA}) where {T <: Integer}

Return all quasismooth, non-toric, log del Pezzo ``\mathbb{C}^*``-surfaces of
Picard number one and Gorenstein index ``ι``, in normal form. This is
Algorithm 6.12 of [HaHaHaSp25](@cite).

# Example:

```jldoctest
julia> sum(ι -> length(classify_by_gorenstein_index(ι, Val(eAeA))), 1 : 20)
1366
```

"""
function classify_by_gorenstein_index(ι :: T, ::Val{eAeA}) where {T <: Integer}
    res = Set{CStarSurface{T,EE}}()
    # By Proposition 6.10 of [HaHaHaSp25], we may assume
    # l = ((1,1), l1, l2) and d = ((0, d02), d1, d2) with 0 < d2 < l2, where
    # a ι⁺ = l1 d2 + l2 d1 and -b ι⁻ = l1 l2 d02 + a ι⁺ for some divisors
    # a, b of l1 + l2.
    ιs = divisors(ι)
    for (l1, l2) in unit_fraction_pairs(ι)
        g, ds = gcd(l1, l2), divisors(l1 + l2)
        # The values b ι⁻ by their residue modulo l1 l2, since l1 l2 must divide a ι⁺ + b ι⁻.
        Bs = Dict{T, Vector{Tuple{T,T}}}()
        for ιm in ιs, b in ds
            push!(get!(Bs, mod(b * ιm, l1 * l2), Tuple{T,T}[]), (ιm, b))
        end
        for ιp in ιs, a in ds
            A = a * ιp
            # d1 is integral if and only if l1 d2 ≡ a ι⁺ mod l2.
            A % g == 0 || continue
            m = l2 ÷ g
            d2_0 = m == 1 ? zero(T) : mod(invmod(l1 ÷ g, m) * (A ÷ g), m)
            for (ιm, b) in get(Bs, mod(-A, l1 * l2), Tuple{T,T}[])
                lcm(ιp, ιm) == ι || continue
                B = b * ιm
                d02 = -(A + B) ÷ (l1 * l2)
                for d2 = d2_0 : m : l2 - 1
                    d2 > 0 && gcd(l2, d2) == 1 || continue
                    d1 = (A - l1 * d2) ÷ l2
                    gcd(l1, d1) == 1 || continue
                    # Near x⁺ and x⁻, we have -K = D_1 + D_2 = div(χ^u) with
                    # u⁺ = (d2 - d1, d1 - d2, l1 + l2) / A and
                    # u⁻ = (d1 - d2 - l2 d02, d2 - d1 - l1 d02, l1 + l2) / -B.
                    gcd(A, d2 - d1, l1 + l2) == a || continue
                    gcd(B, d1 - d2 - l2 * d02, d2 - d1 - l1 * d02, l1 + l2) == b || continue
                    X = CStarSurface{T,EE}(SMatrix{2,4,T}(1, 0, 1, d02, l1, d1, l2, d2), SVector{3,T}(2, 1, 1))
                    push!(res, normal_form(X))
                end
            end
        end
    end
    return collect(res)
end


# Add the normal form of the C*-surface with the given defining data to `res`
# if the data is integral and irredundant, defines a non-quasismooth
# C*-surface with x⁺ (and x⁻ in case EE) and the surface has Gorenstein index ι.
function add_if_valid!(res, ι :: T, C, l, d) where {T <: Integer}
    all(isinteger, Iterators.flatten(l)) && all(isinteger, Iterators.flatten(d)) || return
    l, d = [T.(li) for li in l], [T.(di) for di in d]
    all(li -> all(≥(1), li) && (length(li) > 1 || li[1] ≥ 2), l) || return
    all(i -> all(j -> gcd(l[i][j], d[i][j]) == 1, eachindex(l[i])), eachindex(l)) || return
    all(i -> allunique(d[i] .// l[i]), eachindex(l)) || return
    X = CStarSurface{T,C}([permutedims([li di]) for (li, di) in zip(l, d)]...)
    sum_of_maximal_slopes(X) > 0 || return
    C == EE && (sum_of_minimal_slopes(X) < 0 || return)
    is_quasismooth(X) && return
    gorenstein_index(X) == ι || return
    push!(res, normal_form(X))
end

# All surfaces with l = ((l01, l02), l1, l2) and Gorenstein index ι. Up to
# admissible operations, 0 ≤ d1 < l1 and 0 ≤ d2 < l2, and the orders of the
# local class groups at x⁺ and x⁻ are
#   a ι⁺ =   l1 l2 d01 + l01 (l2 d1 + l1 d2),
#   b ι⁻ = -(l1 l2 d02 + l02 (l2 d1 + l1 d2)).
# By Cramer's rule, the last coordinates of ι⁺ u⁺ and ι⁻ u⁻ are N⁺ / a and N⁻ / b,
# where N^± = l0j l1 + l0j l2 + l1 l2 (1 - l0j) for j = 1, 2 respectively.
function classify_ee_with_fixed_l!(res, ι :: T, l01, l02, l1, l2) where {T <: Integer}
    N(l0) = abs(l0 * l1 + l0 * l2 + l1 * l2 * (1 - l0))
    ιs = divisors(ι)
    for ιp in ιs, ιm in ιs, a in divisors(N(l01)), b in divisors(N(l02)), d1 = 0 : l1 - 1, d2 = 0 : l2 - 1
        s = l2 * d1 + l1 * d2
        add_if_valid!(res, ι, EE, [[l01, l02], [l1], [l2]],
                      [[(a * ιp - l01 * s) // (l1 * l2), -(b * ιm + l02 * s) // (l1 * l2)], [d1], [d2]])
    end
end

# The cases of non-quasismooth surfaces follow Proposition 6.13 of [HaHaHaSp25],
# with the defining matrices written as defining triples. Conditions on ι_h
# not entering the defining data are left to `add_if_valid!`.

function classify_by_gorenstein_index(ι :: T, ::Val{eAeD}) where {T <: Integer}
    res, ιs = Set{CStarSurface{T}}(), divisors(ι)
    for ιp in ιs, ιm in ιs, b in (-2, -4)
        B = b * ιm
        # l = ((1, y), 2, 2), d = ((0, -c ιh), (A/2 - 1), (1)), y = (B + 4c ιh) / A.
        # Near x⁺ and x⁻, we have -K = div(χ^u) with u⁺ = (4 - A, A - 4, 8) / 2A and
        # u⁻ = (B - 2A + 4, B - 4, 8) / 2B, while the hyperbolic fixed point in block 0
        # has local class group of order c ιh. Primitivity of (2, A/2 - 1) needs 4 | A.
        for a in (1, 2, 4)
            A = a * ιp
            A % 4 == 0 && 2A ÷ gcd(2A, A - 4, 8) == ιp && 2abs(B) ÷ gcd(2B, B - 2A + 4, B - 4, 8) == ιm || continue
            for c in divisors(A - B), ιh in ιs
                y, r = divrem(B + 4c * ιh, A)
                r == 0 && y ≥ 2 && gcd(y, c * ιh) == 1 || continue
                lcm(ιp, ιm, c * ιh ÷ gcd(y - 1, c * ιh)) == ι || continue
                add_if_valid!(res, ι, EE, [[1, y], [2], [2]], [[0, -c * ιh], [A ÷ 2 - 1], [1]])
            end
        end
        # l = ((1, 2), y, 2), d = ((0, -ιh), ((A - y)/2), (1)), y = (2A - B) / 2ιh.
        # Here u⁺ = (y + 2 - A, A - y - 2, 2y + 4) / 2A and u⁻ = (4 - 4ιh, B - 4, 8) / 2B,
        # and the hyperbolic fixed point in block 0 has Gorenstein index ιh.
        for ιh in ιs
            isodd(ιh) && lcm(ιp, ιm, ιh) == ι || continue
            2abs(B) ÷ gcd(2B, 4 - 4ιh, B - 4, 8) == ιm || continue
            for a in divisors(4ιh - B)
                A = a * ιp
                y, r = divrem(2A - B, 2ιh)
                r == 0 && y ≥ 2 && iseven(A - y) || continue
                2A ÷ gcd(2A, A - y - 2, 2y + 4) == ιp || continue
                add_if_valid!(res, ι, EE, [[1, 2], [y], [2]], [[0, -ιh], [(A - y) ÷ 2], [1]])
            end
        end
    end
    return collect(res)
end

function classify_by_gorenstein_index(ι :: T, ::Val{eAeE}) where {T <: Integer}
    res = Set{CStarSurface{T}}()
    for (l01, l02, l1, l2) in [(1,3,3,2), (1,4,3,2), (1,5,3,2), (1,3,4,2),
                               (1,3,5,2), (1,2,3,3), (1,2,4,3), (1,2,5,3)]
        classify_ee_with_fixed_l!(res, ι, l01, l02, l1, l2)
    end
    return collect(res)
end

function classify_by_gorenstein_index(ι :: T, ::Val{eDeD}) where {T <: Integer}
    res, ιs = Set{CStarSurface{T}}(), divisors(ι)
    for ιp in ιs, ιm in ιs, a in (2, 4), b in (-2, -4)
        n = a * ιp - b * ιm
        if iseven(n)
            for c in divisors(n ÷ 2)
                add_if_valid!(res, ι, EE, [[2, 2], [n // 2c], [2]], [[-1, -c - 1], [a * ιp // 4], [1]])
            end
        end
        A, B = a * ιp, b * ιm
        A % 4 == 0 && B % 4 == 0 || continue
        # Near x⁺ and x⁻, we have -K = div(χ^u) with u⁺ = (A - 4, A - 4, 8) / 2A and
        # u⁻ = (B - 4, B - 4, 8) / 2B, independently of y.
        2A ÷ gcd(2A, A - 4, 8) == ιp && 2abs(B) ÷ gcd(2B, B - 4, 8) == ιm || continue
        g = gcd(A, B)
        for ιh in ιs, c in divisors(n ÷ 4)
            # l02 = (y B + 4c ιh) / A is integral if and only if y B ≡ -4c ιh mod A.
            (4c * ιh) % g == 0 || continue
            m = A ÷ g
            y0 = m == 1 ? zero(T) : mod(invmod(B ÷ g, m) * (-4c * ιh ÷ g), m)
            for y = y0 + m * cld(2 - y0, m) : m : cld(4c * ιh - A, -B) - 1
                l02 = (y * B + 4c * ιh) ÷ A
                gcd(y, A ÷ 4) == 1 && gcd(l02, B ÷ 4) == 1 || continue
                # The local class group of the hyperbolic fixed point in block 0 has order c ιh.
                lcm(ιp, ιm, c * ιh ÷ gcd(y - l02, (A - B) ÷ 4 - y + l02)) == ι || continue
                add_if_valid!(res, ι, EE, [[y, l02], [2], [2]], [[A ÷ 4 - y, B ÷ 4 - l02], [1], [1]])
            end
        end
    end
    # The table in [HaHaHaSp25] has b = 2, 4 here, while its proof has b < 0,
    # so we try both signs.
    for ιp in ιs, ιm in ιs, a in (2, 4), b in (-4, -2, 2, 4)
        n = a * ιp + b * ιm
        n > 0 && n % 4 == 0 || continue
        for y in divisors(n ÷ 4)
            add_if_valid!(res, ι, EE, [[1, 1], [y], [2], [2]], [[0, -n // 4y], [(a * ιp - 4y) // 4], [1], [1]])
        end
    end
    return collect(res)
end

function classify_by_gorenstein_index(ι :: T, ::Val{eDeE}) where {T <: Integer}
    res = Set{CStarSurface{T}}()
    for (l01, l02, l1, l2) in [(2,3,3,2), (2,3,4,2), (2,3,5,2), (2,4,3,2), (2,5,3,2)]
        classify_ee_with_fixed_l!(res, ι, l01, l02, l1, l2)
    end
    return collect(res)
end

function classify_by_gorenstein_index(ι :: T, ::Val{eEeE}) where {T <: Integer}
    res, ιs = Set{CStarSurface{T}}(), divisors(ι)
    for (l01, l02, l1, l2) in [(2,2,3,3), (2,2,4,3), (2,2,5,3), (3,3,3,2), (3,4,3,2), (3,5,3,2),
                               (4,4,3,2), (4,5,3,2), (5,5,3,2), (3,3,4,2), (3,3,5,2)]
        classify_ee_with_fixed_l!(res, ι, l01, l02, l1, l2)
    end
    # The table in [HaHaHaSp25] has b > 0 here, while its proof has b < 0,
    # so we try both signs.
    for ιp in ιs, ιm in ιs, e = 1 : 2, z = 3 : 5, a in divisors(6 - z), b in [divisors(6 - z) ; -divisors(6 - z)]
        add_if_valid!(res, ι, EE, [[1, 1], [z], [3], [2]], [[0, -(a * ιp + b * ιm) // 6z], [(a * ιp - 2z * e - 3z) // 6], [e], [1]])
    end
    return collect(res)
end

function classify_by_gorenstein_index(ι :: T, ::Val{eDp}) where {T <: Integer}
    res, ιs = Set{CStarSurface{T}}(), divisors(ι)
    for ιp in ιs, ιP in ιs, a in (2, 4)
        n = ιP * (a * ιp + 4)
        n % 4 == 0 || continue
        for y in divisors(n ÷ 4)
            add_if_valid!(res, ι, EP, [[y], [2], [2]], [[a * ιp // 4 - y], [1], [1]])
        end
    end
    return collect(res)
end

function classify_by_gorenstein_index(ι :: T, ::Val{eEp}) where {T <: Integer}
    res, ιs = Set{CStarSurface{T}}(), divisors(ι)
    for ιp in ιs, z = 3 : 5, e = 1 : 2, a in divisors(6 - z)
        add_if_valid!(res, ι, EP, [[z], [3], [2]], [[(a * ιp - (2e + 3) * z) // 6], [e], [1]])
    end
    return collect(res)
end


@doc raw"""
    classify_by_gorenstein_index(ι :: T) where {T <: Integer}

Return all non-toric, log del Pezzo ``\mathbb{C}^*``-surfaces of Picard number
one and Gorenstein index ``ι``, in normal form, see [HaHaHaSp25](@cite). The
subcases of quasismooth surfaces (`eAeA`) and non-quasismooth ones follow
Algorithm 6.12 and Proposition 6.13 there. A single subcase can be classified
with `classify_by_gorenstein_index(ι, Val(st))` for `st` a [`SingularityType`](@ref).

# Example:

```jldoctest
julia> sum(ι -> length(classify_by_gorenstein_index(ι)), 1 : 20)
2110
```

"""
classify_by_gorenstein_index(ι :: T) where {T <: Integer} =
vcat([classify_by_gorenstein_index(ι, Val(st)) for st in instances(SingularityType)]...)
