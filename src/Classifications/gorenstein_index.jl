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
