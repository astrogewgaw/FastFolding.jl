"""
    cluster1d(x, r; sorted = false)

Friends-of-friends clustering of the values `x`: sorted, consecutive values are in the same
cluster when they are at most `r` apart. Returns the indices into `x` of each cluster, in
increasing order of `x`. Pass `sorted = true` if `x` is already sorted, to skip sorting it.
"""
function cluster1d(x::AbstractVector{<:Real}, r::Real; sorted::Bool = false)
    r ≥ 0 || throw(ArgumentError("r = $r must be ≥ 0."))
    ι = sorted ? collect(eachindex(x)) : sortperm(x)
    clusters = Vector{Int}[]
    for (k, i) in enumerate(ι)
        if k == 1 || x[i] - x[ι[k - 1]] > r
            push!(clusters, [i])
        else
            push!(last(clusters), i)
        end
    end
    return clusters
end
