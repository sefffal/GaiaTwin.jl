# Peak prominence on a sampled image, shared by the IPD multi-peak flag and the
# rung-1 sky-mapper resolution test.

"""
    secondary_prominence(img; n_line = 40) -> (P, I_sec, I_saddle, I_peak)

Prominence of the highest non-global local maximum over the minimum on the
straight sample path to the global maximum. P = 0 when the image has a single
maximum. Ties and argmax order follow numpy's row-major (AL, AC) flattening,
for rung-1 parity.

`cap` is the saturation level of the (clipped) image. Samples at the cap that
are connected to the global maximum form one saturated plateau; they are not
secondary candidates, so a saturated primary does not count as many peaks.
"""
function secondary_prominence(img::AbstractMatrix; n_line::Int = 40, cap::Real = Inf)
    A, C = size(img)
    plateau = isfinite(cap) ? _saturated_plateau(img, cap) : nothing
    gbest, ga, gc = -Inf, 0, 0
    sbest, sa, sc = -Inf, 0, 0
    # global argmax, row-major first occurrence
    @inbounds for a in 1:A, c in 1:C
        v = img[a, c]
        if v > gbest
            gbest, ga, gc = v, a, c
        end
    end
    @inbounds for a in 1:A, c in 1:C
        (a == ga && c == gc) && continue
        plateau !== nothing && plateau[a, c] && continue
        v = img[a, c]
        v > sbest || continue
        islm = true
        for da in -1:1, dc in -1:1
            (da == 0 && dc == 0) && continue
            aa, cc = a + da, c + dc
            (1 <= aa <= A && 1 <= cc <= C) || continue
            if v < img[aa, cc]
                islm = false
                break
            end
        end
        islm && ((sbest, sa, sc) = (v, a, c))
    end
    isfinite(sbest) || return 0.0, 0.0, 0.0, gbest
    sad = Inf
    step = 1.0 / (n_line - 1)          # numpy.linspace: k * step
    for k in 0:n_line-1
        u = k * step
        ia = round(Int, (ga - 1) + u * (sa - ga)) + 1
        ic = round(Int, (gc - 1) + u * (sc - gc)) + 1
        sad = min(sad, img[ia, ic])
    end
    return sbest - sad, sbest, sad, gbest
end

"""Samples at or above `cap` 8-connected to the global maximum (flood fill)."""
function _saturated_plateau(img, cap)
    A, C = size(img)
    m = falses(A, C)
    thr = cap * (1 - 1e-12)
    g = argmax(img)
    img[g] >= thr || return m
    stack = [Tuple(g)]
    m[g] = true
    while !isempty(stack)
        a, c = pop!(stack)
        for da in -1:1, dc in -1:1
            aa, cc = a + da, c + dc
            (1 <= aa <= A && 1 <= cc <= C) || continue
            if !m[aa, cc] && img[aa, cc] >= thr
                m[aa, cc] = true
                push!(stack, (aa, cc))
            end
        end
    end
    return m
end
