# IPD, rung 0: the window centroid is the photocentre of the blend.

"""Rung 0: centroid = photocentre, β_f ρ_AL from the primary (epochalypse)."""
struct Photocentre <: AbstractIPD end

"""
    centroid_offset(ipd, optics, det, windows, G, dG, r_al, r_ac, ph_al, ph_ac)

AL IPD centroid relative to the PRIMARY (mas), per transit.
"""
function centroid_offset(::Photocentre, optics, det, windows, G, dG, r_al, r_ac, ph_al, ph_ac)
    f = 10^(-0.4 * dG)
    return (f / (1 + f)) .* r_al
end
