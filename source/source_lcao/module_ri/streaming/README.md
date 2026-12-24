# RI-RS fine quadrature

Set `RIRS_QUAD` before starting ABACUS. The default is `256x3470:0:0`.
The first two fields specify radial shells and peak Lebedev order.
Mapping 0 uses the original cosine mesh, 1 the quadratic mesh. The last
number is the absolute quadrature-weight threshold. Without a partition
suffix the original 2.5 bohr difference switch uses three Becke iterations
at Gamma and two for Bloch samples.

Append at most one radial suffix (`:m4` or `:mk`) to mapping 0 and at most
one partition suffix (`:ssf`, `:becke2` or `:becke3`). The independent
`:pruned` suffix retains the existing bands in r/B for peaks 974 and 1202.
For example, `60x1202:0:1e-12:pruned:m4:ssf` requests all three changes.
For any normalized partition, append `:equal` to disable the Bragg shift
or `:half` to halve its clipped value. Both keep the full distance
denominator and its response. Radius lookup for radial scaling, angular
pruning or nonzero pair adjustment requires labels from H to Lr.

Use `:scale=1.25` with `:m4` or `:mk` to multiply the radial map's Bragg
length by 1.25. Use `:bands=0.8` with `:pruned` to multiply each angular
band boundary by 0.8. Both factors must be finite and positive. Each
defaults to 1 and leaves the partition radii unchanged.

Use `:tail` for screened RI-RS quadrature, for example
`60x974:0:1e-12:becke2:equal:tail`. Build each screened table from its
original auxiliary function out to at least R_aux + 4.4 / omega (bohr),
rounded up to the odd Simpson mesh. Over the final 0.4 / omega apply a
C3 taper to the value and the corresponding product rule to the slope.
The image lists and CUDA tables use this same support for Gamma and
general k. The auxiliary fit, global LRI cutoff and grid defaults are
unchanged. Do not combine this option with `:smooth`.

To check support convergence, `:tail=3.8` replaces 4.4 by 3.8 while
keeping the final taper width at 0.4 / omega. The factor must exceed
0.4. Shorter support reduces image counts but can truncate a physical
tail. Check forces and stresses against a longer table for the system
and basis in use before selecting a smaller extent.

Append `:smooth` to taper the screened auxiliary potential over the last
0.5 bohr of its radial table. A C3 switch multiplies both the value and
its Hermite slope, including the switch derivative. This removes a steep
drop to zero in the last interpolation interval when the potential tail
is finite. It changes the sampled exchange energy. The default preserves
the original tables. For example, use `60x974:0:1e-12:mk:becke2:smooth`.

For a rigid displacement of a rectangular supercell, append `:anchored`
to infer the half-cell grid origin from the first atom. Choose a repeating
site as the first atom. This affects only recognition of translational
families and their common origin. It preserves the Cartesian positions
and explicit off-site columns. The default assumes a zero origin.

## Radial rule

B is the Bragg radius in bohr from the existing PySCF table. These are
finite-interval variants with element-dependent scales. For shell j from
0 through n-1, use theta = pi (j + 1/2) / n, t = t_max sin²(theta/2),
with r(t_max) equal to the maximum orbital cutoff. The differential is
dr/dt times t_max sin(theta) pi/(2n). The volume element adds r² and the
Lebedev weights sum to 4 pi.

* [Treutler and Ahlrichs M4](https://doi.org/10.1063/1.469408) uses
  r = -B (2t)^0.6 log(1-t)/log(2).
* [Mura and Knowles](https://doi.org/10.1063/1.471749) uses
  r = -2.5 B log(1-t³).

## Periodic partitions

For image centres i,j separated by D, let mu = (r_i-r_j)/D and
a = clamp((B_j/B_i - B_i/B_j)/4, -0.5, 0.5). A larger i gets more
weight at the midpoint. Use nu = mu + a(1-mu²) in the [Becke
switch](https://doi.org/10.1063/1.454033) or the
[Stratmann-Scuseria-Frisch switch](https://doi.org/10.1016/0009-2614(96)00600-5)
of half-width 0.64. The latter also includes the Bragg correction here.

Every owner at the same Cartesian point must see the same competitors.
Let h_i be one up to 3/4 of the maximum orbital cutoff, tapering with
the SSF polynomial to zero at the cutoff. Form
P_i = h_i product_{j != i} (1 - h_j + h_j s_ij) and normalize by the
sum of P. This removes both the image and its effect on other products
smoothly as it leaves the sphere.

Direct, translated and Bloch samples use the same host-side partition.
The GPU contracts with these weights and returns their adjoints.
The response includes both tapers, normalization and
d mu = (dr_i - dr_j - mu dD)/D. Integration offsets stay Cartesian.
Image separations enter the strain derivative before atom indices are
folded. A periodic image of the same atom can contribute to stress even
when its force cancels. The weight threshold is a discrete filter, so
finite differences that cross the threshold can include a small jump.
