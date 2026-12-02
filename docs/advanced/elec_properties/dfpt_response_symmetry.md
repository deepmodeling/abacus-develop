# PW DFPT response symmetry

For nonmagnetic insulating PW calculations with norm-conserving
pseudopotentials, `esolver_type dfpt` uses `symmetry` to choose the response
sampling:

| `symmetry` | Response operations |
| --- | --- |
| `-1` | Complete k list, with no response symmetry reduction |
| `0` | Identity and time reversal, whenever they preserve the requested q |
| `1` | Spatial operations and their time-reversal partners that preserve q |

Each finite q has its own response k/k+q list. Ground-state irreducible k
points cannot in general be reused for this purpose. On a uniform
Monkhorst-Pack mesh, the solver constructs occupied states for each response
pair. Gamma retains the ground-state basis and ordering.

For a spatial operation with reciprocal action K, a unitary member requires
q K = q + G. Its antiunitary partner requires -q K = q + G, where G is an
integer reciprocal-lattice vector in fractional coordinates. Pure time
reversal therefore preserves a boundary point such as q=(1/2,0,0), but
does not preserve a generic q. Other spatial operations can supply
antiunitary members at a generic q.

The same operation table controls k-pair reduction, the joint projection of
all 3N displacement densities during response self-consistency, and the
completion of both indices of the force-constant matrix. Antiunitary
members conjugate the response coefficients. Their displacement directions
still use the physical spatial rotation. Atom translations, Bloch phases
and signed Miller-vector maps are retained; the matrix at finite q can be
complex even when an antiunitary member is present.

Orbit weights count distinct k points. A k point fixed by time reversal has
weight one, even if several operations map it to itself. On a C1 cell with
a 3x3x3 unshifted mesh and q=(1/2,0,0), modes 0 and 1 use 14 representatives
for 27 points; mode -1 uses all 27. For a C1 generic q all three modes use
the full response mesh.

The log reports the number of representatives, the full mesh size, and
the numbers of unitary and antiunitary operations. The solver uses the
actual full list when the selected group, k mesh, FFT grid or active
response support is not closed. Explicit nonuniform k weights in mode -1
are retained. Symmetry does not relax ground-state, occupied-subspace or
response convergence requirements.

This response reduction does not reconstruct unsolved q-star members.
The supported scope remains nonmagnetic insulating PW NC LDA/GGA,
including nonlinear core corrections. Magnetic, metallic, USPP, SOC and
distributed response extensions require separate validation.
