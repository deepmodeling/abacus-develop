# Onsite DFT+U mixing and U-ramping

This implementation concerns `dft_plus_u=1` in PW and LCAO. Legacy LCAO
DFT+U and PW density-matrix mixing are outside its scope. Simultaneous
`mixing_dftu` and `mixing_dmr` is rejected.

## Occupation mixing

LCAO uses `n_next = beta*n_projected + (1-beta)*n_previous_input`, with the
resolved `mixing_beta` supplied at DFT+U initialization. Mixing is applied per
atom/spin block before constructing the Hubbard potential. The first unseeded
projection passes through; file-loaded occupations seed the previous input.
`init_occ_mat=2` stays fixed and is never mixed.

Within the existing Hamiltonian atom/spin loop, `compute_occ_from_dmr` only
computes the occupation, `Plus_U_Base::update_occupation` mixes and commits it,
and `cal_pot_onsite` constructs the potential. This preserves SCF execution
order. The complete occupation array is not prepared in a new SCF stage.

PW retains its existing reuse of charge-history coefficients. It does not
introduce a separate occupation-residual Pulay solver. Its first unseeded
projection is not damped against a zero matrix. An occupation update consumes
only fresh charge-history coefficients; a skipped charge update or mixer reset
does not reuse stale coefficients.

## Density-matrix mixing

`mixing_dmr=true` requires LCAO, `scf_thr_type=2`, and `mixing_restart>0`.
It starts at the first threshold-triggered restart. It mixes the solved DMR
after charge mixing and before the next Hamiltonian construction. Collinear
charge and magnetic DMR channels use `mixing_beta` and `mixing_beta_mag`;
DMR mixing omits Kerker screening. Its history advances only when fresh
charge-history coefficients are available.

The existing `symmetry=1` onsite Hubbard path can reconstruct DMR from unmixed
DMK and bypass the mixed DMR. This is tracked separately in
[issue #8488](https://github.com/deepmodeling/abacus-develop/issues/8488).
The program warns at startup on stdout for this combination.
Use `symmetry=0` with onsite +U DMR mixing until that path is repaired.

## Shared U-ramping stages

Any positive `uramping` increment (eV) enables ramping from zero to the target
`hubbard_u`, clamping the final increment. Zero and negative values disable it.
Ramping requires `mixing_restart>scf_thr` and is incompatible with Yukawa U.

PW and LCAO share `Plus_U_Base::update_uramping_stage`. It receives a
mixing-restart event and permission to advance U, updates U through the common
kernel, writes the current U, and returns whether ramping is active, U actually
advanced, and the target was reached. A restart can occur while PW DeltaSpin
still blocks advancement. LCAO retains its existing advancement policy and
initial-U notice. Output streams are explicit dependencies.

The charge routines prepare mixing histories and report restart events; they
do not access DFT+U objects or receive occupation-buffer dimensions. The PW
solver allocates the auxiliary occupation history on the first electronic step
after charge-mixer initialization and before the first occupation update.
The SCF solver connects the restart event to DFT+U and re-arms
threshold scheduling while U remains below target, including a blocked PW
advance. U updates still precede the existing occupation/Hubbard construction.

Reconstructing the charge mixer clears charge, DMR and PW occupation histories
together. The previous physical matrix remains an initial guess. LCAO linear
occupation mixing retains its previous input. Reaching target U does not bypass
the native SCF convergence checks, including in PW-only builds.

## Verification

Focused unit tests cover independent occupation histories, file seeding,
fresh-coefficient/reset behavior, pure occupation projection, and blocked/resumed
U-stage advancement. Input tests verify the warning for onsite +U DMR mixing
with `symmetry=1` and its absence for unaffected combinations.

Energy-only integration comparisons are not included: equal converged energies
do not establish that a mixing switch actually changes the iteration.

## Occupation residual in the running log

For `dft_plus_u=1`, the shared energy printer writes `DFT+U occupation residual`
under `Electron density deviation`, using the existing `GlobalFunc::OUT` format.
The value is `max_(atom,spin) ||n_out - n_in||_F` over the correlated shells,
without dividing by matrix dimension. `nspin=1` uses its physical channel;
`nspin=2` considers each spin separately; `nspin=4` uses the complete stored
Pauli block as one channel.

`OccupationMatrix` implements the norm. `Plus_U_Base` snapshots the input,
accumulates raw output samples before occupation mixing, and tracks validity.
PW samples its reduced projection before `mix_uom`; LCAO samples each projected
atom/spin block before linear mixing and keeps the maximum. The existing
occupation updates and mixing call sites are unchanged. In particular, PW
continues projecting at `iter_init`, so its printed residual belongs to that
projection, rather than a new projection of this iteration's solved wavefunctions.

`N/A` means no valid input/output comparison exists: for example, before the
first unseeded projection has established a reference, or when a file/fixed
occupation is reused without projection. It must not be interpreted as zero.
A file-loaded occupation can seed a valid reference for the next projection.
The residual is observational and does not alter convergence checks, mixing,
U-stage scheduling, or the density-matrix symmetry path. No extra occupation
matrix storage or DMR projection is introduced. Legacy `dft_plus_u=2` does not
print this line.
