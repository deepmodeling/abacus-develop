# Onsite DFT+U mixing and U-ramping

This implementation concerns `dft_plus_u=1` in PW and LCAO. Legacy LCAO
DFT+U and PW density-matrix mixing are outside its scope. Simultaneous
`mixing_dftu` and `mixing_dmr` is rejected.

## Occupation mixing

LCAO uses `n_next = beta*n_projected + (1-beta)*n_previous_input`, with the
resolved `mixing_beta` supplied to the LCAO onsite operator during solver
initialization. Mixing is applied per atom/spin block before constructing the Hubbard potential. The first unseeded
projection passes through; file-loaded occupations seed the previous input.
`init_occ_mat=2` stays fixed and is never mixed.

Within the existing Hamiltonian atom/spin loop, `compute_occ_from_dmr` only
fills a local projected buffer. The temporary stateless
`mix_onsite_occ_linear()` reads the previous block directly from the
existing `OccupationMatrix`, mixes the local buffer, and leaves the stored
matrix untouched. The operator then commits via `set_flat()`, marks that
atom/spin block initialized, and constructs the potential with `cal_pot_onsite`.
The complete occupation array is not prepared in a new SCF stage.

The onsite-specific helper is private to `dftu_nao_op.cpp` in an anonymous
namespace. A block-size mismatch terminates through `ModuleBase::WARNING_QUIT`
before accessing matrix elements.
There is no mixer object or independent occupation-history storage.
`Plus_U_Base::onsite_occ_initialized_` retains one byte per atom/spin
block across ionic/Hamiltonian rebuilds, alongside the existing occupation
matrix. LCAO `set_pot()` initializes these flags immediately after `init_base()`,
only for onsite DFT+U with `mixing_dftu`; file-loaded occupations seed the flags
without copying matrix data. Fixed `init_occ_mat=2` occupations bypass
projection, mixing and write-back.
`add_dftu_op()` uses the existing DFT+U object to bind the flags and takes the
resolved beta from `Input_para`, directly configuring the typed onsite operator
alongside `set_kv()`. Hamiltonian/factory interfaces need no extra flag
parameter, and no post-construction operator-chain traversal is needed.
Construction never copies or resets the flags. The first unseeded projection
passes through unchanged.
This temporary implementation will be replaced when LCAO and PW occupation
mixing are unified using the charge mixing framework. PW and legacy kernels
are not changed or unified by this simplification.

`dftu_nao_occ_legacy.h/.cpp` contain only **legacy `dft_plus_u=2`** occupation
projection and mixing. The only exported occupation entry is
`cal_occ_mat_legacy()`; `cal_occ_mat_k()`, `cal_occ_mat_gamma()` and
`mix_plain()` are file-local helpers in an anonymous namespace. The filenames
already identify their legacy scope, so internal helpers need no suffix.
Onsite projection remains in `dftu_nao_ijr.h`, and onsite Hubbard Hamiltonian
construction remains in `dftu_nao_op.h/.cpp`.
The enable flag is passed explicitly from the LCAO solver; legacy LCAO no longer
allocates or calls the PW `OccMatMixer`. No legacy mixing interface or kernel
is exposed by the common occupation classes. PW retains the
existing `collect()` -> `Charge_Mixing::mix_uom()` -> `write_back()` path and its
first-unseeded-projection protection. A single boolean tracks whether the
complete PW occupation history has been initialized, since there is no
per-block initialization in this helper.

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
charge-history coefficients are available. The solver extracts contiguous
input/output buffers and calls `Charge_Mixing::mix_dmr()`. This wrapper checks
`has_dmr_coefficients()`, handles skipped updates and warnings, and supplies its
owned algorithm, history and configuration to the unchanged stateless
`module_charge::mix_dmr()` kernel. It depends only on raw buffers, not LCAO
containers. DMR initialization and the solver's outer enable conditions stay
unchanged; `has_uom_coefficients()` remains the query for PW occupations.
Both paths skip silently when histories are equal. Other gaps without fresh
coefficients emit a warning through `ModuleBase::WARNING` while skipping the
auxiliary update; mixing histories are not changed by the warning.
The DMR warning check stays directly inside `Charge_Mixing::mix_dmr()`,
matching the guard structure of PW `mix_uom()`. The solver does not inspect
history counters. The coefficient queries remain side-effect-free.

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
`Charge_Mixing::rearm_mixing_restart(iter_limit)` only re-arms restart
scheduling; it preserves restart counters and residual/mixing histories.
`reset_scf_history()` is reserved for a new SCF trial and is not used here.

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
