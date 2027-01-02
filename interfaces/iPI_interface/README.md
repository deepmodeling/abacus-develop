# ABACUS + i-PI interface

[i-PI](https://ipi-code.org/) is an open-source molecular dynamics framework written in Python.
As the server, i-PI integrates the atomic equations of motion and sends the simulation cell and atomic coordinates to ABACUS over a socket.
ABACUS acts as the client, performs a self-consistent field (SCF) calculation, and returns the energy and atomic forces.

In constant-potential mode, i-PI also specifies the total number of electrons for each configuration.
ABACUS returns the Fermi level and the actual electron count obtained from the orbital occupations.
If a vacuum reference window is specified, ABACUS also returns the mean electrostatic potential in that window and the work function.
i-PI uses this feedback to update the electron number for the next step.

For hybrid functionals, each constant-potential step must converge with the current occupations.
With separate LCAO exchange loops, a small `exx_mixing_beta` can make the energy and density appear stationary.
After a damped update, ABACUS also checks the largest absolute difference between the density matrix used to build exchange and the current unmixed result, even when the energy criterion is met.
This additional check uses a tolerance of `max(1e-8, scf_thr)` for real-space convergence.
For the quadratic reciprocal-space residual it uses `max(1e-8, sqrt(scf_thr))`, with `scf_thr` given in Ry.
If the exact-exchange outer loop reaches its iteration limit before convergence, ABACUS stops without returning that frame.
Plane-wave constant-potential calculations do not support DFT-1/2 (`dfthalf_type 1`) or hybrid meta-GGAs such as SCAN0.

## Install the constant-potential version of i-PI

This example uses [i-pi_constant-potential](https://github.com/zhangchenyu-USTC/i-pi_constant-potential).
In a separate environment with Python 3.10 or later, run the following commands to install the revision used in this example and its dependencies, including NumPy < 3.

```bash
git clone https://github.com/zhangchenyu-USTC/i-pi_constant-potential.git
cd i-pi_constant-potential
git checkout --detach af4f51dee322c3b56ddab25117aa541623e1a2aa
python -m pip install -e .
```

Use an ABACUS build that includes the constant-potential socket interface.
The interface currently supports fixed-cell Kohn–Sham DFT calculations in double precision on CPUs.
Use norm-conserving pseudopotentials with either the plane-wave (PW) method or the linear combination of atomic orbitals (LCAO) method.
For both PW and LCAO, keep `vl_in_h`, `vion_in_h`, and `vh_in_h` enabled (the defaults) to include the local ionic and Hartree potentials in the Hamiltonian.
Keep `vnl_in_h 1` and `test_skip_ewald 0` at their defaults so the energy and forces include the same nonlocal pseudopotential and Ewald contributions.
This example sets `calculation scf`, `socket_driver 1`, `cal_force 1`, `cal_stress 0`, and `symmetry 0` in `INPUT`.
The `<electrons>` block in the i-PI input enables electron number control.
The example uses `pbc="true"` on `<ffsocket>` so i-PI wraps coordinates before sending them.
In constant-potential mode, ABACUS also accepts unwrapped coordinates. It computes fractional coordinates in the cell sent by i-PI, reduces each displacement component to the nearest periodic image relative to the previous frame, and maps the result to the fixed `STRU` cell.
Components that differ only by floating-point roundoff retain their previous values, so an equivalent periodic image contributes zero displacement to second-order charge extrapolation.

With smearing, choose `nbands` for the largest electron count expected during the run.
For a shared Fermi level, the electron count must stay below `2 * nbands`. With fixed magnetization, each spin channel must stay below `nbands` electrons.
The socket driver rejects full bands with smearing because the Fermi level cannot be determined reliably.
Increase `nbands` until the Fermi level and work function converge over the full charging range.

## Aluminum electrode at constant work function

The example in `interfaces/iPI_interface/example01/` models a three-layer aluminum electrode with 12 Al atoms per layer.
The calculation uses a PW basis and a plane of compensating charge (the gate, `gate_flag 1`). Implicit solvation is disabled (`imp_sol 0`).
i-PI runs 100 steps at 300 K with a time step of 1 fs to test the interface and the electronic feedback.

| File | Purpose |
| --- | --- |
| `INPUT` | Configures the ABACUS SCF calculation, socket driver, compensating charge plane, potential barrier, and dipole correction. |
| `STRU`, `KPT` | Specify the cell, atomic coordinates, pseudopotential, and Γ-point-only sampling. |
| `init.xyz` | Supplies the initial coordinates to i-PI in the same atom order as `STRU`. |
| `input.xml` | Sets the cell, time step, thermostat, initial electron number, target work function, and reference window in i-PI. |

The example uses `tests/PP_ORB/Al.PD04.PBE.UPF` from the ABACUS repository.
If you copy the example outside the repository, set `pseudo_dir` in `INPUT` to the directory containing the pseudopotential.

### Electron number and work function

The neutral aluminum electrode has 108 valence electrons.
`q_init` sets the initial total electron number. With `q_init` set to 107.5, the slab carries a charge of $+0.5e$ and the compensating plane carries $-0.5e$.
As the electron number changes, ABACUS adjusts the compensating charge to keep the cell electrically neutral.

The mean electrostatic potential in the vacuum window, $V_{\mathrm{vac}}$, serves as the potential reference.
The work function $W$ and the driving force $f_N$ for the electron number in the i-PI potentiostat are given by

$$
W = V_{\mathrm{vac}} - \varepsilon_F,\qquad
f_N = W - W_{\mathrm{target}}.
$$

Here, $\varepsilon_F$ is the Fermi level and `target_workfunction` is set to 5.0 eV.
When the work function exceeds the target, the force tends to increase the electron number.

### Vacuum reference window

The cell is 20 Å long along $z$. In the initial configuration, the top layer of Al atoms lies at $z = 5.68$ Å.
`INPUT` specifies the positions and widths below as fractions of the cell length, while `input.xml` specifies the window boundaries in Å.

| Feature along $z$ | Position | Input settings |
| --- | --- | --- |
| Compensating charge plane | 10 Å | `zgate 0.50` |
| Potential barrier centered on the plane | 9–11 Å | `block_down 0.45`, `block_up 0.55` |
| Vacuum reference window | $12.5 \le z < 15.0$ Å | `potential_average_axis` set to `z` and `potential_average_region` set to `[12.5, 15.0]` |
| Potential drop from the dipole correction | 16–17 Å | `efield_dir 2`, `efield_pos_max 0.80`, `efield_pos_dec 0.05` |

An electric field exists between the charged slab and the compensating plane, so moving the reference window within this region changes the measured potential.
This example places the window on the vacuum potential plateau beyond the compensating plane, between the barrier and the dipole correction region.

The example uses `scf_thr 1e-5` for a short interface test. For production runs, check convergence of both forces and work functions with respect to `scf_thr` over the intended range of electron numbers.

For an orthogonal cell with vacuum along $x$, set `efield_dir` to `0` and `potential_average_axis` to `x`.
For vacuum along $y$, use `1` and `y`, respectively. Adjust the positions of all regions to match the new cell dimensions.

## Run the example

Replace the paths below with your local paths.
The commands assume a Slurm allocation with `SLURM_NTASKS` set. Outside Slurm, replace `$SLURM_NTASKS` with the number of MPI ranks.
The Unix domain socket requires i-PI and MPI rank 0 of ABACUS to run on the same node.
The example allows 10 seconds for i-PI to create the socket. Increase the delay if startup takes longer.

```bash
cd /path/to/abacus-develop/interfaces/iPI_interface/example01
export ABACUS_SOCKET_ADDRESS=/tmp/ipi_abacus_al36_example:UNIX
export OMP_NUM_THREADS=1

i-pi input.xml > ipi.log 2>&1 &

sleep 10

mpirun -np $SLURM_NTASKS /path/to/abacus > abacus.log 2>&1

wait
```

## Check the results

```bash
cat cp.out
grep -c 'CHGDATA nelect=' OUT.ABACUS/running_scf.log
grep -c 'Sending extras JSON' OUT.ABACUS/running_scf.log
```

ABACUS evaluates the initial configuration once and then performs one evaluation per MD step, for a total of 101 evaluations over 100 steps.
Both `grep` commands should print `101`.
`cp.out` contains one row per step from 0 through 100.
Its six columns give the step number, potential energy (eV), total electron number, Fermi level (eV), work function (eV), and target work function (eV), in that order.
i-PI writes the atomic trajectory to `cp.pos_0.xyz`.

For more PW and LCAO examples, see the [ABACUS validation directory in the i-PI repository](https://github.com/zhangchenyu-USTC/i-pi_constant-potential/tree/af4f51dee322c3b56ddab25117aa541623e1a2aa/examples/clients/abacus/validation).
