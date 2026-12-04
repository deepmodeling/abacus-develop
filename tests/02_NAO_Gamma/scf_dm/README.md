CPU and GPU Gamma density matrix calculations use the same scf_out_dm energy reference.
The GPU activation check requires one node and one visible GPU per rank (`CUDA_VISIBLE_DEVICES=0`).
CUDA CI runs Autotest.sh with -n 1 and -n 4 and requires the function-entry marker
`==> HSolverLCAO::dm_from_cusolver` in OUT.autotest/running_scf.log, so CPU DM
cannot satisfy the activation check.
The block size of 3 exercises several DM transfers and a partial final block.
