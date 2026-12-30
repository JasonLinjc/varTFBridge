# Slurm execution and recovery

## Preflight

- Inspect the actual partition/account constraints and existing project runners. Do not treat a historical partition, Python path, or 16-thread setting as universally valid.
- Confirm input existence, sufficient storage, executable/environment availability, CLI arguments and output isolation. For scripts with fixed output paths, make a reviewed parameterized copy before reuse; never import an unknown analysis script just to discover its CLI.
- Confirm that no equivalent task is already queued/running or has valid collected output. After a submission timeout, reconcile scheduler state and receipts before retrying to prevent duplicate jobs.
- Model memory and concurrency together. Dense LD scales quadratically with variant count; adding CPUs does not remove a memory bottleneck. More allocated threads only help if the program uses them. Do not promise GPU acceleration for a CPU implementation.
- Set BLAS/OpenMP thread limits consistently with the allocation. Avoid multiplying multithreaded processes by array concurrency beyond available resources.
- Define expected outputs, collection checks and the dependency behavior before submission. Use success dependencies for success-only collection; an after-any diagnostic collector must preserve failures rather than treating missing outputs as zeros.

## Recovery decisions

| Observed condition | Appropriate next check/action |
|---|---|
| Pending | Read scheduler reason and requested resources; do not label as computational failure |
| TIMEOUT | Inspect progress and documented checkpoint support; extend/requeue only where supported, otherwise use a new attempt with a justified limit |
| OUT_OF_MEMORY | Check MaxRSS and matrix dimensions; adjust memory/concurrency or scientifically justified analysis units, without silently truncating variants |
| Submission rejected | Check account, partition, limits and script syntax; preserve rejection and resubmit only after fixing the identified cause |
| COMPLETED with missing output | Inspect application exit handling and collector; no scientific completion until outputs validate |
| Download stalled | Check size/mtime/transfer logs and source accessibility; use bounded retries and verify publisher checksum/size before downstream use |
| Scientific instability | Route to fine-mapping QC; more walltime or blind identical reruns may not solve harmonization/LD problems |

Checkpoints are valid only if the tool supports them and input/version compatibility is verified. Do not call an unchanged full restart a checkpoint recovery. Preserve the original task record and link each recovery attempt to it.

## Minimal collection checks

Verify nonempty, readable outputs; expected tasks/traits; required columns; duplicate keys; finite quantities where required; tool exit/log diagnostics; input order and checksums when relevant. Keep missing, failed, QC-pending and passing counts separate. Run large collections remotely.

An estimate of completion time should identify the number of active slots, remaining tasks, observed comparable runtimes and queue uncertainty. Do not extrapolate a small ordinary locus to an oversized region without qualification.
