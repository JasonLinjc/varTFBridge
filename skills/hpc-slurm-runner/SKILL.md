---
name: hpc-slurm-runner
description: Inspect, launch, collect, or recover Slurm analyses for the FOODIE blood-trait manuscript on the existing HPC. Use for this project's job status and resource tuning; do not apply to unrelated HPC accounts or generic cloud deployment.
---

# HPC Slurm Runner

Read repository `AGENTS.md`, the requested analysis scope, and the run's manifests. Use the available SSH connector for the correct host, or an already configured SSH alias. Discover available tools; do not hard-code a tool namespace or invent credentials. Failure to connect means status is unknown, not that a job failed.

Read [execution.md](references/execution.md) before submission, recovery or resource changes.

## Status

1. Resolve exact run directory and job/array IDs from saved receipts. Never substitute a remembered job ID for a current observation.
2. Query `squeue` for active work and `sacct` for task state, exit code, elapsed time, limits and memory where available. Inspect bounded log tails and relevant output files. Count array elements separately from `.batch` and `.extern` rows.
3. Report compute completion, output collection and scientific QC separately. Empty queue output alone is not completion. A zero-byte file is not a downloaded dataset; a process being alive is not proof of progress.
4. Provide timestamps, completed/expected counts, failed/missing tasks, remaining blockers and a defensible timing range only when runtime evidence supports it.

## Execute or recover

Reuse existing scripts after inspecting parameters and side effects. Put each changed analysis in a new output directory. Record input provenance, command, environment, resources, dependencies and job IDs. Confirm accepted submission and output paths before reporting a launch.

For an authorized recovery, diagnose the failure first. Recover only affected tasks with a specific change and preserve previous logs/results. If a revised attempt repeats the same failure without new diagnostic evidence, stop automatic resubmission and report the blocker. Never cancel unrelated work. Cancellation requires a user instruction or clearly established authorization for that specific workflow.

When asked to monitor to completion, continue checking in the active task, communicate meaningful changes, and do not replace monitoring with a newly created recurring automation. Do not claim that monitoring continues after the turn ends.

## Deliver

Store a small `jobs.tsv` or JSON receipt with task ID, job ID, parent/dependency, run directory, requested resources, submission command/time, last observed state and observation time. Store a separate collection receipt with expected/observed outputs and validation outcomes. Keep bulk matrices, checkpoints and result tables on HPC; transfer only small summaries.
