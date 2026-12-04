# CO–Ar NMZ SLURM campaign, 2026-10-27

Remote campaign directory: `/home/afinenko/co-ar-nmz-20261027` on
`afinenko@192.168.21.37`, reached through the local SOCKS5 proxy at port 1081.
The source is a snapshot of the uncommitted NMZ implementation based on
`88dbb1f`, not the unrelated existing cluster checkouts. `SOURCE.sha256` records
every uploaded source file. `CAMPAIGN.sha256` records the submitted campaign
inputs/scripts; the initial pilot timer correction is separately recorded in
`logs/pilot-script-v2.sha256`. Binary hashes are saved in `logs/`.

## Execution record

- `39435`: build and numerical controls passed; stopped before trajectories
  because `/usr/bin/time` is unavailable on the compute node.
- `39436`: corrected pilot completed on `n01p006`, 128 MPI ranks,
  **4096 successful / 0 failed / 0 unresolved**, eight statistical blocks.
  Bash measured 71.259 seconds including MPI startup and output;
  the driver reported 49 seconds. Total SLURM job time was 96 seconds,
  including the build and numerical controls.
- `39437`: pilot scalar processing completed, 5.716 seconds.
- `39438`: complete processing-stack preflight passed, 34.081 seconds.
  Matrix spectra used three frequencies here to validate execution; this is
  not a matrix-grid convergence result.
- `39439`: failed after 15m31s in the first ensemble, with exit code 1.
  It saved 131072 attempts: 131071 successful, zero failed integrations,
  one unresolved path in zero-based block 4. Later cases did not run.
  The first ensemble started at 2026-10-27 12:47:27 Moscow time.
  Resource limit: **one node, 128 ranks, 96 GiB, 24 hours**.

The initial throughput estimate gives roughly 12–18 hours for the campaign,
including slower numerical variants. This is an extrapolation from a short
pilot, not a guaranteed completion time. Queue delay is additional. The script
stops on a failed command. Each ensemble writes its correlation at completion;
there is no within-ensemble checkpoint. A time-limit kill preserves earlier
completed ensembles but loses the unfinished ensemble. Never rerun the entire
manifest over existing outputs: the script refuses to overwrite correlations.

## Campaign

`prepare_campaign.py` generates the inputs and `campaign.list`. Eleven cases
have 131072 attempts and eight blocks; the final baseline has 1048576 attempts
and sixteen blocks, for **2490368 attempts** in total. Seed ranges do not overlap
under the engine's 128-rank seed-offset convention.

| Case | Difference from the baseline |
|---|---|
| baseline_check | Independent initial ensemble |
| radius60 | Entry radius 60, escape radius 80 bohr |
| radius80 | Entry radius 80, escape radius 100 bohr |
| escape80 | Escape radius 80 bohr; entry radius remains 40 |
| halfstep | 100 a.u. spacing, cache length 6, unchanged maximum physical duration |
| tighttol | CVODE tolerance 1e-9 |
| longlag | 257 lags at 2000 a.u.; twice the lag range |
| finelag | 257 lags at 1000 a.u.; twice the lag resolution |
| triangular | Triangular channel partition |
| cutoff64 | Channel cutoff 64 instead of 48 |
| torque1e7 | Torque threshold 1e-7; a model-sensitivity case |
| baseline_full | Larger independent baseline ensemble |

The baseline uses 300 K, entry radius 40, escape radius 60 bohr, 200 a.u.
sampling, cache length 3, torque threshold 5e-7, CVODE tolerance 1e-8,
129 lags at 2000 a.u., and channel cutoff 48. All cases retain the same
permanent dipole, PES, distortion, and requantized engine as the implementation.

Every case processes R(0), R(1), R(5), and R(10), at 0.1, 0.3, and 1 bar,
using finite-memory and impact scalar responses. Alternate tail fits are
included for R(0)/R(1). The large baseline adds wider integration grids,
finer frequency grids, a smaller regulator, and matched scalar/matrix grids.
The 201-point matrix comparison is a first coupling diagnostic; further grid
refinement can be required. Torque and binning changes must be interpreted
separately from integration-error convergence.

## Retrieval and interpretation

The local `run_cluster_pilot/pilot-results.tar.gz` preserves the pilot data,
spectra, logs, and hashes. Production files remain on the cluster until fetched.
Use the matching explicit compiler/runtime paths in `cluster_env.sh` and
`Makefile.config`; builds run on compute nodes, not the login node.

After completion, inspect actual counts, overflow, flux balance, tail-fit
residuals, jackknife errors, areas, negative values, regulator sensitivity,
and scalar/matrix differences before reporting physical linewidths. The pilot
R(0) had only 106 incoming and 102 outgoing encounters. Its narrow ±0.5 cm⁻¹
grid captured about 0.793 of the area; the ±20 cm⁻¹ check captured about
0.990. The pilot had no channel-overflow samples.
At 1 bar the pilot's encounter occupancy was about 1.41; retain this diagnostic
when interpreting the binary-scattering approximation and the lower-pressure
results. No convergence or final linewidth claim is made from the pilot.

## Failure investigation

Job `39440` replays the same seed, 128 ranks, eight blocks, and 131072
attempts with three correlation lags. Trajectory sampling/integration settings
are unchanged. Added rejection diagnostics report reason, zero-based rank,
block and local attempt, rank seed, history length and terminal state.
The initial source and executable remain in remote `recovery-39439/`; the
failed correlation remains in its original project directory and in the local
`run_cluster_recovery/failed-39439.tar.gz` archive.

After the diagnostic change, the local NMZ controls and MPI driver regression
suite passed, including the assertion that length-limit failures report a
replayable location and that incomplete ensembles produce no spectrum.

The diagnostic identified `reason=length_limit`, rank 32, seed 2103351328,
block 4, local attempt 118 (indices zero-based). At the limit it had 65537
history samples, time 13107200 a.u. (about 317 ps), radius 63.3630845161 bohr,
positive radial momentum 0.0956519174 a.u., and snapped incoming/outgoing
angular momentum 15. Requantization was enabled. The path had not yet met
the full asymptotic escape criterion. Job `39440` was
intentionally cancelled after identifying the path to release its resources.

Targeted job `39441` runs the same rank seed on one MPI rank, with five
blocks of 128 attempts each. It first requires the original 65536-step limit
to reproduce exactly the rejected block/attempt, then requires all 640
attempts to complete with 1048576 steps available. This retains the original
per-rank draw sequence. Its success is a scheduler prerequisite for recovery
job `39442`; an unsuccessful validation cannot start production.

The recovery manifest is `cluster/nmz/recovery.list`, generated with:

```sh
python3 cluster/nmz/prepare_campaign.py --max-steps 1048576 --suffix retry1 --output recovery
sbatch --dependency=afterok:39441 cluster/nmz/production.sbatch cluster/nmz/recovery.list
```

This raises the duration limit to about 5.07 ns. The 100-a.u. sampling case
uses 2097152 steps for the same physical limit. Original seeds, counts,
blocks, and escape criteria remain unchanged. Every output uses a new
`run_nmz_*_retry1` directory. `RECOVERY.sha256` records this source/config
revision. The source change adds rejection diagnostics only; it does not
relax acceptance checks or alter the estimator.

### Verified recovery result

Job `39441` completed successfully in 12m04s. The original-limit replay
reproduced the exact terminal state and rejected attempt, with 639 successes
out of 640. The longer-limit replay completed **640/640**, zero failures and
zero unresolved paths. The recovered encounter took **29296600 a.u. =
708.6508656 ps**, exceeding the old approximately 317-ps cap. All raw
correlations, static sums, balances, and counts in the four unaffected blocks
were byte-identical. The flux-weighted residence increment independently
agreed with the recovered encounter duration. Local evidence is in
`run_cluster_recovery/replay-results.tar.gz` and `replay-verification.json`.

Production **39442 completed on n01p006**, but only its first ensemble ran (see below). Its first recovery ensemble began
at 2026-10-27 13:29:45 Moscow time. The running log confirms the 1048576-step
limit. Counts, seeds, physical escape criteria, and one-node/24-hour resource
limit are retained. This verifies recovery of the known failure; the full
campaign and its physical convergence assessment are still pending.

## Launcher correction after job 39442

SLURM reported COMPLETED / exit 0 after 16m16s. Only
`nmz_baseline_check_retry1` ran: **131072 successful, zero failed, zero
unresolved, zero overflow samples**. Its processing generated all 26 scalar
spectra. The remaining eleven manifest entries were consumed through MPI
standard input because the shell loop read the manifest on that same input.

`production.sbatch` now reads the manifest on descriptor 3 and supplies
`/dev/null` to each MPI launch. It also verifies the completed case count and
prints `CAMPAIGN_FINISHED completed=N expected=N` only after the entire
manifest completes. The regression test
`python3 tests/nmz/test_campaign_runner.py` reproduces the old failure with
a stdin-consuming launcher and passes with the fix. It also verifies that a
processing failure still propagates a nonzero exit status.

**Job 39443 ran on n01p006**, starting the radius-60 case at
2026-10-27 14:11:35 Moscow time. It uses
`cluster/nmz/remaining-39442.list`: eleven ensembles, 2359296 trajectories,
with the same seeds, settings, and one-node/24-hour resource limit. The
completed baseline is excluded and preserved. The old launcher is archived
remotely as `recovery-39439/production-before-stdin-fix.sbatch`; the updated
launcher and continuation manifest hashes are in `logs/launcher-fix.sha256`.
Thus `RECOVERY.sha256` describes the earlier submission snapshot; use the
launcher-fix hashes for the current script.

The complete baseline is downloaded under local `run_cluster_39442/`, with
a preliminary report (`RESULTS.md`), machine-readable summary, and plots.
Finite-memory one-bar FWHM point estimates are 0.165586, 0.142608, 0.110566,
and 0.092281 cm⁻¹ for R(0), R(1), R(5), and R(10). These remain preliminary linewidths; see the completed analysis below.


## Final campaign status and analysis (2026-10-28)

Job **39443 FAILED** after 5h17m55s, exit 1, after completing all ten
convergence variants. The final `baseline_full_retry1` ensemble has
1,048,575 successful and one unresolved encounter out of 1,048,576.
The unresolved encounter is rank 45, seed 2324712805, block 8, attempt 509;
it remains at R=8.78127 bohr at the 5.073-ns trajectory limit. Its spectrum
is withheld. Do not use the truncated large sample as a completed baseline.

Together with 39442, eleven independent 131,072-trajectory ensembles are
complete. Native postprocessing **39445 COMPLETED** (15m44s, exit 0),
without new trajectories. All 88 standard profiles reproduce the original
outputs. The analysis adds covariance-aware width errors, paired memory
contrasts, wider/finer frequency grids, regulator checks, and matched-grid
matrix responses for R(0)/R(1).

The [analysis report](../../run_cluster_39443/ANALYSIS.md) and
[figure PDF](../../run_cluster_39443/analysis-figures.pdf) summarize the
results. Width differences are below 1.65 combined standard errors, but
baseline errors are 4.5–10.8%; precise shifts and channel flux balance are
not established. Diagnose the exceptional trajectory and channel
stationarity before treating the results as final physical predictions.
Analysis sources are in `analysis/nmz/`; code hashes and native metrics are
saved under `run_cluster_39443/analysis_39443/`.
