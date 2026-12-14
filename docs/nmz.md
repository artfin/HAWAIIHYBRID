# Connected CO–Ar scattering response

The `NMZ_FLUX` calculation extends the existing transition-frequency-sampling
PR/MU encounter loop. It uses the same folded-Maxwell incoming sampler, TFS
alias table, CVODE `make_step`, torque cache, rotational snapping and effective
inertia updates. It does not use a quantum rotor. The legacy branch and its
random-draw order are unchanged. The new branch resets switching state for each
attempt, includes the entry sample, counts every attempt, and continues beyond
outward crossings of R0. `driver.exe` performs both trajectories and response
construction; Python is only used to plot its files.

## Build and run

Use the repository's normal `Makefile.config` dependency paths, then:

```sh
make -j4 driver.exe build/potv.so build/perm_dipole_coar.so hawaii_test.exe
HAWAII_SEED=12345 mpirun -np 2 ./driver.exe example_configs/nmz-co-ar-300K.conf
./driver.exe example_configs/nmz-co-ar-processing.conf
./hawaii_test.exe -replay nmz-controls nmz-driver
python3 scripts/plot_nmz.py run_nmz_co_ar --output run_nmz_co_ar/diagnostics.png
```

The example requests **16 trajectories**, just enough to exercise the pipeline.
It does not establish a physical linewidth, uncertainty convergence or an
isolated-line approximation. In particular, low κ channels may receive no
samples. Their widths and standard errors are undefined, even though a
regulator-only response can be written. Always inspect incoming/outgoing counts,
finite-grid area and minimum intensity. No negative values are clipped and no
finite-grid renormalization is applied.

`NITERATIONS` is the number of independent statistical blocks. Every rank,
including rank zero, samples in NMZ mode. Integer remainders are distributed
exactly across blocks and ranks. `HAWAII_SEED` uses the existing rank-offset
convention; different layouts need statistical, not bitwise, comparison.

## Cartesian dipole autocorrelation in the rotor bath

`ROTOR_BATH_DYNAMICS` simulates a requantized linear rotor
(`LINEAR_MOLECULE_REQ_INTEGER`) and a variable set of active atoms (`ATOM`).
Several atoms can interact with the rotor at the same time. Each invocation
integrates one continuous history on one MPI rank with `TOTAL_TRAJECTORIES = 1`.
The run starts with zero active atoms and the specified `INITIAL_J`.

The input specifies the two masses, `TEMPERATURE`, `PRESSURE_BAR`, the entry
radius `R0`, a potential, and a single permanent-dipole library. The escape
radius comes from `COAR_ESCAPE_RADIUS` or `NMZ_ESCAPE_RADIUS`. The gas density
follows the ideal gas law. The arrival rate and the incoming atom's velocity
are conditional on the rotor's instantaneous velocity relative to the gas.
An optional positive `COAR_SEED` overrides `HAWAII_SEED` for this run.

At temperature `T`, `f_Ar` is the Maxwell density for the atom mass. The rate
is `n * pi * R0^2 * E[|v - V|]` with `v ~ f_Ar` and rotor velocity `V`. The
relative velocity `u` at an entrance has density proportional to
`|u| * f_Ar(u + V)`. The driver samples the impact disk uniformly in area,
then constructs the pair canonical momentum `mu * u`. The trajectory tracks
the gas-frame centre-of-mass velocity as atoms enter and leave.

`CF_FILENAME` names the binary trace, such as `stationary.bin`. The driver
writes one record at every time grid point, from zero to
`(MAXTRAJECTORYLENGTH - 1) * SAMPLING_TIME`. The interval between records is
`SAMPLING_TIME` in atomic units. Each record contains nine native binary64
values in this order.

```text
|J|, N_active, N_inside_R0, mu_x, 0, mu_y, 0, mu_z, 0
```

The dipole components are in the laboratory frame in atomic units. The
accompanying `.json` file records the sampling and reservoir settings,
energy balance and provenance. See the
[297 K example](../example_configs/rotor-bath-coar-297K-trace.conf).

For post-processing, sum
`mu(t) · mu(t + lag)` over a common set of time origins for all lags in each
history. Normalize by the corresponding sum at zero lag. Independent
history groups can be combined in proportion to their counts of valid time
origins. The positive-frequency spectrum comes from this correlation, with
each line's half-width measured above its local spectral background.

## Configuration

Use the usual CO–Ar mass, `LINEAR_MOLECULE_REQ_INTEGER` + `ATOM`, permanent CO
dipole, sampling step, torque settings, PES and CVODE options. The additional
required fields are:

| Field | Meaning |
|---|---|
| `NMZ_KMAX` | Incoming TFS cutoff; positive channels 1…K and their conjugates are retained |
| `NMZ_LAGS` | Number of lag samples, including zero; at least 3 |
| `NMZ_LAG_STEP` | Lag spacing in atomic time units, independent of trajectory output spacing |
| `NMZ_ESCAPE_RADIUS` | Minimum escape radius, at least R0 |
| `CF_FILENAME` | Versioned NMZ output, relative to the project directory |
| `NMZ_TRIANGULAR` | Optional continuous triangular partition; default nearest-integer, ties upward |

A completed encounter must be outward at the escape radius, with requantization
enabled, torque below the switching limit, and `abs(V) < 1e-4 * pR²/(2μ)`.
This last guard ensures positive radial kinetic energy plus potential energy;
it is an asymptotic numerical criterion, not a proof valid for arbitrary PES.
Vary R0 and the escape radius. Boundary recrossings before this condition remain
in the same history. A history that reaches `MAXTRAJECTORYLENGTH`, fails CVODE,
has an invalid observable, or fails snapped-carrier checks is recorded as failed
or unresolved, never replaced by another incoming draw. The driver saves the
diagnostics and returns a nonzero status; `NMZ_MEMORY` refuses incomplete ensembles.
Rejected paths also print their reason, rank seed, zero-based block/local attempt,
history length, and terminal state to standard error for deterministic replay.

Only `FREE_AND_METASTABLE` scattering states are accepted. Poisson lifetimes,
empirical `WEIGHT_PER_J`, and translational envelopes are rejected. Raw complex
sums have an allocation limit of 512 MiB per rank; reduce channels, blocks or
lags if necessary. The complete histories also require memory proportional to
the encounter length. No gas-lifetime termination or Fourier window is used.

## Observable and normalization

The positive rotating dipole is `d+ = (μ + i Lhat × μ)/2`, with free evolution
`exp(-i ωt)`. Channel 0 stores the real static component, 1…K positive carriers,
and K+1…2K conjugates. Nearest and triangular bins reconstruct the real dipole
when all occupied bins are in range. Overflow sample counts are retained and
must converge to negligible values; asymptotic overflow fails the encounter.
Interpolation is linear in a local rotating frame and is exact for free rotation.
Polar axes and zero angular momentum never require Euler-angle divisions.

For each ordered pair (later row i, origin column j), the accumulator integrates

```
Qij(t) = ∫ ds [exp(i ωi t) φi(s+t)·φj(s)* − φi(s)·φj(s)*].
```

The origin range is `−t ≤ s ≤ T`. A merged grid splits at history knots and
lag-shifted knots. Two-point Gauss quadrature treats the interaction pieces;
the incoming/outgoing free-free bridge is integrated analytically. Free tails
retain the accumulated outgoing phase. `Q(0)` is exactly zero for each history.
The reference implementation is O(number of lags × history length), with sparse
channel products. Binning discontinuities need step-size convergence.

Each contribution is multiplied by `2π R0² |pR|/μ` exactly once. The averaged
coefficient divides by the actual sample count and the column's free covariance,
not by the sum of flux weights. The target population is explicitly the existing
TFS proposal: `(2κ+1) exp[-B κ(κ−1)/(kBT)]`, normalized over 1…K. The free
covariance is `population × μ_CO²/2`. This first implementation accepts the
permanent CO dipole convention; it is not a general arbitrary-dipole normalization.

The carrier preserves the historical engine's distortion indexing,
`ωκ = κ/I0 [1 − 2D(κ+1)²/B]`. It is **not** silently replaced by
`2Bκ−4Dκ³`. At an accepted exit, effective inertia is synchronized with the
snapped outgoing bin. R(0) corresponds to κ=1, not zero angular momentum.
The conventional carrier-index correction and historical scalar-cutoff/tail
bugs are not changed in the legacy branch.

The file retains finite-encounter static excess and outgoing-minus-incoming
flux covariance as **stationarity diagnostics**. Requantized scattering need
not preserve a canonical ensemble. No bound-sector equilibrium covariance is
inferred. The same-origin subtraction already implements the connected
`C1 − F0 S1` combination before column normalization. A separately tested
`nmz_static_normalize` helper implements `(C1 − F0 S1) S0⁻¹` for general matrices.
Zero-density static-channel covariance is zero in the incoming TFS ensemble;
it is recorded but excluded from the invertible optical subspace. Any appreciable
static-bin transfer requires an extended ensemble/projection before physical
claims about that sector.

## Processing commands and ownership

All arguments below are positional; integer/float values are accepted for
numeric arguments, with integer checks on indices and grid sizes.

```
READ_NMZ("project/connected.nmz")
NMZ_MEMORY(96)
WRITE_NMZ("memory.txt")
NMZ_SPECTRUM(1, 1.0, -0.5, 0.5, 1001, 0.00001, "finite", "scalar")
WRITE_NMZ("R0-finite.txt")
DROP()
DROP2()
```

`READ_NMZ` pushes a correlation. `NMZ_MEMORY(tail_begin_index)` leaves it in
place and pushes an owned memory object; at least three tail samples are
required. `NMZ_SPECTRUM(kappa, pressure_bar, min_detuning_cm, max_detuning_cm,
points, epsilon_cm, mode, coupling)` leaves memory in place and pushes a spectrum.
Modes are `finite` and `impact`; coupling choices are `scalar` and `matrix`.
The matrix response uses **all positive and conjugate channels**. It is more
expensive than the scalar response. Compare them before assuming an isolated line.

`WRITE_NMZ` writes the top object without consuming it. Correlation output is
round-trippable; memory output is a table of tail coefficients and residuals;
spectrum output includes complex memory, profile, standard errors, peak and
half-height crossings. Only correlation files are accepted by `READ_NMZ`.
Writes respect the project directory. Reads take explicit paths, just as `READ_CF`.
`DROP`, `DROP2`, `SWAP`, and `ROT` support NMZ objects. Generic copying, normalizing,
smoothing and desymmetrization commands reject them with a type error. New arrays
are released on drop, ordinary completion and NMZ processing error paths.

For a diagonal channel, fit `a(t)=c0+c1 t+r(t)` and compute
`H(z)=−c1−z c0−z² L[r](z)`. Thus `q=−c1`, `eta=−c0`, and the impact response
uses `q` from the same encounters. For different carriers, fit
`aij(t)=c0+c1 exp[i(ωi−ωj)t]+rij(t)`. With `zi=z+i(ωi−ωref)`,

```
Σij(z) = −zj c0 − zi c1 − zi zj L[rij](zi).
G(z) = inverse(diag(zi) + n Σ(z)).
```

This preserves matrix ordering and avoids spurious poles at either carrier.
The residual transform integrates its piecewise-linear representation exactly
on each lag interval. The unmeasured residual beyond the lag range is assumed
zero; inspect tail RMS and vary the fit range and maximum lag to validate this.
For matrix impact mode the whole memory matrix is frozen at the selected line's
carrier. Density is introduced only here via the dilute ideal-gas conversion.

All transforms use angular atomic frequency and time; files specify bohr³
and atomic time units. Detuning converts with `2π c_cm t_au`; profile output
includes the matching Jacobian. One bar at 300 K gives
`3.5776583204e-6 bohr⁻³`. Regulator broadening must be decreased until negligible.
Finite-window area is reported, not artificially forced to one.

Uncertainty uses delete-one-block jackknife replicates through tail fit,
transform, inversion and width extraction. Unequal block sizes use actual-count
pseudovalues. Correlations across channels and lags remain intact. Fewer than
two blocks, an unobserved channel, or absent half-height crossings produce
undefined uncertainties/widths. The weighted encounter occupancy is reported
as `n × mean(flux × residence_time)`; assess dilute binary closure separately.

## File schema

`HAWAII_NMZ 1 au scattering connected_origin_raw` is followed by:

1. K, lag count, block count, lag spacing, temperature, entry and escape radii.
2. One provenance line: source commit and combined source SHA-256, config/PES/dipole FNV-1a file hashes,
   rank-zero seed and rank count, inertia, D, torque/cache, time step, tolerance,
   binning and population conventions. FNV-1a is a reproducibility checksum,
   not a cryptographic authenticity claim.
3. `2K+1` rows: carrier, proposal/model population, free covariance.
4. Per block: attempted, successful, failed, unresolved, overflow samples,
   bin-changing encounters, sum of flux, sum of residence times, sum of flux×time.
5. Per block/channel: flux covariance imbalance, incoming count, outgoing count.
6. Per block/row/column: real and imaginary static excess.
7. Per block/lag/row/column: real and imaginary raw origin sum.

No `CFnc.normalized` flag is repurposed. Readers reject unknown versions/units,
nonfinite values, inconsistent counts, malformed/truncated data and nonzero lag-zero sums.

## Validation and production work

`nmz-controls` covers the finite-duration ±1-radian pulse, exact free and static
continuations, helicity sign, exponential memory, signed instantaneous shifts,
noncommuting static normalization and different-carrier matrix memory,
Lorentzian area/width, density conversion, flux normalization and I/O.
`nmz-driver` covers exact count remainders with 1/2/3 ranks, zero PES with rigid/distorted carriers and 100/200-a.u. steps at fixed cache duration, both driver
entry points, matrix processing, round trips, malformed files, incompatible
stack commands, rejected lifetimes, injected CVODE gradient failures and unresolved-path handling.

The legacy comparison configuration retains the production log's 300 K,
200-a.u. sampling, 2²¹ buffer, D, torque/cache, all 30 empirical weights and
per-line cutoff parameters. It reduces requested trajectories to eight and
moment prechecks to 32, and fixes the partition-function ratio for regression.
On two ranks the unchanged legacy allocator actually accumulates four paths.
Its spectrum and initial/final/switch histograms match the reviewed baseline
exactly except for timestamps. This is a software regression, not a fresh
independent calibration to experimental linewidths.

Before physical interpretation, increase trajectory counts and independent
blocks; compare R0=40/60/80 and larger escape radii; vary lag range, tail-fit
range, lag spacing, CVODE tolerance and regulator; compare nearest/triangular
bins and scalar/matrix responses. Halving the trajectory sample step from 200
to 100 a.u. requires doubling the torque-cache length from 3 to 6 to preserve
its physical duration. Independently vary torque threshold/cache duration as
model sensitivity. Check incoming/outgoing populations, static transfers,
overflow, positive spectra within errors, resolved half heights and area.
Repeat for R(0), R(1), R(5), R(10) and 0.1/0.3/1 bar. Bound pairs, Doppler
kinetics, a canonical stationary-ensemble proof, and a converged production
CO–Ar linewidth campaign are not supplied by a successful smoke run.

## Validation performed on 27 October 2026

The local build passed both NMZ suites, all 43 existing configuration tests,
and the translational-envelope, dipole-lifecycle and correlation-checkpoint
regressions. AddressSanitizer, UndefinedBehaviorSanitizer and LeakSanitizer
passed the numerical controls. The real CO–Ar execution example completed
16/16 encounters with zero failed or unresolved paths. Processing-only reuse
reproduced its memory and R(0) spectrum files byte-for-byte. Logs and the
legacy comparison checksums are saved locally under `build/nmz-validation/`.

This seed's 16-path smoke sample has no incoming/outgoing R(0) or R(1)
channel observations. Those response files explicitly report undefined widths
and uncertainties; their regulator peaks are not CO–Ar linewidth predictions.
No production convergence claim is made.

## Cluster execution

Keep SLURM job scripts, campaign inputs, and runtime settings in an experiment
workspace outside the repository. Store each run's logs and results in the
directory selected by `PROJECT_NAME`.
