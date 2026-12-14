# Gordon impact linewidths

Set `CALCULATION_TYPE = FLUX` and `OBSERVABLE = GORDON_LINEWIDTHS` in
`&INPUT` to compute the collisional HWHM of isolated, pure rotational
electric-dipole lines of a rigid linear rotor in an atomic buffer gas.
Each line `R(J)` corresponds to the transition from lower-state `J` to
`J + 1`. The calculation uses the isolated-line, binary-collision impact
approximation.

## Run the CO–Ar example

The 297 K example uses the Pedersen CCSD(T) potential at the same
fixed CO bond length as the rotor-bath calculation. From the repository root,
build the driver and the potential, validate the input, and run with MPI.

```sh
make driver.exe build/potv_coar_cached.so
mpirun -np 1 ./driver.exe -check example_configs/gordon-co-ar-297K.conf
HAWAII_SEED=20261212 mpirun -np 4 ./driver.exe example_configs/gordon-co-ar-297K.conf \
    > gordon-co-ar-297K.out 2>&1
```

The run writes `run_gordon_co_ar_297K/linewidths` at an Ar partial pressure
of 748 Torr.

## Configuration

The first `&MONOMER` block describes a rigid `LINEAR_MOLECULE` with
`II = {I, I, 0}` and zero centrifugal distortion (`DJ` defaults to zero).
The second describes an `ATOM`. The calculation uses the potential and its
gradient. Omit `IDENTICAL_MONOMERS` and spectrum settings such as
`SO_DIPOLE`, `SF_FILENAME` and `NITERATIONS`.

| Keyword | Block | Values and meaning |
| --- | --- | --- |
| `OBSERVABLE` | `&INPUT` | Select `GORDON_LINEWIDTHS` for this calculation. The `FLUX` default is `SPECTRUM`. |
| `PAIR_STATE` | `&INPUT` | Optional. The only accepted explicit value is `FREE_AND_METASTABLE`. The ensemble starts at the incoming sphere. |
| `SO_POTENTIAL` | `&INPUT` | Required. Path to the pair potential library. |
| `PAIR_REDUCED_MASS` | `&INPUT` | Required. Finite, positive pair reduced mass in atomic units. |
| `TEMPERATURE` | `&INPUT` | Required. Finite, positive temperature in kelvin. |
| `PRESSURE` | `&INPUT` | Finite, nonnegative atomic-buffer partial pressure in Torr. Default `748`. |
| `R0` | `&INPUT` | Required. Common radius of the incoming and outgoing spheres, in bohr. Must exceed `IMPACT_PARAMETER_MAX`. |
| `IMPACT_PARAMETER_MAX` | `&INPUT` | Required. Maximum impact parameter in bohr, with `0 < IMPACT_PARAMETER_MAX < R0`. |
| `TOTAL_TRAJECTORIES` | `&INPUT` | Required. At least two contributions included in the estimator per `R(J)`, counted across all MPI ranks. Draws represented by interval midpoints count toward the total. |
| `MAXTRAJECTORYLENGTH` | `&INPUT` | Required. Integer of at least two. Number of grid points used to define the integration time limit, including time zero. |
| `SAMPLING_TIME` | `&INPUT` | Required. Finite, positive time interval in atomic units. The time limit per draw is `(MAXTRAJECTORYLENGTH - 1) * SAMPLING_TIME`. |
| `CVODE_TOLERANCE` | `&INPUT` | Required. Finite, positive solver tolerance. |
| `II` | Rigid `LINEAR_MOLECULE` `&MONOMER` | Required. Moment of inertia in atomic units, entered as `{I, I, 0}` with `I > 0`. |
| `J_MIN`, `J_MAX` | Rigid `LINEAR_MOLECULE` `&MONOMER` | Inclusive lower-state indices of the `R(J)` lines, with `0 <= J_MIN <= J_MAX < INT_MAX`. Defaults `0` and `25`. |
| `PROJECT_NAME` | `&INPUT` | Project directory. Default `run_YYYYMMDD_HHMMSS`. |
| `OUTPUT_FILENAME` | `&INPUT` | Exact output filename. Default `linewidths`. Relative paths resolve under the project directory. Absolute paths are used as supplied. |

`TEMPERATURE` and `PRESSURE` are in `&INPUT` because they describe the gas
conditions for the run. `PRESSURE` refers to the partial pressure of the
atomic collision partner in the second `&MONOMER` block. For a CO–Ar mixture,
enter `P_Ar = x_Ar * P_total` in Torr, where `x_Ar` is the Ar mole fraction.
After averaging the trajectories, the driver multiplies the CO–Ar half-width
per atmosphere by `P_Ar / (760 Torr)`. Adding CO self-broadening requires a
separate CO–CO broadening coefficient.

The time limit must be finite. The example sets it to
`(25001 - 1) * 200 = 5e6` atomic units of time. CVODE takes adaptive steps
and locates the outgoing crossing of `R0` with its root finder. If an
integration call exhausts its internal step budget, Gordon continues the
same trajectory while CVODE is making progress. The time limit still applies
to the whole encounter. Repeating a run with the same `HAWAII_SEED` and MPI
rank count reproduces the sampling streams.

### Updating existing configurations

For a saved input, replace the separate calculation type and any older
Gordon keywords using the settings below. Validation rejects the previous
calculation type and keyword names.

| Previous setting | Current setting |
| --- | --- |
| `CALCULATION_TYPE = PR_MU` | `CALCULATION_TYPE = FLUX` in `&INPUT`. Keep `OBSERVABLE = GORDON_LINEWIDTHS`. |
| `CALCULATION_TYPE = GORDON_LINEWIDTHS` | `CALCULATION_TYPE = FLUX` and `OBSERVABLE = GORDON_LINEWIDTHS` in `&INPUT` |
| `PRESSURE_TORR` | `PRESSURE` in `&INPUT`, still in Torr |
| `GORDON_B_MAX` | `IMPACT_PARAMETER_MAX` in `&INPUT`, still in bohr |
| `GORDON_J_MIN`, `GORDON_J_MAX` | `J_MIN`, `J_MAX` in the rigid `LINEAR_MOLECULE` block |
| `GORDON_SAMPLES_PER_J` | `TOTAL_TRAJECTORIES` in `&INPUT`, still global per line |
| `GORDON_MAX_TIME` | `MAXTRAJECTORYLENGTH` and `SAMPLING_TIME` in `&INPUT`, chosen to give the same horizon |

## Collision model

For line `R(J)`, the initial angular-momentum magnitude is `(J + 1) ℏ`.
The rotor axis is isotropic and the momentum direction is uniform in the
plane perpendicular to it. The sampler is uniform in `b²` up to the square
of `IMPACT_PARAMETER_MAX` and draws the relative speed from the flux-weighted
Maxwell distribution. The phase is sampled at free closest approach and
rotated backwards to the incoming sphere. A long-lived encounter can
contribute a resolved optical loss when it reaches the outgoing sphere
within the time limit.

For each resolved encounter, the optical loss is
`w = 1 − P_el cos(η) (1 + cos(α))/2`. Here `α` is the angle between the
initial and final rotor angular momenta and `η` is the rotational phase
shift relative to free rotation. The elastic probability is
`P_el = max(0, 1 − abs(|L_final| − |L_initial|)/ℏ)` from the triangular
correspondence in Eq. (2.14) of Gordon. The phase follows Appendix A of
Ivanov and Buzykin, selecting the smallest admissible absolute shift
across both directions of the line of nodes. If the endpoint geometry
leaves the loss ambiguous, the calculation bounds it using the available
phase information. [Gordon (1966)](https://doi.org/10.1063/1.1727183),
[Ivanov and Buzykin (2013)](https://doi.org/10.1016/j.jqsrt.2012.12.021)

For each line, the optical cross section is `σ_opt = π b_max² mean(w)`.
The rate coefficient `K = ⟨v⟩ σ_opt` uses the ordinary Maxwell mean relative
speed because the extra speed factor is already in the sampling law. The
Lorentzian HWHM is `γ = n K / (2π c)`, where the buffer number density
`n = P/(k_B T)` follows the ideal gas law. Use `n` in cm⁻³, `K` in cm³/s,
and `c` in cm/s to obtain `γ` in cm⁻¹.

## Results

The output file contains two whitespace-separated numeric columns with one
row per line in ascending order of `J`. The first column is the integer
lower-state index and the second is the collisional HWHM in cm⁻¹ at the
configured partial pressure. Two comment lines beginning with `#` give
the temperature, the buffer partial pressure and the column labels. For
the 297 K example the header is

```text
# Gordon linewidths at T = 297 K, buffer pressure = 748 Torr
# J_lower  HWHM (cm^-1)
```

The impact approximation gives a HWHM proportional to the buffer pressure.

The flux-based startup report gives the planned lines, contributions per
line, solver settings and output path. Each iteration begins with its number,
the total planned count and the line being calculated, such as
`ITERATION 1/26: R(0)`. Its result block gives the HWHM, Monte Carlo standard
error and unresolved half-range, counts by outcome, optical cross section
and rate coefficient, pressure-broadening coefficient, and conservation
diagnostics. Both the iteration wall time and the total wall time since the
first iteration are in seconds.

The reports include the Git commit, configuration path, potential library
path and MPI seeds. The same information appears on stdout and in the
project's `hawaii.log`. The `-quiet` option suppresses the full input dump
in both places.

An unresolved draw, including a timeout or solver failure, contributes the
midpoint of its permitted optical-loss interval to the estimate and counts
toward `TOTAL_TRAJECTORIES`. The log reports the HWHM half-range due to these
intervals separately from the Monte Carlo standard error of the mean.
After each completed `R(J)`, rank zero publishes the cumulative linewidth
table and the pooled angular-momentum histograms as one checkpoint.
`PROJECT_NAME/gordon-checkpoint` selects the latest complete snapshot, and
the configured table and histogram paths resolve to its files. The table
has one row per completed line. The journal reports each line's diagnostics
and confirms when its checkpoint is saved.

If the aggregate loss interval for a line spans `[0, 2]`, the run reports
its HWHM bounds and exits with an error. The published checkpoint still
describes the last completed line. A run that fails before completing a
line leaves any previous checkpoint in place. Output paths that alias
the configuration, potential, active journal or running executable are
rejected.

### Angular-momentum histograms

The shared `FLUX` diagnostics write the rotor's incoming and outgoing
angular-momentum magnitudes in units of ℏ to `jini.dat.1` and `jfin.dat.1`
by default. Use the existing `JINI_HISTOGRAM_BINS`, `JINI_HISTOGRAM_MAX`,
`JINI_HISTOGRAM_FILENAME` and corresponding `JFIN_HISTOGRAM_*` settings in
the rotor's `&MONOMER` block to change the bins, initial maximum, or filename.

The incoming histogram contains every sampled encounter. The outgoing
histogram contains finite angular momenta at the outward crossing of
`R0`, including crossings with an undefined optical phase. Rank zero
writes the distributions aggregated over lines and MPI ranks. Each
histogram is normalized by its own number of entries.

Increase `TOTAL_TRAJECTORIES` to reduce Monte Carlo error at fixed settings.
Check sensitivity to the time horizon separately using the unresolved
fraction and interval, particularly for long-lived encounters. Check
convergence with `R0`, `IMPACT_PARAMETER_MAX` and `CVODE_TOLERANCE`.

## Regression checks

```sh
make hawaii_test.exe
./hawaii_test.exe -replay gordon-scattering gordon-solver gordon-driver
```
