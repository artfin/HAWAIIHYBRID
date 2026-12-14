# Hawaii program for running trajectory-based calculations

# Quick Start 

### 1. Configure your build

Customize your personal build configuration
```
cp Makefile.config.example Makefile.config
```

Edit include and link paths in ```Makefile.config```.

### 2. Compile components 
Compile the driver and required modules with potential energy and dipole functions for your use case.
Let's take the CO2-Ar system as an example:
```
make driver.exe
make build/ai_ids_co2ar.so # dipole moment dynamic lib
make build/ai_pes_co2ar.so # potential energy dynamic lib
```

### 3. Run simulation

Execute driver with the configuration file specifying the parameters of the the simulation:
```
./driver.exe ./examples/correlation_co2_ar.conf
```

## Equilibrium correlations and external campaigns

The main `src/hawaii.c` includes the correlation failure-handling and checkpoint
fixes previously used by the Barbera H2-Ar/D2-Ar campaigns. Integration failures
abort the MPI calculation before accumulation. Each completed iteration writes
a normalized cumulative correlation checkpoint with its actual sample count.
These changes also apply to the normal `make driver.exe` build.

Build the generic driver and check the isotropic correlation adapters with:

```sh
make hawaii_test.exe
./hawaii_test.exe -replay h2ar-correlation correlation-checkpoints
```

The Makefile is the build entry point. It reads `Makefile.config` and accepts
compiler and library overrides as make variables. The driver is `driver.exe`;
the isotropic model libraries are in `build/h2ar-isotropic/`. External campaigns
can copy these outputs and record the engine revision and hashes in their own
provenance records.

Barbera owns its PIMC calculations and HAWAII campaign inputs/results/analysis.
It pins this repository's revision and locates the checkout with `HAWAII_ROOT`
or its local configuration. Changes to the trajectory engine and its model
adapters belong here. The next quantum-rotor extension will use this main engine.

## Dipole library lifecycle

Dipole libraries export `void dipole_lab(double *q, double out[3])` and may
export `void dipole_init(bool log)` and `void dipole_free(void)`. C++ libraries
must use C linkage. The driver initializes each distinct loaded library once
per MPI rank before evaluation, with `log = true` only on rank zero. The two
dipole slots share initialization and cleanup when their paths resolve to the
same library, including symlinks; an omitted second slot uses the first.
The Cartesian flux-based spectrum and `FLUX_TRANSITION_FREQUENCY_SAMPLING`
require the slots to refer to one library.

On normal completion, and after a recoverable post-processing failure, the
driver calls each available cleanup hook once and releases its library
reference before finalizing MPI. Cleanup also runs for libraries with no
initializer. The `-check` option resolves symbols and closes libraries without
calling their hooks or evaluating a dipole.

## Flux-based observables

In `&INPUT`, set `CALCULATION_TYPE = FLUX` and optionally set `OBSERVABLE`.
`SPECTRUM` is the default and retains the existing spectral input and output
settings. `GORDON_LINEWIDTHS` computes impact half-widths for isolated
rotational lines. See the [Gordon calculation guide](docs/gordon.md).
`OBSERVABLE` applies only to `FLUX`.

For existing inputs, replace `PR_MU` with `FLUX` and
`PR_MU_TRANSITION_FREQUENCY_SAMPLING` with `FLUX_TRANSITION_FREQUENCY_SAMPLING`
in `CALCULATION_TYPE`.

For `SPECTRUM`, `TOTAL_TRAJECTORIES` counts the contributions included in the
spectral estimator across all iterations and MPI ranks. The sampler retries
rejected proposals to reach that total. For `GORDON_LINEWIDTHS`, the requested
count applies to each line `R(J)` across all MPI ranks.

### Translational envelopes

By default the spectrum Fourier transforms the Cartesian dipole from
`SO_DIPOLE`. To integrate a translational envelope, use these `&INPUT` settings.

```ini
CALCULATION_TYPE = FLUX
OBSERVABLE = SPECTRUM
TRANSLATIONAL_ENVELOPE = TRUE
ENVELOPE_CHANNELS = 5
SO_ENVELOPE = "/absolute/path/to/model_envelope.so"
ENVELOPE_WINDOW = KAISER
ENVELOPE_DIAGNOSTICS = TRUE
```

The channel count is a positive integer supplied by the input. The model library
exports `int envelope_lab(const double *q, size_t channels, double *out)` and
returns zero after filling every channel. It must reject an unsupported count
before writing. Coordinates have the same layout as the PES callback. Channel
values use atomic dipole units; normalization and angular factors belong to the
model. The engine dynamically allocates the channels and sums their Fourier
powers with the usual trajectory weights and flux-based prefactor.

The library may also export `void envelope_init(bool log)` and
`void envelope_free(void)`. Both hooks are optional. For a calculation, the
driver calls initialization once on each MPI rank before evaluating the
observable, passing `log = true` only on rank zero. On normal completion it
calls cleanup once on each rank before unloading the library. The `-check`
option loads and resolves symbols without calling either hook or the observable.
C++ libraries must export these functions with C linkage.

`ENVELOPE_WINDOW` accepts `KAISER` (the default) or `NONE`; diagnostics default
to false. With diagnostics enabled, `ENVELOPE_DIAGNOSTIC` records time-domain
and FFT powers for a Parseval check. Envelope mode does not require `SO_DIPOLE`
and skips preliminary Cartesian-dipole moment estimates. Cartesian mode can
skip its preliminary estimates by setting the corresponding `INITIALM0_NPOINTS`
or `INITIALM2_NPOINTS` to zero. Poisson analytic continuation is currently
implemented only for Cartesian dipoles and is rejected for envelopes.

The PES and envelope callbacks must agree with the monomer coordinate layout.
For the isotropic H2-Ar/D2-Ar model, see
[the model adapter instructions](PES-IDS/h2ar-isotropic/README.md). In particular,
the three-coordinate envelope PES is used with `ATOM/ATOM`; it is distinct from
the five-coordinate molecular PES used for Cartesian rotor calculations.

Every calculation uses the generic `driver.exe` and selects its method through
the input. Existing envelope inputs must supply the fields above. The separate
model-specific phase-space examples are built with
`make examples/h2ar_phase_control.exe examples/h2ar_phase_components.exe`.
There are no reconstructed source trees or model-specific engine build profiles.

Set `HAWAII_SEED` to an unsigned decimal integer for reproducible MPI streams:
the initializer adds `104729 * rank` when its explicit seed argument is zero.
An explicit nonzero argument takes precedence; an unset environment variable
requests a generated seed. `HAWAII_SEED=0` is deterministic. The underlying
Mersenne Twister retains its existing 32-bit seed behavior. `H2AR_SEED` is no
longer an engine setting.

Envelope selection does not change rotor requantization. The common
`LINEAR_MOLECULE_REQ_HALFINTEGER` rule remains the nearest value in
`{0, 0.5, 1.5, 2.5, ...}`, with ties rounded upward. The historical rule that
excluded 0.5 was specific to an S-band model and is not restored globally.
For a decoupled isotropic translational calculation, `ATOM/ATOM` eliminates
rotor requantization altogether.

Flux integration still samples the flux estimator's trajectories; this change
does not add bound states or resolve its treatment of long-lived states.
Equilibrium correlation calculations retain their separate estimator.

Build and test the generic driver with:

```sh
make hawaii_test.exe
./hawaii_test.exe -replay translational-envelopes correlation-checkpoints
```

The envelope regression uses synthetic callbacks with different channel counts,
so it tests the engine independently of a particular molecular model.

## Running tests

`hawaii_test.exe` is the only test entry point. Build it from the repository root,
then replay all registered checks:

```sh
make hawaii_test.exe
./hawaii_test.exe -replay
```

The build includes the driver, test adapters, model libraries, and the two
legacy examples used by the harness. Make only builds these dependencies;
there is no `make test` target or separate script runner.

Use `./hawaii_test.exe -list` to list names and `-replay NAME ...` to select
configuration tests or numerical suites. The suite includes 43 configuration
tests (41 exact-output snapshots and two numerical checks), the envelope and
correlation-checkpoint MPI regressions,
the H2-Ar model checks, and the two legacy CO2-Ar example checks. Failures,
missing baselines, unknown names, and timeouts return a nonzero exit status.
`-record NAME.conf ...` and `-diff NAME.conf ...` apply only to configuration
snapshots; numerical assertions cannot be overwritten by recording.
`convert-cf-to-sf.conf` requires four successful `CMP` comparisons and
`smooth.conf` requires one, plus successful execution and processing completion.
These checks use the existing numerical tolerances and ignore diagnostic log
formatting, fit-iteration digits, and thread scheduling. Their historical `.out`
logs are not validation baselines; use `-replay` for these two tests.

Run from the repository root with GSL, Eigen, and MPI available. Python,
NumPy, and SciPy are no longer test dependencies. MPI regressions use
`mpirun --oversubscribe` with two or three ranks; `HAWAII_TEST_MPI` can select
an alternative launcher executable or wrapper with the same argument interface.
Each MPI case and configuration snapshot has a 60-second timeout; each legacy
example has a 600-second timeout. MPI timeout cleanup terminates the process
group, and timeouts never satisfy an expected-failure test.

Numerical suites print the temporary directory containing their configurations,
logs, spectra, and (for model correlation checks) isotope/sector JSON controls.
These artifacts are retained for inspection. Snapshot replay writes
`tests/NAME.conf.out.tmp` for comparison with the recorded `.out` file.

### CO–Ar connected scattering response

The `NMZ_FLUX` calculation and `READ_NMZ`, `NMZ_MEMORY`, `NMZ_SPECTRUM`,
`WRITE_NMZ` processing operations are described in [docs/nmz.md](docs/nmz.md).
The example configs include a 300 K trajectory run, saved-file density sweeps,
and a legacy PR/MU regression. These are execution examples, not converged linewidth predictions.
