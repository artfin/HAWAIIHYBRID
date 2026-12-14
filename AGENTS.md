# HAWAIIHYBRID

Check the Git root, branch, and status before editing. Integrate changes directly
into the HAWAIIHYBRID checkout and preserve work already in progress. Reconcile
patches and snapshots with the current source before applying them.

## Changelog

- Document every meaningful change in program behavior in the Changelog,
  including algorithm changes and improvements, new calculation modes, and
  new or changed input keywords. Show the proposed Changelog wording to the
  programmer and obtain explicit approval before editing the Changelog.

## Configuration interface

- Before adding input keywords, agree with the project author on the complete
  list of new keywords for the change, including their names, blocks, and
  meanings in the affected calculation modes. Obtain agreement before changing
  the parser.
- Check the existing keywords for each setting first. Reuse a keyword when its
  meaning fits the calculation mode. Explain the distinction that calls for
  each proposed new keyword.
- Before adding or renaming a configuration field, identify the quantity it
  represents and the object it describes. Review the existing keys and blocks.
  Choose the most descriptive name that follows the project's terminology and
  naming conventions and is unambiguous within the owning block.
- Place run-wide settings in `&INPUT` and monomer properties in the corresponding
  `&MONOMER` block. When several monomers have the same property, use the same
  key and units in each block. For example, use `MASS` in both the linear
  molecule's and the atom's `&MONOMER` blocks. Each block identifies whose mass
  the value describes.
- Document each keyword's units, whether it is required, its default, and its
  valid values. For counts, state whether the value applies to the whole run,
  one `J`, or one MPI rank.
- Validate keyword applicability to the selected `CALCULATION_TYPE`. Reject a
  recognized keyword that the selected mode does not use with an error that
  identifies the keyword and mode.
- Agree on the result format along with the input interface before implementing
  it. Specify the output filename, column order and units, and the destination
  for diagnostics. When renaming a keyword, agree on how previous input files
  will be handled.
- Check configuration changes through `driver.exe`. Update a working example
  and exercise a short valid calculation and representative invalid input.
- Use the existing `HAWAII_SEED` environment variable as the sole user-facing
  seed setting for `driver.exe`. Set it in launch commands, scripts, and tests.
  When it is unset, use the shared seed resolver to generate the seed.

## Calculation reports and results

- Keep console output, including redirected `.out` files, synchronized
  with `hawaii.log` through the shared logging interface. Any differences
  between the two require an explicit instruction from the programmer.
- In the startup report, identify the calculation and observable, the models
  and monomers, effective parameters and units, sampling budget and its scope, solver
  settings, and output paths. Include settings specific to the selected
  observable where they affect the calculation.
- Use one descriptive calculation name across the driver, input examples,
  and documentation. Reuse the shared iteration report. Show the current and
  planned iteration counts, the physical index such as `J`, the elapsed wall
  time for the completed iteration, and the essential results with units.
  Include reproducibility details in the shared report or in a log-only
  section approved by the programmer.
- Save the accumulated state at every calculation checkpoint, including the
  progress count, results, and approved diagnostics. Use the completed iteration
  as the checkpoint boundary unless the programmer specifies another boundary.
  Publish matching files as one checkpoint and preserve the last complete
  checkpoint if publication fails.
- Keep numerical result files compatible with their documented readers.
  Preserve filename rules, columns, units, and header conventions unless a
  format change is agreed. Put human-readable setup and progress in the log.
  Report actual contribution counts and, where applicable, unresolved
  contributions and uncertainty alongside the results.
- For histograms, define the measured quantity, units, when it is measured,
  which trajectories contribute, the aggregation scope, and the normalization.
  Report counts for the populations that were actually measured. Combine MPI
  contributions before normalization and assign each shared output one writer.
- Before adding a new calculation mode, present a diagnostics proposal to the programmer.
  Explain what to measure and why, how and when to collect it, how to aggregate it,
  and what storage it requires. Include filenames, columns, units, and activation settings.
  Save approved diagnostic files in the directory selected by `PROJECT_NAME` using
  plain-text tables and the existing
  `jini`/`jfin` conventions for histograms. Implement, enable, or change diagnostic
  collection or output only after explicit approval from the programmer.

## Systems and modules

- Use one `.c` file per cohesive system or supporting subsystem. Add a matching
  `.h` when other modules use its interface. Group operations around the
  subsystem's responsibility, state, and invariants. A physical model,
  numerical abstraction, or file format can define a module boundary.
- `src/hawaii.c` and `src/hawaii.h` form the package core. Keep shared molecular
  representations and dynamics here, along with the public entry points of
  calculation modes. Each entry point prepares the initial state and
  coordinates its subsystems in calculation order.
- When adding a calculation, check whether an existing driver can run it
  as an observable. Share setup, reporting, trajectory lifecycle, and
  diagnostics where they have the same contract. Keep the sampling law,
  propagation policy, acceptance rules, and estimator explicit. Check
  existing configurations after changing shared code and validate changes to
  the numerical model or sampling separately from structural refactors.
- `src/driver.c` owns configuration parsing and validation, model library
  loading, command dispatch, and collection of executable, configuration,
  and model provenance. Pass this provenance as data through explicit
  interfaces. Calculation and output modules must link independently of the CLI.
- `src/trajectory.c` and `src/trajectory.h` own the CVODE/SUNDIALS interface,
  solver lifecycle, and common integration operations. Keep `make_step`
  independent of the ensemble. It advances a configured trajectory,
  synchronizes the state, and returns the integrator status. The calculation
  system selects the dynamics and owns free rotation, boundary events, and
  sampling.
- Correlation modes use `CFnc` and the shared writer for `READ_CF`-compatible
  output. Document the lag units and normalization. In a rotor-bath run, use
  the `SAMPLING_TIME` grid for the bath, dipoles, and lags. Burn-in delays
  production sampling while the dynamics and reservoir advance. Pool the
  fixed-origin sums across histories before dividing by their pooled zero-lag sum.

## C code

- Keep one implementation of each operation shared across source files.
  Before adding or moving a function, search for equivalent code under other
  names and inside existing functions. Reuse it or move it to the module that
  owns the operation, update its callers, and remove any duplicate definitions.
  Make its inputs, outputs, and invariants explicit. Preserve the callers'
  units, conventions, and sampling behavior, including random draw order where
  it matters for reproducibility. Raise difficult or error-prone changes to
  the programmer.

- Keep all calculation hyperparameters in `CalcParams`. Hyperparameters are
  settings fixed for the duration of the calculation. Pass the temperature of
  the primary ensemble in kelvin as a separate argument to calculation entry
  points, as in the correlation drivers. Keep reweighting target temperatures
  and weights in the settings of the operation that uses them. Reuse existing
  fields and extend `CalcParams` for additional hyperparameters. Pass
  `const CalcParams *` to functions that read these settings. Keep evolving
  state, temporary buffers, and correlation functions in the calculation or
  result structures that own them.

- Use the repository's custom `mtwist` generator for stochastic calculations.
  Resolve the final seed, including any MPI synchronization, during setup.
  Initialize each process's calculation stream once with that seed before
  dispatch. Calculation entry points consume the initialized stream. If a
  calculation requires another generator, explain the need to the user before
  introducing it, and initialize it during setup.
- Draw temporary random variates inside the sampling function that consumes
  them. Pass physical parameters and results across function boundaries.
  Expose draws to the caller when it owns a joint, stratified, or paired
  sample. Preserve established draw order when moving sampling code.

- Keep model-specific PES and dipole callbacks in `PES-IDS/`.

- Match the Makefile target's C standard and keep file-local helpers `static`.
  Preserve callback signatures, phase-space layout, units, and ownership unless
  the task calls for a change. Check CVODE status before accumulating samples.

- Format new and edited C and C++ code with `.clang-format`. Use four spaces
  per indentation level and K&R braces for functions and control blocks.
  Write short guards as one-line `if` statements without braces. Use braces
  around multi-statement bodies and loop bodies. Aim for 100 columns and wrap
  at logical boundaries. Limit reformatting to the edited code.

- Document every nontrivial function with a Doxygen `/** ... */` block
  immediately before its declaration or definition. Use `@brief` to describe
  the operation and explain why the function exists and which calculation mode
  or modes use it. Use `@param` and `@return` where they clarify the contract.
  State the units and assumptions that callers need.

### MoleculeSystem and RHS

- Size the active state with `molecule_system_qp_size()` and pack it through
  `get_qp_from_ms()` and `put_qp_into_ms()`. Keep orbit blocks first and monomer
  blocks second. `Q_SIZE` and `QP_SIZE` are native pair dimensions.
- Treat `MoleculeSystem` as the owner of monomer and orbit storage. Reacquire
  borrowed pointers after membership changes. Destroy dependent integrators
  before calling `free_ms()`.
- Keep one shared `rhs` for pairs and systems with multiple active atoms.
- For changes to state packing, `rhs`, or atom entry and exit, replay
  `linear-atoms-static` for fixed phase points. When trajectory runs are in
  scope, replay `linear-atoms` and `linear-atoms-driver` as well. Cover the
  free-rotor and native-pair limits, multi-atom Hamiltonian derivatives, and the
  `m2` departure that promotes a survivor. Justify any tolerance or baseline
  changes with an independent check.

### Potential and dipole callbacks

- Pass laboratory-frame pair coordinates in the order `Phi, Theta, R`, then
  the internal angles of the reference monomer and its partner. Use bohr for
  `R` and radians for angles. Use `extract_q_and_write_into_ms()` for the
  native pair and `extract_orbit_pair_q()` for an active orbit. Treat `q` as
  read-only and borrow callback buffers only for the duration of the call.
- Libraries selected by `SO_POTENTIAL` export `double pes_lab(double *q)`
  and `void dpes_lab(double *q, double *out)`. Return energy in Hartree and
  fill one gradient entry `dV/dq_i` per input coordinate in the same order.
  Use Hartree per bohr for distance and Hartree per radian for angles.
  The RHS applies the force sign. `void pes_init(void)` is optional.
- Dipole libraries export `void dipole_lab(double *q, double out[3])` and
  fill the Cartesian laboratory components `(x, y, z)` in atomic dipole units
  (`e a0`). The driver calls optional `void dipole_init(bool log)` and
  `void dipole_free(void)` once per distinct library per participating rank,
  with `log` true on rank zero. Use C linkage for C++ library exports.

## Builds and experiments

- Run spectral post-processing through HAWAIIHYBRID's `driver.exe` with a `.conf`
  file containing an `&PROCESSING` block. Implement the transforms, line measurements,
  and uncertainty estimators in the driver. Use additional driver configurations if
  the workflow requires separate processing steps.
- Build through `Makefile` with local paths in `Makefile.config`. Run calculations
  through `driver.exe` with a `.conf` file. This also applies to experimental and
  test programs that use HAWAIIHYBRID modules, unless an exception is explicitly
  documented. The function-level controls in `hawaii_test.exe` are an existing
  exception.
- Keep code linked into the driver in `src/`, including shared pair setup and
  kinematics. Keep reusable, portable example inputs in `example_configs/`.
- Keep run-specific and campaign-specific material outside the repository. Use
  the directory selected by `PROJECT_NAME` in an external experiment workspace.
  This includes actual run configurations, launch scripts and SLURM job files,
  local build and environment settings, campaign manifests and checksums, logs,
  checkpoints, and results.
- Build tests with `make hawaii_test.exe`. For NMZ engine changes run
  `./hawaii_test.exe -replay nmz-controls nmz-driver`. Exercise the affected
  driver configuration on a small case. Document NMZ input and output
  changes in `docs/nmz.md`.
- Before a campaign, record the goal, baseline, parameter changes, comparison
  metric, and resource estimate. Pilot the same workflow before scaling up.
  Store data and logs in a run directory with the exact command, source version,
  configs, model libraries, seed, and MPI rank count. Report uncertainties and
  convergence checks for line-shape results.
