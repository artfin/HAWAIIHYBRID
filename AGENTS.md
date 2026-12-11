# HAWAIIHYBRID

Check the Git root, branch, and status before editing. Integrate changes directly
into the HAWAIIHYBRID checkout and preserve work already in progress. Reconcile
patches and snapshots with the current source before applying them.

## Systems and modules

- Use one `.c` file per cohesive system or supporting subsystem. Add a matching
  `.h` when other modules use its interface. Group operations around the
  subsystem's responsibility, state, and invariants. A physical model,
  numerical abstraction, or file format can define a module boundary.
- `src/hawaii.c` and `src/hawaii.h` form the package core. Keep shared molecular
  representations and dynamics here, along with the public entry points of
  calculation modes. Each entry point prepares the initial state and
  coordinates its subsystems in calculation order.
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
  settings fixed for the duration of the calculation. Reuse existing fields
  and extend `CalcParams` for additional hyperparameters. Pass
  `const CalcParams *` to functions that read these settings. Keep evolving
  state, temporary buffers, and correlation functions in the calculation or
  result structures that own them.

- Use the repository's custom `mtwist` generator for stochastic calculations.
  Resolve the final seed, including any MPI synchronization, during setup.
  Initialize each process's calculation stream once with that seed before
  dispatch. Calculation entry points consume the initialized stream. If a
  calculation requires another generator, explain the need to the user before
  introducing it, and initialize it during setup.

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

- Build through `Makefile` with local paths in `Makefile.config`. Run calculations
  through `driver.exe` with a `.conf` file. This also applies to experimental and
  test programs that use HAWAIIHYBRID modules, unless an exception is explicitly
  documented. The function-level controls in `hawaii_test.exe` and the offline
  `campaign_stats.c` and `pressure_coefficients.c` tools are existing exceptions.
- Keep code linked into the driver in `src/`, including shared pair setup and
  kinematics. Keep independent post-processing and batch launchers in
  `analysis/nmz/`. Keep example inputs in `example_configs/` and SLURM launchers
  in `cluster/nmz/`.
- Build tests with `make hawaii_test.exe`. For NMZ engine changes run
  `./hawaii_test.exe -replay nmz-controls nmz-driver`. Exercise the affected
  driver configuration on a small case. Document NMZ input and output
  changes in `docs/nmz.md`.
- Before a campaign, record the goal, baseline, parameter changes, comparison
  metric, and resource estimate. Pilot the same workflow before scaling up.
  Store data and logs in a run directory with the exact command, source version,
  configs, model libraries, seed, and MPI rank count. Report uncertainties and
  convergence checks for line-shape results.
