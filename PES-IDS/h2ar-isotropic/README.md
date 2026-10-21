# H2-Ar isotropic driver libraries

These HAWAII adapters implement the Le Roy isotropic potential and the Meyer
dipole components 01, 21, 23 and 45 used by the Barbera campaigns. They are
maintained here together with the driver. The radial definitions match Barbera's
independent PIMC model, including the component-21 continuation above 20 bohr.
`source_imports.json` preserves the original import paths and hashes. The build
uses the shared Le Roy implementation in `PES-IDS/ai_pes_h2ar_leroy.c` and its
header, with constants from `src/constants.h`. Only the Meyer implementation and
its required `ai_ids.hpp` base-class interface remain under this model's `vendor/`;
production libraries do not depend on files under `tests/`.

Build the equilibrium-correlation libraries with:

```sh
make h2ar-isotropic-correlation
```

Libraries are written to `build/h2ar-isotropic/`. The repository Makefile includes
the build rules beside this model and tracks source and header dependencies.
The targets are:

| Build libraries | Contents |
| --- | --- |
| `h2ar-isotropic-correlation` | Correlation adapters |
| `h2ar-isotropic-prmu` | Cartesian dipoles and translational envelopes |
| `h2ar-isotropic` | Both sets |

External campaigns may copy these outputs beside their input files. Tests run
only through the repository harness, using GSL and Eigen:

```sh
make hawaii_test.exe
./hawaii_test.exe -replay h2ar-correlation h2ar-cartesian h2ar-envelope h2ar-components h2ar-envelope-abi
```

The correlation checks retain independent radial and angular controls for both
isotopes and all sectors; their temporary output directory is printed by the
harness. To include driver MPI regressions and all other tests, use
`./hawaii_test.exe -replay`.

The translational-envelope ABI is
`int envelope_lab(const double *q, size_t channels, double *out)`.
It receives coordinates `(Phi, Theta, R, ...)` and returns zero after writing
the complete real tensor. The component libraries require these channel counts:

| Library | Component | Channels |
| --- | --- | --- |
| `envelope_01.so` | 01 | 3 |
| `envelope_21.so` | 21 | 3 |
| `envelope_23.so` | 23 | 7 |
| `envelope_45.so` | 45 | 11 |

For example, the generic driver selects the 23 envelope through its input:

```ini
CALCULATION_TYPE = PR_MU
TRANSLATIONAL_ENVELOPE = true
SO_POTENTIAL = "envelope_pes.so"
IDENTICAL_MONOMERS = false
ENVELOPE_CHANNELS = 7
SO_ENVELOPE = "envelope_23.so"
ENVELOPE_WINDOW = KAISER
ENVELOPE_DIAGNOSTICS = true
```

Use two `ATOM` monomer blocks with `envelope_pes.so`, which writes exactly
three potential derivatives. The effective reduced mass remains that of the
chosen isotope and Ar; `IDENTICAL_MONOMERS = false` avoids treating the two
placeholder atoms as identical particles. The original `hawaii_pes.so` writes
five derivatives and belongs to the molecular Cartesian inputs. The ABI check
also verifies the new PES's derivative buffer boundaries and agreement with
the original isotropic surface.

An incorrect channel count returns a nonzero status without writing to `out`.
`./hawaii_test.exe -replay h2ar-envelope-abi` tests the dynamically loaded ABI for all four components against the
tensor definitions, including channel-count rejection and buffer boundaries.
The tensor tests independently verify its normalization against the Cartesian
Meyer dipole and the spherical-harmonic addition theorem. All component selection
and angular definitions remain in the model libraries; the engine processes the
number of channels specified in the input.

The correlation ABI is ATOM/ATOM with coordinates `(Phi, Theta, R)` and three
output channels. For ranks 3 and 5 these channels form an unbiased isotropic
ensemble estimator, rather than a complete tensor contraction per trajectory.
They must not be substituted for a full molecular dipole in an anisotropic
quantum-rotor calculation. That extension needs its own estimator.
