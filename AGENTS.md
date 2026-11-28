# AGENTS.md

Rules for AI coding agents in this repository.

## Setup and commands

rustup with the `rustfmt` and `clippy` components is the only prerequisite.
`Cargo.lock` is committed; CI builds with `--locked`. The minimum supported Rust
version is `rust-version` in `Cargo.toml` (1.88), which CI tests.

```bash
cargo fmt                                                # format (rustfmt defaults)
cargo clippy --all-targets --all-features -- -D warnings # lint, pedantic
cargo test --all-features                                # tests and doc examples
cargo test --no-default-features                         # the core without chemistry
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
cargo package --locked                                   # the crate as published
```

- **Pass test filters after `cargo test`:** `cargo test --test io gzip`.
- **Features:** `cosmolkit` (default) holds `chem` and `molecule`; `cli` holds the
  binaries. Code that needs chemistry is behind `#[cfg(feature = "cosmolkit")]`,
  and the core must build and test without it.
- **Dependabot ignores `rust-version`.** An update that needs a newer Rust fails the
  MSRV test job; hold that dependency back or raise `rust-version` on purpose.
- **Reference fixtures** in `tests/data/reference` come from the Python package:
  `uv run --project ../usr python tools/make_reference.py`. Regenerate them only on
  purpose, and say why in the commit.

## Commits and releases

- **Conventional Commits:** `type(scope): lower-case imperative subject`.
- **The version lives in `Cargo.toml`.** Pushing a tag `v<version>` that matches it
  runs `publish.yml`, which publishes to crates.io by trusted publishing, then
  creates the GitHub release with generated notes.
- **Release notes group pull requests by label**, as `.github/release.yml` lists:
  label a `feat:` pull request `enhancement`, a `fix:` one `bug` and a `docs:` one
  `documentation`.
- **Never push, tag or publish unless asked.**
- **Changes reach `main` by pull request.** A ruleset requires the five CI checks
  to pass; repository admins may bypass it, and agents running with the
  maintainer's login must not. Push a branch and open a pull request instead.
- **A measurement goes in the commit message**, never in a doc comment or a
  comment, where nothing keeps it true.

## The science

- **Do not change what USR computes.** It implements Ballester and Richards
  (2007), doi:10.1002/jcc.20681: the mean, the population standard deviation and
  the cube root of the biased skewness of the distances to `ctd`, `cst`, `fct` and
  `ftf`, in that order. Ties between reference atoms go to the lower index.
- **Do not change the moments to match the paper's text.** Its Figure 3 matches
  the variance and the raw third central moment; the method's author confirmed
  that the population standard deviation and the cube root of the standardised
  skewness are intended. The README says so.
- **USRCAT is additive.** It implements Schreyer and Blundell (2012),
  doi:10.1186/1758-2946-4-27: 60 moments, five blocks of 12. Block 0 is the USR
  moments of all atoms, computed by the same code as `calc_usr_moments`. Blocks 1
  to 4 are the hydrophobic, aromatic, acceptor and donor atoms of
  `chem::USRCAT_SMARTS`, RDKit's SMARTS verbatim. Each block takes the distances
  of its atoms to the four reference points of all atoms. Do not change the
  SMARTS, their order or this layout.
- **A USRCAT block without atoms is 12 zeros.** A block without spread (one
  atom, or a variance at or below `(EPSILON * mean)^2`) has its mean distances, a
  standard deviation of 0 and a skewness of 0. Block 0 keeps USR's NaN.
- **Atom types ignore explicit hydrogens.** The SMARTS match the heavy-atom
  graph; with `explicit_h` the indices map back to the molecule with its Hs,
  through the atom property `usr_atom_index`, whose coordinates count.
- **The USRCAT score is Eq. 1 of the paper:**
  `1 / (1 + sum_k w_k * mean_k |M_i - M_j|)`, weights not normalised, 1 per block
  by default. The zero check on weights must not sum them.
- **SD files are read with `SdfCoordinateMode::Preserve`**, and a 2D layout is
  lifted to a z = 0 conformer afterwards. `Require3D` makes cosmolkit perceive a
  flat sulfonyl sulfur as sp3d2, which changes its USRCAT type.
- **Moments match the Python package to within floating-point tolerance.** Tests
  compare with `common::assert_close`, never bit for bit. The cube root of a
  skewness that is 0 in exact arithmetic, as for two atoms, is near 5e-6, so a
  cross-implementation comparison needs an absolute tolerance (1e-5).

## Code style

- rustfmt defaults (100 columns); clippy `pedantic` with targeted allows in
  `Cargo.toml` and `#[expect(..., reason = "...")]` where a lint is wrong.
- **Name functions, private helpers too, as verb phrases** that cannot be mistaken
  for a variable: `calc_distance`, `find_reference_points`, `read_molecules`. Rust
  conventions keep their names: `new`, `len`, `is_empty`, `iter`, `rows`, `as_*`,
  `into_*`.
- **Idiomatic Rust over a literal translation**, and only earned complexity: no
  `ndarray`, no generic floats, no parallelism until a benchmark asks for it.
- **Types instead of run-time checks** where they can: slices of `[f64; 3]`,
  `usize` indices, `NonZeroUsize`, enums for exclusive choices.
- **Validated newtypes** with private fields and checked constructors
  (`AtomSubsets`, `MomentTable`, `Weights`, `AtomTypes`).
- **One error enum**, `error::Error` with `thiserror`, `#[non_exhaustive]`;
  variants carry the offending values; messages are the Python package's words.
- **Validate before work.** A function that returns an iterator checks its
  arguments when called: `Result<impl Iterator>`. An iterator that can fail part-way
  yields `Result` items (`read_molecules`); never turn such an error into a warning
  and a short result.
- `unsafe` is forbidden. Every public item has a doc comment (`missing_docs`).

## Doc comments and comments

- Every public module, type and function has a doc comment in concise technical
  English, one idea to a sentence, with `# Errors` and `# Examples` sections where
  they apply. A module's doc says what it does, how data passes through it, and,
  under `# Design`, its notable decisions in Rust terms.
- **An example runs.** Doc examples are tests; seed anything random.
- **A `//` comment is one or two lines** on a non-obvious block or the
  constraint a line satisfies.

## Logging

The library logs through the `log` facade and installs no logger.

- **Only `src/cli.rs` installs a logger** (`env_logger` on stderr: the library
  from `WARN`, from `DEBUG` with `-v`).
- **The component that learns a fact logs it**, as `read_molecules` logs a
  skipped record.

## Command line

- Results go to stdout, or to `--out`. Errors, warnings and logs go to stderr.
- Exit codes: 0 for success and for a closed pipe, 2 for a caller's mistake (one
  line `error: ...`), 101 for a panic (Rust's code; the Python package uses 1).
- Two binaries share `src/cli.rs`: `usr` (12 moments) and `usrcat` (60 moments),
  each with `generate` and `search`. Each search refuses the other's database with
  exit 2 and names the other command.
- A command parses options, calls the library and writes the result; logic
  belongs in the library.

## Tests

- `tests/*.rs` mirror the Python test files and use only the public API; unit tests
  sit in `#[cfg(test)] mod tests` only where a private item must be reached.
  `tests/common/mod.rs` holds shared helpers, as `conftest.py` did.
- **Name a test as a sentence that states the outcome:**
  `an_unreadable_record_is_skipped_with_a_warning`.
- **An exact value needs ground truth**, derived by hand or by a separate plain
  computation, and the doc comment says which.
- **Name the defect a regression test exists for** with a doc comment starting
  `Measured:`.
- **Assert the whole message of an error** with `to_string()`.
- `tests/reference.rs` compares with the Python package's fixtures; `tests/cli.rs`
  runs the binaries with `assert_cmd`.
- `tests/data/chembl26-oral-approved.sdf` is 2D. Use `drugs-3d.sdf` where shape
  matters.

## Project structure

```
src/lib.rs        # Crate docs, module list, re-exports
src/moments.rs    # USR and USRCAT moments of coordinates, AtomSubsets, MomentTable
src/similarity.rs # Weights, calc_usr_sim, calc_usrcat_sim
src/search.rs     # screen, Hit, ScreenOptions
src/io.rs         # Moments and hits as CSV
src/chem.rs       # [cosmolkit] USRCAT SMARTS and atom typing
src/molecule.rs   # [cosmolkit] Moments of molecules, tables, read_molecules
src/cli.rs        # [cli] The usr and usrcat commands
src/bin/          # The two binaries
tests/            # Integration tests, mirroring the Python tests; data in tests/data
tools/            # make_reference.py, which writes the Python fixtures
.github/          # CI, publishing, Dependabot and release notes
```
