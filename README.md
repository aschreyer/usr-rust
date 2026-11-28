# usr: Ultrafast Shape Recognition in Rust

[![CI](https://github.com/aschreyer/usr-rust/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/aschreyer/usr-rust/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/usr)](https://crates.io/crates/usr)
[![docs.rs](https://img.shields.io/docsrs/usr)](https://docs.rs/usr)
![MSRV 1.88](https://img.shields.io/badge/MSRV-1.88-orange)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue)](LICENSE)

**usr** is a Rust implementation of _Ultrafast Shape Recognition_ (Ballester and
Richards, 2007) and of **USRCAT**, USR with CREDO atom types (Schreyer and
Blundell, 2012), on top of [cosmolkit](https://crates.io/crates/cosmolkit), a
pure-Rust cheminformatics toolkit. USR describes the shape of a 3D conformer with
12 numbers and compares two shapes without aligning them, which keeps a screen of
a large database cheap. USRCAT adds 48 numbers for where the conformer's
hydrophobic, aromatic, hydrogen-bond acceptor and donor atoms lie. It is a port of
the Python package [rd-usr](https://github.com/aschreyer/usr), and agrees with it
to within floating-point tolerance.

- **Describe shapes.** Calculate the 12 USR moments or the 60 USRCAT moments of
  every conformer in an SD file, of any cosmolkit molecule, or of plain
  coordinates.
- **Search by shape and pharmacophore.** Score a moments database against query
  molecules, weigh the USRCAT atom types as you choose, and keep the best hits per
  query conformer.
- **Use it from Rust or the shell.** The `usr` and `usrcat` commands write plain
  CSV, the same format as the Python package's, so their output works with any
  tool that reads tables.

## How USR works

USR describes a conformer of $N$ atoms at positions
$\mathbf x_1, \dots, \mathbf x_N$ by its distances to four reference points:

- $\mathbf c_{\mathrm{ctd}} = \frac{1}{N} \sum_{k=1}^{N} \mathbf x_k$, the
  centroid;
- $\mathbf c_{\mathrm{cst}}$, the atom closest to $\mathbf c_{\mathrm{ctd}}$:
  $\mathbf x_j$ with $j = \arg\min_k \lVert \mathbf x_k - \mathbf c_{\mathrm{ctd}} \rVert$;
- $\mathbf c_{\mathrm{fct}}$, the atom farthest from $\mathbf c_{\mathrm{ctd}}$:
  $\mathbf x_j$ with $j = \arg\max_k \lVert \mathbf x_k - \mathbf c_{\mathrm{ctd}} \rVert$;
- $\mathbf c_{\mathrm{ftf}}$, the atom farthest from $\mathbf c_{\mathrm{fct}}$:
  $\mathbf x_j$ with $j = \arg\max_k \lVert \mathbf x_k - \mathbf c_{\mathrm{fct}} \rVert$.

Where atoms tie, the one with the lowest index $k$ is taken. For each reference
point $r$, the distances $d_k^r = \lVert \mathbf x_k - \mathbf c_r \rVert$ form a
distribution, summarised by its mean, its population standard deviation and the
cube root of its standardised skewness:

$$
\mu_1^r = \frac{1}{N} \sum_{k=1}^{N} d_k^r, \qquad
\mu_2^r = \sqrt{\frac{1}{N} \sum_{k=1}^{N} \left(d_k^r - \mu_1^r\right)^2}, \qquad
\mu_3^r = \sqrt[3]{\frac{1}{N} \sum_{k=1}^{N}
  \left(\frac{d_k^r - \mu_1^r}{\mu_2^r}\right)^3}
$$

The cube root is real, so $\mu_3^r$ keeps the sign of the skewness. Where
$\mu_2^r = 0$, as for a single atom, the skewness is undefined and $\mu_3^r$ is
NaN. The four distributions give the 12 moments `M1` to `M12`:

$$
M = \left(\mu_1^{\mathrm{ctd}}, \mu_2^{\mathrm{ctd}}, \mu_3^{\mathrm{ctd}},
  \mu_1^{\mathrm{cst}}, \dots, \mu_3^{\mathrm{ftf}}\right)
$$

The similarity of a query conformer $q$ and a database conformer $i$ is

$$
S_{qi} = \frac{1}{1 + \frac{1}{12} \sum_{l=1}^{12} \left| M_l^q - M_l^i \right|}
  \in (0, 1],
$$

1 for identical moments, falling towards 0 as they differ. USR ignores atom
types and needs 3D coordinates; a 2D drawing gives the moments of a flat shape.

> [!NOTE]
> The 2007 paper's text calls $\mu_2$ the variance and $\mu_3$ the skewness, and
> the values in its Figure 3 match the variance and the raw third central
> moment. The method's author has confirmed that the intended descriptors are
> the population standard deviation and the cube root of the standardised
> skewness, as above. This crate computes those.

## How USRCAT works

USRCAT keeps the four reference points of all atoms, and describes four subsets
of the atoms by their distances to them: the hydrophobic, aromatic, hydrogen-bond
acceptor and hydrogen-bond donor atoms, in that order, as the SMARTS in
`usr::chem::USRCAT_SMARTS` type them. These are RDKit's USRCAT definitions. Each
subset gives 12 moments, as above, so a conformer has 60: `M1` to `M12` are the
USR moments of all atoms, `M13` to `M24` the hydrophobic atoms, `M25` to `M36` the
aromatic, `M37` to `M48` the acceptor and `M49` to `M60` the donor atoms.

A subset without atoms has 12 moments of 0. A subset whose distances do not
spread, as a single atom's, has its mean distances, a standard deviation of 0 and
a skewness of 0. The atom types are matched on the molecule without its explicit
hydrogen atoms, also when their coordinates count.

The similarity weighs the mean absolute difference of each block $b$ of 12
moments:

$$
S_{qi} = \frac{1}{1 + \sum_{b=1}^{5} w_b \, \frac{1}{12}
  \sum_{l=1}^{12} \left| M_{b,l}^q - M_{b,l}^i \right|} \in (0, 1],
$$

with $w_b \ge 0$, not all zero, and $w_b = 1$ by default. The weights are not
normalised: weighing only the first block gives the USR score.

## Install

The library, with the chemistry of the default `cosmolkit` feature:

```bash
cargo add usr
```

The `usr` and `usrcat` command lines, from crates.io or from a clone:

```bash
cargo install usr --features cli
cargo install --path . --features cli
```

| Feature | Default | Gives |
|---|---|---|
| `cosmolkit` | yes | the `chem` and `molecule` modules: SD files, SMARTS atom typing, moments of molecules; re-exports `usr::cosmolkit` |
| `cli` | no | the `usr` and `usrcat` binaries (clap, env_logger) |

With `default-features = false` the crate has no chemistry and works on
coordinates you bring: moments, scores, screening and CSV.

The minimum supported Rust version is 1.88.

## Usage

### From the shell

Calculate the moments of every conformer in an SD file (plain or gzipped), then
screen that database with query molecules:

```bash
usr generate tests/data/drugs-3d.sdf -o drugs.csv
usr search tests/data/drugs-3d.sdf drugs.csv --top 2
```

```csv
Query,QueryConformer,Title,Conformer,Score
aspirin,0,aspirin,0,1.0
aspirin,0,caffeine,0,0.925632279199018
caffeine,0,caffeine,0,1.0
caffeine,0,aspirin,0,0.925632279199018
...
```

`usr generate` writes one row per conformer: `Title`, `Conformer` and the moments
`M1` to `M12`. `usr search` takes an SD file or a moments CSV as the query and
writes one row per hit, best first for each query conformer.

- Results go to stdout unless `-o/--out` names a file. Warnings, such as a skipped
  SD record that cosmolkit cannot read, go to stderr; `-v` adds progress.
- Hydrogen atoms are removed before the moments are calculated. Pass
  `--explicit-h` to count them, to both commands alike.
- A wrong input exits with code 2 and a one-line message. An internal fault, a
  panic, exits with Rust's code 101 (the Python package exits 1). A reader that
  closes the pipe early, as `usr search ... | head` does, is not a failure: exit
  code 0.

Run `usr --help`, `usrcat --help` or `<command> <subcommand> --help`, such as
`usrcat search --help`, for every option.

`usrcat` takes the same commands and options, and writes the 60 USRCAT moments.
`usrcat search` also takes `-w/--weights`, one weight per block of 12 moments,
all atoms first, then hydrophobic, aromatic, acceptor and donor atoms:

```bash
usrcat generate tests/data/drugs-3d.sdf -o drugs-usrcat.csv
usrcat search tests/data/drugs-3d.sdf drugs-usrcat.csv --top 2 --weights 1,0.25,0.25,1,1
```

```csv
Query,QueryConformer,Title,Conformer,Score
aspirin,0,aspirin,0,1.0
aspirin,0,paracetamol,0,0.30767735402205054
...
```

A USR database holds 12 moments and a USRCAT database 60. Each `search` refuses
the other's database, with exit code 2 and the name of the command to use. The
CSV files are interchangeable with the Python package's.

### From Rust

[`examples/screen.rs`](examples/screen.rs) screens the six drugs with a naproxen
conformer that cosmolkit embeds (`cargo run --example screen`):

```rust
use std::num::NonZeroUsize;

use usr::chem::{compile_smarts, get_pharmacophore_subsets, get_usrcat_atom_types};
use usr::cosmolkit::{EmbedParams, Molecule};
use usr::molecule::{
    MomentOptions, Typing, get_usr_moment_table, get_usrcat_moment_table, get_usrcat_moments,
    read_molecules,
};
use usr::search::{ScreenOptions, screen};
use usr::similarity::{Weights, calc_usrcat_sim};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let sdf = "tests/data/drugs-3d.sdf";
    let options = MomentOptions::default();

    // One seeded conformer of naproxen, embedded with ETKDGv3 (cosmolkit's
    // `conformer` feature), and named.
    let mut params = EmbedParams::etkdg_v3();
    params.random_seed = 42;
    let naproxen = Molecule::from_smiles("COc1ccc2cc(ccc2c1)[C@H](C)C(=O)O")?
        .with_hydrogens()?
        .with_3d_conformers_with_params(1, &params)?
        .to_builder()
        .with_name("naproxen".to_owned())
        .build()?;

    // USR: shape alone.
    let database = get_usr_moment_table(read_molecules(sdf, true)?, &options)?;
    let query = get_usr_moment_table([&naproxen], &options)?;
    let top = ScreenOptions {
        top: NonZeroUsize::new(3),
        ..Default::default()
    };
    for hit in screen(&query, &database, top)? {
        println!("{:<12} {:.3}", hit.title, hit.score);
    }

    // USRCAT: one weight per block, all atoms, hydrophobic, aromatic, acceptor, donor.
    let types = get_usrcat_atom_types();
    let database = get_usrcat_moment_table(read_molecules(sdf, true)?, &options, types)?;
    let query = get_usrcat_moment_table([&naproxen], &options, types)?;
    let weights = Weights::new(vec![1.0, 0.25, 0.25, 1.0, 1.0], database.width())?;
    let options = ScreenOptions {
        top: NonZeroUsize::new(3),
        weights: Some(weights.clone()),
    };
    for hit in screen(&query, &database, options)? {
        println!("{:<12} {:.3}", hit.title, hit.score);
    }

    // The same scores, unsorted: one query conformer against every database row.
    let moments = query.rows().next().expect("one conformer").moments;
    let scores = database
        .rows()
        .map(|row| calc_usrcat_sim(moments, row.moments, &weights))
        .collect::<Result<Vec<_>, _>>()?;
    println!("{scores:.3?}");

    // The atoms of each type, indexed as naproxen without its hydrogens numbers them.
    println!("{:?}", get_pharmacophore_subsets(&naproxen, false, types)?);

    // Custom types: one block of 12 moments per SMARTS, after the all-atom block.
    let custom = compile_smarts(&["[#7,#8]", "[a]"])?;
    let moments = get_usrcat_moments(&naproxen, false, Typing::Smarts(&custom))?;
    println!("{} conformer, {} moments", moments.len(), moments[0].len());

    Ok(())
}
```

```text
ibuprofen    0.848
diazepam     0.647
paracetamol  0.611
ibuprofen    0.276
paracetamol  0.212
nicotine     0.200
[0.197, 0.178, 0.276, 0.212, 0.200, 0.198]
[[3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13], [2, 3, 4, 5, 6, 7, 8, 9, 10, 11], [1, 15], [16]]
1 conformer, 36 moments
```

The scores differ slightly from the Python package's README, because cosmolkit's
embedding places naproxen's atoms differently from RDKit's; the moments of the same
SD file agree.

Without chemistry (`default-features = false`), moments come from coordinates you
bring, and atom subsets of your own replace the SMARTS types
([`examples/coordinates.rs`](examples/coordinates.rs),
`cargo run --example coordinates --no-default-features`):

```rust
use usr::moments::{AtomSubsets, calc_usr_moments, calc_usrcat_moments};
use usr::similarity::calc_usr_sim;

fn main() -> Result<(), usr::Error> {
    let line = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
    ];
    let usr = calc_usr_moments(&line)?; // [f64; 12]

    // Atom subsets of your own replace the SMARTS types: one block of 12 each.
    let subsets = AtomSubsets::new(vec![vec![0], vec![2, 3]], line.len())?;
    let usrcat = calc_usrcat_moments(&line, &subsets)?; // 36 moments
    assert_eq!(usrcat[..12], usr);

    println!("{usr:?}");
    println!("self-similarity {}", calc_usr_sim(&usr, &usr)?);
    Ok(())
}
```

`read_molecules` yields `Result<Molecule>`: a file that stops being readable part-way,
such as a truncated gzip file, ends in an error rather than a short table.

| Module | Holds |
|---|---|
| `usr::moments` | `calc_usr_moments` and `calc_usrcat_moments` of one conformer's coordinates, `AtomSubsets`, and `MomentTable`, the moments of many conformers |
| `usr::similarity` | `calc_usr_sim` and the weighted `calc_usrcat_sim` of two sets of moments, and `Weights` |
| `usr::search` | `screen`, which yields `Hit`s best first |
| `usr::io` | `read_moment_table`, `write_moment_table` and `write_hits` for CSV |
| `usr::chem` | `USRCAT_SMARTS`, `compile_smarts` and `get_pharmacophore_subsets` for the USRCAT atom types of a molecule (feature `cosmolkit`) |
| `usr::molecule` | `get_usr_moments` and `get_usrcat_moments` for one molecule, `get_usr_moment_table` and `get_usrcat_moment_table` for many, and `read_molecules` for SD files (feature `cosmolkit`) |

The library logs through the [`log`](https://crates.io/crates/log) facade and is
silent until an application installs a logger, such as `env_logger`.

The [API documentation](https://docs.rs/usr) explains, module by module, the
design decisions in Rust terms: why a conformer is a `&[[f64; 3]]`, why
`MomentTable` and `Weights` are validated newtypes, why `screen` returns
`Result<impl Iterator>`, and so on.

## Relation to the Python package

The crate ports `rd-usr` 1.1.0 and keeps what it computes: the same moments, the
same scores, the same CSV formats and the same command lines. Every Python test has
a Rust counterpart or a stated reason why the Rust types make it unnecessary:
[`tests/PORTING.md`](tests/PORTING.md) maps all 126. `tests/reference.rs` compares this
crate's moments and rankings with fixtures the Python package wrote
(`tools/make_reference.py`): the six 3D drugs, three conformers of aspirin and the
983 ChEMBL records, within a relative 1e-9 and an absolute 1e-5.

## Citation

If you use USR in published work, please cite the original method:

> Ballester, P. J. and Richards, W. G. (2007). Ultrafast shape recognition to
> search compound databases for similar molecular shapes. _J. Comput. Chem._,
> 28: 1711–1723. [doi:10.1002/jcc.20681](https://doi.org/10.1002/jcc.20681)

```bibtex
@article{ballester2007usr,
  author  = {Ballester, Pedro J. and Richards, W. Graham},
  title   = {Ultrafast shape recognition to search compound databases for
             similar molecular shapes},
  journal = {Journal of Computational Chemistry},
  volume  = {28},
  number  = {10},
  pages   = {1711--1723},
  year    = {2007},
  doi     = {10.1002/jcc.20681},
}
```

If you use USRCAT, please also cite:

> Schreyer, A. M. and Blundell, T. (2012). USRCAT: real-time ultrafast shape
> recognition with pharmacophoric constraints. _J. Cheminform._, 4: 27.
> [doi:10.1186/1758-2946-4-27](https://doi.org/10.1186/1758-2946-4-27)

```bibtex
@article{schreyer2012usrcat,
  author  = {Schreyer, Adrian M. and Blundell, Tom},
  title   = {{USRCAT}: real-time ultrafast shape recognition with
             pharmacophoric constraints},
  journal = {Journal of Cheminformatics},
  volume  = {4},
  pages   = {27},
  year    = {2012},
  doi     = {10.1186/1758-2946-4-27},
}
```

## Development

[rustup](https://rustup.rs) with the `rustfmt` and `clippy` components is the
only prerequisite; `Cargo.lock` pins every dependency.

```bash
git clone https://github.com/aschreyer/usr-rust.git
cd usr-rust
```

```bash
cargo fmt                                                # format
cargo clippy --all-targets --all-features -- -D warnings # lint
cargo test --all-features                                # tests and doc examples
cargo test --no-default-features                         # the core without chemistry
cargo doc --no-deps --all-features --open                # API documentation
cargo llvm-cov --all-features                            # coverage, with cargo-llvm-cov
```

To regenerate the reference fixtures, with the Python package's environment:

```bash
uv run --project ../usr python tools/make_reference.py
```

CI runs the same commands on stable and on the minimum supported Rust version.
Pushing a `v*` tag that matches the version in `Cargo.toml` publishes it to
crates.io and creates its GitHub release. [AGENTS.md](AGENTS.md) records the code
and test conventions.

## Licence

MIT. See [LICENSE](LICENSE).
