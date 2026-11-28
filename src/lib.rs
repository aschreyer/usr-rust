//! USR: Ultrafast Shape Recognition moments and similarity search.
//!
//! A Rust implementation of USR (Ballester and Richards, 2007) and of USRCAT, USR with
//! CREDO atom types (Schreyer and Blundell, 2012), ported from the Python package
//! [`rd-usr`](https://github.com/aschreyer/usr). USR describes the shape of a 3D
//! conformer with 12 numbers and compares two shapes without aligning them; USRCAT adds
//! 48 numbers for where the conformer's hydrophobic, aromatic, hydrogen-bond acceptor
//! and donor atoms lie. The chemistry, reading SD files and typing atoms with SMARTS,
//! comes from [cosmolkit](https://crates.io/crates/cosmolkit), a pure-Rust toolkit.
//!
//! # Modules
//!
//! From the bottom up:
//!
//! | Module | Holds | Feature |
//! |---|---|---|
//! | [`moments`] | [`calc_usr_moments`](moments::calc_usr_moments) and [`calc_usrcat_moments`](moments::calc_usrcat_moments) of one conformer's coordinates, [`AtomSubsets`](moments::AtomSubsets), [`MomentTable`](moments::MomentTable) | |
//! | [`similarity`] | [`calc_usr_sim`](similarity::calc_usr_sim), the weighted [`calc_usrcat_sim`](similarity::calc_usrcat_sim), [`Weights`](similarity::Weights) | |
//! | [`search`] | [`screen`](search::screen), which yields [`Hit`](search::Hit)s best first | |
//! | [`io`] | moments and hits as CSV | |
//! | `chem` | the USRCAT SMARTS and atom typing | `cosmolkit` |
//! | `molecule` | moments of molecules, tables of many, [`read_molecules`](https://docs.rs/usr/latest/usr/molecule/fn.read_molecules.html) for SD files | `cosmolkit` |
//! | [`error`] | the crate's one [`Error`] | |
//!
//! # Features
//!
//! - `cosmolkit` (default): the `chem` and `molecule` modules, and a re-export of the
//!   [`cosmolkit`](https://docs.rs/cosmolkit) crate this one is built against, so that
//!   callers name the same `Molecule` type. Without it, the crate needs no chemistry
//!   and works on coordinates you bring: `default-features = false`.
//! - `cli`: the `usr` and `usrcat` command lines: `cargo install usr --features cli`.
//!
//! # Examples
//!
//! Score two conformers given as coordinates, without chemistry:
//!
//! ```
//! use usr::moments::calc_usr_moments;
//! use usr::similarity::calc_usr_sim;
//!
//! let line = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [3.0, 0.0, 0.0]];
//! let bent = [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.25, 1.3, 0.0]];
//! let score = calc_usr_sim(&calc_usr_moments(&line)?, &calc_usr_moments(&bent)?)?;
//! assert!(0.0 < score && score < 1.0);
//! # Ok::<(), usr::Error>(())
//! ```
//!
//! Screen an SD file with USRCAT, weighting the atom types:
//!
//! ```no_run
//! # #[cfg(feature = "cosmolkit")]
//! # fn main() -> usr::Result<()> {
//! use std::num::NonZeroUsize;
//!
//! use usr::chem::get_usrcat_atom_types;
//! use usr::molecule::{MomentOptions, get_usrcat_moment_table, read_molecules};
//! use usr::search::{ScreenOptions, screen};
//! use usr::similarity::Weights;
//!
//! let options = MomentOptions::default();
//! let types = get_usrcat_atom_types();
//! let database = get_usrcat_moment_table(read_molecules("library.sdf", true)?, &options, types)?;
//! let query = get_usrcat_moment_table(read_molecules("query.sdf", true)?, &options, types)?;
//!
//! // One weight per block: all atoms, hydrophobic, aromatic, acceptor, donor.
//! let weights = Weights::new(vec![1.0, 0.25, 0.25, 1.0, 1.0], database.width())?;
//! let options = ScreenOptions { top: NonZeroUsize::new(3), weights: Some(weights) };
//! for hit in screen(&query, &database, options)? {
//!     println!("{} {} {:.3}", hit.query, hit.title, hit.score);
//! }
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "cosmolkit"))]
//! # fn main() {}
//! ```
//!
//! # Logging
//!
//! The library logs through the [`log`] facade: a skipped SD record or molecule is a
//! warning, progress is `info` and `debug`. Nothing is printed until the application
//! installs a logger, such as `env_logger`, as the command lines do.
//!
//! # Design, in Rust terms
//!
//! Each module's documentation explains its own choices; the main ones are:
//!
//! - **Types instead of run-time checks.** A conformer is `&[[f64; 3]]`, so a
//!   coordinate array of the wrong shape does not compile; atom indices are `usize`,
//!   so they cannot be negative or boolean; `top` is a
//!   [`NonZeroUsize`](std::num::NonZeroUsize); the choice between custom SMARTS and
//!   custom subsets is an `enum`. Each removes a guard, and its test, that the Python
//!   package needs.
//! - **Validated newtypes** ("parse, don't validate"):
//!   [`AtomSubsets`](moments::AtomSubsets), [`MomentTable`](moments::MomentTable),
//!   [`Weights`](similarity::Weights) and `AtomTypes` have private fields and checked
//!   constructors, so a value that exists is valid and the loops that use it check
//!   nothing.
//! - **One error `enum`** with [`thiserror`], `#[non_exhaustive]` so that variants can
//!   be added without a breaking change, returned as [`Result`] and passed on with `?`.
//!   The messages are the Python package's.
//! - **Iterators that check first.** [`screen`](search::screen) and `read_molecules`
//!   return `Result<impl Iterator>`: arguments are checked when called, and the work
//!   happens lazily as the caller advances the iterator. Hits borrow their titles from
//!   the tables (`Hit<'a>`), so nothing is copied, and the borrow checker ensures the
//!   tables outlive the hits.
//! - **Options structs with `Default`** in place of keyword arguments:
//!   `ScreenOptions { top: NonZeroUsize::new(5), ..Default::default() }`.
//! - **No `ndarray`, no generic floats.** The work is a few loops over tens of atoms
//!   in `f64`, as the Python package computes it; a table stores its moments in one
//!   flat row-major `Vec<f64>`.
//! - **Single-threaded**, as the Python package. Parallel table building or screening
//!   with `rayon` is left until a benchmark shows it pays.
//! - **Numbers agree with the Python package to within floating-point tolerance**,
//!   not bit for bit: `tests/reference.rs` compares moments and rankings with fixtures
//!   the Python package wrote, within a relative 1e-9 and an absolute 1e-5.
#![cfg_attr(docsrs, feature(doc_cfg))]

#[cfg(feature = "cosmolkit")]
#[cfg_attr(docsrs, doc(cfg(feature = "cosmolkit")))]
pub mod chem;
#[cfg(feature = "cli")]
#[doc(hidden)]
pub mod cli;
pub mod error;
pub mod io;
#[cfg(feature = "cosmolkit")]
#[cfg_attr(docsrs, doc(cfg(feature = "cosmolkit")))]
pub mod molecule;
pub mod moments;
pub mod search;
pub mod similarity;

#[cfg(feature = "cosmolkit")]
#[cfg_attr(docsrs, doc(cfg(feature = "cosmolkit")))]
pub use cosmolkit;
pub use error::{Error, Result};
