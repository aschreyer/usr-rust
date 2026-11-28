//! Moments of molecules, and reading molecules from SD files.
//!
//! [`get_usr_moments`] and [`get_usrcat_moments`] compute the moments of every
//! conformer of one cosmolkit [`Molecule`]; [`get_usr_moment_table`] and
//! [`get_usrcat_moment_table`] those of many molecules, as a [`MomentTable`] whose rows
//! name their molecule and conformer. [`read_molecules`] reads an SD file, plain or
//! gzipped. The functions call the `moments` module for the numbers and the `chem`
//! module for the USRCAT atom types.
//!
//! # Design
//!
//! - **Options struct instead of keyword arguments.** [`MomentOptions`] implements
//!   `Default`, so a caller names only what differs:
//!   `MomentOptions { explicit_h: true, ..Default::default() }`. It is not
//!   `#[non_exhaustive]`, which would forbid exactly that syntax outside this crate;
//!   adding a field is then a breaking change, acceptable before 1.0.
//! - **[`Typing`] instead of two optional arguments.** The Python function takes
//!   `subsets=` or `smarts=` and refuses both at once at run time; an `enum` with one
//!   variant per choice makes "both" impossible to write.
//! - **Generic inputs.** The table functions take any `IntoIterator` whose items
//!   implement [`IntoMolecule`]: a `Vec<Molecule>`, an array of references, or the
//!   lazy, fallible iterator of [`read_molecules`], whose error items stop the table.
//!   Each molecule is read once.
//! - **`Result<impl Iterator>` for reading.** [`read_molecules`] checks the path and
//!   opens the file when called, so those errors surface at once; records are read
//!   lazily. A plain file and a gzipped one are different reader types, so both are
//!   boxed as one trait object, `Box<dyn BufRead>`.
//! - **Logging through the [`log`] facade.** A skipped molecule or record is a
//!   `log::warn!`; nothing is printed until the application installs a logger, as the
//!   `usr` and `usrcat` command lines do.

use std::borrow::{Borrow, Cow};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::iter::FusedIterator;
use std::path::{Path, PathBuf};

use cosmolkit::{Molecule, PropertyValue, SdfCoordinateMode, SdfReadParams, SdfRecordStream};

use crate::chem::{
    AtomTypes, get_pharmacophore_subsets, get_usrcat_atom_types, has_hydrogens, remove_hydrogens,
};
use crate::error::{BoxedError, Error, Result};
use crate::moments::{
    AtomSubsets, MomentTable, NUM_MOMENTS, calc_usr_moments, calc_usrcat_moments,
};

/// How the table functions treat hydrogen atoms and name molecules.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct MomentOptions {
    /// Whether the coordinates of explicit hydrogen atoms count. Default `false`,
    /// which removes them first. Atom types ignore explicit hydrogen atoms either way.
    pub explicit_h: bool,
    /// The molecule property, such as an SD data field, that holds the name of a
    /// molecule. Default `None`, the title line of an SD record, which the Python
    /// package calls `_Name`: cosmolkit keeps the title apart from the properties and
    /// reserves keys that start with `_`, so `Some("_Name")` finds nothing.
    pub title_tag: Option<String>,
}

/// An item the table functions take: a [`Molecule`], a reference to one, or a
/// `Result<Molecule>` as [`read_molecules`] yields it.
///
/// A trait rather than a plain `Borrow<Molecule>` bound so that one signature accepts
/// both a `Vec` of molecules and the fallible iterator of an SD file; an error item
/// stops the table with that error.
pub trait IntoMolecule {
    /// The molecule, owned or borrowed.
    type Molecule: Borrow<Molecule>;

    /// Return the molecule, or the error that stands in its place.
    ///
    /// # Errors
    ///
    /// The error of a `Result` item.
    fn into_molecule(self) -> Result<Self::Molecule>;
}

impl IntoMolecule for Molecule {
    type Molecule = Self;

    fn into_molecule(self) -> Result<Self> {
        Ok(self)
    }
}

impl<'a> IntoMolecule for &'a Molecule {
    type Molecule = &'a Molecule;

    fn into_molecule(self) -> Result<Self> {
        Ok(self)
    }
}

impl IntoMolecule for Result<Molecule> {
    type Molecule = Molecule;

    fn into_molecule(self) -> Result<Molecule> {
        self
    }
}

/// How [`get_usrcat_moments`] finds the atoms of each block after the first.
#[derive(Clone, Copy, Debug)]
pub enum Typing<'a> {
    /// The four USRCAT atom types of [`USRCAT_SMARTS`](crate::chem::USRCAT_SMARTS).
    Usrcat,
    /// Atom types of compiled SMARTS of your own, one block each.
    Smarts(&'a AtomTypes),
    /// Atom indices of your own, one subset per block, indexed as
    /// [`get_pharmacophore_subsets`] indexes them.
    Subsets(&'a [Vec<usize>]),
}

/// Return `mol`, or `mol` without its hydrogen atoms unless `explicit_h`.
fn prepare_molecule(mol: &Molecule, explicit_h: bool) -> Result<Cow<'_, Molecule>> {
    if explicit_h || !has_hydrogens(mol) {
        return Ok(Cow::Borrowed(mol));
    }

    Ok(Cow::Owned(remove_hydrogens(mol)?))
}

/// Return the USR moments of every conformer of `mol`, in conformer order.
///
/// With `explicit_h`, the coordinates of explicit hydrogen atoms count; without, they
/// are removed first. A molecule without conformers gives no rows.
///
/// # Errors
///
/// [`Error::ZeroAtoms`] if the molecule has conformers but no atoms, and
/// [`Error::Chemistry`] if cosmolkit cannot remove the hydrogen atoms.
///
/// # Examples
///
/// Three seeded conformers of aspirin (embedding needs cosmolkit's `conformer`
/// feature); a molecule from SMILES alone has no conformers:
///
/// ```
/// use usr::cosmolkit::{EmbedParams, Molecule};
/// use usr::molecule::get_usr_moments;
///
/// let aspirin = Molecule::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
/// assert!(get_usr_moments(&aspirin, false)?.is_empty());
///
/// let mut params = EmbedParams::etkdg_v3();
/// params.random_seed = 42;
/// let embedded = aspirin
///     .with_hydrogens()
///     .and_then(|mol| mol.with_3d_conformers_with_params(3, &params))
///     .unwrap();
/// assert_eq!(get_usr_moments(&embedded, false)?.len(), 3);
/// # Ok::<(), usr::Error>(())
/// ```
pub fn get_usr_moments(mol: &Molecule, explicit_h: bool) -> Result<Vec<[f64; NUM_MOMENTS]>> {
    let target = prepare_molecule(mol, explicit_h)?;

    target
        .conformers_3d()
        .iter()
        .map(|conformer| calc_usr_moments(conformer.coordinates()))
        .collect()
}

/// Return the USRCAT moments of every conformer of `mol`, in conformer order.
///
/// Each row holds `NUM_MOMENTS * (1 + blocks)` moments, 60 for [`Typing::Usrcat`].
/// With `explicit_h`, the coordinates of explicit hydrogen atoms count; atom types
/// ignore them either way. A molecule without conformers gives no rows.
///
/// # Errors
///
/// [`Error::SubsetIndexOutOfRange`] or [`Error::SubsetIndexRepeated`] if
/// [`Typing::Subsets`] are invalid for the atoms of the molecule, even without
/// conformers; [`Error::ZeroAtoms`] if the molecule has conformers but no atoms; and
/// [`Error::Chemistry`] if cosmolkit fails.
///
/// # Examples
///
/// ```
/// use usr::chem::compile_smarts;
/// use usr::cosmolkit::{EmbedParams, Molecule};
/// use usr::molecule::{Typing, get_usrcat_moments};
///
/// let mut params = EmbedParams::etkdg_v3();
/// params.random_seed = 42;
/// let aspirin = Molecule::from_smiles("CC(=O)Oc1ccccc1C(=O)O")
///     .unwrap()
///     .with_hydrogens()
///     .unwrap()
///     .with_3d_conformers_with_params(3, &params)
///     .unwrap();
///
/// let moments = get_usrcat_moments(&aspirin, false, Typing::Usrcat)?;
/// assert_eq!((moments.len(), moments[0].len()), (3, 60));
///
/// // One block of 12 per custom SMARTS, after the all-atom block.
/// let oxygens = compile_smarts(&["[#8]"])?;
/// let moments = get_usrcat_moments(&aspirin, false, Typing::Smarts(&oxygens))?;
/// assert_eq!(moments[0].len(), 24);
/// # Ok::<(), usr::Error>(())
/// ```
pub fn get_usrcat_moments(
    mol: &Molecule,
    explicit_h: bool,
    typing: Typing<'_>,
) -> Result<Vec<Vec<f64>>> {
    let target = prepare_molecule(mol, explicit_h)?;
    let subsets = match typing {
        Typing::Usrcat => get_pharmacophore_subsets(&target, explicit_h, get_usrcat_atom_types())?,
        Typing::Smarts(types) => get_pharmacophore_subsets(&target, explicit_h, types)?,
        Typing::Subsets(subsets) => subsets.to_vec(),
    };
    let subsets = AtomSubsets::new(subsets, target.num_atoms())?;

    target
        .conformers_3d()
        .iter()
        .map(|conformer| calc_usrcat_moments(conformer.coordinates(), &subsets))
        .collect()
}

/// Return the USR moments of every conformer of every molecule.
///
/// A molecule whose title is missing or empty is named `Mol-<n>`, where `n` counts the
/// molecules given, from 1. A molecule without atoms or without conformers adds no
/// row, and a warning names it.
///
/// # Errors
///
/// [`Error::Chemistry`] if cosmolkit cannot remove the hydrogen atoms of a molecule.
///
/// # Examples
///
/// A molecule without a title is named by its position:
///
/// ```
/// use usr::cosmolkit::{EmbedParams, Molecule};
/// use usr::molecule::{MomentOptions, get_usr_moment_table};
///
/// let mut params = EmbedParams::etkdg_v3();
/// params.random_seed = 42;
/// let aspirin = Molecule::from_smiles("CC(=O)Oc1ccccc1C(=O)O")
///     .unwrap()
///     .with_hydrogens()
///     .unwrap()
///     .with_3d_conformers_with_params(3, &params)
///     .unwrap();
///
/// let table = get_usr_moment_table([&aspirin], &MomentOptions::default())?;
/// assert_eq!(table.titles(), ["Mol-1", "Mol-1", "Mol-1"]);
/// assert_eq!(table.conformers(), [0, 1, 2]);
/// # Ok::<(), usr::Error>(())
/// ```
///
/// From an SD file, hydrogen atoms removed as the records are read:
///
/// ```no_run
/// use usr::molecule::{MomentOptions, get_usr_moment_table, read_molecules};
///
/// let mols = read_molecules("drugs.sdf", true)?;
/// let table = get_usr_moment_table(mols, &MomentOptions::default())?;
/// println!("{} conformers", table.len());
/// # Ok::<(), usr::Error>(())
/// ```
pub fn get_usr_moment_table<I>(mols: I, options: &MomentOptions) -> Result<MomentTable>
where
    I: IntoIterator,
    I::Item: IntoMolecule,
{
    build_moment_table(mols, options, "USR", NUM_MOMENTS, |mol| {
        get_usr_moments(mol, options.explicit_h)
    })
}

/// Return the USRCAT moments of every conformer of every molecule, typed with `types`.
///
/// Pass [`get_usrcat_atom_types`] for the 60 USRCAT moments, or the
/// [`compile_smarts`](crate::chem::compile_smarts) of your own SMARTS: a SMARTS is
/// then checked before any molecule is read, since `types` exists only if it parsed.
/// Molecules are named, and skipped with a warning, as [`get_usr_moment_table`] names
/// and skips them.
///
/// # Errors
///
/// [`Error::Chemistry`] if cosmolkit fails on a molecule.
///
/// # Examples
///
/// ```
/// use usr::chem::get_usrcat_atom_types;
/// use usr::cosmolkit::{EmbedParams, Molecule};
/// use usr::molecule::{MomentOptions, get_usrcat_moment_table};
///
/// let mut params = EmbedParams::etkdg_v3();
/// params.random_seed = 42;
/// let aspirin = Molecule::from_smiles("CC(=O)Oc1ccccc1C(=O)O")
///     .unwrap()
///     .with_hydrogens()
///     .unwrap()
///     .with_3d_conformers_with_params(3, &params)
///     .unwrap();
///
/// let options = MomentOptions::default();
/// let table = get_usrcat_moment_table([&aspirin], &options, get_usrcat_atom_types())?;
/// assert_eq!(table.conformers(), [0, 1, 2]);
/// assert_eq!(table.width(), 60);
/// # Ok::<(), usr::Error>(())
/// ```
pub fn get_usrcat_moment_table<I>(
    mols: I,
    options: &MomentOptions,
    types: &AtomTypes,
) -> Result<MomentTable>
where
    I: IntoIterator,
    I::Item: IntoMolecule,
{
    let width = NUM_MOMENTS * (1 + types.len());
    build_moment_table(mols, options, "USRCAT", width, |mol| {
        get_usrcat_moments(mol, options.explicit_h, Typing::Smarts(types))
    })
}

/// Return a table of `calc_moments` of every conformer of every molecule.
///
/// A molecule without atoms or without conformers adds no row, and a warning names it.
/// `descriptor` names the moments in the log.
fn build_moment_table<I, R>(
    mols: I,
    options: &MomentOptions,
    descriptor: &str,
    width: usize,
    mut calc_moments: impl FnMut(&Molecule) -> Result<Vec<R>>,
) -> Result<MomentTable>
where
    I: IntoIterator,
    I::Item: IntoMolecule,
    R: AsRef<[f64]>,
{
    let mut table = MomentTable::new(width)?;
    for (number, item) in (1..).zip(mols) {
        let owned = item.into_molecule()?;
        let mol = owned.borrow();
        let title = get_title(mol, options.title_tag.as_deref(), number);
        if mol.num_atoms() == 0 {
            log::warn!("skipped molecule {number} ({title}): it has no atoms");
            continue;
        }
        if mol.conformers_3d().is_empty() {
            log::warn!("skipped molecule {number} ({title}): it has no conformers");
            continue;
        }
        let rows = calc_moments(mol)?;
        for (conformer, moments) in mol.conformers_3d().iter().zip(&rows) {
            table.push_row(title.as_str(), conformer.id(), moments.as_ref())?;
        }
    }
    log::info!(
        "calculated {descriptor} moments for {} conformers",
        table.len()
    );

    Ok(table)
}

/// Return the title of `mol` from the property `title_tag`, or from the SD title line
/// if `None`; `Mol-<number>` if it is missing or empty.
fn get_title(mol: &Molecule, title_tag: Option<&str>, number: usize) -> String {
    let title = match title_tag {
        None => mol
            .properties()
            .name()
            .map(|text| String::from_utf8_lossy(text.as_ref()).into_owned()),
        Some(tag) => mol.property(tag).and_then(convert_property_to_text),
    };

    title
        .filter(|title| !title.is_empty())
        .unwrap_or_else(|| format!("Mol-{number}"))
}

/// Return a scalar property as text, as RDKit's `GetProp` converts it; `None` for a
/// list.
fn convert_property_to_text(value: &PropertyValue) -> Option<String> {
    match value {
        PropertyValue::String(text) => Some(String::from_utf8_lossy(text.as_ref()).into_owned()),
        PropertyValue::Int(number) => Some(number.to_string()),
        PropertyValue::UInt(number) => Some(number.to_string()),
        PropertyValue::Double(number) => Some(number.to_string()),
        PropertyValue::Bool(flag) => Some(flag.to_string()),
        _ => None,
    }
}

/// Return an iterator over the molecules of an SD file, in file order.
///
/// A name ending in `.gz` is read as gzip. Molecules are sanitised, and with
/// `remove_hs` their explicit hydrogen atoms are removed as each record is read. Every
/// record gets a 3D conformer: a 2D record's has z = 0, as RDKit reads it. A record
/// that cosmolkit cannot read is skipped, and a warning names its position in the
/// file.
///
/// The iterator yields `Result<Molecule>`: if the file itself stops being readable, as
/// a truncated gzip file does, it yields one [`Error::UnreadableFile`] and ends. The
/// table functions take these items as they are and return the error, so a cut-short
/// file never passes for a short one.
///
/// # Errors
///
/// [`Error::NoSuchFile`] if `path` is not a file, [`Error::NotSdFile`] if its name does
/// not end in `.sdf` or `.sdf.gz` (in any case), and [`Error::Io`] if it cannot be
/// opened. All are returned by this call, before any record is read.
///
/// # Examples
///
/// ```no_run
/// use usr::molecule::read_molecules;
///
/// for mol in read_molecules("library.sdf.gz", true)? {
///     println!("{} atoms", mol?.num_atoms());
/// }
/// # Ok::<(), usr::Error>(())
/// ```
#[expect(
    clippy::case_sensitive_file_extension_comparisons,
    reason = "the name is lower-cased first"
)]
pub fn read_molecules(
    path: impl AsRef<Path>,
    remove_hs: bool,
) -> Result<impl Iterator<Item = Result<Molecule>>> {
    let path = path.as_ref();
    if !path.is_file() {
        return Err(Error::NoSuchFile {
            path: path.to_owned(),
        });
    }
    let name = path
        .file_name()
        .map(|name| name.to_string_lossy().to_lowercase())
        .unwrap_or_default();
    if !(name.ends_with(".sdf") || name.ends_with(".sdf.gz")) {
        return Err(Error::NotSdFile {
            name: path
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .into_owned(),
        });
    }

    log::debug!("reading molecules from {}", path.display());
    let file = File::open(path)?;
    let reader: Box<dyn BufRead> = if name.ends_with(".gz") {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    // Not `SdfCoordinateMode::Require3D`: on a flat layout it perceives a sulfonyl
    // sulfur as sp3d2 rather than RDKit's sp3, which changes its USRCAT type.
    // `lift_to_3d` adds the flat conformer instead, after perception.
    let params = SdfReadParams {
        remove_hs,
        coordinate_mode: SdfCoordinateMode::Preserve,
        ..Default::default()
    };

    Ok(MoleculeRecords {
        records: SdfRecordStream::with_params(reader, params),
        path: path.to_owned(),
        is_done: false,
    })
}

/// Return `mol` with a 3D conformer: as it is if it has one, else with its 2D layout
/// at z = 0, as RDKit reads a 2D record; a record without coordinates has a 2D layout
/// of zeros.
///
/// The clone of a 3D molecule is cheap, a reference count: cosmolkit 0.6 shares a
/// molecule's state behind an `Arc` and lends a record's molecule only by reference.
fn lift_to_3d(mol: &Molecule) -> Result<Molecule, cosmolkit::OperationError> {
    match mol.coordinates_2d() {
        Some(layout) if mol.conformers_3d().is_empty() => {
            mol.with_added_3d_conformer(layout.iter().map(|&[x, y]| [x, y, 0.0]).collect())
        }
        _ => Ok(mol.clone()),
    }
}

/// The molecules of an SD file; see [`read_molecules`].
struct MoleculeRecords<R> {
    records: SdfRecordStream<R>,
    path: PathBuf,
    is_done: bool,
}

impl<R: BufRead> Iterator for MoleculeRecords<R> {
    type Item = Result<Molecule>;

    fn next(&mut self) -> Option<Result<Molecule>> {
        while !self.is_done {
            let consumed = self.records.records_consumed();
            let reason: BoxedError = match self.records.next_record() {
                Ok(None) => break,
                Ok(Some(record)) => match record.molecule().map(lift_to_3d) {
                    Ok(Ok(mol)) => return Some(Ok(mol)),
                    Ok(Err(error)) => error.into(),
                    Err(error) => error.into(),
                },
                Err(error) => error.into(),
            };
            let number = self.records.records_consumed();
            if number == consumed {
                // No record was consumed: the file itself cannot be read, as when a
                // gzip stream is cut short. Fail once rather than on the same bytes
                // forever.
                self.is_done = true;
                return Some(Err(Error::UnreadableFile {
                    path: self.path.clone(),
                    reason,
                }));
            }
            log::warn!(
                "skipped record {number} of {}: cosmolkit could not read it ({reason})",
                self.path.display()
            );
        }
        self.is_done = true;

        None
    }
}

impl<R: BufRead> FusedIterator for MoleculeRecords<R> {}
