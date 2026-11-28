//! Chemistry for USRCAT: the pharmacophoric atom types of a molecule.
//!
//! USRCAT (Schreyer and Blundell, 2012) describes, besides all atoms, the atoms of
//! four types, which [`USRCAT_SMARTS`] defines: hydrophobic, aromatic, hydrogen-bond
//! acceptor and hydrogen-bond donor. [`compile_smarts`] turns SMARTS into cosmolkit
//! queries, checking them, and [`get_pharmacophore_subsets`] matches them against a
//! molecule, giving the indices of the atoms of each type.
//!
//! The queries always match the heavy-atom graph, so that an explicit hydrogen atom
//! never changes the type of the atom it is bound to. The `molecule` module calls this
//! one to calculate USRCAT moments.
//!
//! # Design
//!
//! - **[`AtomTypes`] is a validated newtype** around the compiled queries: holding
//!   one proves every SMARTS parsed, so the functions that take it cannot fail on a
//!   bad SMARTS, and a table of molecules compiles its SMARTS once and borrows them.
//! - **The default types are compiled once per process**, on first use, in a
//!   [`std::sync::LazyLock`]: the Rust counterpart of `functools.cache` or a
//!   module-level constant computed at import. [`get_usrcat_atom_types`] hands out a
//!   `&'static` reference to it.
//! - **Hydrogens and indices.** cosmolkit's molecules are values: every operation
//!   returns a new molecule and leaves its input untouched. To map the atoms of the
//!   heavy-atom graph back to the molecule with hydrogens, a copy tags each atom with
//!   its index as an atom property, which survives hydrogen removal.

use std::sync::LazyLock;

use cosmolkit::{AtomId, Molecule, QueryGraph, SubstructMatchParams, parse_smarts};

use crate::error::{Error, Result};

/// The SMARTS of the USRCAT atom types, `(name, SMARTS)`, in block order, as RDKit
/// defines them.
///
/// Hydrophobic, aromatic, hydrogen-bond acceptor and hydrogen-bond donor atoms: the
/// blocks after the all-atom block. A `const`, so it cannot be changed.
pub const USRCAT_SMARTS: [(&str, &str); 4] = [
    (
        "hydrophobic",
        "[#6+0!$(*~[#7,#8,F]),SH0+0v2,s+0,S^3,Cl+0,Br+0,I+0]",
    ),
    ("aromatic", "[a]"),
    (
        "acceptor",
        "[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),\
         $([N&v3;H1,H2]-[!$(*=[O,N,P,S])]),$([N;v3;H0]),$([n,o,s;+0]),F]",
    ),
    ("donor", "[N!H0v3,N!H0+v4,OH+0,SH+0,nH+0]"),
];

/// The atom property that carries an atom's index through hydrogen removal. cosmolkit
/// reserves keys that start with `_`.
const ATOM_INDEX_KEY: &str = "usr_atom_index";

/// Compiled, checked SMARTS queries, one per atom type.
#[derive(Clone, Debug)]
pub struct AtomTypes(Vec<QueryGraph>);

impl AtomTypes {
    /// Return the number of atom types: the USRCAT blocks after the first.
    #[must_use]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Return whether there are no atom types.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// Return the queries of SMARTS strings, checked.
///
/// # Errors
///
/// [`Error::InvalidSmarts`] if a SMARTS is empty or blank, or cosmolkit cannot parse
/// it. cosmolkit accepts the empty SMARTS, which RDKit refuses; this function refuses
/// it too.
///
/// # Examples
///
/// ```
/// use usr::chem::compile_smarts;
///
/// assert_eq!(compile_smarts(&["[#8]", "[#7]"])?.len(), 2);
/// assert_eq!(
///     compile_smarts(&["[C"]).unwrap_err().to_string(),
///     "smarts[0] is not a valid SMARTS: '[C'"
/// );
/// # Ok::<(), usr::Error>(())
/// ```
pub fn compile_smarts(smarts: &[impl AsRef<str>]) -> Result<AtomTypes> {
    let queries = smarts
        .iter()
        .enumerate()
        .map(|(index, text)| {
            let text = text.as_ref();
            let invalid = || Error::InvalidSmarts {
                index,
                smarts: text.to_owned(),
            };
            if text.trim().is_empty() {
                return Err(invalid());
            }
            parse_smarts(text).map_err(|_| invalid())
        })
        .collect::<Result<_>>()?;

    Ok(AtomTypes(queries))
}

/// Return the queries of [`USRCAT_SMARTS`], compiled on first use and shared.
///
/// # Panics
///
/// Never in practice: the four SMARTS are constants that parse, which the tests check.
#[must_use]
pub fn get_usrcat_atom_types() -> &'static AtomTypes {
    static TYPES: LazyLock<AtomTypes> = LazyLock::new(|| {
        compile_smarts(&USRCAT_SMARTS.map(|(_, smarts)| smarts)).expect("the USRCAT SMARTS parse")
    });
    &TYPES
}

/// Return the sorted indices of the atoms of `mol` in any match of each query.
fn match_atom_types(mol: &Molecule, types: &AtomTypes) -> Result<Vec<Vec<usize>>> {
    // No limit: the default of 1000 matches, as RDKit's, cuts large molecules short.
    let params = SubstructMatchParams {
        max_matches: usize::MAX,
        ..Default::default()
    };
    types
        .0
        .iter()
        .map(|query| {
            let matches = mol
                .substruct_matches_with_params(query, &params)
                .map_err(|error| chemistry_error("cannot match a SMARTS", error))?;
            let mut atoms: Vec<usize> = matches
                .into_iter()
                .flat_map(|found| found.atom_mapping)
                .collect();
            atoms.sort_unstable();
            atoms.dedup();
            Ok(atoms)
        })
        .collect()
}

/// Wrap an error of cosmolkit's as [`Error::Chemistry`].
pub(crate) fn chemistry_error(
    context: &'static str,
    error: impl std::error::Error + Send + Sync + 'static,
) -> Error {
    Error::Chemistry {
        context,
        reason: Box::new(error),
    }
}

/// Return whether any atom of `mol` is a hydrogen atom of the graph.
pub(crate) fn has_hydrogens(mol: &Molecule) -> bool {
    mol.atomic_numbers().contains(&1)
}

/// Return `mol` without its explicit hydrogen atoms.
pub(crate) fn remove_hydrogens(mol: &Molecule) -> Result<Molecule> {
    #[cfg(test)]
    tests::count_removal();
    mol.without_hydrogens()
        .map_err(|error| chemistry_error("cannot remove hydrogen atoms", error))
}

/// Return `mol` without its hydrogen atoms, and the index in `mol` of each atom kept.
fn remove_hydrogens_keeping_indices(mol: &Molecule) -> Result<(Molecule, Vec<usize>)> {
    let mut tagged = mol.clone();
    for index in 0..mol.num_atoms() {
        let value = i32::try_from(index).expect("a molecule has fewer than 2^31 atoms");
        tagged
            .set_atom_property_int_(AtomId::new(index), ATOM_INDEX_KEY, value)
            .map_err(|error| chemistry_error("cannot tag an atom", error))?;
    }
    let heavy = remove_hydrogens(&tagged)?;
    let original = (0..heavy.num_atoms())
        .map(|index| {
            let tag = heavy
                .atom_property_int(AtomId::new(index), ATOM_INDEX_KEY)
                .map_err(|error| chemistry_error("cannot read an atom tag", error))?;
            let tag = tag.expect("every atom was tagged");
            Ok(usize::try_from(tag).expect("the tags are non-negative"))
        })
        .collect::<Result<_>>()?;

    Ok((heavy, original))
}

/// Return the atoms of `mol` of each atom type.
///
/// The queries match the molecule without its explicit hydrogen atoms, so that an
/// explicit hydrogen atom never changes the type of the atom it is bound to. A
/// molecule without hydrogen atoms in its graph is matched as it is. `mol` is not
/// modified. It must be sanitised, as [`read_molecules`](crate::molecule::read_molecules)
/// and `Molecule::from_smiles` give it: matching needs the valences sanitising derives,
/// which rebuilding a molecule with `Molecule::to_builder` drops.
///
/// With `explicit_h`, the indices count the explicit hydrogen atoms of `mol`, as its
/// coordinates do; without, they are those of `mol` without its hydrogen atoms, whose
/// coordinates `molecule::get_usrcat_moments` uses.
///
/// Returns, for each type in turn, the 0-based indices of the atoms in any match,
/// sorted by their index in the heavy-atom graph: with `explicit_h` and hydrogen atoms
/// that are not last, the mapped indices need not be in ascending order.
///
/// # Errors
///
/// [`Error::Chemistry`] if cosmolkit fails to remove the hydrogen atoms or to match,
/// as it does on a molecule that is not sanitised.
///
/// # Examples
///
/// Acetic acid: the methyl carbon is hydrophobic, the carbonyl oxygen accepts and the
/// hydroxyl oxygen donates. With its hydrogen atoms, the indices are the same, since
/// adding hydrogens puts them last.
///
/// ```
/// use usr::chem::{get_pharmacophore_subsets, get_usrcat_atom_types};
/// use usr::cosmolkit::Molecule;
///
/// let acid = Molecule::from_smiles("CC(=O)O").unwrap();
/// let types = get_usrcat_atom_types();
/// let expected = [vec![0], vec![], vec![2], vec![3]];
/// assert_eq!(get_pharmacophore_subsets(&acid, false, types)?, expected);
/// let with_h = acid.with_hydrogens().unwrap();
/// assert_eq!(get_pharmacophore_subsets(&with_h, true, types)?, expected);
/// # Ok::<(), usr::Error>(())
/// ```
pub fn get_pharmacophore_subsets(
    mol: &Molecule,
    explicit_h: bool,
    types: &AtomTypes,
) -> Result<Vec<Vec<usize>>> {
    if !has_hydrogens(mol) {
        return match_atom_types(mol, types);
    }
    if !explicit_h {
        return match_atom_types(&remove_hydrogens(mol)?, types);
    }
    let (heavy, original) = remove_hydrogens_keeping_indices(mol)?;
    let subsets = match_atom_types(&heavy, types)?;

    Ok(subsets
        .into_iter()
        .map(|subset| subset.into_iter().map(|index| original[index]).collect())
        .collect())
}

#[cfg(test)]
mod tests {
    //! Ports the two Python tests that count `Chem.RemoveHs` calls by monkeypatching
    //! it. Rust cannot replace a function at run time; a counter compiled into test
    //! builds only takes its place.

    use std::cell::Cell;

    use super::*;

    thread_local! {
        static REMOVALS: Cell<usize> = const { Cell::new(0) };
    }

    /// Count one removal of hydrogen atoms on this thread.
    pub(super) fn count_removal() {
        REMOVALS.set(REMOVALS.get() + 1);
    }

    /// The atom types of phenol, `c1ccccc1O`, derived by hand.
    ///
    /// The ring carbon bound to O is not hydrophobic, and the oxygen accepts and
    /// donates.
    fn make_phenol_types() -> Vec<Vec<usize>> {
        vec![vec![0, 1, 2, 3, 4], (0..6).collect(), vec![6], vec![6]]
    }

    #[test]
    fn a_heavy_atom_molecule_is_typed_without_removing_hs() {
        let mol = Molecule::from_smiles("c1ccccc1O").unwrap();
        REMOVALS.set(0);

        for explicit_h in [false, true] {
            let subsets = get_pharmacophore_subsets(&mol, explicit_h, get_usrcat_atom_types());
            assert_eq!(subsets.unwrap(), make_phenol_types());
        }
        assert_eq!(REMOVALS.get(), 0);
    }

    /// Adding hydrogens puts the H atoms last: both settings index the atoms alike.
    #[test]
    fn a_molecule_with_hs_is_typed_after_one_removal() {
        let mol = Molecule::from_smiles("c1ccccc1O")
            .unwrap()
            .with_hydrogens()
            .unwrap();
        for explicit_h in [false, true] {
            REMOVALS.set(0);

            let subsets = get_pharmacophore_subsets(&mol, explicit_h, get_usrcat_atom_types());

            assert_eq!(subsets.unwrap(), make_phenol_types());
            assert_eq!(REMOVALS.get(), 1);
            assert_eq!(mol.num_atoms(), 13);
        }
    }
}
