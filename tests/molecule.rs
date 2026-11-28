//! Tests for the moments of molecules and tables of molecules.
//!
//! Ports the tests of `tests/unit/test_moments.py` that need molecules. The Python
//! fixture `aspirin_conformers` embeds three conformers with RDKit; here cosmolkit
//! embeds them, with the same seed. The two toolkits place atoms differently, so these
//! tests check properties (rows, ids, titles, what differs); `reference.rs` compares
//! numbers with the Python package on SD files both read. Not ported here:
//!
//! - `test_subsets_and_smarts_together_are_refused`: `Typing` holds one or the other.
//! - `test_usrcat_moments_agree_with_rdkit`: in `reference.rs`, against the Python
//!   package's moments, which its own test checks against RDKit's `GetUSRCAT`.
//! - The `-1` case of `test_invalid_subsets_are_refused_without_conformers`: indices
//!   are `usize`.
#![cfg(feature = "cosmolkit")]

mod common;

use common::capture_warnings;
use rstest::rstest;
use usr::chem::{compile_smarts, get_pharmacophore_subsets, get_usrcat_atom_types};
use usr::cosmolkit::{EmbedParams, Molecule};
use usr::molecule::{
    MomentOptions, Typing, get_usr_moment_table, get_usr_moments, get_usrcat_moment_table,
    get_usrcat_moments, read_molecules,
};
use usr::moments::{AtomSubsets, NUM_MOMENTS, NUM_USRCAT_MOMENTS, calc_usrcat_moments};

/// Return `smiles` with explicit hydrogen atoms and `count` conformers embedded with
/// `ETKDGv3` and `seed`.
fn embed(smiles: &str, count: u32, seed: i32) -> Molecule {
    let mut params = EmbedParams::etkdg_v3();
    params.random_seed = seed;
    Molecule::from_smiles(smiles)
        .unwrap()
        .with_hydrogens()
        .unwrap()
        .with_3d_conformers_with_params(count, &params)
        .unwrap()
}

/// Return `mol` with the title `title`.
///
/// Rebuilding drops the valences cosmolkit derived, which SMARTS matching needs, so
/// the copy is sanitised again, as RDKit requires of a molecule built by hand.
fn rename(mol: &Molecule, title: &str) -> Molecule {
    let mut renamed = mol
        .to_builder()
        .with_name(title.to_owned())
        .build()
        .unwrap();
    renamed.sanitize_().unwrap();
    renamed
}

/// Return aspirin with explicit hydrogen atoms and three seeded 3D conformers.
fn make_aspirin_conformers() -> Molecule {
    rename(&embed("CC(=O)Oc1ccccc1C(=O)O", 3, 42), "aspirin")
}

/// Return the six 3D drugs with their hydrogen atoms.
fn read_drugs() -> Vec<Molecule> {
    read_molecules(common::locate_data("drugs-3d.sdf"), false)
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap()
}

/// Return the coordinates of every conformer of `mol`.
fn collect_coordinates(mol: &Molecule) -> Vec<Vec<[f64; 3]>> {
    mol.conformers_3d()
        .iter()
        .map(|conformer| conformer.coordinates().to_vec())
        .collect()
}

/// Return a molecule without atoms and with one empty conformer.
fn make_empty_molecule() -> Molecule {
    Molecule::new().with_added_3d_conformer(Vec::new()).unwrap()
}

/// Return ethanol, without conformers, titled `ethanol`.
fn make_flat_ethanol() -> Molecule {
    rename(&Molecule::from_smiles("CCO").unwrap(), "ethanol")
}

fn explicit_h() -> MomentOptions {
    MomentOptions {
        explicit_h: true,
        ..Default::default()
    }
}

#[test]
fn seeded_conformer_generation_gives_the_same_moments() {
    let smiles = "CN1CCC[C@H]1c1cccnc1";
    let first = get_usr_moments(&embed(smiles, 4, 42), false).unwrap();

    assert_eq!(first.len(), 4);
    assert_eq!(
        get_usr_moments(&embed(smiles, 4, 42), false).unwrap(),
        first
    );
    assert_ne!(
        get_usr_moments(&embed(smiles, 4, 43), false).unwrap(),
        first
    );
}

/// Measured in the Python package: before the fix, hydrogen atoms counted either way.
#[test]
fn hydrogens_are_removed_unless_explicit_h_is_set() {
    let aspirin = make_aspirin_conformers();
    let heavy = aspirin.without_hydrogens().unwrap();
    let by_hand: Vec<_> = collect_coordinates(&heavy)
        .iter()
        .map(|coords| usr::moments::calc_usr_moments(coords).unwrap())
        .collect();

    let without_h = get_usr_moments(&aspirin, false).unwrap();
    let with_h = get_usr_moments(&aspirin, true).unwrap();

    assert_eq!(without_h, by_hand);
    assert_eq!((with_h.len(), without_h.len()), (3, 3));
    assert_ne!(with_h, without_h);
    assert_eq!(aspirin.num_atoms(), 21);
}

#[test]
fn a_molecule_without_conformers_has_no_rows() {
    assert_eq!(
        get_usr_moments(&make_flat_ethanol(), false).unwrap().len(),
        0
    );
}

/// Measured in the Python package: before the fix, `--explicit-h` wrote a header and
/// no rows.
#[test]
fn explicit_h_on_and_off_both_give_a_row_per_record_and_differ() {
    let drugs = read_drugs();

    let without_h = get_usr_moment_table(&drugs, &MomentOptions::default()).unwrap();
    let with_h = get_usr_moment_table(&drugs, &explicit_h()).unwrap();

    assert_eq!(without_h.titles(), common::DRUG_NAMES);
    assert_eq!(with_h.titles(), common::DRUG_NAMES);
    assert_eq!(without_h.conformers(), [0; 6]);
    assert_eq!(with_h.conformers(), [0; 6]);
    assert_ne!(with_h.moments(), without_h.moments());
}

#[test]
fn a_table_names_rows_by_title_and_conformer() {
    let aspirin = make_aspirin_conformers();
    let untitled = rename(&aspirin, "");

    let table = get_usr_moment_table([&aspirin, &untitled], &MomentOptions::default()).unwrap();

    assert_eq!(
        table.titles(),
        ["aspirin", "aspirin", "aspirin", "Mol-2", "Mol-2", "Mol-2"]
    );
    assert_eq!(table.conformers(), [0, 1, 2, 0, 1, 2]);
    assert_eq!(table.moments()[..36], table.moments()[36..]);
}

#[test]
fn a_table_reads_the_title_from_the_named_property() {
    let mol = make_aspirin_conformers()
        .to_builder()
        .with_property("chembl_id".to_owned(), "CHEMBL25".to_owned())
        .unwrap()
        .build()
        .unwrap();
    let tagged = |tag: &str| MomentOptions {
        title_tag: Some(tag.to_owned()),
        ..Default::default()
    };

    let named = get_usr_moment_table([&mol], &tagged("chembl_id")).unwrap();
    let missing = get_usr_moment_table([&mol], &tagged("missing")).unwrap();

    assert_eq!(named.titles()[0], "CHEMBL25");
    assert_eq!(missing.titles()[0], "Mol-1");
}

/// New in the port: an SD data field names a molecule, as `title_tag` does in Python.
#[test]
fn a_table_reads_the_title_from_an_sd_data_field() {
    let mols = read_molecules(common::locate_data("chembl26-oral-approved.sdf"), true)
        .unwrap()
        .take(1);
    let options = MomentOptions {
        title_tag: Some("pref_name".to_owned()),
        ..Default::default()
    };

    let table = get_usr_moment_table(mols, &options).unwrap();

    assert_eq!(table.titles(), ["SIPONIMOD"]);
}

#[test]
fn a_molecule_without_conformers_is_skipped_with_a_warning() {
    let mols = [make_flat_ethanol(), make_aspirin_conformers()];

    let (table, warnings) =
        capture_warnings(|| get_usr_moment_table(&mols, &MomentOptions::default()));

    assert_eq!(table.unwrap().titles(), ["aspirin"; 3]);
    assert_eq!(
        warnings,
        ["skipped molecule 1 (ethanol): it has no conformers"]
    );
}

#[test]
fn a_molecule_without_atoms_is_skipped_with_a_warning() {
    let mols = [make_empty_molecule(), make_aspirin_conformers()];

    let (table, warnings) =
        capture_warnings(|| get_usr_moment_table(&mols, &MomentOptions::default()));

    assert_eq!(table.unwrap().titles(), ["aspirin"; 3]);
    assert_eq!(warnings, ["skipped molecule 1 (Mol-1): it has no atoms"]);
}

/// New in the port: the Python test feeds coordinates of zero atoms directly; the
/// molecule-level counterpart is a molecule with a conformer and no atoms.
#[test]
fn moments_of_a_molecule_without_atoms_are_refused() {
    let error = get_usr_moments(&make_empty_molecule(), false).unwrap_err();

    assert_eq!(
        error.to_string(),
        "cannot calculate USR moments of zero atoms"
    );
}

#[test]
fn no_molecules_give_an_empty_table() {
    let table = get_usr_moment_table(Vec::<Molecule>::new(), &MomentOptions::default()).unwrap();

    assert!(table.is_empty());
    assert_eq!(table.width(), NUM_MOMENTS);
}

#[test]
fn usrcat_moments_have_a_row_per_conformer_and_the_usr_moments_first() {
    let aspirin = make_aspirin_conformers();
    for explicit_h in [false, true] {
        let moments = get_usrcat_moments(&aspirin, explicit_h, Typing::Usrcat).unwrap();
        let usr = get_usr_moments(&aspirin, explicit_h).unwrap();

        assert_eq!(moments.len(), 3);
        for (row, usr_row) in moments.iter().zip(usr) {
            assert_eq!(row.len(), NUM_USRCAT_MOMENTS);
            assert_eq!(row[..12], usr_row);
        }
    }
}

#[test]
fn custom_subsets_and_smarts_give_a_block_each() {
    let aspirin = make_aspirin_conformers();
    let heavy = aspirin.without_hydrogens().unwrap();
    let oxygens: Vec<usize> = (0..heavy.num_atoms())
        .filter(|&index| heavy.atomic_numbers()[index] == 8)
        .collect();
    let subsets = [oxygens.clone()];
    let checked = AtomSubsets::new(vec![oxygens], heavy.num_atoms()).unwrap();
    let types = compile_smarts(&["[#8]"]).unwrap();

    let by_subsets = get_usrcat_moments(&aspirin, false, Typing::Subsets(&subsets)).unwrap();
    let by_smarts = get_usrcat_moments(&aspirin, false, Typing::Smarts(&types)).unwrap();

    assert_eq!(by_subsets.len(), 3);
    let expected: Vec<Vec<f64>> = collect_coordinates(&heavy)
        .iter()
        .map(|coords| calc_usrcat_moments(coords, &checked).unwrap())
        .collect();
    assert_eq!(by_subsets, expected);
    assert_eq!(by_subsets[0].len(), 24);
    assert_eq!(by_smarts, by_subsets);
}

#[test]
fn explicit_h_moments_use_the_coordinates_with_hydrogens() {
    let aspirin = make_aspirin_conformers();
    let subsets = get_pharmacophore_subsets(&aspirin, true, get_usrcat_atom_types()).unwrap();
    let checked = AtomSubsets::new(subsets.clone(), aspirin.num_atoms()).unwrap();
    let expected: Vec<Vec<f64>> = collect_coordinates(&aspirin)
        .iter()
        .map(|coords| calc_usrcat_moments(coords, &checked).unwrap())
        .collect();

    assert_eq!(
        get_usrcat_moments(&aspirin, true, Typing::Usrcat).unwrap(),
        expected
    );
    assert_eq!(
        get_usrcat_moments(&aspirin, true, Typing::Subsets(&subsets)).unwrap(),
        expected
    );
}

#[test]
fn a_molecule_without_conformers_has_no_usrcat_rows() {
    let mol = make_flat_ethanol();

    assert_eq!(
        get_usrcat_moments(&mol, false, Typing::Usrcat)
            .unwrap()
            .len(),
        0
    );
    let subsets = [vec![0]];
    assert_eq!(
        get_usrcat_moments(&mol, false, Typing::Subsets(&subsets))
            .unwrap()
            .len(),
        0
    );
}

#[test]
fn a_usrcat_table_skips_molecules_without_conformers_or_atoms() {
    let aspirin = make_aspirin_conformers();
    let mols = [make_flat_ethanol(), make_empty_molecule(), aspirin.clone()];
    let options = MomentOptions::default();

    let (table, warnings) =
        capture_warnings(|| get_usrcat_moment_table(&mols, &options, get_usrcat_atom_types()));

    let table = table.unwrap();
    assert_eq!(table.titles(), ["aspirin"; 3]);
    assert_eq!(table.conformers(), [0, 1, 2]);
    let expected = get_usrcat_moments(&aspirin, false, Typing::Usrcat).unwrap();
    assert_eq!(table.moments(), expected.concat());
    assert_eq!(
        warnings,
        [
            "skipped molecule 1 (ethanol): it has no conformers",
            "skipped molecule 2 (Mol-2): it has no atoms",
        ]
    );
}

#[test]
fn a_usrcat_table_has_a_block_per_custom_smarts() {
    let types = compile_smarts(&["[#7]", "[#8]"]).unwrap();

    let table = get_usrcat_moment_table(read_drugs(), &explicit_h(), &types).unwrap();

    assert_eq!(table.titles(), common::DRUG_NAMES);
    assert_eq!((table.len(), table.width()), (6, 36));
}

#[test]
fn no_molecules_give_an_empty_usrcat_table() {
    let none = Vec::<Molecule>::new;
    let options = MomentOptions::default();
    let custom = compile_smarts(&["[#8]"]).unwrap();

    let usrcat = get_usrcat_moment_table(none(), &options, get_usrcat_atom_types()).unwrap();
    let custom = get_usrcat_moment_table(none(), &options, &custom).unwrap();

    assert_eq!((usrcat.len(), usrcat.width()), (0, NUM_USRCAT_MOMENTS));
    assert_eq!((custom.len(), custom.width()), (0, 24));
}

/// An iterator that fails the test if anything reads it.
struct Unread;

impl Iterator for Unread {
    type Item = Molecule;

    fn next(&mut self) -> Option<Molecule> {
        panic!("a molecule was read");
    }
}

/// The SMARTS are compiled before the table function is called, so a bad one stops
/// the work before any molecule is read: `and_then` never runs.
#[test]
fn an_invalid_smarts_is_refused_before_any_molecule_is_read() {
    let result = compile_smarts(&["[C"])
        .and_then(|types| get_usrcat_moment_table(Unread, &MomentOptions::default(), &types));

    assert_eq!(
        result.unwrap_err().to_string(),
        "smarts[0] is not a valid SMARTS: '[C'"
    );
}

#[rstest]
#[case::out_of_range(vec![vec![999]], "subsets[0] holds the atom index 999, outside 0 to 2")]
#[case::repeated(vec![vec![0, 0]], "subsets[0] holds the atom index 0 more than once")]
fn invalid_subsets_are_refused_without_conformers(
    #[case] subsets: Vec<Vec<usize>>,
    #[case] message: &str,
) {
    let error = get_usrcat_moments(&make_flat_ethanol(), false, Typing::Subsets(&subsets));

    assert_eq!(error.unwrap_err().to_string(), message);
}
