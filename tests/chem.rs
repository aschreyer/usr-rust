//! Tests for the USRCAT atom types: SMARTS, their queries and atom typing.
//!
//! Ports `tests/unit/test_chem.py`. Elsewhere or not ported:
//!
//! - `test_the_usrcat_smarts_cannot_be_changed`: `USRCAT_SMARTS` is a `const` array,
//!   so assigning to it does not compile.
//! - The case of `test_an_invalid_smarts_is_refused` that passes one string instead of
//!   a list: `compile_smarts` takes a slice, so a lone `&str` does not compile.
//! - `test_custom_smarts_are_compiled_once`: there is no global cache. The caller
//!   compiles custom SMARTS once into `AtomTypes` and lends them to every molecule,
//!   which the borrow in `get_usrcat_moment_table`'s signature shows.
//! - `test_a_heavy_atom_molecule_is_typed_without_removing_hs` and
//!   `test_a_molecule_with_hs_is_typed_after_one_removal` (2 cases) count hydrogen
//!   removals, so they are unit tests in `src/chem.rs`, where a test-only counter is.
#![cfg(feature = "cosmolkit")]

use rstest::rstest;
use usr::chem::{USRCAT_SMARTS, compile_smarts, get_pharmacophore_subsets, get_usrcat_atom_types};
use usr::cosmolkit::{AtomId, Molecule, SubstructMatchParams};

#[test]
fn the_usrcat_smarts_name_four_types_in_block_order() {
    let names: Vec<&str> = USRCAT_SMARTS.iter().map(|(name, _)| *name).collect();

    assert_eq!(names, ["hydrophobic", "aromatic", "acceptor", "donor"]);
    assert_eq!(USRCAT_SMARTS[1].1, "[a]");
}

/// Typing runs on the heavy-atom graph, so both settings give the same types.
///
/// Matched on the graph with explicit Hs, the acceptor SMARTS also types the hydroxyl
/// oxygen of an acid and the nitrogen of an amide or urea as acceptors: the test shows
/// that first.
#[rstest]
#[case::acetic_acid("CC(=O)O", vec![2], vec![3])]
#[case::urea("NC(=O)N", vec![2], vec![0, 3])]
#[case::acetamide("CC(N)=O", vec![3], vec![2])]
fn explicit_hydrogens_do_not_make_acids_and_amides_acceptors(
    #[case] smiles: &str,
    #[case] acceptors: Vec<usize>,
    #[case] donors: Vec<usize>,
) {
    let mol = Molecule::from_smiles(smiles)
        .unwrap()
        .with_hydrogens()
        .unwrap();
    let pattern = compile_smarts(&[USRCAT_SMARTS[2].1]).unwrap();
    let query = usr::cosmolkit::parse_smarts(USRCAT_SMARTS[2].1).unwrap();
    let naive: std::collections::BTreeSet<usize> = mol
        .substruct_matches_with_params(&query, &SubstructMatchParams::default())
        .unwrap()
        .into_iter()
        .map(|found| found.atom_mapping[0])
        .collect();

    assert!(acceptors.iter().all(|atom| naive.contains(atom)));
    assert!(naive.len() > acceptors.len());
    assert_eq!(pattern.len(), 1);
    for explicit_h in [false, true] {
        let subsets = get_pharmacophore_subsets(&mol, explicit_h, get_usrcat_atom_types());
        assert_eq!(subsets.unwrap()[2..], [acceptors.clone(), donors.clone()]);
    }
}

/// Derived by hand for acetic acid renumbered to put its acidic H first.
///
/// With Hs, the atoms are H 0, O 1, C 2, O 3, C 4 and three Hs; without, O 0, C 1,
/// O 2 and C 3. The methyl carbon is hydrophobic, the carbonyl oxygen accepts and the
/// hydroxyl oxygen donates. The caller's molecule keeps no trace of the mapping.
#[test]
fn explicit_h_subsets_index_the_molecule_with_its_hydrogens() {
    // Adding Hs numbers C 0, C 1, O 2 (carbonyl), O 3 (hydroxyl), H 4 to 6 and H 7 on O 3.
    let added = Molecule::from_smiles("CC(=O)O")
        .unwrap()
        .with_hydrogens()
        .unwrap();
    let order = [7, 3, 1, 2, 0, 4, 5, 6].map(AtomId::new);
    let mol = added.with_atoms_renumbered(&order).unwrap();
    let types = get_usrcat_atom_types();

    let with_h = get_pharmacophore_subsets(&mol, true, types).unwrap();
    let without_h = get_pharmacophore_subsets(&mol, false, types).unwrap();

    assert_eq!(mol.atomic_numbers()[..5], [1, 8, 6, 8, 6]);
    assert_eq!(with_h, [vec![4], vec![], vec![3], vec![1]]);
    assert_eq!(without_h, [vec![3], vec![], vec![2], vec![0]]);
    for index in 0..mol.num_atoms() {
        let tag = mol.atom_property_int(AtomId::new(index), "usr_atom_index");
        assert_eq!(tag.unwrap(), None);
    }
}

#[test]
fn custom_smarts_type_the_atoms() {
    let mol = Molecule::from_smiles("OCc1ccccc1O").unwrap();
    let types = compile_smarts(&["[#8]", "[c;R]~[c;R]"]).unwrap();

    let subsets = get_pharmacophore_subsets(&mol, false, &types).unwrap();

    assert_eq!(subsets, [vec![0, 8], (2..8).collect()]);
}

#[rstest]
#[case::empty(&["[#8]", ""], "smarts[1] is not a valid SMARTS: ''")]
#[case::blank(&["  "], "smarts[0] is not a valid SMARTS: '  '")]
#[case::unclosed(&["[C"], "smarts[0] is not a valid SMARTS: '[C'")]
fn an_invalid_smarts_is_refused(#[case] smarts: &[&str], #[case] message: &str) {
    let error = compile_smarts(smarts).unwrap_err();

    assert_eq!(error.to_string(), message);
}

#[test]
fn the_default_queries_are_compiled_once() {
    assert!(std::ptr::eq(
        get_usrcat_atom_types(),
        get_usrcat_atom_types()
    ));
    assert_eq!(get_usrcat_atom_types().len(), USRCAT_SMARTS.len());
}
