//! Cross-implementation tests: this crate against the Python package.
//!
//! `tools/make_reference.py` wrote the fixtures in `tests/data/reference` with the
//! Python package `rd-usr`, whose own tests check its moments against RDKit's
//! `GetUSRCAT` and its scores against `GetUSRScore`. Here the same SD files go through
//! this crate, and the moments, scores and rankings must agree to within a tolerance:
//! `rel 1e-9` and `abs 1e-5`, since the cube root of a skewness that is 0 in exact
//! arithmetic, as for a subset of two atoms, is near 5e-6 with either sign.
//!
//! The tests that read molecules need the `cosmolkit` feature; the scoring tests read
//! only the Python package's moments.

mod common;

use common::{HitRow, assert_close, read_reference_hits, read_reference_table};
use rstest::rstest;
use usr::search::{Hit, ScreenOptions, screen};
use usr::similarity::Weights;

/// Return the hits of a screen as rows, to compare with a fixture.
fn convert_hits<'a>(hits: impl Iterator<Item = Hit<'a>>) -> Vec<HitRow> {
    hits.map(|hit| {
        (
            hit.query.to_owned(),
            hit.query_conformer,
            hit.title.to_owned(),
            hit.conformer,
            hit.score,
        )
    })
    .collect()
}

/// Return the weights of a hits fixture, by its name.
fn select_weights(fixture: &str) -> Option<Weights> {
    let values = match fixture {
        "hits-usrcat-weighted.csv" => vec![1.0, 0.25, 0.0, 2.0, 0.5],
        "hits-usrcat-readme.csv" => vec![1.0, 0.25, 0.25, 1.0, 1.0],
        _ => return None,
    };
    Some(Weights::new(values, 60).unwrap())
}

/// Assert that two rankings agree: the same queries and the same scores in order to
/// within `rel` and `abs`, and the same database rows, where rows whose scores tie to
/// within `abs`, or 1e-12 if that is less, may come in either order.
#[track_caller]
fn assert_same_ranking(actual: &[HitRow], expected: &[HitRow], rel: f64, abs: f64) {
    assert_eq!(actual.len(), expected.len());
    let scores = |rows: &[HitRow]| rows.iter().map(|row| row.4).collect::<Vec<_>>();
    assert_close(&scores(actual), &scores(expected), rel, abs);
    let tie = abs.max(1e-12);
    let mut start = 0;
    while start < expected.len() {
        let (query, score) = (&expected[start].0, expected[start].4);
        let end = (start..expected.len())
            .find(|&index| &expected[index].0 != query || (expected[index].4 - score).abs() > tie)
            .unwrap_or(expected.len());
        let keys = |rows: &[HitRow]| {
            let mut keys: Vec<_> = rows
                .iter()
                .map(|row| (row.0.clone(), row.1, row.2.clone(), row.3))
                .collect();
            keys.sort();
            keys
        };
        assert_eq!(keys(&actual[start..end]), keys(&expected[start..end]));
        start = end;
    }
}

/// Scoring alone: this crate's screen of the Python package's moments gives the
/// Python package's hits. Python checks the same scores against RDKit's `GetUSRScore`,
/// with these weight settings, so this stands in for that check.
#[rstest]
#[case::usr("usr.csv", "hits-usr.csv")]
#[case::usrcat("usrcat.csv", "hits-usrcat.csv")]
#[case::usrcat_weighted("usrcat.csv", "hits-usrcat-weighted.csv")]
#[case::usrcat_readme("usrcat.csv", "hits-usrcat-readme.csv")]
fn screening_python_moments_gives_python_hits(#[case] moments: &str, #[case] hits: &str) {
    let table = read_reference_table(moments);
    let options = ScreenOptions {
        weights: select_weights(hits),
        ..Default::default()
    };

    let actual = convert_hits(screen(&table, &table, options).unwrap());

    assert_same_ranking(&actual, &read_reference_hits(hits), 1e-12, 0.0);
}

#[cfg(feature = "cosmolkit")]
mod molecules {
    use usr::chem::get_usrcat_atom_types;
    use usr::molecule::{
        MomentOptions, get_usr_moment_table, get_usrcat_moment_table, read_molecules,
    };

    use usr::moments::MomentTable;

    use super::*;

    /// The tolerances of a cross-implementation comparison of moments.
    const REL: f64 = 1e-9;
    const ABS: f64 = 1e-5;

    /// Assert that two tables agree: titles, conformer ids and moments within tolerance.
    #[track_caller]
    fn assert_same_table(actual: &MomentTable, expected: &MomentTable) {
        assert_eq!(actual.titles(), expected.titles());
        assert_eq!(actual.conformers(), expected.conformers());
        assert_eq!(actual.width(), expected.width());
        for (a, e) in actual.rows().zip(expected.rows()) {
            assert_close(a.moments, e.moments, REL, ABS);
        }
    }

    /// Return the moments of an SD file in `tests/data`, as `generate` computes them.
    fn build_table(sdf: &str, descriptor: &str, explicit_h: bool) -> MomentTable {
        let mols = read_molecules(common::locate_data(sdf), !explicit_h).unwrap();
        let options = MomentOptions {
            explicit_h,
            ..Default::default()
        };
        match descriptor {
            "usr" => get_usr_moment_table(mols, &options).unwrap(),
            _ => get_usrcat_moment_table(mols, &options, get_usrcat_atom_types()).unwrap(),
        }
    }

    #[rstest]
    #[case::drugs_usr("drugs-3d.sdf", "usr", false, "usr.csv")]
    #[case::drugs_usr_h("drugs-3d.sdf", "usr", true, "usr-h.csv")]
    #[case::drugs_usrcat("drugs-3d.sdf", "usrcat", false, "usrcat.csv")]
    #[case::drugs_usrcat_h("drugs-3d.sdf", "usrcat", true, "usrcat-h.csv")]
    #[case::aspirin_usr("aspirin-3conf.sdf", "usr", false, "aspirin-usr.csv")]
    #[case::aspirin_usr_h("aspirin-3conf.sdf", "usr", true, "aspirin-usr-h.csv")]
    #[case::aspirin_usrcat("aspirin-3conf.sdf", "usrcat", false, "aspirin-usrcat.csv")]
    #[case::aspirin_usrcat_h("aspirin-3conf.sdf", "usrcat", true, "aspirin-usrcat-h.csv")]
    #[case::chembl_usr("chembl26-oral-approved.sdf", "usr", false, "chembl-usr.csv")]
    #[case::chembl_usrcat("chembl26-oral-approved.sdf", "usrcat", false, "chembl-usrcat.csv")]
    fn moments_agree_with_the_python_package(
        #[case] sdf: &str,
        #[case] descriptor: &str,
        #[case] explicit_h: bool,
        #[case] fixture: &str,
    ) {
        let actual = build_table(sdf, descriptor, explicit_h);

        assert_same_table(&actual, &read_reference_table(fixture));
    }

    /// End to end on the library: moments from the SD file, then a screen, rank the
    /// drugs as the Python package does.
    ///
    /// The scores have an absolute tolerance: a moment near 0 may differ by up to
    /// [`ABS`], which moves a block's mean absolute difference by up to `ABS / 12`
    /// and a score, below 1, by less than that.
    #[rstest]
    #[case::usr("usr", "hits-usr.csv")]
    #[case::usrcat("usrcat", "hits-usrcat.csv")]
    #[case::usrcat_weighted("usrcat", "hits-usrcat-weighted.csv")]
    #[case::usrcat_readme("usrcat", "hits-usrcat-readme.csv")]
    fn rankings_agree_with_the_python_package(#[case] descriptor: &str, #[case] hits: &str) {
        let table = build_table("drugs-3d.sdf", descriptor, false);
        let options = ScreenOptions {
            weights: select_weights(hits),
            ..Default::default()
        };

        let actual = convert_hits(screen(&table, &table, options).unwrap());

        assert_same_ranking(&actual, &read_reference_hits(hits), REL, ABS / 12.0);
    }
}
