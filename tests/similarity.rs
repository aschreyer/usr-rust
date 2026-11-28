//! Tests for the USR and USRCAT similarity of two sets of moments.
//!
//! Ports `tests/unit/test_similarity.py`. The drug moments come from the reference
//! fixtures the Python package wrote, so these tests need no chemistry. Not ported:
//!
//! - the cases of `test_mismatched_shapes_are_refused`,
//!   `test_mismatched_usrcat_shapes_are_refused` and `test_invalid_weights_are_refused`
//!   that pass a matrix or a scalar where a vector belongs: the arguments are slices
//!   and a `Vec<f64>`, so those shapes do not compile;
//! - `test_usrcat_similarity_agrees_with_rdkit` (3 cases) moves to `reference.rs`,
//!   which compares the scores with the Python package's, checked against `RDKit`.

mod common;

use common::{assert_close, read_reference_table};
use rstest::rstest;
use usr::Error;
use usr::moments::MomentTable;
use usr::search::{ScreenOptions, screen};
use usr::similarity::{Weights, calc_usr_sim, calc_usrcat_sim};

/// Return the all-against-all scores of the rows of `table`, with `score`.
fn calc_all_scores(table: &MomentTable, score: impl Fn(&[f64], &[f64]) -> f64) -> Vec<Vec<f64>> {
    table
        .rows()
        .map(|a| table.rows().map(|b| score(a.moments, b.moments)).collect())
        .collect()
}

/// Return the USR scores of the six 3D drugs against one another, without Hs.
fn calc_drug_scores() -> Vec<Vec<f64>> {
    calc_all_scores(&read_reference_table("usr.csv"), |a, b| {
        calc_usr_sim(a, b).unwrap()
    })
}

/// Derived by hand: the mean absolute difference is 1, and 1 / (1 + 1) = 0.5.
#[test]
fn moments_differing_by_one_everywhere_score_one_half() {
    assert_eq!(calc_usr_sim(&[0.0; 12], &[1.0; 12]).unwrap(), 0.5);
}

/// Derived by hand: three differences of 3 average to 3, and 1 / (1 + 3) = 0.25.
///
/// Measured in the Python package: before the fix, `calc_usr_sim` divided by 12
/// whatever the length, and scored this pair 1 / (1 + 9/12).
#[test]
fn the_score_averages_over_the_length_of_the_vectors() {
    assert_eq!(calc_usr_sim(&[0.0; 3], &[3.0; 3]).unwrap(), 0.25);
}

#[test]
fn a_descriptor_is_identical_to_itself() {
    let scores = calc_drug_scores();

    for (index, row) in scores.iter().enumerate() {
        assert_eq!(row[index], 1.0);
    }
}

#[test]
fn the_score_is_symmetric() {
    let scores = calc_drug_scores();

    for (i, row) in scores.iter().enumerate() {
        for (j, score) in row.iter().enumerate() {
            assert_eq!(*score, scores[j][i]);
        }
    }
}

#[test]
fn different_drugs_score_below_one() {
    let scores = calc_drug_scores();

    for (i, row) in scores.iter().enumerate() {
        for (j, score) in row.iter().enumerate() {
            if i != j {
                assert!(0.0 < *score && *score < 1.0, "{i}, {j}: {score}");
            }
        }
    }
}

/// The Python test compares one row against a matrix with one row against each row
/// alone; here the counterpart is a screen, which scores all rows at once, against
/// the pairwise function.
#[test]
fn each_row_scores_as_it_would_alone() {
    let table = read_reference_table("usr.csv");
    let alone = calc_drug_scores();

    let screened: Vec<Vec<f64>> = table
        .rows()
        .map(|query| {
            let mut scores = vec![0.0; table.len()];
            let single = single_row_table(query.title, query.moments);
            for hit in screen(&single, &table, ScreenOptions::default()).unwrap() {
                let index = table.titles().iter().position(|t| t == hit.title).unwrap();
                scores[index] = hit.score;
            }
            scores
        })
        .collect();

    assert_eq!(screened, alone);
}

fn single_row_table(title: &str, moments: &[f64]) -> MomentTable {
    let mut table = MomentTable::new(moments.len()).unwrap();
    table.push_row(title, 0, moments).unwrap();
    table
}

#[rstest]
#[case::lengths_differ(12, 11)]
#[case::empty(0, 0)]
fn mismatched_lengths_are_refused(#[case] left: usize, #[case] right: usize) {
    let error = calc_usr_sim(&vec![0.0; left], &vec![0.0; right]).unwrap_err();

    assert!(matches!(error, Error::MomentLengths { .. }));
    assert_eq!(
        error.to_string(),
        format!(
            "cannot calculate USR similarities: the moments must be of the same, positive \
             length, not {left} and {right}"
        )
    );
}

/// Derived by hand: blocks that differ by 1 and 3 add up to 4, so 1 / (1 + 4).
///
/// With the weights 2 and 0.5: 1 / (1 + 2 + 1.5) = 1 / 4.5. With the second block
/// weighed 0: 1 / (1 + 1).
#[test]
fn usrcat_blocks_are_averaged_then_weighted() {
    let a = [0.0; 24];
    let b: Vec<f64> = [1.0; 12].into_iter().chain([3.0; 12]).collect();
    let weigh = |values: Vec<f64>| Weights::new(values, 24).unwrap();

    assert_eq!(
        calc_usrcat_sim(&a, &b, &Weights::uniform(24).unwrap()).unwrap(),
        0.2
    );
    assert_eq!(
        calc_usrcat_sim(&a, &b, &weigh(vec![2.0, 0.5])).unwrap(),
        1.0 / 4.5
    );
    assert_eq!(
        calc_usrcat_sim(&a, &b, &weigh(vec![1.0, 0.0])).unwrap(),
        0.5
    );
}

#[test]
fn usrcat_and_usr_similarity_agree_on_twelve_moments() {
    let table = read_reference_table("usr.csv");
    let weights = Weights::uniform(12).unwrap();

    let usrcat = calc_all_scores(&table, |a, b| calc_usrcat_sim(a, b, &weights).unwrap());

    for (usrcat_row, usr_row) in usrcat.iter().zip(calc_drug_scores()) {
        assert_close(usrcat_row, &usr_row, 1e-15, 0.0);
    }
}

#[test]
fn a_usrcat_descriptor_is_identical_to_itself_and_symmetric() {
    let table = read_reference_table("usrcat.csv");
    let weights = Weights::uniform(60).unwrap();

    let scores = calc_all_scores(&table, |a, b| calc_usrcat_sim(a, b, &weights).unwrap());

    for (i, row) in scores.iter().enumerate() {
        assert_eq!(row[i], 1.0);
        for (j, score) in row.iter().enumerate() {
            assert_eq!(*score, scores[j][i]);
        }
    }
}

#[rstest]
#[case::lengths_differ(24, 12)]
#[case::empty(0, 0)]
fn mismatched_usrcat_lengths_are_refused(#[case] left: usize, #[case] right: usize) {
    let weights = Weights::uniform(24).unwrap();

    let error = calc_usrcat_sim(&vec![0.0; left], &vec![0.0; right], &weights).unwrap_err();

    assert_eq!(
        error.to_string(),
        format!(
            "cannot calculate USRCAT similarities: the moments must be of the same, \
             positive length, not {left} and {right}"
        )
    );
}

#[rstest]
#[case(0)]
#[case(3)]
#[case(13)]
fn usrcat_moments_not_in_blocks_of_twelve_are_refused(#[case] size: usize) {
    let error = Weights::uniform(size).unwrap_err();

    assert!(matches!(error, Error::UnweightableMoments { .. }));
    assert_eq!(
        error.to_string(),
        format!("moments come in blocks of 12, so {size} moments cannot be weighted")
    );
}

/// New in the port: weights checked for one width do not fit moments of another.
#[test]
fn moments_not_in_blocks_of_twelve_are_refused_when_scored() {
    let weights = Weights::uniform(12).unwrap();

    let error = calc_usrcat_sim(&[0.0; 13], &[0.0; 13], &weights).unwrap_err();

    assert_eq!(
        error.to_string(),
        "moments come in blocks of 12, so 13 moments cannot be weighted"
    );
}

#[rstest]
#[case::count(
    vec![1.0, 1.0],
    "weights must hold one weight per block of 12 moments, 5 in all, not 2"
)]
#[case::negative(
    vec![1.0, -0.5, 1.0, 1.0, 1.0],
    "weights must be finite and non-negative, not [1.0, -0.5, 1.0, 1.0, 1.0]"
)]
#[case::nan(
    vec![1.0, f64::NAN, 1.0, 1.0, 1.0],
    "weights must be finite and non-negative, not [1.0, nan, 1.0, 1.0, 1.0]"
)]
#[case::infinite(
    vec![f64::INFINITY, 1.0, 1.0, 1.0, 1.0],
    "weights must be finite and non-negative, not [inf, 1.0, 1.0, 1.0, 1.0]"
)]
#[case::zero(vec![0.0; 5], "weights must not all be zero, not [0.0, 0.0, 0.0, 0.0, 0.0]")]
fn invalid_weights_are_refused(#[case] weights: Vec<f64>, #[case] message: &str) {
    let error = Weights::new(weights, 60).unwrap_err();

    assert_eq!(error.to_string(), message);
}

/// New in the port: weights for one width do not fit moments of another.
#[test]
fn weights_for_another_number_of_blocks_are_refused_when_scored() {
    let weights = Weights::uniform(24).unwrap();

    let error = calc_usrcat_sim(&[0.0; 60], &[0.0; 60], &weights).unwrap_err();

    assert_eq!(
        error.to_string(),
        "weights must hold one weight per block of 12 moments, 5 in all, not 2"
    );
}

#[test]
fn default_weights_are_one_per_block() {
    assert_eq!(Weights::uniform(36).unwrap().as_slice(), [1.0, 1.0, 1.0]);
}

/// The Python test scores one row against a matrix of zero rows; the counterpart
/// screens against a table of zero rows.
#[test]
fn an_empty_database_gives_no_usrcat_scores() {
    let query = single_row_table("q", &[0.0; 60]);
    let database = MomentTable::new(60).unwrap();

    assert_eq!(
        screen(&query, &database, ScreenOptions::default())
            .unwrap()
            .count(),
        0
    );
}

/// Derived by hand: a difference of 1 weighed 1 scores 1 / 2.
#[test]
fn twelve_moments_take_one_weight() {
    let weights = Weights::new(vec![1.0], 12).unwrap();

    assert_eq!(
        calc_usrcat_sim(&[0.0; 12], &[1.0; 12], &weights).unwrap(),
        0.5
    );
}

/// Measured in the Python package: summing the weights to test them for zero
/// overflowed to inf.
#[test]
fn huge_finite_weights_are_accepted_without_overflow() {
    let weights = Weights::new(vec![1e308, 1e308], 24).unwrap();

    assert_eq!(weights.as_slice(), [1e308, 1e308]);
    assert_eq!(
        calc_usrcat_sim(&[1.0; 24], &[1.0; 24], &weights).unwrap(),
        1.0
    );
}
