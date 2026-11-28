//! Tests for screening a table of moments against query moments.
//!
//! Ports `tests/unit/test_search.py`. Not ported:
//! `test_a_top_below_one_is_refused_before_scoring`, since `top` is a `NonZeroUsize`,
//! which cannot be zero; the CLI test `search_refuses_a_top_below_one` keeps the
//! run-time check of the command line.

mod common;

use std::num::NonZeroUsize;

use common::read_reference_table;
use usr::moments::{MomentTable, NUM_MOMENTS};
use usr::search::{Hit, ScreenOptions, screen};
use usr::similarity::Weights;

/// Return a table with one row per value, every moment of the row that value.
fn make_table(values: &[f64]) -> MomentTable {
    let mut table = MomentTable::new(NUM_MOMENTS).unwrap();
    for (number, value) in values.iter().enumerate() {
        table
            .push_row(format!("mol-{number}"), number, &[*value; NUM_MOMENTS])
            .unwrap();
    }
    table
}

/// Return a table with one row per list of five values, each repeated 12 times.
fn make_usrcat_table(rows: &[[f64; 5]]) -> MomentTable {
    let mut table = MomentTable::new(60).unwrap();
    for (number, row) in rows.iter().enumerate() {
        let moments: Vec<f64> = row.iter().flat_map(|value| [*value; NUM_MOMENTS]).collect();
        table
            .push_row(format!("mol-{number}"), number, &moments)
            .unwrap();
    }
    table
}

fn keep_top(top: usize) -> ScreenOptions {
    ScreenOptions {
        top: NonZeroUsize::new(top),
        ..Default::default()
    }
}

/// The Python test embeds three conformers of aspirin; here they come from the
/// fixture the Python package wrote, numbered 0 to 2.
#[test]
fn each_query_row_finds_itself_first() {
    let fixture = read_reference_table("aspirin-usr.csv");
    let mut table = MomentTable::new(NUM_MOMENTS).unwrap();
    for (number, row) in fixture.rows().enumerate() {
        table.push_row(row.title, number, row.moments).unwrap();
    }

    let hits: Vec<_> = screen(&table, &table, keep_top(1))
        .unwrap()
        .map(|hit| (hit.query_conformer, hit.conformer, hit.score))
        .collect();

    assert_eq!(hits, [(0, 0, 1.0), (1, 1, 1.0), (2, 2, 1.0)]);
}

/// Derived by hand: against 0, the rows 2, 1, 1 and 0 score 1/3, 1/2, 1/2 and 1.
#[test]
fn hits_come_best_first_and_ties_keep_database_order() {
    let query = make_table(&[0.0]);
    let database = make_table(&[2.0, 1.0, 1.0, 0.0]);

    let hits: Vec<_> = screen(&query, &database, ScreenOptions::default())
        .unwrap()
        .collect();

    let hit = |title, conformer, score| Hit {
        query: "mol-0",
        query_conformer: 0,
        title,
        conformer,
        score,
    };
    assert_eq!(
        hits,
        [
            hit("mol-3", 3, 1.0),
            hit("mol-1", 1, 0.5),
            hit("mol-2", 2, 0.5),
            hit("mol-0", 0, 1.0 / 3.0),
        ]
    );
}

#[test]
fn top_keeps_that_many_hits_per_query_row() {
    let query = make_table(&[0.0, 2.0]);
    let database = make_table(&[2.0, 1.0, 0.0]);

    let hits: Vec<_> = screen(&query, &database, keep_top(2))
        .unwrap()
        .map(|hit| (hit.query_conformer, hit.conformer))
        .collect();

    assert_eq!(hits, [(0, 2), (0, 1), (1, 0), (1, 1)]);
}

#[test]
fn a_row_with_an_undefined_moment_comes_last() {
    let mut database = MomentTable::new(NUM_MOMENTS).unwrap();
    database.push_row("mol-0", 0, &[5.0; NUM_MOMENTS]).unwrap();
    let mut undefined = [0.0; NUM_MOMENTS];
    undefined[2] = f64::NAN;
    database.push_row("mol-1", 1, &undefined).unwrap();

    let query = make_table(&[0.0]);

    let hits: Vec<_> = screen(&query, &database, ScreenOptions::default())
        .unwrap()
        .collect();

    assert_eq!(
        hits.iter().map(|hit| hit.conformer).collect::<Vec<_>>(),
        [0, 1]
    );
    assert!(hits[1].score.is_nan());
}

#[test]
fn an_empty_database_gives_no_hits() {
    let (query, database) = (make_table(&[0.0]), make_table(&[]));

    let hits = screen(&query, &database, ScreenOptions::default()).unwrap();

    assert_eq!(hits.count(), 0);
}

/// Derived by hand: against 0, the rows score 1/3 and 1/6, or 1/3 and 1/2.
///
/// Row 0 differs by 2 in the first block only and row 1 by 1 in every block. Equal
/// weights score them 1/3 and 1/6; weighing only the first block, 1/3 and 1/2.
#[test]
fn weights_decide_which_usrcat_block_counts() {
    let query = make_usrcat_table(&[[0.0; 5]]);
    let database = make_usrcat_table(&[[2.0, 0.0, 0.0, 0.0, 0.0], [1.0; 5]]);
    let shape_only = ScreenOptions {
        weights: Some(Weights::new(vec![1.0, 0.0, 0.0, 0.0, 0.0], 60).unwrap()),
        ..Default::default()
    };
    let rank = |options| -> Vec<(usize, f64)> {
        screen(&query, &database, options)
            .unwrap()
            .map(|hit| (hit.conformer, hit.score))
            .collect()
    };

    assert_eq!(
        rank(ScreenOptions::default()),
        [(0, 1.0 / 3.0), (1, 1.0 / 6.0)]
    );
    assert_eq!(rank(shape_only), [(1, 0.5), (0, 1.0 / 3.0)]);
}

#[test]
fn query_and_database_of_different_descriptors_are_refused() {
    let query = make_table(&[0.0]);
    let database = make_usrcat_table(&[[0.0; 5]]);

    let error = screen(&query, &database, ScreenOptions::default())
        .err()
        .unwrap();

    assert_eq!(
        error.to_string(),
        "the query has 12 moments per row and the database 60: both must hold the same \
         descriptor"
    );
}

/// Weights for 12 moments are valid on their own; the screen of 60 refuses them
/// before scoring.
#[test]
fn invalid_weights_are_refused_before_scoring() {
    let table = make_usrcat_table(&[]);
    let options = ScreenOptions {
        weights: Some(Weights::new(vec![1.0], 12).unwrap()),
        ..Default::default()
    };

    let error = screen(&table, &table, options).err().unwrap();

    assert_eq!(
        error.to_string(),
        "weights must hold one weight per block of 12 moments, 5 in all, not 1"
    );
}
