//! Similarity search: score a database of moments against query moments.
//!
//! [`screen`] scores each query row against every database row with the weighted
//! USRCAT score of the `similarity` module, which for USR moments and the default
//! weights is the USR score, and yields the database rows best first, as [`Hit`]s.
//! Both sides are [`MomentTable`]s, which the `molecule` module calculates and the
//! `io` module reads. Every row is a conformer, so a molecule with several conformers
//! in the database can be hit several times.
//!
//! # Design
//!
//! - **`Result<impl Iterator>`.** [`screen`] checks its arguments when called and
//!   returns an error before any scoring; only then does it hand out a lazy iterator,
//!   which scores one query row at a time as it advances. The outer `Result` says in
//!   the type what the Python package achieved with a separate generator function.
//! - **Borrowed hits.** A [`Hit<'a>`](Hit) borrows its titles from the two tables:
//!   no string is copied, and the borrow checker guarantees the tables outlive the
//!   hits.
//! - **Stable sort, NaN last.** `slice::sort_by` is stable, as `NumPy`'s
//!   `kind="stable"`, so equal scores keep their database order. `f64` is not `Ord`
//!   because of NaN, so the comparison puts NaN last explicitly; `f64::total_cmp`
//!   alone would sort NaN first in a descending order.
//! - **Options struct.** Rust has no keyword arguments with defaults; a struct that
//!   implements `Default` takes their place:
//!   `ScreenOptions { top: NonZeroUsize::new(5), ..Default::default() }`. `top` is a
//!   `NonZeroUsize`, so "keep zero hits" cannot be asked for.

use std::cmp::Ordering;
use std::num::NonZeroUsize;

use crate::error::{Error, Result};
use crate::moments::{MomentTable, Row};
use crate::similarity::{Weights, calc_weighted_sim};

/// How [`screen`] scores and how many hits it keeps.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ScreenOptions {
    /// The number of hits to keep per query row. `None`, the default, keeps every
    /// database row.
    pub top: Option<NonZeroUsize>,
    /// One weight per block of 12 moments. `None`, the default, weighs each block 1.
    pub weights: Option<Weights>,
}

/// The score of one database conformer against one query conformer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hit<'a> {
    /// The title of the query molecule.
    pub query: &'a str,
    /// The conformer id of the query row.
    pub query_conformer: usize,
    /// The title of the database molecule.
    pub title: &'a str,
    /// The conformer id of the database row.
    pub conformer: usize,
    /// The similarity of the two rows, in the interval `(0, 1]`, or NaN where either
    /// has an undefined moment.
    pub score: f64,
}

/// Yield the database rows that score highest against each query row.
///
/// The query rows are taken in order. For each, the database rows come in descending
/// score order; rows with equal scores keep their database order, and a NaN score
/// comes last.
///
/// # Errors
///
/// [`Error::DescriptorMismatch`] if the query and database rows differ in length, and
/// [`Error::WeightCount`] unless the weights hold one weight per block of the rows.
/// Both are returned by this call, before any scoring.
///
/// # Examples
///
/// ```
/// use std::num::NonZeroUsize;
///
/// use usr::moments::{MomentTable, NUM_MOMENTS};
/// use usr::search::{ScreenOptions, screen};
///
/// let mut database = MomentTable::new(NUM_MOMENTS)?;
/// database.push_row("far", 0, &[2.0; NUM_MOMENTS])?;
/// database.push_row("near", 0, &[1.0; NUM_MOMENTS])?;
/// let mut query = MomentTable::new(NUM_MOMENTS)?;
/// query.push_row("probe", 0, &[0.0; NUM_MOMENTS])?;
///
/// let options = ScreenOptions { top: NonZeroUsize::new(1), ..Default::default() };
/// let best: Vec<_> = screen(&query, &database, options)?.collect();
/// assert_eq!((best[0].title, best[0].score), ("near", 0.5));
/// # Ok::<(), usr::Error>(())
/// ```
pub fn screen<'a>(
    query: &'a MomentTable,
    database: &'a MomentTable,
    options: ScreenOptions,
) -> Result<impl Iterator<Item = Hit<'a>> + 'a> {
    let width = query.width();
    if database.width() != width {
        return Err(Error::DescriptorMismatch {
            query: width,
            database: database.width(),
        });
    }
    let weights = match options.weights {
        Some(weights) if weights.len() * crate::moments::NUM_MOMENTS != width => {
            return Err(Error::WeightCount {
                expected: width / crate::moments::NUM_MOMENTS,
                actual: weights.len(),
            });
        }
        Some(weights) => weights,
        None => Weights::uniform(width)?,
    };
    let top = options.top.map_or(usize::MAX, NonZeroUsize::get);

    Ok(query
        .rows()
        .flat_map(move |row| rank_database(row, database, &weights, top)))
}

/// Return the `top` best hits of one query row, best first.
fn rank_database<'a>(
    query: Row<'a>,
    database: &'a MomentTable,
    weights: &Weights,
    top: usize,
) -> Vec<Hit<'a>> {
    let scores: Vec<f64> = database
        .rows()
        .map(|row| calc_weighted_sim(query.moments, row.moments, weights.as_slice()))
        .collect();
    let mut order: Vec<usize> = (0..scores.len()).collect();
    order.sort_by(|&a, &b| compare_scores_descending(scores[a], scores[b]));
    order.truncate(top);

    order
        .into_iter()
        .map(|index| {
            let row = database.row(index).expect("the index came from the table");
            Hit {
                query: query.title,
                query_conformer: query.conformer,
                title: row.title,
                conformer: row.conformer,
                score: scores[index],
            }
        })
        .collect()
}

/// Order scores from best to worst, with NaN after every number.
fn compare_scores_descending(a: f64, b: f64) -> Ordering {
    match (a.is_nan(), b.is_nan()) {
        (true, true) => Ordering::Equal,
        (true, false) => Ordering::Greater,
        (false, true) => Ordering::Less,
        (false, false) => b.total_cmp(&a),
    }
}
