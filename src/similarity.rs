//! USR and USRCAT similarity: the score between two sets of moments.
//!
//! The USR score of two moment vectors `a` and `b` of length `n` is
//! `1 / (1 + mean(|a - b|))`: 1 for identical moments, falling towards 0 as they
//! differ. [`calc_usr_sim`] computes it.
//!
//! The USRCAT score splits the vectors into blocks of
//! [`NUM_MOMENTS`] and weights the mean absolute difference of each block:
//! `1 / (1 + sum_k w_k * mean_k(|a - b|))`, Eq. 1 of Schreyer and Blundell (2012).
//! [`calc_usrcat_sim`] computes it with [`Weights`], which are checked once when made.
//! With one block and the weight 1, the two scores agree. The `search` module calls
//! the same scoring for every pair of query and database rows.
//!
//! # Design
//!
//! The functions score one pair, not one row against a matrix as the Python package
//! does: an iterator over the database rows does the rest, and the hot loop in
//! `search::screen` calls an unchecked helper after checking the lengths once.
//! [`Weights`] is a validated newtype, so a `&Weights` is known to be finite,
//! non-negative and not all zero wherever it is passed.

use crate::error::{Error, Result};
use crate::moments::NUM_MOMENTS;

/// The weight of each block of [`NUM_MOMENTS`] moments, checked: finite,
/// non-negative and not all zero.
///
/// # Examples
///
/// ```
/// use usr::similarity::Weights;
///
/// assert_eq!(Weights::uniform(60)?.as_slice(), [1.0; 5]);
/// assert!(Weights::new(vec![1.0, -1.0], 24).is_err());
/// # Ok::<(), usr::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Weights(Vec<f64>);

impl Weights {
    /// Check one weight per block of `num_moments` moments.
    ///
    /// The zero check compares each weight with 0 rather than summing them, so huge
    /// finite weights cannot overflow to infinity.
    ///
    /// # Errors
    ///
    /// [`Error::UnweightableMoments`] if `num_moments` is not a positive multiple of
    /// [`NUM_MOMENTS`]; [`Error::WeightCount`] unless there is one weight per block;
    /// [`Error::InvalidWeight`] if a weight is negative, NaN or infinite; and
    /// [`Error::ZeroWeights`] if every weight is 0.
    pub fn new(values: Vec<f64>, num_moments: usize) -> Result<Self> {
        let blocks = count_blocks(num_moments)?;
        if values.len() != blocks {
            return Err(Error::WeightCount {
                expected: blocks,
                actual: values.len(),
            });
        }
        if !values
            .iter()
            .all(|value| value.is_finite() && *value >= 0.0)
        {
            return Err(Error::InvalidWeight { weights: values });
        }
        if !values.iter().any(|value| *value > 0.0) {
            return Err(Error::ZeroWeights { weights: values });
        }

        Ok(Self(values))
    }

    /// Return the weight 1 for every block of `num_moments` moments.
    ///
    /// # Errors
    ///
    /// [`Error::UnweightableMoments`] if `num_moments` is not a positive multiple of
    /// [`NUM_MOMENTS`].
    pub fn uniform(num_moments: usize) -> Result<Self> {
        Ok(Self(vec![1.0; count_blocks(num_moments)?]))
    }

    /// Check that there is one weight per block of `num_moments` moments.
    ///
    /// # Errors
    ///
    /// [`Error::UnweightableMoments`] if `num_moments` is not a positive multiple of
    /// [`NUM_MOMENTS`], and [`Error::WeightCount`] if the weights number otherwise.
    pub(crate) fn check_width(&self, num_moments: usize) -> Result<()> {
        let blocks = count_blocks(num_moments)?;
        if self.len() != blocks {
            return Err(Error::WeightCount {
                expected: blocks,
                actual: self.len(),
            });
        }

        Ok(())
    }

    /// Return the weights, one per block.
    #[must_use]
    pub fn as_slice(&self) -> &[f64] {
        &self.0
    }

    /// Return the number of blocks.
    #[must_use]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Return whether there are no weights. Never true for a checked value; here for
    /// the convention that a type with `len` has `is_empty`.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// Return the number of blocks of [`NUM_MOMENTS`] in `num_moments`.
fn count_blocks(num_moments: usize) -> Result<usize> {
    if num_moments == 0 || !num_moments.is_multiple_of(NUM_MOMENTS) {
        return Err(Error::UnweightableMoments { num_moments });
    }

    Ok(num_moments / NUM_MOMENTS)
}

/// Return the USR similarity of two sets of moments, in the interval `(0, 1]`.
///
/// The score is `1 / (1 + mean(|a - b|))`, the mean taken over the actual length of
/// the vectors. NaN if either set has a NaN moment.
///
/// # Errors
///
/// [`Error::MomentLengths`] if the sets differ in length or are empty.
///
/// # Examples
///
/// Moments that differ by 0.5 each score 1 / 1.5:
///
/// ```
/// use usr::similarity::calc_usr_sim;
///
/// let score = calc_usr_sim(&[0.0; 12], &[0.5; 12])?;
/// assert!((score - 1.0 / 1.5).abs() < 1e-15);
/// # Ok::<(), usr::Error>(())
/// ```
pub fn calc_usr_sim(a: &[f64], b: &[f64]) -> Result<f64> {
    check_lengths(a, b, "USR")?;
    let total: f64 = a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum();

    Ok(1.0 / (1.0 + total / a.len() as f64))
}

/// Return the weighted USRCAT similarity of two sets of moments, in `(0, 1]`.
///
/// The score is `1 / (1 + sum_k w_k * d_k)`, where `d_k` is the mean absolute
/// difference of block `k` of [`NUM_MOMENTS`] moments and `w_k` its weight, as in
/// Schreyer and Blundell (2012), Eq. 1. The weights are not normalised.
///
/// # Errors
///
/// [`Error::MomentLengths`] if the sets differ in length or are empty;
/// [`Error::UnweightableMoments`] if their length is not a multiple of
/// [`NUM_MOMENTS`]; and [`Error::WeightCount`] unless `weights` holds one weight per
/// block of the sets.
///
/// # Examples
///
/// Two blocks that differ by 1 and 3 score 1 / (1 + 1 + 3) with equal weights, and
/// 1 / (1 + 1) when the second block weighs nothing:
///
/// ```
/// use usr::similarity::{Weights, calc_usrcat_sim};
///
/// let a = [0.0; 24];
/// let b: Vec<f64> = [1.0; 12].into_iter().chain([3.0; 12]).collect();
/// assert_eq!(calc_usrcat_sim(&a, &b, &Weights::uniform(24)?)?, 0.2);
/// assert_eq!(calc_usrcat_sim(&a, &b, &Weights::new(vec![1.0, 0.0], 24)?)?, 0.5);
/// # Ok::<(), usr::Error>(())
/// ```
pub fn calc_usrcat_sim(a: &[f64], b: &[f64], weights: &Weights) -> Result<f64> {
    check_lengths(a, b, "USRCAT")?;
    weights.check_width(a.len())?;

    Ok(calc_weighted_sim(a, b, weights.as_slice()))
}

/// Raise [`Error::MomentLengths`] unless `a` and `b` have the same positive length.
fn check_lengths(a: &[f64], b: &[f64], descriptor: &'static str) -> Result<()> {
    if a.is_empty() || a.len() != b.len() {
        return Err(Error::MomentLengths {
            descriptor,
            left: a.len(),
            right: b.len(),
        });
    }

    Ok(())
}

/// Return the USRCAT score of `a` and `b`, whose lengths are `weights.len()` blocks;
/// the caller has checked them.
pub(crate) fn calc_weighted_sim(a: &[f64], b: &[f64], weights: &[f64]) -> f64 {
    let (blocks_a, _) = a.as_chunks::<NUM_MOMENTS>();
    let (blocks_b, _) = b.as_chunks::<NUM_MOMENTS>();
    let distance: f64 = blocks_a
        .iter()
        .zip(blocks_b)
        .zip(weights)
        .map(|((block_a, block_b), weight)| {
            let total: f64 = block_a
                .iter()
                .zip(block_b)
                .map(|(x, y)| (x - y).abs())
                .sum();
            weight * (total / NUM_MOMENTS as f64)
        })
        .sum();

    1.0 / (1.0 + distance)
}
