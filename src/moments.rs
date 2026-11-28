//! USR and USRCAT moments: the shape descriptors of Ultrafast Shape Recognition.
//!
//! USR (Ballester and Richards, 2007) describes the shape of one conformer by the
//! distributions of its atomic distances to four reference points:
//!
//! - `ctd`, the centroid of the atoms;
//! - `cst`, the atom closest to `ctd`;
//! - `fct`, the atom farthest from `ctd`;
//! - `ftf`, the atom farthest from `fct`.
//!
//! Each distribution contributes its mean, its population standard deviation and the
//! cube root of its population skewness, in that order, so a conformer has
//! [`NUM_MOMENTS`] moments.
//!
//! USRCAT (Schreyer and Blundell, 2012) adds a block of [`NUM_MOMENTS`] moments for each
//! subset of atoms, such as the four pharmacophoric atom types of
//! `chem::USRCAT_SMARTS`: the distances of the subset's atoms to the same four
//! reference points, which all atoms define. With those four types a conformer has
//! [`NUM_USRCAT_MOMENTS`] moments, the USR moments first.
//!
//! [`calc_usr_moments`] and [`calc_usrcat_moments`] compute the moments of one
//! conformer's coordinates; this module needs no chemistry. A [`MomentTable`] holds
//! the moments of many conformers, one named row each: the `molecule` module (feature
//! `cosmolkit`) builds it from molecules, the `io` module reads and writes it, and
//! the `search` module screens it.
//!
//! # Design
//!
//! - **One conformer, `&[Point]`.** The Python package takes a `(conformers, atoms, 3)`
//!   array and checks its shape at run time. Here a conformer is a slice of
//!   `[f64; 3]`, so "three coordinates per atom" is a fact of the type and those shape
//!   errors cannot happen. Callers map over conformers with an iterator. cosmolkit
//!   stores coordinates as `&[[f64; 3]]` too, so no copy is made.
//! - **Plain arrays and loops, no `ndarray`.** The work is a few passes over tens of
//!   atoms; a linear-algebra crate would add a dependency and generic shapes without
//!   making it faster.
//! - **`[f64; 12]` for USR, `Vec<f64>` for USRCAT.** A fixed-size array carries its
//!   length in the type and lives on the stack; the USRCAT length depends on the
//!   number of subsets, known only at run time.
//! - **Validated newtypes.** [`AtomSubsets`] and [`MomentTable`] have private fields
//!   and checked constructors ("parse, don't validate"): a value that exists is valid,
//!   so the loops that use it check nothing. Indices are `usize`, so the Python
//!   package's guards against negative and boolean indices are not needed.

use crate::error::{Error, Result};

/// The moments per conformer: three for each of the four reference points.
pub const NUM_MOMENTS: usize = 12;

/// The USRCAT moments per conformer with the four USRCAT atom types: 12 for all atoms
/// and 12 for each type.
pub const NUM_USRCAT_MOMENTS: usize = NUM_MOMENTS * 5;

/// The x, y and z coordinates of one atom.
pub type Point = [f64; 3];

/// Return the Euclidean distance between two points.
fn calc_distance(a: &Point, b: &Point) -> f64 {
    let [dx, dy, dz] = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Return the index of the atom closest to (`farthest = false`) or farthest from
/// `point`. A tie goes to the lower index, as `argmin` and `argmax` break it.
fn find_extreme_atom(coords: &[Point], point: &Point, farthest: bool) -> usize {
    let mut best = 0;
    let mut best_distance = calc_distance(&coords[0], point);
    for (index, atom) in coords.iter().enumerate().skip(1) {
        let distance = calc_distance(atom, point);
        let is_better = if farthest {
            distance > best_distance
        } else {
            distance < best_distance
        };
        if is_better {
            best = index;
            best_distance = distance;
        }
    }

    best
}

/// Return `ctd`, `cst`, `fct` and `ftf` of a conformer with at least one atom.
fn find_reference_points(coords: &[Point]) -> [Point; 4] {
    let count = coords.len() as f64;
    let mut ctd = [0.0; 3];
    for atom in coords {
        for (sum, value) in ctd.iter_mut().zip(atom) {
            *sum += value;
        }
    }
    let ctd = ctd.map(|sum| sum / count);
    let cst = coords[find_extreme_atom(coords, &ctd, false)];
    let fct = coords[find_extreme_atom(coords, &ctd, true)];
    let ftf = coords[find_extreme_atom(coords, &fct, true)];

    [ctd, cst, fct, ftf]
}

/// The mean and the second and third central moments of a set of distances.
struct CentralMoments {
    mean: f64,
    second: f64,
    third: f64,
}

impl CentralMoments {
    /// Return the mean and the central moments of `distances`, which are not empty.
    fn calc(distances: &[f64]) -> Self {
        let count = distances.len() as f64;
        let mean = distances.iter().sum::<f64>() / count;
        let (mut second, mut third) = (0.0, 0.0);
        for distance in distances {
            let deviation = distance - mean;
            second += deviation * deviation;
            third += deviation * deviation * deviation;
        }

        Self {
            mean,
            second: second / count,
            third: third / count,
        }
    }

    /// Return whether the variance exceeds the floating-point resolution of the mean,
    /// the threshold `scipy.stats.skew` applies too.
    fn has_spread(&self) -> bool {
        self.second > (f64::EPSILON * self.mean).powi(2)
    }

    /// Return the cube root of the skewness, keeping its sign.
    fn calc_root_skewness(&self) -> f64 {
        (self.third / self.second.powf(1.5)).cbrt()
    }

    /// Return the USR moments: a skewness without spread is NaN.
    fn to_shape_moments(&self) -> [f64; 3] {
        let skewness = if self.has_spread() {
            self.calc_root_skewness()
        } else {
            f64::NAN
        };
        [self.mean, self.second.sqrt(), skewness]
    }

    /// Return the USRCAT feature moments: without spread, std and skewness are 0.
    fn to_feature_moments(&self) -> [f64; 3] {
        if self.has_spread() {
            [self.mean, self.second.sqrt(), self.calc_root_skewness()]
        } else {
            [self.mean, 0.0, 0.0]
        }
    }
}

/// Return the USR moments of all atoms of a conformer with at least one atom.
fn calc_shape_block(coords: &[Point], points: [Point; 4]) -> [f64; NUM_MOMENTS] {
    let triples = points.map(|point| {
        let distances: Vec<f64> = coords
            .iter()
            .map(|atom| calc_distance(atom, &point))
            .collect();
        CentralMoments::calc(&distances).to_shape_moments()
    });

    flatten_block(triples)
}

/// Return the USRCAT moments of the atoms `subset` of a conformer: 12 zeros if empty.
fn calc_feature_block(
    coords: &[Point],
    subset: &[usize],
    points: [Point; 4],
) -> [f64; NUM_MOMENTS] {
    if subset.is_empty() {
        return [0.0; NUM_MOMENTS];
    }
    let triples = points.map(|point| {
        let distances: Vec<f64> = subset
            .iter()
            .map(|&index| calc_distance(&coords[index], &point))
            .collect();
        CentralMoments::calc(&distances).to_feature_moments()
    });

    flatten_block(triples)
}

/// Return the three moments of each of the four reference points, one after another.
fn flatten_block(triples: [[f64; 3]; 4]) -> [f64; NUM_MOMENTS] {
    triples
        .as_flattened()
        .try_into()
        .expect("four times three moments are twelve")
}

/// Return the USR moments of one conformer.
///
/// The calculation has three steps. The reference points come first: `ctd` from the
/// coordinates, `cst` and `fct` from the distances to `ctd`, and `ftf` from the
/// distances to `fct`. Next, the distances of every atom to all four points. Last,
/// the mean, standard deviation and cube root of the skewness of each distribution
/// of distances. Where two atoms are equally close or far, the reference point is
/// the one with the lower index.
///
/// Returns, for `ctd`, `cst`, `fct` and `ftf` in turn, the mean, the population
/// standard deviation and the cube root of the population skewness of the distances.
/// A skewness is NaN where the variance is zero to within the floating-point
/// resolution of the mean, as for a single atom.
///
/// # Errors
///
/// [`Error::ZeroAtoms`] if `coords` is empty.
///
/// # Examples
///
/// Four atoms on a line, one unit apart:
///
/// ```
/// use usr::moments::calc_usr_moments;
///
/// let line = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
/// let moments = calc_usr_moments(&line)?;
/// assert_eq!(moments[..3], [1.0, 0.5, 0.0]);
/// # Ok::<(), usr::Error>(())
/// ```
pub fn calc_usr_moments(coords: &[Point]) -> Result<[f64; NUM_MOMENTS]> {
    if coords.is_empty() {
        return Err(Error::ZeroAtoms { descriptor: "USR" });
    }

    Ok(calc_shape_block(coords, find_reference_points(coords)))
}

/// Return the USRCAT moments of one conformer.
///
/// The first block is the USR moments of all atoms, as [`calc_usr_moments`] computes
/// them. Each subset adds a block of the same moments of the distances of its atoms to
/// the reference points of all atoms. A subset without spread, as one atom has, has
/// the mean distance to each point, a standard deviation of 0 and a skewness of 0. An
/// empty subset has 12 moments of 0.
///
/// Returns `NUM_MOMENTS * (1 + subsets.len())` moments.
///
/// # Errors
///
/// [`Error::ZeroAtoms`] if `coords` is empty, and [`Error::AtomCountMismatch`] if
/// `subsets` index a different number of atoms than `coords` holds.
///
/// # Examples
///
/// Four atoms on a line, one unit apart: `cst` is the second atom, `fct` the first and
/// `ftf` the last. The first atom alone is 1.5, 1, 0 and 3 from them:
///
/// ```
/// use usr::moments::{AtomSubsets, calc_usrcat_moments};
///
/// let line = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
/// let subsets = AtomSubsets::new(vec![vec![0], vec![]], line.len())?;
/// let moments = calc_usrcat_moments(&line, &subsets)?;
/// assert_eq!(moments.len(), 36);
/// assert_eq!(moments[12..24], [1.5, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0]);
/// # Ok::<(), usr::Error>(())
/// ```
pub fn calc_usrcat_moments(coords: &[Point], subsets: &AtomSubsets) -> Result<Vec<f64>> {
    if coords.is_empty() {
        return Err(Error::ZeroAtoms {
            descriptor: "USRCAT",
        });
    }
    if coords.len() != subsets.num_atoms {
        return Err(Error::AtomCountMismatch {
            expected: subsets.num_atoms,
            actual: coords.len(),
        });
    }

    let points = find_reference_points(coords);
    let mut moments = Vec::with_capacity(NUM_MOMENTS * (1 + subsets.len()));
    moments.extend(calc_shape_block(coords, points));
    for subset in subsets.iter() {
        moments.extend(calc_feature_block(coords, subset, points));
    }

    Ok(moments)
}

/// Atom index sets, one per USRCAT block after the first, checked against a number of
/// atoms: every index is below it and none appears twice in a subset.
///
/// # Examples
///
/// ```
/// use usr::moments::AtomSubsets;
///
/// let subsets = AtomSubsets::new(vec![vec![0, 2], vec![]], 3)?;
/// assert_eq!(subsets.len(), 2);
/// assert!(AtomSubsets::new(vec![vec![3]], 3).is_err());
/// # Ok::<(), usr::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AtomSubsets {
    subsets: Vec<Vec<usize>>,
    num_atoms: usize,
}

impl AtomSubsets {
    /// Check `subsets` against `num_atoms` atoms.
    ///
    /// # Errors
    ///
    /// [`Error::SubsetIndexOutOfRange`] if an index is `num_atoms` or more, and
    /// [`Error::SubsetIndexRepeated`] if a subset holds an index twice.
    pub fn new(subsets: Vec<Vec<usize>>, num_atoms: usize) -> Result<Self> {
        let mut seen = vec![false; num_atoms];
        for (number, subset) in subsets.iter().enumerate() {
            seen.fill(false);
            for &index in subset {
                let Some(flag) = seen.get_mut(index) else {
                    return Err(Error::SubsetIndexOutOfRange {
                        subset: number,
                        index,
                        num_atoms,
                    });
                };
                if *flag {
                    return Err(Error::SubsetIndexRepeated {
                        subset: number,
                        index,
                    });
                }
                *flag = true;
            }
        }

        Ok(Self { subsets, num_atoms })
    }

    /// Return the number of subsets: the USRCAT blocks after the first.
    #[must_use]
    pub fn len(&self) -> usize {
        self.subsets.len()
    }

    /// Return whether there are no subsets, which leaves the USR moments alone.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.subsets.is_empty()
    }

    /// Return the number of atoms the subsets index.
    #[must_use]
    pub fn num_atoms(&self) -> usize {
        self.num_atoms
    }

    /// Iterate over the subsets, in block order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &[usize]> {
        self.subsets.iter().map(Vec::as_slice)
    }

    /// Return the subsets, giving up the check.
    #[must_use]
    pub fn into_inner(self) -> Vec<Vec<usize>> {
        self.subsets
    }
}

/// USR or USRCAT moments of many conformers, one row each.
///
/// Row `i` holds the moments of conformer `conformer` of the molecule named `title`.
/// A molecule with several conformers has several rows. Every row has the same number
/// of moments, the table's [`width`](Self::width): a positive multiple of
/// [`NUM_MOMENTS`], 12 for USR and [`NUM_USRCAT_MOMENTS`] for USRCAT.
///
/// The moments are stored in one flat, row-major `Vec<f64>`, the usual layout of a
/// dense two-dimensional array in Rust; [`rows`](Self::rows) slices it.
///
/// `==` compares moments as `f64`, so a table that holds a NaN moment is not equal to
/// itself.
///
/// # Examples
///
/// ```
/// use usr::moments::{MomentTable, NUM_MOMENTS};
///
/// let mut table = MomentTable::new(NUM_MOMENTS)?;
/// table.push_row("benzene", 0, &[0.0; NUM_MOMENTS])?;
/// assert_eq!(table.len(), 1);
/// assert_eq!(table.rows().next().unwrap().title, "benzene");
/// # Ok::<(), usr::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct MomentTable {
    titles: Vec<String>,
    conformers: Vec<usize>,
    moments: Vec<f64>,
    width: usize,
}

/// One row of a [`MomentTable`], borrowed from it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Row<'a> {
    /// The name of the molecule.
    pub title: &'a str,
    /// The conformer id.
    pub conformer: usize,
    /// The moments, [`MomentTable::width`] of them.
    pub moments: &'a [f64],
}

impl MomentTable {
    /// Return an empty table of `width` moments per row.
    ///
    /// # Errors
    ///
    /// [`Error::TableWidth`] unless `width` is a positive multiple of [`NUM_MOMENTS`].
    pub fn new(width: usize) -> Result<Self> {
        if width == 0 || !width.is_multiple_of(NUM_MOMENTS) {
            return Err(Error::TableWidth { width });
        }

        Ok(Self {
            titles: Vec::new(),
            conformers: Vec::new(),
            moments: Vec::new(),
            width,
        })
    }

    /// Append a row.
    ///
    /// # Errors
    ///
    /// [`Error::RowWidth`] unless `moments` holds [`width`](Self::width) values.
    pub fn push_row(
        &mut self,
        title: impl Into<String>,
        conformer: usize,
        moments: &[f64],
    ) -> Result<()> {
        if moments.len() != self.width {
            return Err(Error::RowWidth {
                expected: self.width,
                actual: moments.len(),
            });
        }
        self.titles.push(title.into());
        self.conformers.push(conformer);
        self.moments.extend_from_slice(moments);

        Ok(())
    }

    /// Return the number of rows.
    #[must_use]
    pub fn len(&self) -> usize {
        self.titles.len()
    }

    /// Return whether the table has no rows.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.titles.is_empty()
    }

    /// Return the number of moments per row.
    #[must_use]
    pub fn width(&self) -> usize {
        self.width
    }

    /// Return the row at `index`, if there is one.
    #[must_use]
    pub fn row(&self, index: usize) -> Option<Row<'_>> {
        let title = self.titles.get(index)?;
        let start = index * self.width;
        Some(Row {
            title,
            conformer: self.conformers[index],
            moments: &self.moments[start..start + self.width],
        })
    }

    /// Iterate over the rows, in order.
    pub fn rows(&self) -> impl ExactSizeIterator<Item = Row<'_>> + Clone {
        self.titles
            .iter()
            .zip(&self.conformers)
            .zip(self.moments.chunks_exact(self.width))
            .map(|((title, &conformer), moments)| Row {
                title,
                conformer,
                moments,
            })
    }

    /// Return the title of every row.
    #[must_use]
    pub fn titles(&self) -> &[String] {
        &self.titles
    }

    /// Return the conformer id of every row.
    #[must_use]
    pub fn conformers(&self) -> &[usize] {
        &self.conformers
    }

    /// Return the moments of every row, row after row: `len() * width()` values.
    #[must_use]
    pub fn moments(&self) -> &[f64] {
        &self.moments
    }
}
