//! Tests for the USR and USRCAT moments of coordinates and tables.
//!
//! Ports `tests/unit/test_moments.py`. The tests on molecules are in `molecule.rs`.
//! Python tests that check run-time guards the Rust types make unnecessary are not
//! ported; each is named where its counterpart would be:
//!
//! - `test_coordinates_in_another_shape_are_refused` (6 cases): a conformer is a
//!   `&[[f64; 3]]`, so coordinates of another shape do not compile.
//! - `test_a_boolean_atom_index_is_refused` (2 cases) and the `-1` cases of the subset
//!   tests: indices are `usize`, which has neither booleans nor negative values.
//! - `test_a_table_refuses_other_numbers_of_moments` with the shape `(12,)`: a table
//!   is built from a width, never from a one-dimensional array.
//! - `test_zero_conformers_give_zero_usrcat_rows`: the functions take one conformer,
//!   so zero conformers are an empty iterator, which maps to zero rows; the molecule
//!   test `a_molecule_without_conformers_has_no_usrcat_rows` covers the molecule case.

mod common;

use common::assert_close;
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rstest::rstest;
use usr::Error;
use usr::moments::{
    AtomSubsets, MomentTable, NUM_MOMENTS, Point, calc_usr_moments, calc_usrcat_moments,
};

/// Return the distance between two points, written out, for the oracles.
fn measure(p: &[f64], q: &[f64]) -> f64 {
    let mut total = 0.0;
    for axis in 0..3 {
        total += (p[axis] - q[axis]) * (p[axis] - q[axis]);
    }
    total.sqrt()
}

/// Return the position of the first smallest (`largest = false`) or largest value.
fn locate_first_extreme(values: &[f64], largest: bool) -> usize {
    let mut position = 0;
    for index in 1..values.len() {
        if (largest && values[index] > values[position])
            || (!largest && values[index] < values[position])
        {
            position = index;
        }
    }
    position
}

/// Return the four reference points of `points`, from the definitions.
fn locate_references(points: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let count = points.len() as f64;
    let mut centroid = vec![0.0; 3];
    for axis in 0..3 {
        for point in points {
            centroid[axis] += point[axis];
        }
        centroid[axis] /= count;
    }
    let to_centroid: Vec<f64> = points.iter().map(|p| measure(p, &centroid)).collect();
    let closest = points[locate_first_extreme(&to_centroid, false)].clone();
    let farthest = points[locate_first_extreme(&to_centroid, true)].clone();
    let to_farthest: Vec<f64> = points.iter().map(|p| measure(p, &farthest)).collect();
    let farthest_from_farthest = points[locate_first_extreme(&to_farthest, true)].clone();

    vec![centroid, closest, farthest, farthest_from_farthest]
}

/// Return the mean, standard deviation and cube root of the skewness of `values`.
fn summarise(values: &[f64]) -> Vec<f64> {
    let count = values.len() as f64;
    let mean = values.iter().sum::<f64>() / count;
    let mut second = 0.0;
    let mut third = 0.0;
    for value in values {
        second += (value - mean).powi(2);
        third += (value - mean).powi(3);
    }
    second /= count;
    third /= count;
    vec![mean, second.sqrt(), (third / second.powf(1.5)).cbrt()]
}

/// Return the USR moments of `points`, from the definitions.
///
/// The oracle for `calc_usr_moments`. It shares no code with it: nested `Vec`s,
/// index loops and the moment sums written out. A tie between reference atoms goes to
/// the first.
fn calc_moments_by_formula(points: &[Vec<f64>]) -> Vec<f64> {
    let mut moments = Vec::new();
    for reference in locate_references(points) {
        let distances: Vec<f64> = points.iter().map(|p| measure(p, &reference)).collect();
        moments.extend(summarise(&distances));
    }
    moments
}

/// Return the USRCAT moments of the atoms `subset` of `points`, from the definitions:
/// the reference points of all atoms, the distances of the subset alone.
fn calc_usrcat_block_by_formula(points: &[Vec<f64>], subset: &[usize]) -> Vec<f64> {
    let mut moments = Vec::new();
    for reference in locate_references(points) {
        let distances: Vec<f64> = subset
            .iter()
            .map(|&index| measure(&points[index], &reference))
            .collect();
        moments.extend(summarise(&distances));
    }
    moments
}

/// Return `count` seeded random points with coordinates in `[-scale, scale)`.
fn make_random_points(rng: &mut StdRng, count: usize, scale: f64) -> Vec<Point> {
    (0..count)
        .map(|_| std::array::from_fn(|_| rng.random_range(-scale..scale)))
        .collect()
}

/// Return points as the nested `Vec`s the oracles take.
fn convert_to_vecs(points: &[Point]) -> Vec<Vec<f64>> {
    points.iter().map(|point| point.to_vec()).collect()
}

/// Four atoms on the x axis at 0, 1, 2 and 3.
///
/// ctd is at 1.5, cst the atom at 1 (the lower index of a tie), fct the atom at 0 and
/// ftf the atom at 3.
const LINE: [Point; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [2.0, 0.0, 0.0],
    [3.0, 0.0, 0.0],
];

fn make_subsets(subsets: &[&[usize]], num_atoms: usize) -> AtomSubsets {
    AtomSubsets::new(subsets.iter().map(|s| s.to_vec()).collect(), num_atoms).unwrap()
}

/// Derived by hand for atoms at x = 0, 0 and 3.
///
/// ctd is x = 1, so its distances are 1, 1, 2: mean 4/3, variance 2/9, third central
/// moment 2/27 and skewness 1/sqrt(2). cst is the first atom (distances 0, 0, 3: mean
/// 1, variance 2, skewness 1/sqrt(2)); fct is the third (3, 3, 0: mean 2, variance 2,
/// skewness -1/sqrt(2)); ftf is the first again. The cube root of 1/sqrt(2) is
/// 2^(-1/6).
#[test]
fn three_collinear_atoms_have_the_hand_derived_moments() {
    let coords = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
    let root = 2f64.powf(-1.0 / 6.0);
    let sqrt2 = 2f64.sqrt();
    let expected = [
        4.0 / 3.0,
        sqrt2 / 3.0,
        root,
        1.0,
        sqrt2,
        root,
        2.0,
        sqrt2,
        -root,
        1.0,
        sqrt2,
        root,
    ];

    assert_close(&calc_usr_moments(&coords).unwrap(), &expected, 1e-14, 0.0);
}

/// Derived by hand: the centroid skewness is 0/0, so the moment is NaN.
///
/// The vertices are alternate corners of the cube of side 2 centred on the origin, so
/// every vertex is sqrt(3) from the centroid. Every other reference point is a vertex,
/// whose distances are 0 once and 2*sqrt(2) three times: mean 3*sqrt(2)/2, standard
/// deviation sqrt(6)/2, and skewness -2/sqrt(3), whose cube root is
/// -(2/sqrt(3))^(1/3).
#[test]
fn a_regular_tetrahedron_has_an_undefined_centroid_skewness() {
    let coords = [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
    ];
    let vertex = [
        3.0 * 2f64.sqrt() / 2.0,
        6f64.sqrt() / 2.0,
        -(2.0 / 3f64.sqrt()).cbrt(),
    ];

    let moments = calc_usr_moments(&coords).unwrap();

    assert_close(&moments[..2], &[3f64.sqrt(), 0.0], 0.0, 1e-14);
    assert!(moments[2].is_nan());
    assert_close(&moments[3..], &vertex.repeat(3), 1e-14, 0.0);
}

/// Derived by hand: every distance is 0, so each skewness is 0/0.
#[test]
fn a_single_atom_has_zero_distances_and_undefined_skewness() {
    let moments = calc_usr_moments(&[[1.5, -2.0, 0.25]]).unwrap();

    for index in [0, 1, 3, 4, 6, 7, 9, 10] {
        assert_eq!(moments[index], 0.0);
    }
    for index in [2, 5, 8, 11] {
        assert!(moments[index].is_nan());
    }
}

/// Checked against a separate computation: `calc_moments_by_formula`.
///
/// That is a plain implementation of the definitions in a different style. The points
/// are seeded, drawn uniformly rather than from a normal distribution as in the
/// Python test, which needs no extra crate. Two summation orders round differently,
/// so the comparison has a tolerance.
#[test]
fn moments_of_random_conformers_agree_with_the_formula() {
    let mut rng = StdRng::seed_from_u64(7);
    for count in [3, 10, 50] {
        for _ in 0..5 {
            let coords = make_random_points(&mut rng, count, 8.0);

            let moments = calc_usr_moments(&coords).unwrap();

            assert_close(
                &moments,
                &calc_moments_by_formula(&convert_to_vecs(&coords)),
                1e-12,
                0.0,
            );
        }
    }
}

/// Checked against `calc_moments_by_formula`, which takes the first of a tie.
///
/// The centroid is the origin, and every squared distance is an integer, so ties are
/// exact. Atoms 1 and 5 tie as the closest to the centroid, 0 and 4 as the farthest,
/// and 3 and 5 as the farthest from atom 0. Swapping either pair of a tie changes the
/// moments, so each of cst, fct and ftf is pinned to the lower index.
#[test]
fn a_tie_between_reference_atoms_goes_to_the_lower_index() {
    let coords: Vec<Point> = [
        [-3, -1, 2],
        [-2, 1, -1],
        [2, -2, 0],
        [0, -1, -3],
        [2, 1, 3],
        [1, 2, -1],
    ]
    .iter()
    .map(|point| point.map(f64::from))
    .collect();
    let moments = calc_usr_moments(&coords).unwrap();

    assert_close(
        &moments,
        &calc_moments_by_formula(&convert_to_vecs(&coords)),
        1e-12,
        0.0,
    );
    for (first, second) in [(1, 5), (0, 4), (3, 5)] {
        let mut swapped = coords.clone();
        swapped.swap(first, second);
        let other = calc_usr_moments(&swapped).unwrap();
        assert!(
            moments
                .iter()
                .zip(other)
                .any(|(a, b)| (a - b).abs() > 1e-8 * a.abs().max(1.0)),
            "swapping {first} and {second} left the moments unchanged"
        );
    }
}

/// Rotate `point` by the unit quaternion `[w, x, y, z]`.
fn rotate(point: Point, quaternion: [f64; 4]) -> Point {
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let [scalar, axis @ ..] = quaternion;
    // p' = p + 2s (q x p) + 2 q x (q x p), for the vector part q of the quaternion.
    let twice_cross = cross(axis, point).map(|value| 2.0 * value);
    let outer = cross(axis, twice_cross);
    std::array::from_fn(|k| point[k] + scalar * twice_cross[k] + outer[k])
}

/// A random rotation comes from a seeded unit quaternion, so no linear-algebra crate
/// is needed. The Python test moves an aspirin conformer; seeded random points do the
/// same here without chemistry.
#[test]
fn moments_are_invariant_under_rotation_and_translation() {
    let mut rng = StdRng::seed_from_u64(11);
    let coords = make_random_points(&mut rng, 21, 4.0);
    let quaternion: [f64; 4] = std::array::from_fn(|_| rng.random_range(-1.0..1.0));
    let norm = quaternion
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    let quaternion = quaternion.map(|value| value / norm);
    let shift = [12.5, -3.0, 40.0];

    let moved: Vec<Point> = coords
        .iter()
        .map(|&point| {
            let rotated = rotate(point, quaternion);
            [
                rotated[0] + shift[0],
                rotated[1] + shift[1],
                rotated[2] + shift[2],
            ]
        })
        .collect();

    assert_close(
        &calc_usr_moments(&moved).unwrap(),
        &calc_usr_moments(&coords).unwrap(),
        1e-9,
        0.0,
    );
}

#[rstest]
#[case::usr("USR")]
#[case::usrcat("USRCAT")]
fn coordinates_of_zero_atoms_are_refused(#[case] descriptor: &str) {
    let error = if descriptor == "USR" {
        calc_usr_moments(&[]).unwrap_err()
    } else {
        calc_usrcat_moments(&[], &make_subsets(&[], 0)).unwrap_err()
    };

    assert!(matches!(error, Error::ZeroAtoms { .. }));
    assert_eq!(
        error.to_string(),
        format!("cannot calculate {descriptor} moments of zero atoms")
    );
}

/// In Python the three columns of a table could differ in length; here rows are
/// pushed whole, so the counterpart is a row of the wrong width.
#[test]
fn a_table_whose_columns_differ_in_length_is_refused() {
    let mut table = MomentTable::new(NUM_MOMENTS).unwrap();

    let error = table.push_row("a", 0, &[0.0; 11]).unwrap_err();

    assert!(matches!(error, Error::RowWidth { .. }));
    assert_eq!(
        error.to_string(),
        "this moment table holds 12 moments per row, not 11"
    );
    assert!(table.is_empty());
}

/// Derived by hand: the atom at 0 is 1.5, 1, 0 and 3 from ctd, cst, fct and ftf.
#[test]
fn a_one_atom_subset_has_its_distances_as_means_and_zero_spread() {
    let moments = calc_usrcat_moments(&LINE, &make_subsets(&[&[0]], 4)).unwrap();

    assert_eq!(
        moments[12..],
        [1.5, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0]
    );
}

/// Derived by hand for the atoms at 0 and 3.
///
/// From ctd both are 1.5 away: no spread, so the standard deviation and skewness are
/// 0. From cst they are 1 and 2: mean 1.5, deviation 0.5. From fct and ftf, 0 and 3:
/// mean 1.5, deviation 1.5. Two values have a third central moment of 0.
#[test]
fn a_two_atom_subset_has_the_hand_derived_moments() {
    let moments = calc_usrcat_moments(&LINE, &make_subsets(&[&[0, 3]], 4)).unwrap();

    assert_close(
        &moments[12..],
        &[1.5, 0.0, 0.0, 1.5, 0.5, 0.0, 1.5, 1.5, 0.0, 1.5, 1.5, 0.0],
        0.0,
        1e-12,
    );
}

#[test]
fn an_empty_subset_has_twelve_zero_moments() {
    let subsets = make_subsets(&[&[], &[1]], 4);
    for _conformer in 0..2 {
        let moments = calc_usrcat_moments(&LINE, &subsets).unwrap();

        assert_eq!(moments.len(), 36);
        assert_eq!(moments[12..24], [0.0; 12]);
    }
}

#[test]
fn the_first_usrcat_block_is_the_usr_moments() {
    let mut rng = StdRng::seed_from_u64(3);
    let subsets = make_subsets(&[&[0, 2, 4], &[1]], 9);
    for _conformer in 0..4 {
        let coords = make_random_points(&mut rng, 9, 6.0);

        let moments = calc_usrcat_moments(&coords, &subsets).unwrap();

        assert_eq!(moments[..12], calc_usr_moments(&coords).unwrap());
    }
}

/// Checked against a separate computation: `calc_usrcat_block_by_formula`.
///
/// The points are seeded and every subset has at least three atoms, so every
/// skewness is defined. Two summation orders round differently: a tolerance.
#[test]
fn usrcat_moments_of_random_conformers_agree_with_the_formula() {
    let mut rng = StdRng::seed_from_u64(5);
    let subsets: [Vec<usize>; 3] = [
        (0..20).step_by(2).collect(),
        vec![3, 7, 19],
        vec![1, 4, 5, 6, 18, 0],
    ];
    let checked = AtomSubsets::new(subsets.to_vec(), 20).unwrap();
    for _conformer in 0..5 {
        let coords = make_random_points(&mut rng, 20, 8.0);
        let points = convert_to_vecs(&coords);

        let moments = calc_usrcat_moments(&coords, &checked).unwrap();

        assert_close(
            &moments[..12],
            &calc_moments_by_formula(&points),
            1e-12,
            0.0,
        );
        for (number, subset) in subsets.iter().enumerate() {
            let block = &moments[12 * (number + 1)..12 * (number + 2)];
            assert_close(
                block,
                &calc_usrcat_block_by_formula(&points, subset),
                1e-12,
                0.0,
            );
        }
    }
}

#[rstest]
#[case::out_of_range(vec![vec![0], vec![4]], "subsets[1] holds the atom index 4, outside 0 to 3")]
#[case::repeated(vec![vec![0, 2, 0]], "subsets[0] holds the atom index 0 more than once")]
fn a_subset_with_an_invalid_index_is_refused(
    #[case] subsets: Vec<Vec<usize>>,
    #[case] message: &str,
) {
    let error = AtomSubsets::new(subsets, LINE.len()).unwrap_err();

    assert_eq!(error.to_string(), message);
}

/// New in the port: subsets checked for one molecule cannot be applied to the
/// coordinates of another.
#[test]
fn subsets_for_another_number_of_atoms_are_refused() {
    let error = calc_usrcat_moments(&LINE, &make_subsets(&[&[0]], 3)).unwrap_err();

    assert_eq!(
        error.to_string(),
        "the subsets index 3 atoms, but the coordinates hold 4"
    );
}

#[rstest]
#[case(24)]
#[case(60)]
fn a_table_accepts_any_positive_multiple_of_twelve_moments(#[case] width: usize) {
    let mut table = MomentTable::new(width).unwrap();
    table.push_row("a", 0, &vec![0.0; width]).unwrap();

    assert_eq!(table.width(), width);
    assert_eq!(table.rows().next().unwrap().moments.len(), width);
}

#[rstest]
#[case(11)]
#[case(0)]
#[case(13)]
fn a_table_refuses_other_numbers_of_moments(#[case] width: usize) {
    let error = MomentTable::new(width).unwrap_err();

    assert_eq!(
        error.to_string(),
        format!("a moment table holds a positive multiple of 12 moments per row, not {width}")
    );
}

/// Derived by hand: every distance is 0; USR leaves the skewness NaN, USRCAT 0.
#[test]
fn a_single_atom_has_a_usr_block_and_a_zero_feature_block() {
    let moments = calc_usrcat_moments(&[[1.0, 2.0, 3.0]], &make_subsets(&[&[0]], 1)).unwrap();

    for index in [2, 5, 8, 11] {
        assert!(moments[index].is_nan());
    }
    for index in [0, 1, 3, 4, 6, 7, 9, 10] {
        assert_eq!(moments[index], 0.0);
    }
    assert_eq!(moments[12..], [0.0; 12]);
}

#[test]
fn no_subsets_give_the_usr_moments_alone() {
    let moments = calc_usrcat_moments(&LINE, &make_subsets(&[], 4)).unwrap();

    assert_eq!(moments, calc_usr_moments(&LINE).unwrap());
}

/// New in the port: rows come back as they went in.
#[test]
fn a_table_returns_its_rows_in_order() {
    let mut table = MomentTable::new(NUM_MOMENTS).unwrap();
    table.push_row("a", 3, &[1.0; 12]).unwrap();
    table.push_row("b", 0, &[2.0; 12]).unwrap();

    let rows: Vec<_> = table
        .rows()
        .map(|row| (row.title, row.conformer, row.moments[0]))
        .collect();

    assert_eq!(rows, [("a", 3, 1.0), ("b", 0, 2.0)]);
    assert_eq!(table.row(1).unwrap().title, "b");
    assert!(table.row(2).is_none());
    assert_eq!(table.moments().len(), 24);
}
