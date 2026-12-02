use itertools::Itertools;
use nalgebra::{Matrix3, Vector3};
use std::time::Instant;

use crate::geometry::{center_and_normalise, normalise, rotation_matrix};
use crate::matching::{assignment::best_permutation, automorphism::*, linalg::*, permutations::*};

/// Brute-force search all n! automorphisms of a Reference Shape. Expects centered and normalised coordinates to work.
fn naive_find_automorphism(points: &[Vector3<f64>]) -> Vec<Vec<usize>> {
    // Expects centered and normalized coordinates.
    let n = points.len();
    let mut automorphisms: Vec<Vec<usize>> = Vec::new();

    for perm in (0..n).permutations(n) {
        // Build the reordered point set using this permutation:
        let reordered: Vec<Vector3<f64>> = perm.iter().map(|&p| points[p]).collect();

        let h = correlation_matrix(points, &reordered);
        let (_, a_i) = optimal_rotation(h);
        let s = shape_measure(&a_i, n);

        if s.abs() < 1e-6 {
            automorphisms.push(perm);
        }
    }
    automorphisms
}

/// Finds the best permutation by iterating all over the n! permutation list
/// but prunes by automorphisms using naive_find_automorphism.
fn best_permutation_brute_force(
    reference: &mut [Vector3<f64>],
    problem: &mut [Vector3<f64>],
) -> (f64, Vec<usize>) {
    let n = problem.len();
    debug_assert_eq!(n, reference.len());

    // Normalise inputs
    center_and_normalise(reference);
    center_and_normalise(problem);

    let mut best_s = f64::INFINITY;
    let mut best_perm: Vec<usize> = Vec::new();

    let naive_start = Instant::now();
    let ref_automorphisms: Vec<Vec<usize>> = naive_find_automorphism(reference);
    let naive_time = naive_start.elapsed();
    println!("naive time: {:?}", naive_time);
    let mut visited: std::collections::HashSet<Vec<usize>> = std::collections::HashSet::new();

    for perm in (0..n).permutations(n) {
        // Build the reordered point set using this permutation:
        let reordered: Vec<Vector3<f64>> = perm.iter().map(|&p| reference[p]).collect();

        // If this permutation of the reference shape is an automorphism of a visited order, skip it.
        if visited.contains(&perm) {
            continue;
        }

        // Mark every permutation equivalent to this one (perm composed with
        // each automorphism) as visited, so we don't redo them later.
        for a in &ref_automorphisms {
            let equiv: Vec<usize> = (0..n).map(|i| a[perm[i]]).collect();
            visited.insert(equiv);
        }

        // Shape calculation
        let h = correlation_matrix(problem, &reordered);
        let (_, a_i) = optimal_rotation(h);
        let s = shape_measure(&a_i, n);

        if s < best_s {
            best_s = s;
            best_perm = perm;
        }
    }
    (best_s, best_perm)
}

#[test]
fn recovers_from_rotation() {
    let reference = [
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(2.0, 0.0, 1.0),
        Vector3::new(1.0, 1.0, 0.0),
        Vector3::new(1.0, 0.0, 1.0),
        Vector3::new(-0.0, 0.0, 1.0),
    ];

    let know_rotation = Matrix3::new(0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0);

    let rotated = reference
        .iter()
        .map(|&v| know_rotation * v)
        .collect::<Vec<_>>();

    let h = correlation_matrix(&reference, &rotated);
    let (recovered_r, _) = optimal_rotation(h);

    recovered_r
        .iter()
        .zip(know_rotation.iter())
        .for_each(|(r1, r2)| assert!((r1 - r2).abs() < 1e-10));
}

fn octahedron() -> [Vector3<f64>; 7] {
    [
        Vector3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, -1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(-1.0, 0.0, 0.0),
        Vector3::new(-0.0, -1.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    ]
}
#[test]
fn bnb_automorphisms_matches_naive() {
    let mut reference = octahedron();

    center_and_normalise(&mut reference);
    let mut bnb_automorphisms = find_automorphisms(&reference, true);
    let mut all_automorphisms = naive_find_automorphism(&reference);
    let perms = bnb_automorphisms.len();
    bnb_automorphisms.sort();
    all_automorphisms.sort();
    assert_eq!(perms, 48); // Finds all the 48 symmetry elements of the octahedron.
    assert_eq!(
        bnb_automorphisms,
        all_automorphisms,
        "Expected {:?}, found: {:?}",
        all_automorphisms.len(),
        bnb_automorphisms.len()
    );
}

fn noisy_square() -> Vec<Vector3<f64>> {
    vec![
        Vector3::new(-0.1, 0.05, 0.0),
        Vector3::new(0.95, 0.0, 0.1),
        Vector3::new(1.0, 0.90, 0.0),
        Vector3::new(0.05, 1.05, 0.0),
    ]
}

fn square() -> Vec<Vector3<f64>> {
    vec![
        Vector3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(1.0, 1.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
    ]
}

#[test]
fn automorphism_does_not_change_best_score() {
    let mut reference = square();
    let mut problem = [
        Vector3::new(0.1, 0.0, 0.0),
        Vector3::new(1.0, 0.1, 0.0),
        Vector3::new(0.0, 0.9, 0.0),
        Vector3::new(0.95, 1.0, 0.0),
    ]; // Noisy square.
    let (best_s, _) = best_permutation_brute_force(&mut reference, &mut problem);

    // Brute force all n! permutations.
    let n = reference.len();
    let mut true_best_s = f64::INFINITY;

    for perm in (0..n).permutations(n) {
        let reordered: Vec<Vector3<f64>> = perm.iter().map(|&p| reference[p]).collect();
        let h = correlation_matrix(&problem, &reordered);
        let (_, a_i) = optimal_rotation(h);
        let s = shape_measure(&a_i, n);
        if s < true_best_s {
            true_best_s = s;
        }
    }
    assert!(
        (best_s - true_best_s).abs() < 1e-9,
        "dedup changed the result: got {best_s}, expected {true_best_s}"
    );
}

#[test]
fn branch_and_bound_matches_brute_force_results() {
    let mut reference = square();
    let mut problem = [
        Vector3::new(0.1, 0.0, 0.0),
        Vector3::new(1.0, 0.1, 0.0),
        Vector3::new(0.0, 0.9, 0.0),
        Vector3::new(0.95, 1.0, 0.0),
    ]; // Noisy square.

    let (s_bf, _) = best_permutation_brute_force(&mut reference, &mut problem);
    let (s_bnb, _, _, _) = find_best_permutation(&mut reference, &mut problem, false); // square() has no centre point

    assert!(
        (s_bf - s_bnb).abs() < 1e-10,
        "true optimal value was pruned. Expected {s_bf}, found {s_bnb}."
    )
}

#[test]
fn bnb_matches_bf_matches_shape21_hard() {
    let mut problem = [
        // Coordinates from refined FeHS dataset.
        Vector3::new(4.92991, 10.3899, 12.9237),
        Vector3::new(6.20468, 10.6922, 14.7747),
        Vector3::new(5.00034, 8.51382, 13.9503),
        Vector3::new(6.80263, 10.0749, 11.7725),
        Vector3::new(5.47238, 12.2809, 12.1201),
        Vector3::new(3.30536, 11.3249, 13.862),
        Vector3::new(3.74731, 9.47729, 11.4687),
    ];

    let mut reference = octahedron();

    let shape21_result = 2.109;

    let (s_bf, _) = best_permutation_brute_force(&mut reference, &mut problem);
    let (s_bnb, _, _, _) = find_best_permutation(&mut reference, &mut problem, true); // octahedron() has centre first

    assert!(
        (s_bf - s_bnb).abs() < 1e-10,
        "true optimal value was pruned. Expected {s_bf}, found {s_bnb}."
    );
    assert!(
        (s_bnb - shape21_result).abs() < 1e-3,
        "Calculation doesn't match SHAPE 2.1 output: Expected {shape21_result}, found {s_bnb}."
    )
}

// REVIEW-CUT: asserts wall-clock time (AGENTS.md forbids it); its SHAPE 2.1 check repeats bnb_matches_bf_matches_shape21_hard.
#[test]
fn bnb_is_faster_than_bf() {
    let problem = [
        // From Eu7 dataset.
        Vector3::new(5.44844, 5.38278, 7.85016),
        Vector3::new(6.16348, 8.57381, 7.75539),
        Vector3::new(4.83935, 2.1473, 8.09115),
        Vector3::new(2.93143, 5.57194, 8.26729),
        Vector3::new(7.99552, 5.18822, 8.38373),
        Vector3::new(5.22877, 5.61787, 10.3971),
        Vector3::new(4.39975, 6.62039, 5.71296),
        Vector3::new(6.48067, 4.00061, 5.84709),
    ];

    let reference = [
        // Capped trigonal prism
        Vector3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(0.68689018, 0.68689018, 0.23741035),
        Vector3::new(-0.68689018, 0.68689018, 0.23741035),
        Vector3::new(0.68689018, -0.68689018, 0.23741035),
        Vector3::new(-0.68689018, -0.68689018, 0.23741035),
        Vector3::new(0.61748904, 0.0, -0.78657949),
        Vector3::new(-0.61748904, 0.0, -0.78657949),
    ];

    let mut ref_bf = reference;
    let mut prob_bf = problem;

    let shape21_result = 2.630;

    let start_bf = Instant::now();
    let (s_bf, _) = best_permutation_brute_force(&mut ref_bf, &mut prob_bf);
    let time_bf = start_bf.elapsed();

    let mut ref_bnb = reference;
    let mut prob_bnb = problem;

    let start_bnb = Instant::now();
    let (s_bnb, _, _, _) = find_best_permutation(&mut ref_bnb, &mut prob_bnb, true); // capped trigonal prism has centre first
    let time_bnb = start_bnb.elapsed();

    assert!(
        (s_bf - s_bnb).abs() < 1e-10,
        "true optimal value was pruned. Expected {s_bf}, found {s_bnb}."
    );
    assert!(
        (s_bnb - shape21_result).abs() < 1e-3,
        "Calculation doesn't match SHAPE 2.1 output: Expected {shape21_result}, found {s_bnb}."
    );

    println!("Brute force: {:?}, Branch & bound: {:?}", time_bf, time_bnb);
    assert!(
        time_bnb < time_bf,
        "expected B&B to be faster: bf={:?}, bnb={:?}",
        time_bf,
        time_bnb
    );
}

#[test]
fn strain_12_point_test() {
    let mut problem = [
        // 11 coordinate Lanthanum complex
        Vector3::new(4.95508, 11.3487, 7.16088),
        Vector3::new(5.71619, 10.8511, 9.51126),
        Vector3::new(2.62287, 11.6697, 8.08526),
        Vector3::new(5.03435, 13.813, 6.40506),
        Vector3::new(5.95314, 11.5481, 4.72175),
        Vector3::new(4.64156, 13.2917, 8.93972),
        Vector3::new(5.48014, 8.89859, 6.26662),
        Vector3::new(3.88241, 9.16413, 8.32509),
        Vector3::new(3.27692, 12.3607, 5.2059),
        Vector3::new(3.09533, 9.74408, 5.83297),
        Vector3::new(7.15277, 12.9425, 7.81747),
        Vector3::new(7.65921, 10.4947, 6.88486),
    ];

    let mut reference = [
        Vector3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.5),
        Vector3::new(0.80901699, 0.58778525, -0.5),
        Vector3::new(0.30901699, 0.95105652, 0.5),
        Vector3::new(-0.30901699, 0.95105652, -0.5),
        Vector3::new(-0.80901699, 0.58778525, 0.5),
        Vector3::new(-1.0, 0.0, -0.5),
        Vector3::new(-0.80901699, -0.58778525, 0.5),
        Vector3::new(-0.30901699, -0.95105652, -0.5),
        Vector3::new(0.30901699, -0.95105652, 0.5),
        Vector3::new(0.80901699, -0.58778525, -0.5),
        Vector3::new(0.0, 0.0, -1.11803399),
    ];

    let start = Instant::now();
    let (s, _, _, _) = find_best_permutation(&mut reference, &mut problem, true); // metal centre first in both arrays
    let time = start.elapsed();
    println!("Find Optimal Permutation Time: {:?}", time);

    let shape21_result = 7.288;

    assert!(
        (s - shape21_result).abs() < 1e-3,
        "Calculation doesn't match SHAPE 2.1. Expected: {shape21_result}, found {s}."
    );
}

#[test]
fn can_reconstruct_original() {
    let mut reference = noisy_square();

    // Rotation of 90-deg in z-axis
    let rotation = Matrix3::new(0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0);

    let translation = Vector3::new(2.0, 0.0, 0.0);

    let mut problem: Vec<Vector3<f64>> = reference
        .iter()
        .map(|p| rotation * p + translation)
        .collect();

    let (s, best_perm, reconstructed, rot_mat) =
        find_best_permutation(&mut reference, &mut problem, false); // noisy_square() has no centre point

    println!("s = {s}");
    println!("best_perm = {:?}", best_perm);
    assert_eq!(best_perm, vec![0, 1, 2, 3]);
    assert!(s.abs() < 1e-6, "expected low CShM, got {s}");

    println!("known rotation:\n{}", rotation);
    println!("best_rot_matrix:\n{:.2}", rot_mat);
    println!("best_rot_matrix^T:\n{:.2}", rot_mat.transpose());

    // reconstructed[i] should now match the ORIGINAL problem[i] (before
    // find_best_permutation mutated it via center_and_normalise).
    // Recompute the original problem here since `problem` was mutated in place:
    let original_problem: Vec<Vector3<f64>> = noisy_square()
        .iter() // see note below
        .map(|p| rotation * p + translation)
        .collect();

    for (rec, orig) in reconstructed.iter().zip(original_problem.iter()) {
        assert!(
            (rec - orig).norm() < 1e-6,
            "mismatch: {:?} vs {:?}",
            rec,
            orig
        );
    }
}

#[test]
fn can_rotate_and_assign() {
    let mut shape: Vec<Vector3<f64>> = octahedron().to_vec();
    normalise(&mut shape);

    let axis = Vector3::new(0.0, 0.0, 1.0);
    let angle = 85.0; // Approximate C4 rotation.

    let rot_mat = rotation_matrix(axis, angle);

    let rotated: Vec<Vector3<f64>> = shape
        .iter()
        .map(|v| rot_mat * *v)
        .collect::<Vec<Vector3<f64>>>();

    let perm = best_permutation(&shape, rotated.as_slice());
    let expected_perm = vec![0, 1, 3, 4, 5, 2, 6];

    assert_eq!(perm, expected_perm)
}
