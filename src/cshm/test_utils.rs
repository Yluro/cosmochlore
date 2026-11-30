#![cfg(test)]
use crate::cshm::linalg::*;
use crate::cshm::lookup;
use crate::geometry::center_and_normalise;
use crate::xyz::{Atom, Structure};
use itertools::Itertools;
use nalgebra::Vector3;
/// BRUTE FORCE FUNCTIONS USED FOR SANITY-CHECKS AND TESTING. NOT USING THEM IN FINAL BUILDS.
use std::time::Instant;

/// Brute-force search all n! automorphisms of a Reference Shape. Expects centered and normalised coordinates to work.
pub(crate) fn naive_find_automorphism(points: &[Vector3<f64>]) -> Vec<Vec<usize>> {
    // Expects centered and normalised coordinates.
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
pub(crate) fn best_permutation_brute_force(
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

/// The high-spin iron(II) complex of `tests/FeHS.xyz`, Fe first (label, [x, y, z] in Å).
pub const FEHS: [(&str, [f64; 3]); 7] = [
    ("Fe6", [4.93013, 10.3906, 12.9236]),
    ("N004", [6.21021, 10.6927, 14.7824]),
    ("N006", [4.99632, 8.50231, 13.9489]),
    ("N008", [6.81046, 10.0777, 11.7691]),
    ("N00B", [5.46476, 12.2907, 12.1187]),
    ("N00C", [3.30099, 11.3236, 13.8608]),
    ("N00D", [3.74774, 9.47633, 11.4653]),
];

/// A structure from `(label, [x, y, z])` rows, the first row being the centre.
pub fn structure_from_rows(rows: &[(&str, [f64; 3])]) -> Structure {
    let atom = |&(label, [x, y, z]): &(&str, [f64; 3])| Atom {
        label: label.to_string(),
        coords: Vector3::new(x, y, z),
    };
    Structure {
        centre: Some(atom(&rows[0])),
        ligands: rows[1..].iter().map(atom).collect(),
    }
}

/// Build a structure from a given reference shape vertices and index. Test-only helper.
#[cfg(test)]
pub fn structure_from_shape(vertices: u8, index: usize) -> Structure {
    let shape = lookup::resolve_shapes(vertices, Some(&[index]))
        .unwrap()
        .remove(0);
    Structure {
        centre: Some(Atom {
            label: "M".to_string(),
            coords: shape.centre,
        }),
        ligands: shape
            .vertices
            .iter()
            .map(|v| Atom {
                label: "L".to_string(),
                coords: *v,
            })
            .collect(),
    }
}
