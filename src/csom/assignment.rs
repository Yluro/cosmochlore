use crate::matching::assignment::best_permutation;
use nalgebra::Vector3;

/// Hungarian matching of the atoms in `indices`, written into `pairing`.
/// With `has_centre`, atom `0` is pinned to itself.
fn assign_group(
    indices: &[usize],
    a: &[Vector3<f64>],
    b: &[Vector3<f64>],
    has_centre: bool,
    pairing: &mut [usize],
) {
    let (pinned, rest): (Vec<usize>, Vec<usize>) = if has_centre {
        indices.iter().copied().partition(|&i| i == 0)
    } else {
        (Vec::new(), indices.to_vec())
    };

    for i in pinned {
        pairing[i] = i;
    }

    if rest.is_empty() {
        return;
    }

    let a_subset: Vec<Vector3<f64>> = rest.iter().map(|&i| a[i]).collect();
    let b_subset: Vec<Vector3<f64>> = rest.iter().map(|&i| b[i]).collect();

    // `assignment` indexes into the subset; map it back through `rest`.
    let assignment = best_permutation(&a_subset, &b_subset);

    for (&i, &k) in rest.iter().zip(&assignment) {
        pairing[i] = rest[k];
    }
}

/// Min squared-distance matching of A to B within each label group.
///
/// Returns `pairing`: `a[i]` pairs with `b[pairing[i]]`. With `ignore_labels` the groups are
/// ignored, so `pairing[i]` may be another element. With `has_centre`, atom `0` is pinned.
pub fn best_permutation_multiple_atoms(
    a: &[Vector3<f64>],
    b: &[Vector3<f64>],
    groups: &[Vec<usize>],
    ignore_labels: bool,
    has_centre: bool,
) -> Vec<usize> {
    debug_assert_eq!(a.len(), b.len());

    let mut pairing = vec![0usize; a.len()];

    if ignore_labels {
        let all_indices: Vec<usize> = (0..a.len()).collect();
        assign_group(&all_indices, a, b, has_centre, &mut pairing);
    } else {
        for indices in groups {
            assign_group(indices, a, b, has_centre, &mut pairing);
        }
    }

    pairing
}
