//! Element labels: stripping atom names to element symbols and grouping atoms by element.

use std::collections::BTreeMap;

pub(crate) fn strip_label(label: &str) -> String {
    let end = label
        .char_indices()
        .nth(
            if label.chars().nth(1).is_some_and(|c| c.is_ascii_lowercase()) {
                2
            } else {
                1
            },
        )
        .map_or(label.len(), |(i, _)| i);

    label[..end].to_string()
}

pub(crate) fn strip_all_labels(labels: &[String]) -> Vec<String> {
    labels.iter().map(|l| strip_label(l)).collect()
}

/// Splits an array of points A and labels L given the different labels of L
///
/// ["Cl", "Cl2", "O"] -> ["Cl", "Cl"], ["O",]
///
/// `BTreeMap` keeps the group order fixed across runs.
fn split_by_atoms(labels: &[String]) -> BTreeMap<String, Vec<usize>> {
    let mut result: BTreeMap<String, Vec<usize>> = BTreeMap::new();

    for (i, label) in labels.iter().enumerate() {
        result
            .entry(label.clone()) // Get the entry for the element
            .or_default() // If element is not present, insert an empty Vec<>
            .push(i); // Push the Vector3 to the first element.
    }
    result
}

/// Precomputes the index groups `best_permutation_multiple_atoms` restricts its search to.
pub(crate) fn group_by_label(labels: &[String]) -> Vec<Vec<usize>> {
    split_by_atoms(labels).into_values().collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn label_groups_come_out_in_label_order() {
        let labels: Vec<String> = ["O", "N", "Cl", "N"]
            .iter()
            .map(|l| l.to_string())
            .collect();
        assert_eq!(group_by_label(&labels), vec![vec![2], vec![1, 3], vec![0]]);
    }
}
