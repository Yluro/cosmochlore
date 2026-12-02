//! Direction samplings shared by the orientation searches.

use nalgebra::Vector3;
use std::f64::consts::PI;

/// Spreads `n` unit vectors evenly over the upper hemisphere (z >= 0) with a Fibonacci
/// lattice. Each one is a candidate direction for the structure's principal symmetry axis.
///
/// Returns `n` candidate z-axes as Vec<Vector3<f64>>
pub(crate) fn fibonacci_hemisphere(n: usize) -> Vec<Vector3<f64>> {
    if n == 0 {
        return vec![Vector3::z()];
    }

    let golden_angle: f64 = PI * (3.0 - 5.0f64.sqrt());

    (0..n)
        .map(|i| {
            // z runs from 1 (the pole) down to 1/n, stopping short of the equator, where a
            // sample and its antipode would seed the same axis twice.
            let z = 1.0 - i as f64 / n as f64;
            let r = (1.0 - z * z).sqrt();
            let theta = golden_angle * i as f64;

            Vector3::new(r * theta.cos(), r * theta.sin(), z)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fibonacci_hemisphere_samples_unit_vectors_on_the_upper_hemisphere() {
        let directions = fibonacci_hemisphere(20);

        assert_eq!(directions.len(), 20);
        assert!(
            (directions[0] - Vector3::z()).norm() < 1e-12,
            "the pole should be the first sample, got {}",
            directions[0]
        );
        for d in &directions {
            assert!((d.norm() - 1.0).abs() < 1e-12, "not a unit vector: {d}");
            assert!(d.z > 0.0, "sample below the equator: {d}");
        }
    }
}
