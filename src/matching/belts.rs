//! Belt matching: a heuristic vertex pairing for large CN (PLAN.md measure 21, steps 1–5).

use crate::geometry::{center_and_normalise, perpendicular_frame};
use itertools::Itertools;
use nalgebra::{Matrix3, Vector3};
use std::f64::consts::TAU;

/// Height tolerance between vertices of one layer, as a fraction of the RMS radius.
const LAYER_TOL: f64 = 1e-3;

/// Vector to flip candidate axes for belt separation. If vector points away from this vector,
/// it is flipped. The number is chosen at random so no axis is perpendicular to it.
const SIGN: Vector3<f64> = Vector3::new(0.3, 0.5, 0.81);

/// Search knobs: scan directions, assignments kept after ranking, permutations repaired.
pub(crate) struct BeltSettings {
    pub directions: usize,
    pub keep: usize,
    pub repair: usize,
}

impl Default for BeltSettings {
    fn default() -> Self {
        Self {
            directions: 200,
            keep: 8,
            repair: 3,
        }
    }
}

/// A reference shape cut into height layers along its belt axis. The centre is not included.
pub(crate) struct ReferenceBelts {
    pub axis: Vector3<f64>,
    /// Vertex indices per layer, top down, each sorted by azimuth.
    pub layers: Vec<Vec<usize>>,
    /// Azimuths of `layers`, measured from the first vertex of the largest layer.
    pub azimuths: Vec<Vec<f64>>,
    /// Index of the largest layer (the first one on ties).
    pub largest: usize,
}

impl ReferenceBelts {
    /// Step 1 for `vertices` (centre excluded), re-centred and normalized first.
    pub(crate) fn new(shape_vertices: &[Vector3<f64>]) -> Self {
        let mut vertices = shape_vertices.to_vec();
        center_and_normalise(&mut vertices);
        let (axis, layers) = belt_axis(&vertices);

        let (x, y) = perpendicular_frame(&axis);

        let largest = (0..layers.len()) // Find the key of the largest layer
            .rev()
            .max_by_key(|&b| layers[b].len())
            .unwrap_or(0);


        // The first point of the largest layer is used as a reference angle.
        let reference_point = vertices[layers[largest][0]];
        let zero_angle = reference_point.dot(&y).atan2(reference_point.dot(&x));
        // For each point in the shape, calculate its angle in reference to the zero_angle
        let angles: Vec<f64> = vertices
            .iter()
            .map(|p| (p.dot(&y).atan2(p.dot(&x)) - zero_angle).rem_euclid(TAU))
            .collect();

        // Sort the vertices inside each layer by angles
        let layers: Vec<Vec<usize>> = layers
            .into_iter()
            .map(|mut l| {
                l.sort_by(|&i, &j| angles[i].total_cmp(&angles[j]));
                l
            })
            .collect();

        // Store the angles of the points.
        let azimuths = layers
            .iter()
            .map(|l| l.iter().map(|&k| angles[k]).collect())
            .collect();

        Self {
            axis,
            layers,
            azimuths,
            largest,
        }
    }
}

/// Returns the best belt axis for a given shape and the IDs of the layers in groups.
/// The best axis minimizes the number of layers and
/// has the centroid of each layer in its axis.
///
/// If no axis that meets that criteria is found, returns `(Vector3::z(), layers)`
fn belt_axis(shape: &[Vector3<f64>]) -> (Vector3<f64>, Vec<Vec<usize>>) {
    let mut best_axis: Option<(Vector3<f64>, Vec<Vec<usize>>)> = None;
    let mut heights: Vec<f64> = Vec::with_capacity(shape.len());

    for axis in candidate_axes(shape) {
        // Count the layers the axis will produce
        let n = layer_count(shape, &axis, &mut heights);

        // If we have already found an axis with as few or fewer layers, skip this candidate
        if best_axis.as_ref().is_some_and(|(_, b)| n >= b.len()) {
            continue;
        }
        // Build the layers of the current candidate
        let layers = height_layers(shape, &axis);
        // Centred is the condition that all points in a belt have the centroid along the axis.
        let centered = layers.iter().all(|l| {
            let sum: Vector3<f64> = l.iter().map(|&k| shape[k]).sum();
            let tol = LAYER_TOL * l.len() as f64;
            sum.cross(&axis).norm_squared() < tol * tol
        });
        if centered {
            best_axis = Some((axis, layers));
        }
    }

    best_axis.map_or((Vector3::z(), height_layers(shape, &Vector3::z())), |(axis, layers)| (axis, layers))
}


/// Returns the number of layers an `axis` will give on a given `shape` without building the layer indices.
fn layer_count(shape: &[Vector3<f64>], axis: &Vector3<f64>, heights: &mut Vec<f64>) -> usize {
    heights.clear();
    heights.extend(shape.iter().map(|p| p.dot(axis)));
    heights.sort_unstable_by(|a, b| b.total_cmp(a));
    1 + heights
        .windows(2)
        .filter(|w| w[0] - w[1] >= LAYER_TOL)
        .count()
}

/// Returns a collection of potential high symmetry axes for a given shape Q.
///
/// Vertices are of 3 types: Vectors along 1 vertex; Vectors along the middle point of two
/// vertices (edges + others); Vectors along the normal of three vertices (faces + others)
///
/// Vectors are deduplicated at 1e-6 and oriented along the same direction of SIGN
fn candidate_axes(shape: &[Vector3<f64>]) -> Vec<Vector3<f64>> {
    let vertices = shape.iter().copied();
    let midpoints = shape.iter().array_combinations().map(|[p, q]| p + q);
    let ring_normals = shape
        .iter()
        .array_combinations()
        .map(|[p, q, r]| (p - r).cross(&(q - r)));

    let mut keys: Vec<[i64; 3]> = vertices // Chain the three types of axes into one iterator
        .chain(midpoints)
        .chain(ring_normals)
        // Filter if the norm is very small, else compute the norm
        .filter_map(|d| d.try_normalize(1e-6))
        // Flip them if they point away from SIGN
        .map(|d| if d.dot(&SIGN) < 0.0 { -d } else { d })
        // Map them to Integer grid
        .map(|d| [d.x, d.y, d.z].map(|c| (c * 1e6).round() as i64))
        .collect();

    keys.sort_unstable(); // Sort the integer list and deduplicate them
    keys.dedup();
    // Turn them again into Vector3<f64> and return the values.
    keys.into_iter()
        .map(|k| Vector3::new(k[0] as f64, k[1] as f64, k[2] as f64).normalize())
        .collect()
}

/// Indices of a shape `Q` grouped by height in layers within `LAYER_TOL` along an axis `a`.
fn height_layers(shape: &[Vector3<f64>], candidate_axis: &Vector3<f64>) -> Vec<Vec<usize>> {
    // (index, height) vector for each point in the shape
    let mut vertices_by_height: Vec<(usize, f64)> = shape
        .iter()
        .map(|p| p.dot(candidate_axis))
        .enumerate()
        .collect();
    // Sort by descending order
    vertices_by_height.sort_by(|(_, hi), (_, hj)| hj.total_cmp(hi));

    //
    let mut layers: Vec<Vec<usize>> = Vec::new();
    let mut previous_height = f64::INFINITY;

    for (index, height) in vertices_by_height {
        // If the layers are not too close in height then create a new layer
        if previous_height - height >= LAYER_TOL {
            layers.push(Vec::new())
        }
        layers.last_mut().unwrap().push(index);
        previous_height = height
    }
    layers
}

/// Step 3: Polynator's cost of a layer assignment (flat, round layers on one axis).
fn layer_cost(_groups: &[Vec<Vector3<f64>>]) -> f64 {
    unimplemented!("step 3")
}

/// Step 4: the axis through the problem's layer centroids, `fallback` when they coincide.
fn layer_axis(_groups: &[Vec<Vector3<f64>>], _fallback: &Vector3<f64>) -> Vector3<f64> {
    unimplemented!("step 4")
}

/// Step 5: pairwise swaps from `first` on, kept while they lower S. Returns the repaired S.
fn swap_repair(
    _problem: &[Vector3<f64>],
    _reference: &[Vector3<f64>],
    _perm: &mut [usize],
    _first: usize,
) -> f64 {
    unimplemented!("step 5")
}

/// Steps 2–5: heuristic best pairing of `problem` to `reference`, centre pinned with
/// `has_centre`. Returns S, the permutation and the rotation; S is an upper bound on the CShM.
pub(crate) fn belt_match(
    _problem: &[Vector3<f64>],
    _reference: &[Vector3<f64>],
    _has_centre: bool,
    _settings: &BeltSettings,
) -> (f64, Vec<usize>, Matrix3<f64>) {
    unimplemented!("steps 2–5")
}
