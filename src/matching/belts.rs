//! Belt matching: a heuristic vertex pairing for large coordination numbers.

use crate::geometry::{center_and_normalise, perpendicular_frame};
use crate::math::gcd;
use itertools::Itertools;
use nalgebra::{Matrix3, Vector3};
use std::cmp::Reverse;
use std::f64::consts::TAU;

/// Height tolerance between vertices of one layer, as a fraction of the RMS radius.
const LAYER_TOL: f64 = 1e-3;

/// Tolerance retried when no axis passes at `LAYER_TOL`, for slightly distorted shapes.
const LOOSE_LAYER_TOL: f64 = 1e-2;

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
    /// Step 1 for `shape_vertices` (centre excluded), re-centred and normalized first.
    /// Expects Non-degenerate input coordinates.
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
            .map(|p| {
                let angle = (p.dot(&y).atan2(p.dot(&x)) - zero_angle).rem_euclid(TAU);
                // rem_euclid rounds a tiny negative angle up to TAU itself.
                if angle < TAU { angle } else { 0.0 }
            })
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

/// Returns the belt axis of a shape and its layers: the fewest layers with every layer centroid
/// on the axis, ranked by `layer_rank`. Retries at `LOOSE_LAYER_TOL`, then without centroids.
fn belt_axis(shape: &[Vector3<f64>]) -> (Vector3<f64>, Vec<Vec<usize>>) {
    let candidates = candidate_axes(shape);
    best_axis(shape, &candidates, LAYER_TOL, true)
        .or_else(|| best_axis(shape, &candidates, LOOSE_LAYER_TOL, true))
        .or_else(|| best_axis(shape, &candidates, LAYER_TOL, false))
        .unwrap_or_else(|| {
            (
                Vector3::z(),
                height_layers(shape, &Vector3::z(), LOOSE_LAYER_TOL),
            )
        })
}

/// Best ranked candidate axis at height tolerance `tol`. With `centred`, only axes that hold
/// every layer centroid within `tol` count.
fn best_axis(
    shape: &[Vector3<f64>],
    candidates: &[Vector3<f64>],
    tol: f64,
    centred: bool,
) -> Option<(Vector3<f64>, Vec<Vec<usize>>)> {
    let mut best: Option<(LayerRank, Vector3<f64>, Vec<Vec<usize>>)> = None;
    let mut heights: Vec<f64> = Vec::with_capacity(shape.len());

    for axis in candidates {
        // Count the layers the axis will produce
        let n = layer_count(shape, axis, tol, &mut heights);
        if best.as_ref().is_some_and(|(rank, _, _)| n > rank.0) {
            continue;
        }
        let layers = height_layers(shape, axis, tol);
        if centred && !centroids_on_axis(shape, &layers, axis, tol) {
            continue;
        }
        let rank = layer_rank(&layers);
        if best.as_ref().is_none_or(|(b, _, _)| rank < *b) {
            best = Some((rank, *axis, layers));
        }
    }
    best.map(|(_, axis, layers)| (axis, layers))
}

/// Layer count, then axis order, higher first (lower ranks win).
type LayerRank = (usize, Reverse<usize>);

/// Ranks layers: fewer first, then the higher axis order, estimated as the gcd of the ring sizes.
/// IC-12 takes its C5 axis (1/5/5/1) over a C3 (3/3/3/3), COC-12 its C4 (4/4/4) over a C3 (3/6/3).
fn layer_rank(layers: &[Vec<usize>]) -> LayerRank {
    let order = layers.iter().map(Vec::len).filter(|&n| n > 1).fold(0, gcd);
    (layers.len(), Reverse(order))
}

/// Whether the centroid of every layer lies within `tol` of `axis`.
fn centroids_on_axis(
    shape: &[Vector3<f64>],
    layers: &[Vec<usize>],
    axis: &Vector3<f64>,
    tol: f64,
) -> bool {
    layers.iter().all(|l| {
        let sum: Vector3<f64> = l.iter().map(|&k| shape[k]).sum();
        let centroid_tolerance = tol * l.len() as f64;
        sum.cross(axis).norm_squared() < centroid_tolerance * centroid_tolerance
    })
}

/// Returns the number of layers an `axis` gives on a `shape` without building the layers.
fn layer_count(
    shape: &[Vector3<f64>],
    axis: &Vector3<f64>,
    tol: f64,
    heights: &mut Vec<f64>,
) -> usize {
    heights.clear();
    heights.extend(shape.iter().map(|p| p.dot(axis)));
    heights.sort_unstable_by(|a, b| b.total_cmp(a));
    1 + heights.windows(2).filter(|w| w[0] - w[1] >= tol).count()
}

/// Returns a collection of potential high symmetry axes for a given shape Q.
///
/// Candidates are of 3 types: Vectors along 1 vertex; Vectors along the middle point of two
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

/// Indices of a shape grouped top down into layers of heights within `tol` along an axis.
fn height_layers(
    shape: &[Vector3<f64>],
    candidate_axis: &Vector3<f64>,
    tol: f64,
) -> Vec<Vec<usize>> {
    // (index, height) vector for each point in the shape
    let mut vertices_by_height: Vec<(usize, f64)> = shape
        .iter()
        .map(|p| p.dot(candidate_axis))
        .enumerate()
        .collect();
    // Sort by descending order
    vertices_by_height.sort_by(|(_, hi), (_, hj)| hj.total_cmp(hi));

    let mut layers: Vec<Vec<usize>> = Vec::new();
    let mut previous_height = f64::INFINITY;

    for (index, height) in vertices_by_height {
        // If the layers are not too close in height then create a new layer
        if previous_height - height >= tol {
            layers.push(Vec::new())
        }
        layers.last_mut().unwrap().push(index); // Push the vertex to the last layer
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
