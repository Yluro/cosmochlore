/// TESTS FOR CSHM MODULE
use nalgebra::Vector3;

use crate::cshm::lookup::*;
use crate::data::standard_shapes::*;
use crate::geometry::center_and_normalise;

#[test]
fn centre_and_normalises_correctly() {
    let mut points = Vec::from([
        Vector3::new(1.0, 0.0, 0.0), // Regular octahedron centered at 1 0 0
        Vector3::new(2.0, 0.0, 1.0),
        Vector3::new(1.0, 1.0, 0.0),
        Vector3::new(1.0, 0.0, 1.0),
        Vector3::new(-0.0, 0.0, 1.0),
        Vector3::new(1.0, -1.0, 0.0),
        Vector3::new(1.0, 0.0, -1.0),
    ]);

    center_and_normalise(&mut points);

    let mut centroid = [0.0; 3];

    for point in points.iter() {
        centroid[0] += point[0];
        centroid[1] += point[1];
        centroid[2] += point[2];
    }

    centroid[0] /= points.len() as f64;
    centroid[1] /= points.len() as f64;
    centroid[2] /= points.len() as f64;

    for point in centroid.iter() {
        assert!(point.abs() < 1e-10)
    }

    let mut s2: f64 = 0.0;
    for point in points.iter() {
        s2 += point[0] * point[0] + point[1] * point[1] + point[2] * point[2]
    }
    assert!((s2 - points.len() as f64).abs() < 1e-10);
}

#[test]
fn finds_correct_number_of_shapes() {
    let counts: Vec<usize> = BUILTIN_SHAPES
        .iter()
        .map(|(_, shapes)| shapes.len())
        .collect();

    let expected = vec![3, 4, 4, 5, 5, 7, 13, 13, 13, 7, 13, 1, 2, 1, 1];
    assert_eq!(counts, expected)
}

// REVIEW-CUT: the cshm golden prints every 6-vertex symbol and name; odis --full covers index lookup.
#[test]
fn matches_shape21_library() {
    let shapes = shape_by_vertex(12).unwrap();
    let result = shapes_by_index(shapes, &[12]).unwrap();

    assert_eq!(result[0].name, "Sphenomegacorona J88");
    assert_eq!(result[0].symbol, "JSPMC-12");

    let shapes = shape_by_vertex(6).unwrap();
    let result = shapes_by_index(shapes, &[0, 2]).unwrap();

    assert_eq!(result[0].name, "Hexagon");
    assert_eq!(result[1].symbol, "OC-6");
}

#[test]
fn error_on_bad_vertex_count() {
    let result = resolve_shapes(99, Some([0, 1].as_slice()));
    assert!(matches!(
        result,
        Err(ShapeLookupError::NoShapesForVertexCount(99))
    ));
}

#[test]
fn error_on_bad_index() {
    let result = resolve_shapes(6, Some([0, 1, 7].as_slice()));
    assert!(matches!(result, Err(ShapeLookupError::IndexOutOfBounds(7))));
}
