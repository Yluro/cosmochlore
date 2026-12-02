#![cfg(test)]
use crate::cshm::lookup;
use crate::xyz::{Atom, Structure};
use nalgebra::Vector3;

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
