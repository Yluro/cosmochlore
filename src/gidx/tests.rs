use crate::cshm::test_utils::{structure_from_rows, structure_from_shape};
use crate::geometry::{TETRAHEDRAL_ANGLE, angle_btw_vectors};
use crate::gidx::calc::calculate_gidx;
use crate::gidx::calc::tau6::trans_angles;
use crate::gidx::calc::tau8::{SA_DIHEDRAL, TD_PHI, TD_THETA, calc_cube_delta};
use crate::gidx::{GidxError, GidxResult, SquareFace};
use crate::xyz::{Atom, Structure};
use itertools::Itertools;
use nalgebra::Vector3;

/// Index of each built-in shape in its vertex-count list.
const SP_4: usize = 0;
const T_4: usize = 1;
const SS_4: usize = 2;
const V_TBPY_4: usize = 3;
const TBPY_5: usize = 2;
const SPY_5: usize = 3;
const HP_6: usize = 0;
const PPY_6: usize = 1;
const OC_6: usize = 2;
const TPR_6: usize = 3;
const JPPY_6: usize = 4;
const HBPY_8: usize = 2;
const CU_8: usize = 3;
const TDD_8: usize = 5;
const BTPR_8: usize = 9;

/// `(alpha, beta, tau4, tau4')` of a four-coordinate result.
fn four(result: &GidxResult) -> (f64, f64, f64, f64) {
    match *result {
        GidxResult::Four {
            alpha,
            beta,
            tau4,
            tau4_prime,
        } => (alpha, beta, tau4, tau4_prime),
        _ => panic!("expected a four-coordinate result"),
    }
}

/// `(alpha, beta, tau5)` of a five-coordinate result.
fn five(result: &GidxResult) -> (f64, f64, f64) {
    match *result {
        GidxResult::Five { alpha, beta, tau5 } => (alpha, beta, tau5),
        _ => panic!("expected a five-coordinate result"),
    }
}

/// `([alpha1, alpha2, alpha3], tau6, [gamma1, ..., gamma5], tau6')` of a six-coordinate result.
fn six(result: &GidxResult) -> ([f64; 3], f64, [f64; 5], f64) {
    match *result {
        GidxResult::Six {
            alpha1,
            alpha2,
            alpha3,
            tau6,
            gammas,
            tau6_prime,
            ..
        } => ([alpha1, alpha2, alpha3], tau6, gammas, tau6_prime),
        _ => panic!("expected a six-coordinate result"),
    }
}

/// `(faces, dihedral_a, dihedral_b, tau8', delta)` of an eight-coordinate result.
fn eight(result: &GidxResult) -> ([SquareFace; 2], f64, f64, f64, f64) {
    match *result {
        GidxResult::Eight {
            faces,
            dihedral_a,
            dihedral_b,
            tau8_prime,
            cube_delta,
            ..
        } => (faces, dihedral_a, dihedral_b, tau8_prime, cube_delta),
        _ => panic!("expected an eight-coordinate result"),
    }
}

/// A structure with the centre at the origin and the ligands at the given vectors.
fn structure_from_vectors(vectors: &[Vector3<f64>]) -> Structure {
    Structure {
        centre: Some(Atom {
            label: "M".to_string(),
            coords: Vector3::zeros(),
        }),
        ligands: vectors
            .iter()
            .map(|&coords| Atom {
                label: "L".to_string(),
                coords,
            })
            .collect(),
    }
}

/// Kepert's hard-sphere dodecahedron from its defining conditions (see `TD_THETA`).
fn hard_sphere_dodecahedron() -> Vec<Vector3<f64>> {
    let mut w = 0.64_f64;
    for _ in 0..50 {
        w -= (12.0 * w.powi(3) - 7.0 * w * w - 2.0 * w + 1.0) / (36.0 * w * w - 14.0 * w - 2.0);
    }
    let (c_a, c_b) = (w.sqrt(), (2.0 * w - 1.0) / w.sqrt());
    let (s_a, s_b) = ((1.0 - c_a * c_a).sqrt(), (1.0 - c_b * c_b).sqrt());

    vec![
        Vector3::new(-s_a, 0.0, c_a),
        Vector3::new(s_a, 0.0, c_a),
        Vector3::new(0.0, -s_b, c_b),
        Vector3::new(0.0, s_b, c_b),
        Vector3::new(-s_b, 0.0, -c_b),
        Vector3::new(s_b, 0.0, -c_b),
        Vector3::new(0.0, -s_a, -c_a),
        Vector3::new(0.0, s_a, -c_a),
    ]
}

/// The equal-edge square antiprism: tan²α = 2√2, the lower ring turned by 45°.
fn hard_sphere_antiprism() -> Vec<Vector3<f64>> {
    let alpha = (2.0 * 2.0_f64.sqrt()).sqrt().atan();
    let (s, c) = (alpha.sin(), alpha.cos());

    (0..4)
        .map(|k| {
            let azimuth = k as f64 * std::f64::consts::FRAC_PI_2;
            Vector3::new(s * azimuth.cos(), s * azimuth.sin(), c)
        })
        .chain((0..4).map(|k| {
            let azimuth = std::f64::consts::FRAC_PI_4 + k as f64 * std::f64::consts::FRAC_PI_2;
            Vector3::new(s * azimuth.cos(), s * azimuth.sin(), -c)
        }))
        .collect()
}

#[test]
fn tau4_and_tau4_prime_hit_the_ideal_anchors() {
    // (shape, alpha, beta, tau4, tau4'). The seesaw (beta = 180°) leaves only the first term
    // of tau4' and the trigonal pyramid (alpha = beta) only the second.
    let anchors = [
        (SP_4, 180.0, 180.0, 0.0, 0.0),
        (
            SS_4,
            90.0,
            180.0,
            90.0 / (360.0 - 2.0 * TETRAHEDRAL_ANGLE),
            90.0 / (360.0 - TETRAHEDRAL_ANGLE),
        ),
        (
            V_TBPY_4,
            120.0,
            120.0,
            120.0 / (360.0 - 2.0 * TETRAHEDRAL_ANGLE),
            60.0 / (180.0 - TETRAHEDRAL_ANGLE),
        ),
    ];
    for (index, alpha, beta, tau4, tau4_prime) in anchors {
        let result = four(&calculate_gidx(&structure_from_shape(4, index)).unwrap());

        assert!((result.0 - alpha).abs() < 1e-6, "shape {index} alpha");
        assert!((result.1 - beta).abs() < 1e-6, "shape {index} beta");
        assert!((result.2 - tau4).abs() < 1e-6, "shape {index} tau4");
        assert!((result.3 - tau4_prime).abs() < 1e-6, "shape {index} tau4'");
    }

    // Alternate cube corners give exactly 1; the paper's rounded 141° and 109.5° give 1.0004.
    let corners = [
        Vector3::new(1.0, 1.0, 1.0),
        Vector3::new(1.0, -1.0, -1.0),
        Vector3::new(-1.0, 1.0, -1.0),
        Vector3::new(-1.0, -1.0, 1.0),
    ];
    let (_, _, tau4, tau4_prime) =
        four(&calculate_gidx(&structure_from_vectors(&corners)).unwrap());
    assert!((tau4 - 1.0).abs() < 1e-12);
    assert!((tau4_prime - 1.0).abs() < 1e-12);
}

#[test]
fn tau5_hits_the_ideal_anchors_and_the_papers_cadmium() {
    // The square pyramid's two trans-basal angles are both arccos(-0.875) = 151.04°.
    let anchors = [
        (TBPY_5, 120.0, 180.0, 1.0),
        (SPY_5, 151.0442, 151.0442, 0.0),
    ];
    for (index, alpha, beta, tau5) in anchors {
        let result = five(&calculate_gidx(&structure_from_shape(5, index)).unwrap());

        assert!((result.0 - alpha).abs() < 1e-3, "shape {index} alpha");
        assert!((result.1 - beta).abs() < 1e-3, "shape {index} beta");
        assert!((result.2 - tau5).abs() < 1e-6, "shape {index} tau5");
    }

    // Cd1 of Stoeckli-Evans et al. (2025): 161.00° and 142.63°, tau5 = 0.31.
    let (alpha, beta, tau5) = five(&calculate_gidx(&structure_from_rows(&CD_ONCL3)).unwrap());
    assert!((alpha - 142.63).abs() < 1e-2);
    assert!((beta - 161.00).abs() < 1e-2);
    assert!((tau5 - 0.3063).abs() < 1e-4);
}

#[test]
fn tau6_and_tau6_prime_hit_the_anchors_and_the_literature() {
    // Five smallest angles: 60° hexagon, 72° pentagonal pyramids, 90° octahedron and
    // arccos(1/7) prism. Trans angles: 180° for the hexagon and octahedron, arccos(-5/7) prism.
    let prism_gamma = (1.0_f64 / 7.0).acos().to_degrees();
    let prism_trans = (-5.0_f64 / 7.0).acos().to_degrees();
    let anchors = [
        (HP_6, 60.0, 5.0 / 3.0, Some(0.0)),
        (PPY_6, 72.0, 1.0, None),
        (OC_6, 90.0, 0.0, Some(0.0)),
        (
            TPR_6,
            prism_gamma,
            (450.0 - 5.0 * prism_gamma) / 90.0,
            Some((540.0 - 3.0 * prism_trans) / 180.0),
        ),
        (JPPY_6, 72.0, 1.0, None),
    ];
    for (index, gamma, tau6_prime, tau6) in anchors {
        let result = six(&calculate_gidx(&structure_from_shape(6, index)).unwrap());

        for g in result.2 {
            assert!((g - gamma).abs() < 1e-3, "shape {index}: {g} vs {gamma}");
        }
        assert!((result.3 - tau6_prime).abs() < 1e-5, "shape {index} tau6'");
        if let Some(tau6) = tau6 {
            assert!((result.1 - tau6).abs() < 1e-3, "shape {index} tau6");
        }
    }

    // Cd2 of Stoeckli-Evans et al. (2025): trans angles 170.34, 161.49 and 159.61°, tau6 = 0.27.
    let (alphas, tau6, _, tau6_prime) =
        six(&calculate_gidx(&structure_from_rows(&CD_ONCL4)).unwrap());
    for (alpha, published) in alphas.iter().zip([170.34, 161.49, 159.61]) {
        assert!((alpha - published).abs() < 1e-2, "{alpha} vs {published}");
    }
    assert!((tau6 - 0.2698).abs() < 1e-4);
    assert!((tau6_prime - 0.4710).abs() < 1e-3);

    // The CSD sites, against independently computed values. The paper's tau6 (0, 0.06, 0.16,
    // 0.17, 0.73 for IQATAY Cd1-4 and ULESAH) are these rounded.
    for ((name, rows), (tau6, tau6_prime)) in CD6.iter().zip(CD6_VALUES) {
        let (_, computed, _, computed_prime) =
            six(&calculate_gidx(&structure_from_rows(rows)).unwrap());

        assert!((computed - tau6).abs() < 1e-3, "{name} tau6");
        assert!((computed_prime - tau6_prime).abs() < 1e-3, "{name} tau6'");
    }

    // The trans-angle pairing is the best of all 720 orderings on 50 pseudo-random sets.
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    };
    for _ in 0..50 {
        let vectors: Vec<Vector3<f64>> = (0..6)
            .map(|_| Vector3::new(next(), next(), next()) + Vector3::new(0.1, 0.0, 0.0))
            .collect();
        let brute_force = (0..6)
            .permutations(6)
            .map(|p| {
                angle_btw_vectors(vectors[p[0]], vectors[p[1]])
                    + angle_btw_vectors(vectors[p[2]], vectors[p[3]])
                    + angle_btw_vectors(vectors[p[4]], vectors[p[5]])
            })
            .fold(f64::NEG_INFINITY, f64::max);
        let found: f64 = trans_angles(&vectors).unwrap().iter().sum();

        assert!(
            (found - brute_force).abs() < 1e-9,
            "{found} vs {brute_force}"
        );
    }
}

#[test]
fn tau8_and_tau8_prime_hit_the_anchors_and_the_supporting_information() {
    // Hard-sphere dodecahedron: 1 for both indices. Hard-sphere antiprism: 0.
    let (faces, dihedral_a, dihedral_b, tau8_prime, delta) =
        eight(&calculate_gidx(&structure_from_vectors(&hard_sphere_dodecahedron())).unwrap());
    for face in faces {
        assert!((face.theta - TD_THETA).abs() < 1e-9 && (face.phi - TD_PHI).abs() < 1e-9);
        assert!((face.tau8 - 1.0).abs() < 1e-12);
    }
    assert!((dihedral_a - 90.0).abs() < 1e-9 && (dihedral_b - 90.0).abs() < 1e-9);
    assert!((tau8_prime - 1.0).abs() < 1e-12 && delta.abs() < 1e-12);

    let (faces, dihedral_a, dihedral_b, tau8_prime, delta) =
        eight(&calculate_gidx(&structure_from_vectors(&hard_sphere_antiprism())).unwrap());
    for face in faces {
        assert!(face.tau8.abs() < 1e-9);
    }
    assert!((dihedral_a - SA_DIHEDRAL).abs() < 1e-9 && (dihedral_b - SA_DIHEDRAL).abs() < 1e-9);
    assert!(tau8_prime.abs() < 1e-9 && delta.abs() < 1e-9);

    // The cube: tau8 = 0 like the antiprism, tau8' = 1 like the dodecahedron, so delta = 1.
    let (faces, _, _, tau8_prime, delta) =
        eight(&calculate_gidx(&structure_from_shape(8, CU_8)).unwrap());
    for face in faces {
        assert!(face.tau8.abs() < 1e-6);
        assert!((face.theta - TETRAHEDRAL_ANGLE).abs() < 1e-4);
    }
    assert!((tau8_prime - 1.0).abs() < 1e-4 && (delta - 1.0).abs() < 1e-4);

    // The bicapped trigonal prism: one face like a dodecahedron, the other like an antiprism,
    // and delta = tau8' - the larger tau8 = 0.408 - 1.167.
    let (faces, _, _, _, delta) = eight(&calculate_gidx(&structure_from_shape(8, BTPR_8)).unwrap());
    let (low, high) = (
        faces[0].tau8.min(faces[1].tau8),
        faces[0].tau8.max(faces[1].tau8),
    );
    assert!(
        low.abs() < 1e-3 && (high - 1.17).abs() < 0.01,
        "{low} {high}"
    );
    assert!((delta + 0.759).abs() < 0.005);
    // The SI's WF6(py)2, in either face order: tau8 = 1.10 and 0.00, tau8' = 0.61, delta = -0.49.
    assert!((calc_cube_delta(1.10, 0.0, 0.61) + 0.49).abs() < 1e-12);
    assert!((calc_cube_delta(0.0, 1.10, 0.61) + 0.49).abs() < 1e-12);

    // Table S10 of the SI, which rounds to two decimals (NbCl4(PH3)4 is 0.01 off in tau8').
    for ((name, rows), (tau8, tau8_prime, delta)) in TAU8.iter().zip(TAU8_SI) {
        let (faces, _, _, computed_prime, computed_delta) =
            eight(&calculate_gidx(&structure_from_rows(rows)).unwrap());

        for face in faces {
            assert!(
                (face.tau8 - tau8).abs() < 0.015,
                "{name}: tau8 {}",
                face.tau8
            );
        }
        assert!((computed_prime - tau8_prime).abs() < 0.015, "{name}: tau8'");
        assert!((computed_delta - delta).abs() < 0.015, "{name}: delta");
    }
}

#[test]
fn rejects_structures_without_defined_indices() {
    let mut no_centre = structure_from_shape(4, T_4);
    no_centre.centre = None;
    assert!(matches!(
        calculate_gidx(&no_centre),
        Err(GidxError::NoCentre)
    ));

    let mut three = structure_from_shape(4, T_4);
    three.ligands.truncate(3);
    assert!(matches!(
        calculate_gidx(&three),
        Err(GidxError::UnsupportedCoordination { n: 3 })
    ));
    for vertices in [7, 9] {
        assert!(matches!(
            calculate_gidx(&structure_from_shape(vertices, 1)),
            Err(GidxError::UnsupportedCoordination { n }) if n == vertices as usize
        ));
    }

    // A ligand on the centre: with four or five ligands its NaN angles would otherwise sort to
    // the bottom and go unnoticed.
    for (vertices, index) in [(4, T_4), (5, TBPY_5), (6, OC_6), (8, TDD_8)] {
        let mut structure = structure_from_shape(vertices, index);
        structure.ligands[2].coords = structure.centre.as_ref().unwrap().coords;
        assert!(
            matches!(calculate_gidx(&structure), Err(GidxError::UndefinedAngle)),
            "{vertices} ligands"
        );
    }

    // The hexagonal bipyramid's axial ligands are antipodal: no plane through them and the centre.
    assert!(matches!(
        calculate_gidx(&structure_from_shape(8, HBPY_8)),
        Err(GidxError::UndefinedPlane)
    ));
}

/// tau6 and tau6' of the `CD6` sites, computed independently, in `CD6` order.
const CD6_VALUES: [(f64, f64); 7] = [
    (0.0000, 0.1201),
    (0.0586, 0.1879),
    (0.1589, 0.3053),
    (0.1733, 0.2934),
    (0.7336, 0.5110),
    (0.8199, 1.0445),
    (0.6820, 0.9950),
];

/// tau8, tau8' and delta that Table S10 of the SI gives for the `TAU8` structures, in `TAU8` order.
const TAU8_SI: [(f64, f64, f64); 8] = [
    (0.92, 1.00, 0.08),
    (0.36, 0.41, 0.05),
    (0.45, 0.52, 0.07),
    (0.01, 0.14, 0.13),
    (0.55, 0.62, 0.06),
    (0.22, 0.32, 0.09),
    (0.01, 0.15, 0.14),
    (0.91, 1.00, 0.09),
];

/// One coordination sphere, centre first: label and [x, y, z] in Å.
type Rows<const N: usize> = [(&'static str, [f64; 3]); N];

/// Cd1 (CdONCl3) and Cd2 (CdONCl4) of Stoeckli-Evans et al., Acta Cryst. E81, 393-400
/// (2025), CCDC 2441688, from the fractional coordinates of the supporting information.
const CD_ONCL3: Rows<6> = [
    ("Cd1", [6.18403, 12.69910, 7.20280]),
    ("O1", [5.03750, 12.82268, 5.15546]),
    ("N3", [7.81940, 12.17629, 5.69285]),
    ("Cl1", [4.30070, 11.74221, 8.44098]),
    ("Cl2", [6.38607, 15.10826, 7.98044]),
    ("Cl3", [8.04110, 12.06770, 9.04477]),
];
const CD_ONCL4: Rows<7> = [
    ("Cd2", [7.56302, 14.52441, 10.21580]),
    ("O2", [8.30426, 13.27215, 12.01076]),
    ("N6", [5.53480, 13.49810, 11.08745]),
    ("Cl2", [6.38607, 15.10826, 7.98044]),
    ("Cl3i", [10.13247, 14.94390, 9.60809]),
    ("Cl3", [8.04110, 12.06770, 9.04477]),
    ("Cl4", [7.48486, 16.68777, 11.49744]),
];

/// Six-coordinate Cd sites whose tau6 Stoeckli-Evans et al. (2025) quote, by CSD refcode:
/// the six nearest donors, metal at the origin.
const CD6: [(&str, Rows<7>); 7] = [
    // Octahedral Cd of a heptacadmium chloride cluster.
    (
        "IQATAY_Cd1",
        [
            ("Cd", [0.0, 0.0, 0.0]),
            ("Cl1", [-0.68242, -2.45075, -0.18321]),
            ("Cl2", [0.68242, 2.45075, 0.18321]),
            ("Cl3", [-1.42590, 0.63619, -2.12985]),
            ("Cl4", [1.42590, -0.63619, 2.12985]),
            ("Cl5", [-2.18207, 0.39637, 1.44104]),
            ("Cl6", [2.18207, -0.39637, -1.44104]),
        ],
    ),
    (
        "IQATAY_Cd2",
        [
            ("Cd", [0.0, 0.0, 0.0]),
            ("Cl1", [2.12596, -0.49574, -1.38512]),
            ("Cl2", [-2.09319, 0.35261, 1.48946]),
            ("Cl3", [-1.40767, 0.65103, -2.08661]),
            ("Cl4", [0.74495, 2.49285, 0.17987]),
            ("Cl5", [1.36979, -0.73556, 2.18577]),
            ("Cl6", [-0.70699, -2.61648, 0.0]),
        ],
    ),
    (
        "IQATAY_Cd3",
        [
            ("Cd", [0.0, 0.0, 0.0]),
            ("N1", [-0.31066, -2.24529, -0.62678]),
            ("Cl1", [-2.11572, 0.42603, 1.37555]),
            ("Cl2", [1.52376, -0.52581, 1.99737]),
            ("Cl3", [0.64657, 2.60536, -0.01476]),
            ("Cl4", [2.14622, -0.24176, -1.63901]),
            ("Cl5", [-1.43020, 0.72444, -2.20053]),
        ],
    ),
    (
        "IQATAY_Cd4",
        [
            ("Cd", [0.0, 0.0, 0.0]),
            ("O1", [-0.99300, -1.97532, -0.38880]),
            ("O2", [1.46238, -0.39759, 1.72814]),
            ("Cl1", [2.11724, -0.31429, -1.39665]),
            ("Cl2", [-1.99455, 0.57568, 1.49165]),
            ("Cl3", [-1.37209, 0.85973, -2.14472]),
            ("Cl4", [0.73623, 2.67430, 0.16834]),
        ],
    ),
    // Trigonal-prismatic Cd of a macrobicyclic hexaamine cage.
    (
        "ULESAH_Cd1",
        [
            ("Cd", [0.0, 0.0, 0.0]),
            ("N1", [-0.07257, -1.58815, 1.79503]),
            ("N2", [-0.07257, 1.58815, 1.79503]),
            ("N3", [-1.50355, -1.59028, -1.00097]),
            ("N4", [-1.50355, 1.59028, -1.00097]),
            ("N5", [1.62336, -1.59634, -0.78555]),
            ("N6", [1.62336, 1.59634, -0.78555]),
        ],
    ),
    // Pentagonal-pyramidal Cd of a macrocyclic pentaaza ligand.
    (
        "VAPSAG_Cd1",
        [
            ("Cd", [0.0, 0.0, 0.0]),
            ("N1", [0.81265, 1.25715, -1.68437]),
            ("N2", [0.28396, -1.45077, 1.75910]),
            ("N3", [-1.46204, 1.51850, 0.94493]),
            ("N4", [2.12401, 0.79929, 0.95609]),
            ("N5", [-1.63600, -1.92384, -0.04768]),
            ("N6", [-1.36652, -0.24023, -2.12212]),
        ],
    ),
    // Pentagonal-pyramidal Cd of a xanthurenato complex.
    (
        "CIJBII_Cd1",
        [
            ("Cd", [0.0, 0.0, 0.0]),
            ("O1", [1.31986, -1.79506, -0.09838]),
            ("N1", [-0.53495, 1.62365, -1.45530]),
            ("O2", [-1.66423, -1.51057, 0.36528]),
            ("O3", [-0.78778, 1.85897, 1.21548]),
            ("O4", [0.62432, -0.11420, 2.30603]),
            ("O5", [0.05926, -0.77127, -2.48845]),
        ],
    ),
];

/// B3LYP/aVTZ geometries (donor atoms only) of Turnbull, Wetmore and Gerken, Chem. Eur. J.
/// (2021), SI section 4.2.
const TAU8: [(&str, Rows<9>); 8] = [
    (
        "WF4_PH3_4_D2d",
        [
            ("W", [0.0, 0.0, 0.0]),
            ("F1", [0.0, 1.865961, 0.604995]),
            ("F2", [-1.865961, 0.0, -0.604995]),
            ("F3", [0.0, -1.865961, 0.604995]),
            ("F4", [1.865961, 0.0, -0.604995]),
            ("P1", [1.714725, 0.0, 2.028187]),
            ("P2", [-1.714725, 0.0, 2.028187]),
            ("P3", [0.0, 1.714725, -2.028187]),
            ("P4", [0.0, -1.714725, -2.028187]),
        ],
    ),
    (
        "WF4_PH3_4_D2",
        [
            ("W", [0.0, 0.0, 0.0]),
            ("F1", [0.721521, 0.996154, 1.500215]),
            ("F2", [-0.721521, -0.996154, 1.500215]),
            ("F3", [0.721521, -0.996154, -1.500215]),
            ("F4", [-0.721521, 0.996154, -1.500215]),
            ("P1", [1.935580, 1.597998, -0.916169]),
            ("P2", [1.935580, -1.597998, 0.916169]),
            ("P3", [-1.935580, 1.597998, 0.916169]),
            ("P4", [-1.935580, -1.597998, -0.916169]),
        ],
    ),
    (
        "WBr4_PH3_4_D2",
        [
            ("W", [0.0, 0.0, 0.0]),
            ("Br1", [-1.883337, 1.630026, 0.870629]),
            ("Br2", [-1.883337, -1.630026, -0.870629]),
            ("Br3", [1.883337, -1.630026, 0.870629]),
            ("Br4", [1.883337, 1.630026, -0.870629]),
            ("P1", [1.008670, 1.322396, 1.976946]),
            ("P2", [-1.008670, -1.322396, 1.976946]),
            ("P3", [-1.008670, 1.322396, -1.976946]),
            ("P4", [1.008670, -1.322396, -1.976946]),
        ],
    ),
    (
        "MoF4_PH3_4_D2",
        [
            ("Mo", [0.0, 0.0, 0.0]),
            ("F1", [0.640511, 1.089197, 1.481299]),
            ("F2", [-0.640511, -1.089197, 1.481299]),
            ("F3", [0.640511, -1.089197, -1.481299]),
            ("F4", [-0.640511, 1.089197, -1.481299]),
            ("P1", [1.983382, 1.473242, -0.942632]),
            ("P2", [1.983382, -1.473242, 0.942632]),
            ("P3", [-1.983382, 1.473242, 0.942632]),
            ("P4", [-1.983382, -1.473242, -0.942632]),
        ],
    ),
    (
        "MoCl4_PH3_4_D2",
        [
            ("Mo", [0.0, 0.0, 0.0]),
            ("Cl1", [0.791628, 1.559829, 1.738490]),
            ("Cl2", [-0.791628, -1.559829, 1.738490]),
            ("Cl3", [0.791628, -1.559829, -1.738490]),
            ("Cl4", [-0.791628, 1.559829, -1.738490]),
            ("P1", [1.971049, 1.294351, -1.037364]),
            ("P2", [1.971049, -1.294351, 1.037364]),
            ("P3", [-1.971049, 1.294351, 1.037364]),
            ("P4", [-1.971049, -1.294351, -1.037364]),
        ],
    ),
    (
        "NbCl4_PH3_4_D2",
        [
            ("Nb", [0.0, 0.0, 0.0]),
            ("Cl1", [0.854378, 1.497168, 1.861283]),
            ("Cl2", [-0.854378, -1.497168, 1.861283]),
            ("Cl3", [0.854378, -1.497168, -1.861283]),
            ("Cl4", [-0.854378, 1.497168, -1.861283]),
            ("P1", [2.031335, 1.440399, -0.984287]),
            ("P2", [2.031335, -1.440399, 0.984287]),
            ("P3", [-2.031335, 1.440399, 0.984287]),
            ("P4", [-2.031335, -1.440399, -0.984287]),
        ],
    ),
    (
        "TaCl4_PH3_4_D2",
        [
            ("Ta", [0.0, 0.0, 0.0]),
            ("Cl1", [0.890264, 1.429042, 1.896231]),
            ("Cl2", [-0.890264, -1.429042, 1.896231]),
            ("Cl3", [0.890264, -1.429042, -1.896231]),
            ("Cl4", [-0.890264, 1.429042, -1.896231]),
            ("P1", [1.992925, 1.498356, -0.942326]),
            ("P2", [1.992925, -1.498356, 0.942326]),
            ("P3", [-1.992925, 1.498356, 0.942326]),
            ("P4", [-1.992925, -1.498356, -0.942326]),
        ],
    ),
    (
        "TaCl4_PH3_4_D2d",
        [
            ("Ta", [0.0, 0.0, 0.0]),
            ("Cl1", [0.0, 2.388165, 0.831610]),
            ("Cl2", [-2.388165, 0.0, -0.831610]),
            ("Cl3", [0.0, -2.388165, 0.831610]),
            ("Cl4", [2.388165, 0.0, -0.831610]),
            ("P1", [1.719643, 0.0, 2.060737]),
            ("P2", [-1.719643, 0.0, 2.060737]),
            ("P3", [0.0, 1.719643, -2.060737]),
            ("P4", [0.0, -1.719643, -2.060737]),
        ],
    ),
];
