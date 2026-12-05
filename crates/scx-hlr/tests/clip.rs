// Written for solidcorex. Apache-2.0.
//! The silhouette clip strip (`scx_hlr::SilhouetteClip`, #23856), against the pin's test and
//! closed forms.
#![allow(clippy::unwrap_used, clippy::float_cmp)]

use scx_hlr::{BadClip, SilhouetteClip};
use scx_num::vector3d::{Point3, Vec3};

fn strip(heights: Vec<[f64; 2]>) -> SilhouetteClip {
    SilhouetteClip::new(
        Point3::new(37.0, 2.0, 0.0),
        Point3::new(37.0, 38.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        heights,
        1e-6,
    )
    .unwrap()
}

#[test]
fn a_descending_silhouette_keeps_the_gaps_between_covered_jog_spans() {
    let clip = strip(vec![[2.0, 4.0], [6.0, 8.0]]);
    let a = Point3::new(37.0, 10.0, 10.0);
    let b = Point3::new(37.0, 10.0, 0.0);
    // z = 10 (1 - t), so the covered heights remove t = 0.2..0.4 and 0.6..0.8.
    let kept = clip.remaining(a, b, vec![[0.0, 0.5], [0.55, 1.0]]);
    let want = [[0.0, 0.2], [0.4, 0.5], [0.55, 0.6], [0.8, 1.0]];
    assert_eq!(kept.len(), want.len());
    for (k, w) in kept.iter().zip(want) {
        assert!(
            (k[0] - w[0]).abs() < 1e-12 && (k[1] - w[1]).abs() < 1e-12,
            "{kept:?}"
        );
    }
}

#[test]
fn an_ascending_line_and_a_line_off_the_strip_plane() {
    let clip = strip(vec![[2.0, 4.0]]);
    // z = 10 t: the covered heights remove t = 0.2..0.4
    let up = clip.remaining(
        Point3::new(37.0, 10.0, 0.0),
        Point3::new(37.0, 10.0, 10.0),
        vec![[0.0, 1.0]],
    );
    assert!((up[0][1] - 0.2).abs() < 1e-12 && (up[1][0] - 0.4).abs() < 1e-12);
    // off the strip's plane by more than the tolerance: untouched
    let off = clip.remaining(
        Point3::new(38.0, 10.0, 0.0),
        Point3::new(38.0, 10.0, 10.0),
        vec![[0.0, 1.0]],
    );
    assert_eq!(off, vec![[0.0, 1.0]]);
}

#[test]
fn a_bad_strip_is_refused_by_name() {
    let p = Point3::new(0.0, 0.0, 0.0);
    let q = Point3::new(1.0, 0.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    assert_eq!(
        SilhouetteClip::new(p, p, z, vec![], 0.0),
        Err(BadClip::NoDirection)
    );
    assert_eq!(
        SilhouetteClip::new(p, q, Vec3::new(1.0, 0.0, 0.0), vec![], 0.0),
        Err(BadClip::NotPerpendicular)
    );
    assert_eq!(
        SilhouetteClip::new(p, q, z, vec![], -1.0),
        Err(BadClip::BadTolerance)
    );
    assert_eq!(
        SilhouetteClip::new(p, q, z, vec![[1.0, 2.0], [1.5, 3.0]], 0.0),
        Err(BadClip::BadHeights)
    );
}
