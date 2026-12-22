//! The similarity test of two gene sets.
//!
//! The Hall of Fame uses it to keep one entry for each niche. The selection
//! commands use it to drop the near duplicates of an ordered candidate list.
//! Both use the same thresholds, so a selection never gives two decoys that
//! the Hall of Fame would call the same.

use std::f64::consts::PI;

use crate::constants::{HOF_UNIQUENESS_ROTATION_THRESHOLD, HOF_UNIQUENESS_TRANSLATION_THRESHOLD};

/// How far apart two gene sets must be to count as different.
#[derive(Debug, Clone, Copy)]
pub struct Thresholds {
    /// Radians, for the three rotation genes.
    pub rotation: f64,
    /// Angstroms, for the three translation genes.
    pub translation: f64,
}

impl Default for Thresholds {
    fn default() -> Self {
        Self {
            rotation: HOF_UNIQUENESS_ROTATION_THRESHOLD,
            translation: HOF_UNIQUENESS_TRANSLATION_THRESHOLD,
        }
    }
}

/// The shorter way round the circle between two angles, in radians.
fn angular_difference(a: f64, b: f64) -> f64 {
    let diff = (a - b).abs();
    if diff > PI {
        2.0 * PI - diff
    } else {
        diff
    }
}

/// True when every gene of `a` is within the thresholds of `b`.
fn genes_are_similar(a: &[f64; 6], b: &[f64; 6], t: &Thresholds) -> bool {
    for i in 0..3 {
        if angular_difference(a[i], b[i]) > t.rotation {
            return false;
        }
    }
    for i in 3..6 {
        if (a[i] - b[i]).abs() > t.translation {
            return false;
        }
    }
    true
}

/// The position of the first item of `existing` that is similar to `genes`.
pub fn find_similar<'a>(
    genes: &[f64; 6],
    existing: impl IntoIterator<Item = &'a [f64; 6]>,
    t: &Thresholds,
) -> Option<usize> {
    existing
        .into_iter()
        .position(|other| genes_are_similar(genes, other, t))
}

/// The indices of the first `limit` unique items of an ordered list, in its
/// own sequence. The caller sorts the list first, best item first, because
/// this function keeps the first item of each group of similar ones.
///
/// A run holds tens of thousands of candidates and a selection wants a few,
/// so the search stops at `limit` instead of filtering the whole list.
pub fn unique_indices<'a>(
    ordered: impl IntoIterator<Item = &'a [f64; 6]>,
    limit: usize,
    t: &Thresholds,
) -> Vec<usize> {
    let mut kept: Vec<&[f64; 6]> = Vec::new();
    let mut indices = Vec::new();
    for (index, genes) in ordered.into_iter().enumerate() {
        if indices.len() == limit {
            break;
        }
        if find_similar(genes, kept.iter().copied(), t).is_none() {
            kept.push(genes);
            indices.push(index);
        }
    }
    indices
}

#[cfg(test)]
mod tests {
    use super::*;

    const ORIGIN: [f64; 6] = [0.0; 6];

    #[test]
    fn angular_difference_of_the_same_angle_is_zero() {
        assert!(angular_difference(0.0, 0.0).abs() < 0.001);
    }

    #[test]
    fn angular_difference_goes_the_short_way() {
        assert!(angular_difference(0.0, 2.0 * PI - 0.1) < 0.2);
    }

    #[test]
    fn angular_difference_of_opposite_angles_is_pi() {
        assert!((angular_difference(0.0, PI) - PI).abs() < 0.001);
    }

    #[test]
    fn close_genes_are_similar() {
        let near = [0.1, 0.1, 0.1, 0.5, 0.5, 0.5];
        assert!(genes_are_similar(&ORIGIN, &near, &Thresholds::default()));
    }

    #[test]
    fn a_large_rotation_makes_genes_different() {
        let turned = [PI, PI, PI, 0.0, 0.0, 0.0];
        assert!(!genes_are_similar(&ORIGIN, &turned, &Thresholds::default()));
    }

    #[test]
    fn a_large_translation_makes_genes_different() {
        let moved = [0.0, 0.0, 0.0, 10.0, 10.0, 10.0];
        assert!(!genes_are_similar(&ORIGIN, &moved, &Thresholds::default()));
    }

    #[test]
    fn find_similar_gives_the_first_match() {
        let moved = [0.0, 0.0, 0.0, 10.0, 10.0, 10.0];
        let near = [0.1, 0.1, 0.1, 0.5, 0.5, 0.5];
        let existing = [moved, near];
        let t = Thresholds::default();
        assert_eq!(find_similar(&ORIGIN, existing.iter(), &t), Some(1));
        assert_eq!(find_similar(&moved, [near].iter(), &t), None);
    }

    #[test]
    fn unique_indices_keeps_the_first_of_a_similar_group() {
        let near = [0.1, 0.1, 0.1, 0.5, 0.5, 0.5];
        let moved = [0.0, 0.0, 0.0, 10.0, 10.0, 10.0];
        let list = [ORIGIN, near, moved, near];
        let indices = unique_indices(list.iter(), 10, &Thresholds::default());
        assert_eq!(indices, vec![0, 2]);
    }

    #[test]
    fn unique_indices_stops_at_the_limit() {
        let moved = [0.0, 0.0, 0.0, 10.0, 10.0, 10.0];
        let far = [0.0, 0.0, 0.0, 20.0, 20.0, 20.0];
        let list = [ORIGIN, moved, far];
        let indices = unique_indices(list.iter(), 2, &Thresholds::default());
        assert_eq!(indices, vec![0, 1]);
        assert!(unique_indices(list.iter(), 0, &Thresholds::default()).is_empty());
    }

    #[test]
    fn wider_thresholds_keep_fewer_items() {
        let moved = [0.0, 0.0, 0.0, 10.0, 10.0, 10.0];
        let list = [ORIGIN, moved];
        let wide = Thresholds {
            rotation: PI,
            translation: 20.0,
        };
        assert_eq!(unique_indices(list.iter(), 10, &wide), vec![0]);
    }
}
