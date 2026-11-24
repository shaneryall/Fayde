//! A static k-d tree for radius searches; Fayde uses it over star unit vectors.
//!
//! The tree is a permutation of the points, split at the median along each axis in turn
//! (Bentley 1975, *Commun. ACM* 18(9), 509). Searches use Euclidean distance and return indices
//! into the points; [`chord`] turns an angle in radians into the distance between two unit
//! vectors that far apart, so a cone search is a radius search of `chord(angle)`.

use fayde_core::Portable;

/// A k-d tree whose nodes refer to points by their original numbers. The middle position of
/// each subtree's range holds its root.
pub(crate) trait Nodes<const D: usize> {
    /// Returns the number of nodes.
    fn count(&self) -> usize;
    /// Returns the original point number and coordinates at tree position `k`.
    fn node(&self, k: usize) -> (usize, [f64; D]);
}

#[derive(Debug, Clone)]
pub struct KdTree<const D: usize> {
    points: Vec<[f64; D]>,
    order: Vec<u32>,
}

impl<const D: usize> Nodes<D> for KdTree<D> {
    fn count(&self) -> usize {
        self.order.len()
    }

    fn node(&self, k: usize) -> (usize, [f64; D]) {
        let i = self.order[k] as usize;
        (i, self.points[i])
    }
}

impl<const D: usize> KdTree<D> {
    pub fn build(points: Vec<[f64; D]>) -> Self {
        let order = tree_order(&points);
        Self { points, order }
    }

    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    pub fn point(&self, i: usize) -> [f64; D] {
        self.points[i]
    }

    pub fn within(&self, q: [f64; D], r: f64) -> Vec<usize> {
        within(self, q, r)
    }

    pub fn any_within(&self, q: [f64; D], r: f64) -> bool {
        any_within(self, q, r)
    }
}

/// Returns the point numbers in k-d tree order. Each split selects the median along its axis
/// and breaks ties by point number.
pub(crate) fn tree_order<const D: usize>(points: &[[f64; D]]) -> Vec<u32> {
    assert!(points.len() < u32::MAX as usize, "too many points");
    let mut order: Vec<u32> = (0..points.len() as u32).collect();
    build_rec(points, &mut order, 0);
    order
}

/// Returns the point numbers within distance `r` of `q`, in increasing order.
pub(crate) fn within<T: Nodes<D> + ?Sized, const D: usize>(
    t: &T,
    q: [f64; D],
    r: f64,
) -> Vec<usize> {
    let mut out = Vec::new();
    within_rec(t, 0, t.count(), 0, q, r * r, r, &mut out);
    out.sort_unstable();
    out
}

/// Returns whether any point lies within distance `r` of `q`.
pub(crate) fn any_within<T: Nodes<D> + ?Sized, const D: usize>(t: &T, q: [f64; D], r: f64) -> bool {
    any_rec(t, 0, t.count(), 0, q, r * r, r)
}

fn any_rec<T: Nodes<D> + ?Sized, const D: usize>(
    t: &T,
    lo: usize,
    hi: usize,
    depth: usize,
    q: [f64; D],
    r2: f64,
    r: f64,
) -> bool {
    if lo >= hi {
        return false;
    }
    let mid = lo + (hi - lo) / 2;
    let (_, p) = t.node(mid);
    let d2: f64 = (0..D).map(|k| (p[k] - q[k]) * (p[k] - q[k])).sum();
    if d2 <= r2 {
        return true;
    }
    let diff = q[depth % D] - p[depth % D];
    (diff - r <= 0.0 && any_rec(t, lo, mid, depth + 1, q, r2, r))
        || (diff + r >= 0.0 && any_rec(t, mid + 1, hi, depth + 1, q, r2, r))
}

#[allow(clippy::too_many_arguments)]
fn within_rec<T: Nodes<D> + ?Sized, const D: usize>(
    t: &T,
    lo: usize,
    hi: usize,
    depth: usize,
    q: [f64; D],
    r2: f64,
    r: f64,
    out: &mut Vec<usize>,
) {
    if lo >= hi {
        return;
    }
    let mid = lo + (hi - lo) / 2;
    let (idx, p) = t.node(mid);
    let d2: f64 = (0..D).map(|k| (p[k] - q[k]) * (p[k] - q[k])).sum();
    if d2 <= r2 {
        out.push(idx);
    }
    let axis = depth % D;
    let diff = q[axis] - p[axis];
    if diff - r <= 0.0 {
        within_rec(t, lo, mid, depth + 1, q, r2, r, out);
    }
    if diff + r >= 0.0 {
        within_rec(t, mid + 1, hi, depth + 1, q, r2, r, out);
    }
}

fn build_rec<const D: usize>(points: &[[f64; D]], order: &mut [u32], depth: usize) {
    if order.len() <= 1 {
        return;
    }
    let axis = depth % D;
    let mid = order.len() / 2;
    order.select_nth_unstable_by(mid, |&a, &b| {
        points[a as usize][axis]
            .total_cmp(&points[b as usize][axis])
            .then(a.cmp(&b))
    });
    let (left, right) = order.split_at_mut(mid);
    build_rec(points, left, depth + 1);
    build_rec(points, &mut right[1..], depth + 1);
}

pub fn chord(angle: f64) -> f64 {
    2.0 * (angle / 2.0).psin()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_brute_force() {
        let mut s = 12345u64;
        let mut rnd = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let pts: Vec<[f64; 3]> = (0..3000).map(|_| [rnd(), rnd(), rnd()]).collect();
        let tree = KdTree::build(pts.clone());
        for _ in 0..200 {
            let q = [rnd(), rnd(), rnd()];
            let r = 0.15 * rnd();
            let brute: Vec<usize> = (0..pts.len())
                .filter(|&i| (0..3).map(|k| (pts[i][k] - q[k]).ppowi(2)).sum::<f64>() <= r * r)
                .collect();
            assert_eq!(tree.within(q, r), brute);
            assert_eq!(tree.any_within(q, r), !brute.is_empty());
        }
        for r in [0.0, 1e-9, f64::NAN] {
            let q = [rnd(), rnd(), rnd()];
            assert_eq!(tree.any_within(q, r), !tree.within(q, r).is_empty());
        }
        assert!(KdTree::<3>::build(vec![]).within([0.0; 3], 1.0).is_empty());
    }
}
