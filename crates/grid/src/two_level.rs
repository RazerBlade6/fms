//! Mapping between the fine terrain grid and the coarse climate grid.
//!
//! The two meshes are optimized independently, so they are not exactly nested.
//! Each fine cell is assigned wholly to the coarse cell containing its centre
//! (its *parent*). A fine centre equally near two or more coarse centres (both
//! grids being subdivided icosahedra, some lie exactly on a coarse cell's
//! boundary) takes its parent by a tie-break on the candidates' positions that
//! commutes with the mirror z → −z and the half turn about z, so a world and its
//! images get parents that are images of each other. The one exception is a
//! fine centre on the equator tied between a coarse cell and that cell's own
//! mirror image: it goes to the lower index.
//!
//! Aggregation (fine → coarse) uses these parent/child sets; interpolation
//! (coarse → fine) uses barycentric weights on the coarse Delaunay triangle
//! containing each fine cell centre.

use glam::DVec3;
use rayon::prelude::*;

use crate::locate::{CellLocator, triangle_around};
use crate::mesh::{CellId, SphereMesh};

/// Barycentric interpolation stencil: three coarse cells and their weights.
pub type Stencil = ([CellId; 3], [f64; 3]);

/// Angular distance (radians) within which two coarse centres count as
/// equally near a fine centre. The centroidal meshes repeat under the mirror
/// and the half turn to 6e-12 rad or better (frequencies up to 160), and the
/// gaps of true ties are at most 5e-12 rad; the smallest gaps that are not
/// ties are 1e-7 rad (frequencies 16 and 160) and 1e-5 rad (32 and 160). The
/// tolerance lies at least a hundred times from both.
const TIE_TOLERANCE: f64 = 1e-9;

/// Tolerance on the tie-break keys, which are coordinates of unit vectors. The
/// smallest key difference that settles a tie at frequencies 32 and 160 is
/// 5e-4.
const KEY_TOLERANCE: f64 = 1e-9;

/// The gap between the two largest dot products p·c of a fine centre p with
/// the candidate coarse centres c, above which the fine centre has no tie and
/// takes the nearest without the full search. An angle grows at least as fast
/// as its cosine falls, so the angular gap is at least as large; at ten times
/// [`TIE_TOLERANCE`] and far above either measure's round-off (about 1e-15),
/// the full search would keep the nearest alone.
const CLEAR_GAP: f64 = 1e-8;

/// Angle between unit vectors, accurate for small angles.
fn angle(a: DVec3, b: DVec3) -> f64 {
    fms_math::atan2(a.cross(b).length(), a.dot(b))
}

/// The candidates for the parent of a point in coarse cell `nearest`: the
/// cell, its neighbours and theirs, each once. Every centre equally near a
/// point of a cell shares a Voronoi edge or vertex with that cell, so the two
/// rings hold them all (four co-circular centres included).
fn ring(coarse: &SphereMesh, nearest: CellId) -> Vec<CellId> {
    let mut ring: Vec<CellId> = vec![nearest];
    for &n in coarse.cell_neighbors(nearest) {
        ring.push(n);
        ring.extend_from_slice(coarse.cell_neighbors(n));
    }
    ring.sort_unstable();
    ring.dedup();
    ring
}

/// The parent of a fine centre `p` in coarse cell `nearest`: the same cell as
/// [`tie_broken_parent`], reached directly when the two largest dot products
/// of `p` with the [`ring`]'s centres are more than [`CLEAR_GAP`] apart.
fn parent_of(coarse: &SphereMesh, nearest: CellId, p: DVec3) -> CellId {
    let centers = coarse.cell_centers();
    let mut first = (nearest, p.dot(centers[nearest as usize]));
    let mut second = (CellId::MAX, f64::NEG_INFINITY);
    // The ring's cells, some more than once; a repeat of the leading cell is
    // skipped, and a repeat of another cannot raise the second.
    for &n in coarse.cell_neighbors(nearest) {
        for &c in std::iter::once(&n).chain(coarse.cell_neighbors(n)) {
            let d = p.dot(centers[c as usize]);
            if d > first.1 {
                second = first;
                first = (c, d);
            } else if c != first.0 && d > second.1 {
                second = (c, d);
            }
        }
    }
    if first.1 - second.1 > CLEAR_GAP {
        return first.0;
    }
    tie_broken_parent(coarse, &ring(coarse, nearest), p)
}

/// The candidates of `ring` within [`TIE_TOLERANCE`] of the nearest to `p`,
/// nearest first, with each one's angular distance.
fn tied_candidates(coarse: &SphereMesh, ring: &[CellId], p: DVec3) -> Vec<(CellId, f64)> {
    let centers = coarse.cell_centers();
    let mut all: Vec<(CellId, f64)> = ring
        .iter()
        .map(|&c| (c, angle(p, centers[c as usize])))
        .collect();
    all.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
    let best = all[0].1;
    all.retain(|&(_, d)| d - best <= TIE_TOLERANCE);
    all
}

/// The parent of a fine centre `p`: the nearest coarse cell of `ring`, with
/// ties (within [`TIE_TOLERANCE`]) broken by keys that are unchanged under the
/// mirror z → −z and the half turn about z, so a point and its images choose
/// images of each other.
///
/// The keys, each with [`KEY_TOLERANCE`], apply in turn to the tied cells:
/// smaller |z| (a cell on the equator wins over a pair straddling it), larger
/// x·y, larger |x|, larger (p × c)·ẑ (separates a cell from its half-turn
/// image), and last the lowest index. Only the last is not symmetric: it is
/// reached by a fine centre on the equator tied between a coarse cell and
/// that cell's own mirror image, which no rule can give to either.
fn tie_broken_parent(coarse: &SphereMesh, ring: &[CellId], p: DVec3) -> CellId {
    let mut tied = tied_candidates(coarse, ring, p);
    if tied.len() == 1 {
        return tied[0].0;
    }
    let centers = coarse.cell_centers();
    let keys: [&dyn Fn(DVec3) -> f64; 4] =
        [&|c| -c.z.abs(), &|c| c.x * c.y, &|c| c.x.abs(), &|c| {
            p.x * c.y - p.y * c.x
        }];
    for key in keys {
        let best = tied
            .iter()
            .map(|&(c, _)| key(centers[c as usize]))
            .fold(f64::NEG_INFINITY, f64::max);
        tied.retain(|&(c, _)| key(centers[c as usize]) >= best - KEY_TOLERANCE);
        if tied.len() == 1 {
            return tied[0].0;
        }
    }
    tied.iter().map(|&(c, _)| c).min().expect("a candidate")
}

/// Precomputed fine ↔ coarse mapping.
#[derive(Clone, Debug)]
pub struct TwoLevelMap {
    /// Coarse parent of each fine cell.
    parent: Vec<CellId>,
    /// CSR offsets into `children`; length `n_coarse + 1`.
    child_offsets: Vec<u32>,
    /// Fine children of each coarse cell, sorted by index.
    children: Vec<CellId>,
    /// Area of each child as a fraction of its parent's total child area,
    /// aligned with `children`.
    child_weights: Vec<f64>,
    /// For each fine cell: the three coarse cells around it and their
    /// barycentric weights.
    interpolation: Vec<Stencil>,
}

impl TwoLevelMap {
    /// Build the mapping. `fine_areas` are the fine cells' areas (any consistent
    /// unit), used to weight aggregation.
    ///
    /// # Panics
    /// If some coarse cell receives no fine cell. That cannot happen when the fine
    /// mesh is at least about twice the frequency of the coarse one.
    pub fn new(coarse: &SphereMesh, fine: &SphereMesh, fine_areas: &[f64]) -> Self {
        assert_eq!(fine_areas.len(), fine.n_cells());
        let locator = CellLocator::new(coarse);

        let located: Vec<(CellId, Stencil)> = fine
            .cell_centers()
            .par_iter()
            .map(|&p| {
                let nearest = locator.locate(coarse, p);
                let parent = parent_of(coarse, nearest, p);
                let (t, w) = triangle_around(coarse, p, nearest);
                (parent, (coarse.triangles()[t as usize], w))
            })
            .collect();
        let (parent, interpolation): (Vec<CellId>, Vec<_>) = located.into_iter().unzip();

        let n_coarse = coarse.n_cells();
        let mut child_offsets = vec![0u32; n_coarse + 1];
        for &p in &parent {
            child_offsets[p as usize + 1] += 1;
        }
        for i in 0..n_coarse {
            child_offsets[i + 1] += child_offsets[i];
        }
        let mut fill = child_offsets.clone();
        let mut children = vec![0 as CellId; fine.n_cells()];
        for (f, &p) in parent.iter().enumerate() {
            children[fill[p as usize] as usize] = f as CellId;
            fill[p as usize] += 1;
        }
        if let Some(empty) = (0..n_coarse).find(|&c| child_offsets[c] == child_offsets[c + 1]) {
            panic!(
                "coarse cell {empty} has no fine children; the fine mesh is too coarse \
                 (frequency {} vs {})",
                fine.frequency(),
                coarse.frequency()
            );
        }

        let mut child_weights = vec![0.0; children.len()];
        for c in 0..n_coarse {
            let range = child_offsets[c] as usize..child_offsets[c + 1] as usize;
            let total: f64 = children[range.clone()]
                .iter()
                .map(|&f| fine_areas[f as usize])
                .sum();
            for i in range {
                child_weights[i] = fine_areas[children[i] as usize] / total;
            }
        }

        Self {
            parent,
            child_offsets,
            children,
            child_weights,
            interpolation,
        }
    }

    /// Number of coarse cells.
    pub fn n_coarse(&self) -> usize {
        self.child_offsets.len() - 1
    }

    /// Number of fine cells.
    pub fn n_fine(&self) -> usize {
        self.parent.len()
    }

    /// Coarse parent of each fine cell.
    pub fn parents(&self) -> &[CellId] {
        &self.parent
    }

    /// Fine children of `coarse_cell`, sorted by index.
    pub fn children(&self, coarse_cell: CellId) -> &[CellId] {
        let c = coarse_cell as usize;
        &self.children[self.child_offsets[c] as usize..self.child_offsets[c + 1] as usize]
    }

    /// Interpolation stencil of `fine_cell`: three coarse cells and weights.
    pub fn interpolation(&self, fine_cell: CellId) -> Stencil {
        self.interpolation[fine_cell as usize]
    }

    /// Area-weighted mean of an *intensive* fine field (temperature, elevation, …)
    /// over each coarse cell's children.
    pub fn restrict_mean(&self, fine: &[f64], coarse: &mut [f64]) {
        assert_eq!(fine.len(), self.n_fine());
        assert_eq!(coarse.len(), self.n_coarse());
        coarse.par_iter_mut().enumerate().for_each(|(c, out)| {
            let range = self.child_offsets[c] as usize..self.child_offsets[c + 1] as usize;
            *out = self.children[range.clone()]
                .iter()
                .zip(&self.child_weights[range])
                .map(|(&f, &w)| w * fine[f as usize])
                .sum();
        });
    }

    /// Sum of an *extensive* fine field (water volume, mass, …) over each coarse
    /// cell's children. Conserves the global total exactly (up to round-off).
    pub fn restrict_sum(&self, fine: &[f64], coarse: &mut [f64]) {
        assert_eq!(fine.len(), self.n_fine());
        assert_eq!(coarse.len(), self.n_coarse());
        coarse.par_iter_mut().enumerate().for_each(|(c, out)| {
            *out = self
                .children(c as CellId)
                .iter()
                .map(|&f| fine[f as usize])
                .sum();
        });
    }

    /// Variance of a fine field about its area-weighted mean within each coarse
    /// cell (e.g. sub-grid orography). `mean` must come from
    /// [`TwoLevelMap::restrict_mean`] of the same field.
    pub fn restrict_variance(&self, fine: &[f64], mean: &[f64], coarse: &mut [f64]) {
        assert_eq!(fine.len(), self.n_fine());
        assert_eq!(mean.len(), self.n_coarse());
        assert_eq!(coarse.len(), self.n_coarse());
        coarse.par_iter_mut().enumerate().for_each(|(c, out)| {
            let range = self.child_offsets[c] as usize..self.child_offsets[c + 1] as usize;
            *out = self.children[range.clone()]
                .iter()
                .zip(&self.child_weights[range])
                .map(|(&f, &w)| w * (fine[f as usize] - mean[c]).powi(2))
                .sum();
        });
    }

    /// Barycentric interpolation of a coarse field onto fine cell centres.
    pub fn prolong(&self, coarse: &[f64], fine: &mut [f64]) {
        assert_eq!(coarse.len(), self.n_coarse());
        assert_eq!(fine.len(), self.n_fine());
        fine.par_iter_mut()
            .zip(&self.interpolation)
            .for_each(|(out, (cells, w))| {
                *out = w[0] * coarse[cells[0] as usize]
                    + w[1] * coarse[cells[1] as usize]
                    + w[2] * coarse[cells[2] as usize];
            });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::MeshGeometry;
    use crate::mesh::LloydOptions;
    use std::sync::OnceLock;

    /// A pair of grids with each fine centre's parent, its nearest coarse
    /// centres found by brute force, and each grid's images under the mirror
    /// z → −z and the half turn about z.
    struct Pair {
        coarse: SphereMesh,
        fine: SphereMesh,
        map: TwoLevelMap,
        /// For each fine cell, the coarse cells within [`TIE_TOLERANCE`] of the
        /// nearest (brute force over every coarse cell), with each one's
        /// angular distance.
        nearest: Vec<Vec<(CellId, f64)>>,
        coarse_mirror: Vec<CellId>,
        coarse_turn: Vec<CellId>,
        fine_mirror: Vec<CellId>,
        fine_turn: Vec<CellId>,
    }

    fn mirror(p: DVec3) -> DVec3 {
        DVec3::new(p.x, p.y, -p.z)
    }

    fn turn(p: DVec3) -> DVec3 {
        DVec3::new(-p.x, -p.y, p.z)
    }

    /// The cell holding each centre's image under `f`, checked to be a
    /// permutation whose centres repeat the images to 1e-10 rad.
    fn images(mesh: &SphereMesh, f: fn(DVec3) -> DVec3) -> Vec<CellId> {
        let locator = CellLocator::new(mesh);
        let centers = mesh.cell_centers();
        let perm: Vec<CellId> = centers
            .iter()
            .map(|&p| {
                let q = f(p);
                let c = locator.locate(mesh, q);
                assert!(angle(q, centers[c as usize]) < 1e-10, "not symmetric");
                c
            })
            .collect();
        let mut seen = vec![false; perm.len()];
        for &c in &perm {
            assert!(!seen[c as usize], "not a permutation");
            seen[c as usize] = true;
        }
        perm
    }

    fn pair(coarse_frequency: u32, fine_frequency: u32) -> Pair {
        let (coarse, _) = SphereMesh::centroidal(coarse_frequency, LloydOptions::default());
        let (fine, _) = SphereMesh::centroidal(fine_frequency, LloydOptions::default());
        let map = TwoLevelMap::new(&coarse, &fine, &MeshGeometry::new(&fine).cell_areas);
        let nearest = fine
            .cell_centers()
            .par_iter()
            .map(|&p| {
                let all: Vec<(CellId, f64)> = coarse
                    .cell_centers()
                    .iter()
                    .enumerate()
                    .map(|(c, &q)| (c as CellId, angle(p, q)))
                    .collect();
                let least = all.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
                all.into_iter()
                    .filter(|x| x.1 - least <= TIE_TOLERANCE)
                    .collect()
            })
            .collect();
        Pair {
            coarse_mirror: images(&coarse, mirror),
            coarse_turn: images(&coarse, turn),
            fine_mirror: images(&fine, mirror),
            fine_turn: images(&fine, turn),
            coarse,
            fine,
            map,
            nearest,
        }
    }

    /// Climate frequency 8 and terrain frequency 20, the small world of the
    /// downscaling's tests.
    fn small() -> &'static Pair {
        static PAIR: OnceLock<Pair> = OnceLock::new();
        PAIR.get_or_init(|| pair(8, 20))
    }

    /// Climate frequency 10 and terrain frequency 40, the grids of the
    /// mapping's integration tests.
    fn larger() -> &'static Pair {
        static PAIR: OnceLock<Pair> = OnceLock::new();
        PAIR.get_or_init(|| pair(10, 40))
    }

    fn pairs() -> [&'static Pair; 2] {
        [small(), larger()]
    }

    /// Fine cells whose parent is not the image of their image's parent.
    fn moved(pair: &Pair, coarse_image: &[CellId], fine_image: &[CellId]) -> Vec<usize> {
        let parents = pair.map.parents();
        (0..parents.len())
            .filter(|&g| coarse_image[parents[g] as usize] != parents[fine_image[g] as usize])
            .collect()
    }

    #[test]
    fn the_grids_have_ties_that_the_located_cell_does_not_carry_to_images() {
        // The tests below have something to test: fine centres tied between
        // two or more coarse centres, and parents by the nearest located cell
        // alone that are not images of each other. Pinned: the ties, and the
        // located parents moved by the mirror and by the half turn.
        for (pair, expected) in pairs().into_iter().zip([(240, 140, 136), (300, 166, 128)]) {
            let ties = pair.nearest.iter().filter(|t| t.len() > 1).count();
            let locator = CellLocator::new(&pair.coarse);
            let located: Vec<CellId> = pair
                .fine
                .cell_centers()
                .iter()
                .map(|&p| locator.locate(&pair.coarse, p))
                .collect();
            let count = |coarse_image: &[CellId], fine_image: &[CellId]| {
                (0..located.len())
                    .filter(|&g| {
                        coarse_image[located[g] as usize] != located[fine_image[g] as usize]
                    })
                    .count()
            };
            let found = (
                ties,
                count(&pair.coarse_mirror, &pair.fine_mirror),
                count(&pair.coarse_turn, &pair.fine_turn),
            );
            eprintln!(
                "({}, {}): ties, and located parents moved by the mirror and the half turn: {found:?}",
                pair.coarse.frequency(),
                pair.fine.frequency()
            );
            assert_eq!(found, expected);
        }
    }

    #[test]
    fn parents_are_images_under_the_half_turn() {
        for pair in pairs() {
            let moved = moved(pair, &pair.coarse_turn, &pair.fine_turn);
            assert!(moved.is_empty(), "{moved:?}");
        }
    }

    #[test]
    fn parents_are_images_under_the_mirror_but_on_the_equator_between_mirror_images() {
        // The exceptions: a fine centre on the equator tied between coarse
        // cells that are each other's mirror images, none on the equator.
        // Their count is pinned for each pair.
        for (pair, expected) in pairs().into_iter().zip([16, 20]) {
            let moved = moved(pair, &pair.coarse_mirror, &pair.fine_mirror);
            eprintln!(
                "({}, {}): {} exceptions",
                pair.coarse.frequency(),
                pair.fine.frequency(),
                moved.len()
            );
            for &g in &moved {
                let p = pair.fine.cell_centers()[g];
                assert_eq!(pair.fine_mirror[g] as usize, g, "{g}");
                assert!(p.z.abs() < 1e-9, "{g}: {p}");
                let tied = &pair.nearest[g];
                assert!(tied.len() > 1, "{g}");
                for &(c, _) in tied {
                    let image = pair.coarse_mirror[c as usize];
                    assert_ne!(image, c, "{g}");
                    assert!(tied.iter().any(|&(d, _)| d == image), "{g}");
                }
            }
            assert_eq!(moved.len(), expected);
        }
    }

    #[test]
    fn the_parent_is_one_of_the_nearest() {
        for pair in pairs() {
            for (g, &parent) in pair.map.parents().iter().enumerate() {
                assert!(
                    pair.nearest[g].iter().any(|&(c, _)| c == parent),
                    "{g}: {parent} {:?}",
                    pair.nearest[g]
                );
            }
        }
    }

    #[test]
    fn without_a_tie_the_parent_is_the_located_cell() {
        for pair in pairs() {
            let locator = CellLocator::new(&pair.coarse);
            for (g, &p) in pair.fine.cell_centers().iter().enumerate() {
                if pair.nearest[g].len() == 1 {
                    assert_eq!(pair.map.parents()[g], locator.locate(&pair.coarse, p));
                }
            }
        }
    }

    #[test]
    fn the_direct_path_gives_the_full_searchs_parent() {
        for pair in pairs() {
            let locator = CellLocator::new(&pair.coarse);
            for &p in pair.fine.cell_centers() {
                let nearest = locator.locate(&pair.coarse, p);
                assert_eq!(
                    parent_of(&pair.coarse, nearest, p),
                    tie_broken_parent(&pair.coarse, &ring(&pair.coarse, nearest), p)
                );
            }
        }
    }
}
