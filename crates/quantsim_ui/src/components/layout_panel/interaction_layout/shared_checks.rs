//! Place a shared data site between the checks which contain it. The two axes
//! below are projections of actual check memberships, independent of wire IDs,
//! circuit names and existing positions.
use super::{Neighbors, Site};
use quantsim_core::circuit::{CheckRegion, Circuit};
use std::collections::{BTreeMap, BTreeSet};

pub(super) struct Supports {
    pub groups: Vec<Vec<usize>>,
    membership: Vec<Vec<usize>>,
    readers: Vec<Vec<usize>>,
    physical: BTreeMap<usize, Vec<usize>>,
    first_step: Vec<usize>,
}

impl Supports {
    pub fn new(circuit: &Circuit, checks: &[CheckRegion], links: &[[usize; 2]]) -> Self {
        let n = circuit.num_qubits;
        let mut groups = Vec::new();
        let mut indices = BTreeMap::new();
        let mut first_step = Vec::new();
        let mut ranges = BTreeSet::new();
        let mut membership = vec![Vec::new(); if checks.is_empty() { 0 } else { n }];
        for region in checks {
            let mut wires = region.wires.clone();
            wires.sort_unstable();
            wires.dedup();
            if wires.len() < 2 || wires.last().is_some_and(|&q| q >= n) {
                continue;
            }
            let i = *indices.entry(wires.clone()).or_insert_with(|| {
                let i = groups.len();
                for &q in &wires {
                    membership[q].push(i);
                }
                groups.push(wires);
                first_step.push(region.start);
                i
            });
            first_step[i] = first_step[i].min(region.start);
            ranges.insert((i, region.start, region.end));
        }
        let mut readers = vec![Vec::new(); membership.len()];
        let mut physical = BTreeMap::<_, Vec<_>>::new();
        if membership.iter().any(|m| m.len() > 1) {
            for &[a, b] in links {
                if a < n && b < n && circuit.qubit_roles.get(a) == circuit.qubit_roles.get(b) {
                    physical.entry(a).or_default().push(b);
                    physical.entry(b).or_default().push(a);
                }
            }
            // A reader belongs beside a check only when it interacts with every
            // member during that check's interval. Later correction gates are irrelevant.
            let mut events = vec![Vec::new(); n];
            for (t, column) in circuit.steps.iter().enumerate() {
                for op in column {
                    if let &[a, b] = op.qubits.as_slice() {
                        let (a, b) = (a as usize, b as usize);
                        if a >= n || b >= n {
                            continue;
                        }
                        for (q, peer) in [(a, b), (b, a)] {
                            if !membership[q].is_empty() && membership[peer].is_empty() {
                                events[q].push((t + 1, peer));
                            }
                        }
                    }
                }
            }
            for (i, start, end) in ranges {
                let mut touched = BTreeMap::<usize, usize>::new();
                for &q in &groups[i] {
                    let list = &events[q];
                    let start = list.partition_point(|&(t, _)| t < start);
                    let peers: BTreeSet<_> = list[start..]
                        .iter()
                        .take_while(|&&(t, _)| t <= end)
                        .map(|&(_, p)| p)
                        .collect();
                    for peer in peers {
                        *touched.entry(peer).or_default() += 1;
                    }
                }
                for (peer, count) in touched {
                    if count == groups[i].len() && readers[peer].last() != Some(&i) {
                        readers[peer].push(i);
                    }
                }
            }
        }
        Self {
            groups,
            membership,
            readers,
            physical,
            first_step,
        }
    }

    pub fn arrange(
        &self,
        circuit: &Circuit,
        graph: &[Neighbors],
        wires: &[usize],
        sites: &mut [Site],
    ) -> bool {
        if self.groups.is_empty() {
            return false;
        }
        let mut data: Vec<_> = wires
            .iter()
            .copied()
            .filter(|&q| !self.membership[q].is_empty())
            .collect();
        if !data.iter().any(|&q| self.membership[q].len() > 1) {
            return false;
        }
        data.sort_unstable();
        // A wire with k memberships has weight 1/k on each check. Thus a wire
        // common to two or three regions lies at their midpoint or centroid.
        let dot = |a: usize, b: usize| {
            let (a, b) = (&self.membership[a], &self.membership[b]);
            let (a, b) = if a.len() <= b.len() { (a, b) } else { (b, a) };
            let shared = a.iter().filter(|g| b.binary_search(g).is_ok()).count();
            shared as f64 / (a.len() as f64 * b.len() as f64)
        };
        let origin = *data
            .iter()
            .min_by_key(|&&q| (self.membership[q].len(), q))
            .unwrap();
        let inner = |a, b| dot(a, b) - dot(a, origin) - dot(b, origin) + dot(origin, origin);
        let furthest = |score: &dyn Fn(usize) -> f64| {
            *data
                .iter()
                .max_by(|&&a, &&b| score(a).total_cmp(&score(b)).then(b.cmp(&a)))
                .unwrap()
        };
        let u = furthest(&|q| inner(q, q));
        let span = inner(u, u).sqrt();
        if span < 1e-9 {
            return false;
        }
        let x = |q| inner(q, u) / span;
        let v = furthest(&|q| inner(q, q) - x(q) * x(q));
        let height = (inner(v, v) - x(v) * x(v)).max(0.).sqrt();
        let point = |q| {
            let y = if height > 1e-8 {
                (inner(q, v) - x(q) * x(v)) / height
            } else {
                0.
            };
            [x(q), y]
        };
        // If the two axes discard much of the membership geometry, sparse
        // support edges guide the ordinary interaction layout instead. Test
        // before placing anything so that fallback gets an untouched component.
        let mut energy = 0.;
        let mut residual = 0.;
        let projected: Vec<_> = data.iter().copied().map(point).collect();
        for (&q, &[x, y]) in data.iter().zip(&projected) {
            let norm = inner(q, q);
            energy += norm;
            residual += (norm - x * x - y * y).max(0.);
        }
        if residual > 0.2 * energy {
            return false;
        }
        // A seam read by a two-site check makes a natural horizontal axis.
        let groups: BTreeSet<_> = data
            .iter()
            .flat_map(|&q| &self.membership[q])
            .copied()
            .collect();
        let mut axis = [1., 0.];
        if let Some(&i) = groups
            .iter()
            .filter(|&&i| self.groups[i].len() == 2)
            .min_by_key(|&&i| (self.first_step[i], &self.groups[i]))
        {
            let a = point(self.groups[i][0]);
            let b = point(self.groups[i][1]);
            let d = (b[0] - a[0]).hypot(b[1] - a[1]);
            if d > 1e-8 {
                axis = [(b[0] - a[0]) / d, (b[1] - a[1]) / d];
            }
        }
        let mut used = Vacancies::default();
        let max_members = data
            .iter()
            .map(|&q| self.membership[q].len())
            .max()
            .unwrap();
        let center2 =
            [0, 1].map(|a| projected.iter().map(|p| p[a]).sum::<f64>() / data.len() as f64);
        let inset = data
            .iter()
            .any(|&q| (2..max_members).contains(&self.membership[q].len()));
        let scale = (2.5 * (data.len() as f64).sqrt()).max(if inset { 10. } else { 6. }) / span;
        for (&q, &point2) in data.iter().zip(&projected) {
            let [x, y] = if (2..max_members).contains(&self.membership[q].len()) {
                // An intermediate membership is set slightly inside the hull.
                // This makes each adjoining check visibly turn at the shared wire.
                [0, 1].map(|a| 0.7 * point2[a] + 0.3 * center2[a])
            } else {
                point2
            };
            sites[q] = take_site(
                [
                    scale * (axis[0] * x + axis[1] * y),
                    scale * (axis[0] * y - axis[1] * x),
                ],
                &mut used,
            );
        }
        let center = |w: &[usize], sites: &[Site]| {
            std::array::from_fn::<_, 2, _>(|a| {
                w.iter().map(|&q| sites[q][a] as f64).sum::<f64>() / w.len() as f64
            })
        };
        let middle = center(&data, sites);
        let bounds = [0, 1].map(|a| {
            let mut extent = [i64::MAX, i64::MIN];
            for &q in &data {
                extent = [extent[0].min(sites[q][a]), extent[1].max(sites[q][a])];
            }
            extent
        });
        let centers: BTreeMap<_, _> = groups
            .iter()
            .map(|&i| (i, center(&self.groups[i], sites)))
            .collect();
        for &q in wires {
            let records = &self.readers[q];
            if !records.is_empty() {
                let mut target = [0.; 2];
                for &i in records {
                    let c = centers[&i];
                    for j in 0..2 {
                        target[j] += c[j] / records.len() as f64;
                    }
                }
                sites[q] = take_site(target, &mut used);
            }
        }
        // Extend the remaining gate-connected pieces out from the side of the
        // checks they touch. A two-wire boundary then grows into a parallel row.
        let mut remaining: BTreeSet<_> = wires
            .iter()
            .copied()
            .filter(|&q| self.membership[q].is_empty() && self.readers[q].is_empty())
            .collect();
        while let Some(seed) = remaining.pop_first() {
            let mut part = vec![seed];
            let mut targets = Vec::new();
            let mut i = 0;
            while i < part.len() {
                let q = part[i];
                let mut sum = [0.; 2];
                let mut total = 0.;
                for &(p, w) in &graph[q] {
                    if !self.membership[p].is_empty() || !self.readers[p].is_empty() {
                        for a in 0..2 {
                            sum[a] += sites[p][a] as f64 * w as f64;
                        }
                        total += w as f64;
                    } else if circuit.qubit_roles.get(q) == circuit.qubit_roles.get(p)
                        && remaining.remove(&p)
                    {
                        part.push(p);
                    }
                }
                // A same-role physical connection to a data site distinguishes
                // the outside edge of a patch from its cross-patch readouts.
                let mut linked = [0.; 2];
                let mut count = 0;
                for &p in self.physical.get(&q).into_iter().flatten() {
                    if data.binary_search(&p).is_ok() {
                        count += 1;
                        for a in 0..2 {
                            linked[a] += sites[p][a] as f64;
                        }
                    } else if remaining.remove(&p) {
                        part.push(p);
                    }
                }
                targets.push(if count > 0 {
                    Some(linked.map(|s| s / count as f64))
                } else {
                    (total > 0.).then(|| sum.map(|s| s / total))
                });
                i += 1;
            }
            let count = targets.iter().flatten().count();
            let attachment = if count == 0 {
                middle
            } else {
                std::array::from_fn(|a| {
                    targets.iter().flatten().map(|p| p[a]).sum::<f64>() / count as f64
                })
            };
            let mut d = [attachment[0] - middle[0], attachment[1] - middle[1]];
            let norm = d[0].hypot(d[1]);
            d = if norm > 0.5 {
                d.map(|v| v / norm)
            } else {
                [0., -1.]
            };
            let outside = (0..2)
                .map(|a| (bounds[a][usize::from(d[a] > 0.)] as f64 - attachment[a]) * d[a])
                .sum::<f64>()
                .max(0.)
                + 2.;
            for (&q, p) in part.iter().zip(targets) {
                let t = p.unwrap_or(attachment);
                sites[q] = take_site([t[0] + outside * d[0], t[1] + outside * d[1]], &mut used);
            }
        }
        true
    }
}

/// Resolve projection collisions on successive square shells of the integer grid.
#[derive(Default)]
struct Vacancies {
    used: BTreeSet<Site>,
    next: BTreeMap<Site, usize>,
}

fn take_site(point: [f64; 2], vacancies: &mut Vacancies) -> Site {
    let [x, y] = point.map(|v| v.round() as i64);
    let next = vacancies.next.entry([x, y]).or_default();
    loop {
        let i = *next;
        *next += 1;
        let [dx, dy] = if i == 0 {
            [0, 0]
        } else {
            let r = i.isqrt().div_ceil(2);
            let k = i - (2 * r - 1).pow(2);
            let side = k % 4;
            // Visit the middle of each side first, then alternate offsets.
            let along = k / 4;
            let offset = along.div_ceil(2) as i64 * if along.is_multiple_of(2) { -1 } else { 1 };
            let r = r as i64;
            match side {
                0 => [offset, -r],
                1 => [-offset, r],
                2 => [r, offset],
                _ => [-r, -offset],
            }
        };
        let p = [x + dx, y + dy];
        if vacancies.used.insert(p) {
            return p;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::positions;
    use super::*;
    use quantsim_core::circuits::load_template;

    fn arrange(name: &str, step: usize) -> (Vec<Site>, Vec<CheckRegion>) {
        let mut circuit = load_template(name).unwrap();
        let mut checks = circuit.infer_check_regions();
        let layout = circuit.layout.take().unwrap();
        checks.extend(layout.check_regions);
        let p = positions(&circuit, step, &checks, &layout.links);
        assert_eq!(p.iter().collect::<BTreeSet<_>>().len(), p.len());
        (p, checks)
    }

    fn near_mean(p: &[Site], q: usize, members: &[usize], tolerance: f64) {
        for axis in 0..2 {
            let mean =
                members.iter().map(|&m| p[m][axis] as f64).sum::<f64>() / members.len() as f64;
            assert!(
                (p[q][axis] as f64 - mean).abs() <= tolerance,
                "q{q}, {members:?}: {p:?}"
            );
        }
    }

    #[test]
    fn steane_single_double_and_triple_memberships_share_boundaries() {
        let (p, checks) = arrange("error_correction_steane", 12);
        assert_eq!(checks.len(), 6);
        for (a, b, q) in [(0, 1, 2), (0, 3, 4), (1, 3, 5)] {
            let cross = |v: usize| {
                (p[b][0] - p[a][0]) * (p[v][1] - p[a][1])
                    - (p[b][1] - p[a][1]) * (p[v][0] - p[a][0])
            };
            let inset = cross(q) as f64 / cross(6) as f64;
            assert!(inset > 0.1 && inset < 0.6, "q{q} inset {inset}: {p:?}");
            for axis in 0..2 {
                let midpoint = (p[a][axis] + p[b][axis]) as f64 / 2.;
                assert!(
                    (p[q][axis] as f64 - (0.7 * midpoint + 0.3 * p[6][axis] as f64)).abs() <= 0.75
                );
            }
        }
        near_mean(&p, 6, &[0, 1, 3], 0.6);
        for (members, z, x) in [
            ([0, 2, 4, 6], 7, 10),
            ([1, 2, 5, 6], 8, 11),
            ([3, 4, 5, 6], 9, 12),
        ] {
            near_mean(&p, z, &members, 1.5);
            near_mean(&p, x, &members, 1.5);
        }
    }

    #[test]
    fn many_independent_overlaps_fall_back_to_the_compact_support_chain() {
        use quantsim_core::circuit::CheckBasis;
        let n = 257;
        let circuit = Circuit::new(n);
        let checks: Vec<_> = (1..n)
            .map(|q| CheckRegion {
                wires: vec![q - 1, q],
                basis: CheckBasis::Z,
                start: 1,
                end: 1,
            })
            .collect();
        let sites = positions(&circuit, 0, &checks, &[]);
        let width = super::super::side(n);
        for (q, &[x, y]) in sites.iter().enumerate() {
            let column = q as i64 % width;
            assert_eq!(y, q as i64 / width);
            assert_eq!(
                x,
                if y % 2 == 0 {
                    column
                } else {
                    width - 1 - column
                }
            );
        }
    }

    #[test]
    fn crowded_projection_fills_shells_without_holes() {
        let mut vacancies = Vacancies::default();
        for _ in 0..65 * 65 {
            take_site([0., 0.], &mut vacancies);
        }
        assert_eq!(vacancies.used.len(), 65 * 65);
        assert!(
            vacancies
                .used
                .iter()
                .all(|p| p.iter().all(|a| a.abs() <= 32))
        );
        assert_eq!(vacancies.next[&[0, 0]], 65 * 65);
    }

    #[test]
    fn lattice_surgery_shares_the_same_boundary_for_merge_readout_and_split() {
        let (p, checks) = arrange("error_correction_lattice_surgery", 5);
        assert_eq!(checks.len(), 7);
        assert_eq!(p[1][1], p[4][1]);
        assert_eq!(p[3][1], p[6][1]);
        assert_eq!(p[1][0], p[3][0]);
        assert_eq!(p[4][0], p[6][0]);
        assert!(p[1][0] < p[4][0]);
        near_mean(&p, 8, &[1, 4], 0.6);
        near_mean(&p, 9, &[3, 6], 0.6);
        near_mean(&p, 11, &[1, 3], 0.6);
        near_mean(&p, 12, &[4, 6], 0.6);
        near_mean(&p, 13, &[1, 4, 3, 6], 0.6);

        assert!(p[0][0] < p[1][0] && p[2][0] < p[3][0]);
        assert!(p[5][0] > p[4][0] && p[7][0] > p[6][0]);
        assert_eq!(p[0][1], p[1][1]);
        assert_eq!(p[2][1], p[3][1]);
        assert_eq!(p[5][1], p[4][1]);
        assert_eq!(p[7][1], p[6][1]);
    }
}
