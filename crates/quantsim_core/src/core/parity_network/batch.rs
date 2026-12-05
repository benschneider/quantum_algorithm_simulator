//! Evaluate independent parity observables within one numerical arena budget.
use super::{ParityPlan, Result, C};
use std::{cmp::Reverse, collections::BTreeMap};

struct Job<'a> {
    plan: &'a ParityPlan,
    value: f64,
    gradient: Vec<f64>,
}

#[derive(Default)]
struct Lane<'a> {
    #[cfg(not(target_arch = "wasm32"))]
    offset: usize,
    jobs: Vec<Job<'a>>,
    indices: Vec<u32>,
    prefix: Vec<C>,
}
impl Lane<'_> {
    fn run(&mut self, params: &[f64], a: &mut [C]) -> Result<()> {
        for job in &mut self.jobs {
            let n = job.plan.entries;
            job.value = job.plan.contract(
                params,
                &mut job.gradient,
                &mut a[..job.plan.storage()],
                &mut self.indices,
                &mut self.prefix,
                n,
            )?;
        }
        Ok(())
    }
}
// Metadata only. Defer allocating result and scratch buffers until the
// schedule has been chosen. Lengths are in Complex64 entries.
#[derive(Default)]
struct Queue {
    ids: Vec<usize>,
    len: usize,
    work: u128,
}
#[derive(Default)]
struct Group {
    lanes: Vec<Queue>,
    len: usize,
    duration: u128,
}
impl Group {
    fn push(&mut self, i: usize, id: usize, p: &ParityPlan) {
        if i == self.lanes.len() {
            self.lanes.push(Queue::default());
        }
        let lane = &mut self.lanes[i];
        self.len += p.storage().saturating_sub(lane.len);
        lane.len = lane.len.max(p.storage());
        lane.work += p.input_visits().max(1) as u128;
        lane.ids.push(id);
        self.duration = self.duration.max(lane.work);
    }
    // Fill a gap in time and space, without extending this group.
    fn fit(&self, p: &ParityPlan, cap: usize, workers: usize) -> Option<usize> {
        let spare = cap - self.len;
        if self.lanes.len() < workers && p.storage() <= spare {
            return Some(self.lanes.len());
        }
        self.lanes
            .iter()
            .enumerate()
            .filter(|(_, l)| {
                p.storage().saturating_sub(l.len) <= spare
                    && l.work + p.input_visits().max(1) as u128 <= self.duration
            })
            .min_by_key(|(_, l)| l.work)
            .map(|(j, _)| j)
    }
}
fn schedule(plans: &[&ParityPlan], workers: usize, cap: usize) -> Vec<Group> {
    let mut jobs: Vec<_> = (0..plans.len()).collect();
    if workers > 1 {
        jobs.sort_by_key(|&i| Reverse(plans[i].input_visits()));
    }
    let mut groups = BTreeMap::<usize, Group>::new();
    for &i in &jobs {
        let p = plans[i];
        let width = workers.min(cap / p.storage());
        let b = groups.entry(width).or_default();
        let lane = if b.lanes.len() < width {
            b.lanes.len()
        } else {
            (0..width).min_by_key(|&j| b.lanes[j].work).unwrap()
        };
        b.push(lane, i, p);
    }
    let ordinary: Vec<_> = groups.into_values().collect();
    if ordinary.len() < 2 {
        return ordinary;
    }
    // First fit in descending work order. A new group lasts for the
    // duration of its first job. Search a bounded set of recent groups
    // to avoid quadratic planning on long lists of incompatible jobs.
    let mut packed: Vec<Group> = vec![];
    for i in jobs {
        let start = packed.len().saturating_sub(64);
        let p = plans[i];
        let slot = packed[start..]
            .iter()
            .enumerate()
            .find_map(|(j, g)| g.fit(p, cap, workers).map(|lane| (start + j, lane)));
        let (j, lane) = slot.unwrap_or_else(|| {
            packed.push(Group::default());
            (packed.len() - 1, 0)
        });
        packed[j].push(lane, i, p);
    }
    // Each job occupies its buffer throughout its lane. In visit units,
    // sum(work * storage) / cap bounds the duration from below, as
    // does sum(work) / workers. Allow extra barriers only when the
    // memory bound is larger. Visits are an estimate, not a clock.
    if packed.len() > ordinary.len() {
        let mut area = 0u128;
        let mut work = 0u128;
        for p in plans {
            let v = p.input_visits().max(1) as u128;
            area += v * p.storage() as u128;
            work += v;
        }
        if area / cap as u128 <= work / workers as u128 {
            return ordinary;
        }
    }
    // A small penalty for each fork/join avoids a proliferation of
    // barriers when jobs cost only a few thousand input visits.
    let cost = |groups: &[Group]| groups.iter().map(|g| g.duration + 8192).sum::<u128>();
    if cost(&packed) < cost(&ordinary) {
        packed
    } else {
        ordinary
    }
}

fn run(lanes: &mut [Lane<'_>], arena: &mut [C], params: &[f64]) -> Result<()> {
    #[cfg(not(target_arch = "wasm32"))]
    if lanes.len() > 1 {
        let (l, r) = lanes.split_at_mut(lanes.len() / 2);
        let (a, b) = arena.split_at_mut(r[0].offset - l[0].offset);
        let (x, y) = rayon::join(|| run(l, a, params), || run(r, b, params));
        return x.and(y);
    }
    debug_assert_eq!(lanes.len(), 1);
    lanes[0].run(params, arena)
}

/// Reusable batch of independent observables evaluated at a common binding.
/// Plans may have different gates and readouts, with the same parameter count.
/// Execution order can vary. Each result retains its plan's serial arithmetic.
///
/// ```
/// use quantsim_core::core::parity_network::{Gate,ParityBatch,ParityPlan};
/// let g = [Gate::Phase {wires:vec![0,1],slot:0,scale:1.},
///          Gate::Mix {wire:0,slot:1,scale:1.}];
/// let a = ParityPlan::new(2,2,&g,&[0,1]).unwrap();
/// let b = ParityPlan::new(2,2,&g,&[0]).unwrap();
/// let mut batch = ParityBatch::new([&a,&b],2,32<<20).unwrap();
/// for params in [[0.,0.3],[0.5,0.3]] {
///     let rows = batch.evaluate(&params).unwrap();
///     for ((value,grad),plan) in rows.zip([&a,&b]) {
///         let (v,g) = plan.evaluate(&params).unwrap();
///         assert_eq!((value,grad), (v,g.as_slice()));
///     }
/// }
/// ```
pub struct ParityBatch<'a> {
    bands: Vec<Vec<Lane<'a>>>,
    positions: Vec<(usize, usize, usize)>,
    params: Option<usize>,
    arena: Vec<C>,
}

impl<'a> ParityBatch<'a> {
    /// Allocate a shared arena for values and adjoints using at most `arena_budget_bytes`.
    /// Plan metadata, result rows, indices and product scratch are separate.
    /// Reject if any single plan exceeds the allowance. Uses up to `workers`
    /// lanes on the current Rayon pool. WebAssembly always uses one lane.
    pub fn new(
        plans: impl IntoIterator<Item = &'a ParityPlan>,
        workers: usize,
        arena_budget_bytes: usize,
    ) -> Result<Self> {
        if workers == 0 {
            return Err("zero batch workers");
        }
        #[cfg(not(target_arch = "wasm32"))]
        let workers = if workers > 1 {
            workers.min(rayon::current_num_threads())
        } else {
            1
        };
        #[cfg(target_arch = "wasm32")]
        let workers = 1;
        let mut list = vec![];
        let mut params = None;
        for p in plans {
            if *params.get_or_insert(p.params) != p.params {
                return Err("batch parameter counts differ");
            }
            if p.arena_bytes() > arena_budget_bytes {
                return Err("plan exceeds batch arena budget");
            }
            list.push(p);
        }
        let cap = arena_budget_bytes / std::mem::size_of::<C>();
        let groups = schedule(&list, workers, cap);
        let mut positions = vec![(0, 0, 0); list.len()];
        let mut entries = 0;
        let mut bands = Vec::with_capacity(groups.len());
        for g in groups {
            let mut offset = 0;
            let mut lanes = Vec::with_capacity(g.lanes.len());
            for queue in g.lanes {
                let mut lane = Lane {
                    #[cfg(not(target_arch = "wasm32"))]
                    offset,
                    jobs: Vec::with_capacity(queue.ids.len()),
                    ..Lane::default()
                };
                offset += queue.len;
                let mut n = 0;
                for i in queue.ids {
                    let p = list[i];
                    positions[i] = (bands.len(), lanes.len(), lane.jobs.len());
                    lane.jobs.push(Job {
                        plan: p,
                        value: 0.,
                        gradient: vec![0.; p.params],
                    });
                    n = n.max(p.max_inputs);
                }
                lane.indices.resize(n, 0);
                lane.prefix.resize(n, C::ONE);
                lanes.push(lane);
            }
            debug_assert_eq!(offset, g.len);
            debug_assert!(offset <= cap);
            entries = entries.max(offset);
            bands.push(lanes);
        }
        Ok(Self {
            bands,
            positions,
            params,
            arena: vec![C::ZERO; entries],
        })
    }

    /// Logical bytes of numerical arena storage across all lanes.
    pub fn arena_bytes(&self) -> usize {
        self.arena.len() * std::mem::size_of::<C>()
    }

    /// Maximum number of simultaneous evaluations in this schedule.
    pub fn lanes(&self) -> usize {
        self.bands.iter().map(Vec::len).max().unwrap_or(0)
    }

    /// Evaluate all plans. Return rows in the original input order only after
    /// all jobs succeed. Evaluating again after an error resets active buffers.
    pub fn evaluate(
        &mut self,
        params: &[f64],
    ) -> Result<impl ExactSizeIterator<Item = (f64, &[f64])>> {
        if self.params.is_some_and(|n| n != params.len()) || params.iter().any(|v| !v.is_finite()) {
            return Err("invalid parameters");
        }
        for b in &mut self.bands {
            run(b, &mut self.arena, params)?;
        }
        let bands = &self.bands;
        Ok(self.positions.iter().map(move |&(b, l, i)| {
            let job = &bands[b][l].jobs[i];
            (job.value, job.gradient.as_slice())
        }))
    }
}
