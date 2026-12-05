//! Compare exact cut-frontier storage using the same compiled incoming transitions.
#[path = "../gate-dominance/src/heap.rs"]
mod heap;
use std::{
    collections::HashMap,
    env, fs,
    hash::{DefaultHasher, Hash, Hasher},
    time::Instant,
};

fn memory_budget() -> usize {
    256 << 20
}

#[cfg(arbitrary)]
type Scalar = num_bigint::BigInt;
#[cfg(not(arbitrary))]
type Scalar = i128;
type Value = [Scalar; 4];

fn rotate(x: &Value, k: u8) -> Value {
    std::array::from_fn(|j| {
        let i = (j + 8 - k as usize) & 7;
        if i < 4 {
            x[i].clone()
        } else {
            -&x[i - 4]
        }
    })
}

// Compare signed rotations by index; allocate the chosen coefficients just once.
fn compare_digit(value: &Value, i: usize, j: usize) -> std::cmp::Ordering {
    let a = &value[i & 3];
    let b = &value[j & 3];
    #[cfg(arbitrary)]
    let (aneg, bneg, magnitude) = {
        use num_bigint::Sign::{Minus, NoSign};
        (
            (a.sign() == Minus) ^ (i & 4 != 0 && a.sign() != NoSign),
            (b.sign() == Minus) ^ (j & 4 != 0 && b.sign() != NoSign),
            a.magnitude().cmp(b.magnitude()),
        )
    };
    #[cfg(not(arbitrary))]
    let (aneg, bneg, magnitude) = (
        (*a < 0) ^ (i & 4 != 0 && *a != 0),
        (*b < 0) ^ (j & 4 != 0 && *b != 0),
        a.unsigned_abs().cmp(&b.unsigned_abs()),
    );
    bneg.cmp(&aneg)
        .then(if aneg { magnitude.reverse() } else { magnitude })
}

fn representative(x: Value) -> (Value, u32) {
    let mut best = 0;
    for k in 1..8 {
        let cmp = (0..4)
            .map(|j| compare_digit(&x, (j + 8 - k) & 7, (j + 8 - best) & 7))
            .find(|cmp| !cmp.is_eq());
        if cmp.is_some_and(|cmp| cmp.is_gt()) {
            best = k;
        }
    }
    if best == 0 {
        (x, 0)
    } else {
        (rotate(&x, best as u8), (8 - best) as u32)
    }
}

trait Frontier {
    fn reserve(entries: usize) -> Self;
    fn read(&self, i: usize) -> (&Value, u8);
    fn push(&mut self, value: Value);
}

impl Frontier for Vec<Value> {
    fn reserve(entries: usize) -> Self {
        Vec::with_capacity(entries)
    }
    fn read(&self, i: usize) -> (&Value, u8) {
        (&self[i], 0)
    }
    fn push(&mut self, value: Value) {
        Vec::push(self, value);
    }
}

struct Palette<const UNITS: bool> {
    handles: Vec<u32>,
    values: Vec<Value>,
    // Slots store one-based IDs; coefficient keys live only once.
    slots: Vec<u32>,
}

fn hash(value: &Value) -> usize {
    let mut h = DefaultHasher::new();
    value.hash(&mut h);
    h.finish() as usize
}

fn slot(value: &Value, values: &[Value], slots: &[u32]) -> usize {
    let mask = slots.len() - 1;
    let mut pos = hash(value) & mask;
    while slots[pos] != 0 && values[slots[pos] as usize - 1] != *value {
        pos = (pos + 1) & mask;
    }
    pos
}

impl<const UNITS: bool> Frontier for Palette<UNITS> {
    fn reserve(entries: usize) -> Self {
        Self {
            handles: Vec::with_capacity(entries),
            values: Vec::new(),
            slots: vec![0; 8],
        }
    }
    fn read(&self, i: usize) -> (&Value, u8) {
        let h = self.handles[i];
        (
            &self.values[(h >> 3) as usize],
            if UNITS { (h & 7) as u8 } else { 0 },
        )
    }
    fn push(&mut self, x: Value) {
        let (value, phase) = if UNITS { representative(x) } else { (x, 0) };
        let mut pos = slot(&value, &self.values, &self.slots);
        if self.slots[pos] == 0 {
            if (self.values.len() + 1) * 4 > self.slots.len() * 3 {
                self.slots = vec![0; self.slots.len() * 2];
                for (i, key) in self.values.iter().enumerate() {
                    let s = slot(key, &self.values, &self.slots);
                    self.slots[s] = i as u32 + 1;
                }
                pos = slot(&value, &self.values, &self.slots);
            }
            self.values.push(value);
            self.slots[pos] = self.values.len() as u32;
        }
        self.handles.push(((self.slots[pos] - 1) << 3) | phase);
    }
}

struct Layer {
    ends: Vec<usize>,
    incoming: Vec<(usize, u8)>,
}

fn compile(rows: &[u128], phases: &[u8]) -> Vec<Layer> {
    let mut keys = vec![0u128];
    rows.iter()
        .enumerate()
        .map(|(i, row)| {
            let remaining = u128::MAX.checked_shl((i + 1) as u32).unwrap_or(0);
            let mut index = HashMap::new();
            let mut sources = Vec::<Vec<(usize, u8)>>::new();
            for (parent, key) in keys.iter().enumerate() {
                let rest = key & remaining;
                let k = phases[i] ^ (((key >> i) & 1) as u8 * 4);
                // High bit marks the branch on which the output address contributes.
                for (dest, exponent) in [(rest, 0), (rest ^ (row & remaining), 8 + k)] {
                    let id = *index.entry(dest).or_insert_with(|| {
                        sources.push(Vec::new());
                        sources.len() - 1
                    });
                    sources[id].push((parent, exponent));
                }
            }
            keys.resize(sources.len(), 0);
            for (key, id) in index {
                keys[id] = key;
            }
            let mut incoming = Vec::new();
            let ends = sources
                .into_iter()
                .map(|arcs| {
                    incoming.extend(arcs);
                    incoming.len()
                })
                .collect();
            Layer { ends, incoming }
        })
        .collect()
}

fn evaluate<F: Frontier>(layers: &[Layer], address: u128) -> Value {
    let mut active = F::reserve(1);
    active.push([1, 0, 0, 0].map(Scalar::from));
    for (q, layer) in layers.iter().enumerate() {
        let out_sign = ((address >> q & 1) * 4) as u8;
        let mut out = F::reserve(layer.ends.len());
        let mut start = 0;
        for &end in &layer.ends {
            let mut sum = Value::default();
            for &(parent, code) in &layer.incoming[start..end] {
                let (x, base) = active.read(parent);
                let phase = if code == 0 {
                    base
                } else {
                    (base + ((code & 7) ^ out_sign)) & 7
                };
                for (j, v) in x.iter().enumerate() {
                    let k = j + phase as usize;
                    if k & 4 == 0 {
                        sum[k & 3] += v;
                    } else {
                        sum[k & 3] -= v;
                    }
                }
            }
            out.push(sum);
            start = end;
        }
        active = out;
    }
    let (value, phase) = active.read(0);
    rotate(value, phase)
}

fn main() {
    let args: Vec<_> = env::args().collect();
    if args[1] == "--check-units" {
        for mask in 0..625 {
            let x = std::array::from_fn(|i| Scalar::from((mask / 5i32.pow(i as u32)) % 5 - 2));
            let canonical = (0..8).map(|k| rotate(&x, k)).max().unwrap();
            for k in 0..8 {
                let v = rotate(&x, k);
                let (stored, undo) = representative(v.clone());
                assert_eq!(stored, canonical);
                assert_eq!(rotate(&stored, undo as u8), v);
            }
        }
        return;
    }
    let data = fs::read_to_string(&args[2]).unwrap();
    let mut lines = data.lines();
    let parse = |s: &str| {
        s.split_whitespace()
            .map(|v| v.parse::<u128>().unwrap())
            .collect::<Vec<_>>()
    };
    let rows = parse(lines.next().unwrap());
    let phases = parse(lines.next().unwrap())
        .into_iter()
        .map(|v| v as u8)
        .collect::<Vec<_>>();
    let addresses = parse(lines.next().unwrap());
    assert!(rows.len() <= if cfg!(arbitrary) { 128 } else { 126 });
    let layers = compile(&rows, &phases);
    let run = match args[1].as_str() {
        "inline" => evaluate::<Vec<Value>>,
        "intern" => evaluate::<Palette<false>>,
        "units" => evaluate::<Palette<true>>,
        _ => panic!(),
    };
    // Cap rank at ten in the fixtures, matching the native cut-readout admission limit.
    assert!(layers.iter().all(|l| l.ends.len() <= 1024));
    let baseline = heap::start();
    let start = Instant::now();
    let repeats = 8;
    for _ in 0..repeats {
        for &address in &addresses {
            std::hint::black_box(run(&layers, address));
        }
    }
    let ms = start.elapsed().as_secs_f64() * 1000. / f64::from(repeats);
    let extra = heap::peak() - baseline;
    print!("{ms:.6},{extra}");
    for address in addresses {
        for c in run(&layers, address) {
            print!(",{c}");
        }
    }
    println!();
}
