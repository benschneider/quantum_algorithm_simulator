//! Compile phases and product amplitudes into bounded tables of output parities.
//! The phase can be nonlinear in the address. The address map itself must be affine.
use super::{Action, Product, TerminalMonomialRemap, B, C};

#[derive(Clone, Copy, Default)]
struct Form(u64, bool);
impl Form {
    fn xor(&mut self, other: Self) {
        self.0 ^= other.0;
        self.1 ^= other.1;
    }
}
#[derive(Clone, Copy)]
struct Term {
    target: Form,
    controls: [Form; 2],
    factors: [C; 2],
}
const TRUE: Form = Form(0, true);
mod paths;
pub(in crate::core::compact) use paths::try_paths;

fn apply_action(bits: &mut [Form], phases: &mut Vec<Term>, action: &Action) -> Option<()> {
    match *action {
        Action::Swap(a, b) => bits.swap(a as usize, b as usize),
        Action::Target {
            wire,
            flip,
            controls,
            phase,
        } => {
            let target = bits[wire as usize];
            let forms = controls.map(|c| c.map_or(TRUE, |q| bits[q as usize]));
            if let Some(factors) = phase {
                phases.push(Term {
                    target,
                    controls: forms,
                    factors,
                });
            }
            if flip {
                if controls[1].is_some() {
                    return None;
                }
                bits[wire as usize].xor(forms[0]);
            }
        }
    }
    Some(())
}
fn terms(source: &Product, map: &TerminalMonomialRemap) -> Option<Vec<Term>> {
    let mut bits = (0..map.width)
        .map(|i| Form(1 << i, false))
        .collect::<Vec<_>>();
    let mut phases = Vec::new();
    for action in &map.actions {
        apply_action(&mut bits, &mut phases, action)?;
    }
    let mut terms = source
        .0
        .iter()
        .zip(bits)
        .map(|(&factors, target)| Term {
            target,
            controls: [TRUE; 2],
            factors,
        })
        .collect::<Vec<_>>();
    terms.extend(phases);
    Some(terms)
}

#[derive(Default)]
struct Table {
    masks: Vec<u64>,
    values: Vec<C>,
}
impl Table {
    fn push(&mut self, t: &Term, limit: usize) -> bool {
        self.push_mode::<true>(t, limit)
    }
    // Planning uses the same mask packing without constructing weights.
    fn push_mode<const BUILD: bool>(&mut self, t: &Term, limit: usize) -> bool {
        // Identity factors need no bits.
        if t.factors == [C::ONE; 2] {
            return true;
        }
        let forms = [
            t.controls[0],
            t.controls[1],
            if t.factors[0] == t.factors[1] {
                TRUE
            } else {
                t.target
            },
        ];
        let count = self.masks.len();
        let mut codes = [0usize; 3];
        for (j, f) in forms.iter().enumerate() {
            if f.0 == 0 {
                continue;
            }
            let pos = self
                .masks
                .iter()
                .position(|m| *m == f.0)
                .unwrap_or_else(|| {
                    self.masks.push(f.0);
                    self.masks.len() - 1
                });
            codes[j] = 1 << pos;
        }
        if self.masks.len() > limit {
            self.masks.truncate(count);
            return false;
        }
        if !BUILD {
            return true;
        }
        if self.values.is_empty() {
            self.values.push(C::ONE);
        }
        for _ in count..self.masks.len() {
            self.values.extend_from_within(..);
        }
        for (i, v) in self.values.iter_mut().enumerate() {
            let bit = |j: usize| forms[j].1 ^ (i & codes[j] != 0);
            if bit(0) && bit(1) {
                *v *= t.factors[usize::from(bit(2))];
            }
        }
        true
    }
    fn apply(&self, width: usize, addresses: &[u64], out: &mut [C]) {
        if self.values.is_empty() {
            return;
        }
        self.project(width, addresses, |i, k| out[i] *= self.values[k as usize]);
    }
    fn project(&self, width: usize, addresses: &[u64], mut visit: impl FnMut(usize, u8)) {
        if addresses.len() < 1024 {
            for (pos, &a) in addresses.iter().enumerate() {
                let mut k = 0;
                for (i, m) in self.masks.iter().enumerate() {
                    k |= (((a & m).count_ones() as usize) & 1) << i;
                }
                visit(pos, k as u8);
            }
            return;
        }
        // Tabulate each input byte's contribution to the table address.
        let mut select = [[0u8; 256]; 8];
        for (j, table) in select.iter_mut().enumerate().take(width.div_ceil(8)) {
            for h in 0..8.min(width - j * 8) {
                let mut mask = 0;
                for (k, m) in self.masks.iter().enumerate() {
                    mask |= (((m >> (8 * j + h)) & 1) as u8) << k;
                }
                for i in 0..1 << h {
                    table[i + (1 << h)] = table[i] ^ mask;
                }
            }
        }
        for (pos, &a) in addresses.iter().enumerate() {
            let mut index = 0;
            let bytes = a.to_le_bytes();
            for (table, b) in select.iter().zip(bytes).take(width.div_ceil(8)) {
                index ^= table[b as usize];
            }
            visit(pos, index);
        }
    }
}

pub(super) fn evaluate(
    source: &Product,
    map: &TerminalMonomialRemap,
    addresses: &[B],
) -> Option<Vec<C>> {
    if addresses.len() < 64 || map.width > 64 {
        return None;
    }
    let terms = terms(source, map)?;
    let limit = (addresses.len().ilog2() as usize - 3).clamp(3, 8);
    let addr = addresses
        .iter()
        .map(|x| u64::try_from(x).unwrap())
        .collect::<Vec<_>>();
    let mut out = vec![C::ONE; addr.len()];
    let mut table = Table::default();
    for term in &terms {
        if !table.push(term, limit) {
            table.apply(map.width, &addr, &mut out);
            table.values.clear();
            table.masks.clear();
            let added = table.push(term, limit);
            debug_assert!(added);
        }
    }
    table.apply(map.width, &addr, &mut out);
    Some(out)
}
