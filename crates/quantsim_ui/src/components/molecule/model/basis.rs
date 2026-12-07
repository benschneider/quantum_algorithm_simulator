//! First two rows of the STO-3G basis from the EMSL Basis Set Exchange,
//! as tabulated in PySCF's gto/basis/sto-3g.dat (Hehre, Stewart & Pople, 1969).
use rustint::basis::{BasisSet, Nucleus, Shell};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Element {
    H,
    He,
    Li,
    Be,
    B,
    C,
    N,
    O,
    F,
    Ne,
}

impl Element {
    pub const ALL: &'static [Self] = &[
        Self::H,
        Self::He,
        Self::Li,
        Self::Be,
        Self::B,
        Self::C,
        Self::N,
        Self::O,
        Self::F,
        Self::Ne,
    ];

    pub fn symbol(self) -> &'static str {
        ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne"][self as usize]
    }

    pub fn charge(self) -> usize {
        self as usize + 1
    }

    pub fn orbitals(self) -> usize {
        if self.charge() <= 2 {
            1
        } else {
            5
        }
    }

    fn exponents(self) -> ([f64; 3], Option<[f64; 3]>) {
        match self {
            Self::H => ([3.42525091, 0.62391373, 0.16885540], None),
            Self::He => ([6.36242139, 1.15892300, 0.31364979], None),
            Self::Li => (
                [16.1195750, 2.9362007, 0.7946505],
                Some([0.6362897, 0.1478601, 0.0480887]),
            ),
            Self::Be => (
                [30.1678710, 5.4951153, 1.4871927],
                Some([1.3148331, 0.3055389, 0.0993707]),
            ),
            Self::B => (
                [48.7911130, 8.8873622, 2.4052670],
                Some([2.2369561, 0.5198205, 0.1690618]),
            ),
            Self::C => (
                [71.6168370, 13.0450960, 3.5305122],
                Some([2.9412494, 0.6834831, 0.2222899]),
            ),
            Self::N => (
                [99.1061690, 18.0523120, 4.8856602],
                Some([3.7804559, 0.8784966, 0.2857144]),
            ),
            Self::O => (
                [130.7093200, 23.8088610, 6.4436083],
                Some([5.0331513, 1.1695961, 0.3803890]),
            ),
            Self::F => (
                [166.6791300, 30.3608120, 8.2168207],
                Some([6.4648032, 1.5022812, 0.4885885]),
            ),
            Self::Ne => (
                [207.0156100, 37.7081510, 10.2052970],
                Some([8.2463151, 1.9162662, 0.6232293]),
            ),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Atom {
    pub element: Element,
    /// Planar coordinates in ångströms.
    pub xy: [f64; 2],
}

impl Atom {
    pub fn distance(&self, other: &Self) -> f64 {
        (self.xy[0] - other.xy[0]).hypot(self.xy[1] - other.xy[1])
    }
}

pub(super) fn build(atoms: &[Atom]) -> BasisSet {
    let mut nuclei = Vec::with_capacity(atoms.len());
    let mut shells = Vec::new();
    for (atom_idx, atom) in atoms.iter().enumerate() {
        let center = [atom.xy[0] / super::BOHR, atom.xy[1] / super::BOHR, 0.];
        nuclei.push(Nucleus {
            charge: atom.element.charge() as f64,
            position: center,
        });
        let mut add_shell = |l, exponents: [f64; 3], coefficients: [f64; 3]| {
            shells.push(Shell {
                l,
                center,
                exponents: exponents.to_vec(),
                coefficients: coefficients.to_vec(),
                atom_idx,
            });
        };
        let (inner, outer) = atom.element.exponents();
        add_shell(0, inner, [0.15432897, 0.53532814, 0.44463454]);
        if let Some(outer) = outer {
            add_shell(0, outer, [-0.09996723, 0.39951283, 0.70011547]);
            add_shell(1, outer, [0.15591627, 0.60768372, 0.39195739]);
        }
    }
    BasisSet::new(shells, nuclei)
}
