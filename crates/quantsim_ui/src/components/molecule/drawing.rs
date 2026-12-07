//! Schematic molecular geometry. Distance guides are independent of the Hamiltonian.
use super::{
    label,
    model::{Atom, Element},
    AMBER, BG, BLUE, PAPER,
};
use egui::{pos2, vec2, Align2, Color32, FontId, Painter, Pos2, Rect};

fn color(element: Element) -> Color32 {
    match element {
        Element::H => PAPER,
        Element::He => Color32::from_rgb(174, 223, 219),
        Element::Li => Color32::from_rgb(190, 161, 222),
        Element::Be => Color32::from_rgb(169, 199, 133),
        Element::B => Color32::from_rgb(222, 177, 147),
        Element::C => Color32::from_rgb(173, 184, 196),
        Element::N => BLUE,
        Element::O => Color32::from_rgb(235, 133, 113),
        Element::F => Color32::from_rgb(150, 203, 157),
        Element::Ne => Color32::from_rgb(164, 205, 226),
    }
}

/// Diagram points, chosen separately from physical radii so symbols remain readable.
pub(super) fn radius(element: Element) -> f32 {
    match element {
        Element::H | Element::He => 13.,
        Element::Li | Element::Be => 18.,
        _ => 16.,
    }
}

pub(super) fn paint_atom(
    painter: &Painter,
    element: Element,
    pos: Pos2,
    radius: f32,
    selected: bool,
) {
    let fill = color(element);
    // Offset concentric disks give the spheres a common upper-left light.
    painter.circle_filled(
        pos + vec2(0., 1.5),
        radius + 1.,
        Color32::from_black_alpha(88),
    );
    for i in 0..=8 {
        let t = i as f32 / 8.;
        painter.circle_filled(
            pos + vec2(-0.24, -0.26) * (radius * t),
            radius * (1. - 0.65 * t),
            fill.lerp_to_gamma(BG, 0.23 * (1. - t)),
        );
    }
    label(
        painter,
        pos,
        element.symbol(),
        (radius * 1.08).clamp(11., 26.),
        BG,
    );
    if selected {
        painter.circle_stroke(pos, radius + 3.5, (2., AMBER));
    }
}

// Cordero et al., Dalton Trans. (2008), Table 2, Å; carbon uses the sp³ radius.
// https://doi.org/10.1039/B801115J
fn covalent_radius(element: Element) -> Option<f64> {
    Some(match element {
        Element::H => 0.31,
        Element::Li => 1.28,
        Element::Be => 0.96,
        Element::B => 0.84,
        Element::C => 0.76,
        Element::N => 0.71,
        Element::O => 0.66,
        Element::F => 0.57,
        Element::He | Element::Ne => return None,
    })
}

/// Display nearby pairs between half and 1.25 times their summed radii.
/// The lower bound suppresses near-coincident placements while dragging.
/// This estimates connectivity; it does not measure bond order or stability.
fn near_pair(a: &Atom, b: &Atom) -> bool {
    let (Some(ra), Some(rb)) = (covalent_radius(a.element), covalent_radius(b.element)) else {
        return false;
    };
    let sum = ra + rb;
    (0.5 * sum..=1.25 * sum).contains(&a.distance(b))
}

pub(super) fn paint_links(painter: &Painter, atoms: &[Atom], positions: &[Pos2]) {
    debug_assert_eq!(atoms.len(), positions.len());
    for (i, atom) in atoms.iter().enumerate() {
        for (j, other) in atoms[..i].iter().enumerate() {
            if near_pair(atom, other) {
                paint_link(
                    painter,
                    [positions[i], positions[j]],
                    [atom.element, other.element],
                );
            }
        }
    }
}

pub(super) fn paint_link(painter: &Painter, ends: [Pos2; 2], elements: [Element; 2]) {
    let mid = ends[0].lerp(ends[1], 0.5);
    painter.line_segment(ends, (6., Color32::from_rgb(59, 66, 75)));
    for (end, element) in ends.into_iter().zip(elements) {
        painter.line_segment([end, mid], (3.5, color(element).gamma_multiply(0.83)));
    }
}

pub(super) fn paint_scale(painter: &Painter, rect: Rect, points_per_angstrom: f32) {
    if rect.width() < 75. || !points_per_angstrom.is_finite() || points_per_angstrom <= 0. {
        return;
    }
    let max_width = (rect.width() * 0.24).min(80.);
    let max_distance = max_width / points_per_angstrom;
    let decade = 10.0_f32.powf(max_distance.log10().floor());
    let ratio = max_distance / decade;
    let unit = if ratio >= 5. {
        5.
    } else if ratio >= 2. {
        2.
    } else {
        1.
    };
    let distance = unit * decade;
    let a = pos2(rect.left() + 12., rect.bottom() - 9.);
    let b = a + vec2(distance * points_per_angstrom, 0.);
    painter.line_segment([a, b], (1., PAPER));
    for end in [a, b] {
        painter.line_segment([end - vec2(0., 2.), end + vec2(0., 2.)], (1., PAPER));
    }
    let precision = (-decade.log10()).round().max(0.) as usize;
    painter.text(
        a - vec2(0., 2.),
        Align2::LEFT_BOTTOM,
        format!("{distance:.precision$} Å"),
        FontId::proportional(11.),
        PAPER,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(element: Element, xy: [f64; 2]) -> Atom {
        Atom { element, xy }
    }

    #[test]
    fn water_links_each_hydrogen_to_oxygen() {
        let o = atom(Element::O, [0., 0.]);
        let a = atom(Element::H, [-0.758, 0.586]);
        let b = atom(Element::H, [0.758, 0.586]);
        assert!(near_pair(&o, &a));
        assert!(near_pair(&b, &o));
        assert!(!near_pair(&a, &b));
    }

    #[test]
    fn separates_fragments_and_omits_overlaps_and_noble_gases() {
        let h = |x| atom(Element::H, [x, 0.]);
        assert!(near_pair(&h(0.), &h(0.74)));
        assert!(near_pair(&h(4.), &h(4.74)));
        assert!(!near_pair(&h(0.74), &h(4.)));
        assert!(!near_pair(&h(0.), &h(0.)));
        assert!(near_pair(&h(0.), &atom(Element::Li, [1.6, 0.])));
        for element in [Element::He, Element::Ne] {
            assert!(!near_pair(&h(0.), &atom(element, [0.7, 0.])));
        }
    }
}
