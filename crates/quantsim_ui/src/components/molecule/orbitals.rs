use super::{
    active_readout::DeterminantModel,
    drawing::{paint_atom, paint_link, paint_links, paint_scale, radius},
    model::{Atom, OrbitalGeometry},
    BG, BLUE,
};
use egui::{vec2, Sense, Ui};
use quantsim_core::core::engine::QuantumState;

pub(super) fn show(
    ui: &mut Ui,
    geometry: &OrbitalGeometry,
    selected: &mut Option<usize>,
    step: usize,
    state: Option<&QuantumState>,
) {
    let occupation = state.and_then(occupations);
    show_readout(
        ui,
        &geometry.atoms,
        geometry.links,
        &geometry.weights,
        selected,
        step,
        occupation.as_ref().map(|counts| counts.as_slice()),
    );
}

pub(super) fn show_sector(
    ui: &mut Ui,
    model: &DeterminantModel,
    selected: &mut Option<usize>,
    step: usize,
    state: Option<&QuantumState>,
) {
    let sector = &model.sector;
    let support = state.map(|s| sector_support(s, &model.addresses, &model.unused));
    let counts = match (state, support) {
        (Some(s), Some(SectorSupport::Physical { norm })) => Some(sector_occupations(
            s,
            &sector.masks,
            &model.addresses,
            sector.orbitals,
            norm,
        )),
        _ => None,
    };
    show_readout(
        ui,
        &model.atoms,
        None,
        &model.weights,
        selected,
        step,
        counts.as_deref(),
    );
    if let Some(SectorSupport::Outside { fraction }) = support {
        let percent = 100. * fraction;
        let amount = if percent < 0.01 {
            "Less than 0.01%".to_string()
        } else {
            format!("{percent:.2}%")
        };
        ui.label(format!("{amount} of this step’s probability is outside the determinant basis. Orbital occupations are undefined."));
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum SectorSupport {
    Physical { norm: f64 },
    Outside { fraction: f64 },
    Invalid,
}

/// Report padding before interpreting computational addresses as determinants.
pub(super) fn sector_support(
    state: &QuantumState,
    addresses: &[usize],
    unused: &[usize],
) -> SectorSupport {
    let size = addresses.len() + unused.len();
    if addresses.is_empty()
        || size != state.state_vector.len()
        || state.num_qubits != size.trailing_zeros() as usize
    {
        return SectorSupport::Invalid;
    }
    // Both address lists are validated once when the molecule is exported.
    let norm = |indices: &[usize]| {
        indices
            .iter()
            .map(|&i| {
                let a = state.state_vector[i];
                f64::from(a.re).powi(2) + f64::from(a.im).powi(2)
            })
            .sum::<f64>()
    };
    let inside = norm(addresses);
    let outside = norm(unused);
    let total = inside + outside;
    if !total.is_finite() || total <= 0. {
        return SectorSupport::Invalid;
    }
    let fraction = outside / total;
    // Allow accumulated single-precision gate roundoff in nominally empty addresses.
    if fraction <= 1e-10 {
        SectorSupport::Physical { norm: inside }
    } else {
        SectorSupport::Outside { fraction }
    }
}

fn sector_occupations(
    state: &QuantumState,
    masks: &[usize],
    addresses: &[usize],
    orbitals: usize,
    norm: f64,
) -> Vec<f64> {
    let mut counts = vec![0.; orbitals];
    for (&mask, &address) in masks.iter().zip(addresses) {
        let amp = state.state_vector[address];
        let probability = (f64::from(amp.re).powi(2) + f64::from(amp.im).powi(2)) / norm;
        for (i, value) in counts.iter_mut().enumerate() {
            let alpha = (mask >> i) & 1;
            let beta = (mask >> (i + orbitals)) & 1;
            *value += probability * (alpha + beta) as f64;
        }
    }
    counts
}

fn show_readout(
    ui: &mut Ui,
    atoms: &[Atom],
    links: Option<&[[usize; 2]]>,
    weights: &[impl AsRef<[f64]>],
    selected: &mut Option<usize>,
    step: usize,
    occupation: Option<&[f64]>,
) {
    if atoms.is_empty() {
        return;
    }
    let mut i = selected.filter(|&i| i < atoms.len()).unwrap_or(0);
    let atom_name = |i: usize| format!("{} {}", atoms[i].element.symbol(), i + 1);
    ui.horizontal_wrapped(|ui| {
        egui::ComboBox::from_label("Inspect atom")
            .width(60.)
            .selected_text(atom_name(i))
            .show_ui(ui, |ui| {
                for atom in 0..atoms.len() {
                    ui.selectable_value(&mut i, atom, atom_name(atom));
                }
            });
    });
    atom_map(ui, atoms, links, &mut i);
    ui.small(if links.is_some() {
        "Links show the two O–H pairs in the stretch."
    } else {
        "Links are estimated from interatomic distances."
    });
    *selected = Some(i);
    let meter_width = ((ui.available_width() - 64.) / 2.).clamp(32., 115.);
    egui::Grid::new("active_orbital_readout").show(ui, |ui| {
        ui.strong("Orbital");
        ui.strong(format!("{} share", atom_name(i))).on_hover_text(
            "Löwdin weights at this geometry. The atom shares in each orbital add to 100%.",
        );
        ui.strong(format!("Electrons · step {step}")).on_hover_text(
            "Expected active electrons in this orbital across the molecule, on a scale of 0 to 2.",
        );
        ui.end_row();
        for (orbital, fraction) in weights[i].as_ref().iter().enumerate() {
            ui.label(orbital.to_string());
            meter(
                ui,
                meter_width,
                *fraction,
                format!("{:.1}%", 100. * fraction),
            );
            if let Some(counts) = occupation {
                meter(
                    ui,
                    meter_width,
                    counts[orbital] / 2.,
                    format!("{:.3}", counts[orbital]),
                );
            } else {
                ui.monospace("—");
            }
            ui.end_row();
        }
    });
}

fn meter(ui: &mut Ui, width: f32, fraction: f64, value: String) {
    ui.vertical(|ui| {
        ui.spacing_mut().item_spacing.y = 1.;
        ui.monospace(value);
        let (track, _) = ui.allocate_exact_size(vec2(width, 4.), Sense::hover());
        ui.painter().rect_filled(
            track,
            2.,
            ui.visuals().widgets.noninteractive.bg_stroke.color,
        );
        let filled = fraction.clamp(0., 1.) as f32 * width;
        if filled > 0. {
            let color = if ui.visuals().dark_mode {
                BLUE
            } else {
                egui::Color32::from_rgb(40, 112, 152)
            };
            ui.painter().rect_filled(
                egui::Rect::from_min_size(track.min, vec2(filled, track.height())),
                2.,
                color,
            );
        }
    });
}

fn atom_map(ui: &mut Ui, atoms: &[Atom], links: Option<&[[usize; 2]]>, selected: &mut usize) {
    let width = ui.available_width().max(1.);
    let mut lo = atoms[0].xy;
    let mut hi = lo;
    for atom in atoms {
        for axis in 0..2 {
            lo[axis] = lo[axis].min(atom.xy[axis]);
            hi[axis] = hi[axis].max(atom.xy[axis]);
        }
    }
    let span_x = hi[0] - lo[0];
    let span_y = hi[1] - lo[1];
    let height = (88. * span_y as f32 + 60.).clamp(130., 280.);
    let (response, painter) = ui.allocate_painter(vec2(width, height), Sense::click());
    let rect = response.rect;
    painter.rect_filled(rect, 4., BG);
    let usable = egui::Rect::from_min_max(rect.min, rect.max - vec2(0., 24.));
    let scale = (f64::from((usable.width() - 52.).max(1.)) / span_x.max(0.1))
        .min(f64::from(usable.height() - 52.) / span_y.max(0.1))
        .min(105.);
    let positions: Vec<_> = atoms
        .iter()
        .map(|atom| {
            let dx = atom.xy[0] - 0.5 * (lo[0] + hi[0]);
            let dy = atom.xy[1] - 0.5 * (lo[1] + hi[1]);
            usable.center() + vec2((dx * scale) as f32, (-dy * scale) as f32)
        })
        .collect();
    if let Some(pointer) = response
        .interact_pointer_pos()
        .filter(|_| response.clicked())
    {
        if let Some((i, _)) = atoms
            .iter()
            .enumerate()
            .map(|(i, _)| (i, positions[i].distance(pointer)))
            .filter(|&(i, d)| d <= radius(atoms[i].element) + 5.)
            .min_by(|a, b| a.1.total_cmp(&b.1))
        {
            *selected = i;
        }
    }
    if let Some(pairs) = links {
        for &[a, b] in pairs {
            paint_link(
                &painter,
                [positions[a], positions[b]],
                [atoms[a].element, atoms[b].element],
            );
        }
    } else {
        paint_links(&painter, atoms, &positions);
    }
    for (i, atom) in atoms.iter().enumerate() {
        paint_atom(
            &painter,
            atom.element,
            positions[i],
            radius(atom.element),
            *selected == i,
        );
    }
    paint_scale(&painter, rect, scale as f32);
}

fn occupations(state: &QuantumState) -> Option<[f64; 2]> {
    if state.num_qubits != 2 || state.state_vector.len() != 4 {
        return None;
    }
    // Each wire chooses an orbital for one electron. A set bit occupies orbital 1.
    let mut counts = [0.; 2];
    let mut norm = 0.;
    for (index, amp) in state.state_vector.iter().enumerate() {
        let p = f64::from(amp.re).powi(2) + f64::from(amp.im).powi(2);
        let ones = f64::from(index.count_ones());
        counts[0] += (2. - ones) * p;
        counts[1] += ones * p;
        norm += p;
    }
    (norm.is_finite() && norm > 0.).then(|| counts.map(|value| value / norm))
}

#[cfg(test)]
mod tests {
    use super::super::model::Element;
    use super::*;
    use egui::{Event, FullOutput, PointerButton, Pos2, RawInput, Rect, Shape};

    #[test]
    fn stretched_water_displays_both_authored_oh_links() {
        use super::super::model::{generate, MAX};
        let geometry = generate(MAX).unwrap().orbital_geometry;
        let ctx = egui::Context::default();
        let count_visible_oh_links = |links: Option<&[[usize; 2]]>| {
            let frame = ctx.run(
                RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(390., 360.))),
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default()
                        .show(ctx, |ui| atom_map(ui, &geometry.atoms, links, &mut 0));
                },
            );
            let centers = |symbol: &str| {
                frame
                    .shapes
                    .iter()
                    .filter_map(|s| match &s.shape {
                        Shape::Text(t) if t.galley.text() == symbol => {
                            Some(t.visual_bounding_rect().center())
                        }
                        _ => None,
                    })
                    .collect::<Vec<_>>()
            };
            let oxygen = centers("O")[0];
            let hydrogens = centers("H");
            assert_eq!(hydrogens.len(), 2);
            hydrogens
                .iter()
                .filter(|h| {
                    frame.shapes.iter().any(|s| match &s.shape {
                        Shape::LineSegment { points: [a, b], .. } => {
                            (a.distance(oxygen) < 2. && b.distance(**h) < 2.)
                                || (b.distance(oxygen) < 2. && a.distance(**h) < 2.)
                        }
                        _ => false,
                    })
                })
                .count()
        };
        assert_eq!(count_visible_oh_links(geometry.links), 2);
        assert_eq!(count_visible_oh_links(None), 1);
    }

    #[test]
    fn clicking_an_atom_updates_its_orbital_weights() {
        let geometry = OrbitalGeometry {
            links: None,
            atoms: vec![
                Atom {
                    element: Element::Li,
                    xy: [0., 0.],
                },
                Atom {
                    element: Element::H,
                    xy: [1.6, 0.],
                },
            ],
            weights: vec![[0.25, 0.8], [0.75, 0.2]],
        };
        let mut selected = None;
        let ctx = egui::Context::default();
        let mut frame = |events| {
            ctx.run(
                RawInput {
                    events,
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(420., 400.))),
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default()
                        .show(ctx, |ui| show(ui, &geometry, &mut selected, 0, None));
                },
            )
        };
        let find = |frame: &FullOutput, label: &str| {
            frame.shapes.iter().find_map(|s| match &s.shape {
                Shape::Text(t) if t.galley.text() == label => {
                    Some(t.visual_bounding_rect().center())
                }
                _ => None,
            })
        };
        let initial = frame(vec![]);
        assert!(find(&initial, "25.0%").is_some());
        let pos = find(&initial, "H").unwrap();
        let click = |pressed| Event::PointerButton {
            pos,
            pressed,
            button: PointerButton::Primary,
            modifiers: Default::default(),
        };
        frame(vec![Event::PointerMoved(pos), click(true)]);
        let clicked = frame(vec![click(false)]);
        assert_eq!(selected, Some(1));
        assert!(find(&clicked, "75.0%").is_some());
        assert!(find(&clicked, "20.0%").is_some());
    }

    #[test]
    fn determinant_readout_checks_padding_before_computing_occupations() {
        // A valid determinant at address 3 and unused address 1 exercise
        // scattered encodings as well as complex amplitudes.
        let masks = [0b001001, 0b001010, 0b100100];
        let addresses = [3, 2, 0];
        let unused = [1];
        let mut state = QuantumState::new(2);
        state.state_vector[0] = nalgebra::Complex::new(0., 2.);
        state.state_vector[3].re = 1.;
        assert_eq!(
            sector_support(&state, &addresses, &unused),
            SectorSupport::Physical { norm: 5. }
        );
        let counts = sector_occupations(&state, &masks, &addresses, 3, 5.);
        assert_eq!(counts, [0.4, 0., 1.6]);

        state.state_vector[1].re = 1e-7;
        assert_eq!(
            sector_support(&state, &addresses, &unused),
            SectorSupport::Physical { norm: 5. }
        );
        state.state_vector[1].re = 1.;
        assert_eq!(
            sector_support(&state, &addresses, &unused),
            SectorSupport::Outside { fraction: 1. / 6. }
        );
        state.state_vector[1].re = f32::NAN;
        assert_eq!(
            sector_support(&state, &addresses, &unused),
            SectorSupport::Invalid
        );
        assert_eq!(
            sector_support(&QuantumState::new(3), &addresses, &unused),
            SectorSupport::Invalid
        );
    }

    #[test]
    fn prepared_h6_chain_occupations_match_pyscf_one_particle_density() {
        use super::super::{
            builder::Builder, model::active_integrals, sector::Sector, sector_circuit,
        };
        let atoms = Builder::hydrogen_chain().atoms;
        let ints = active_integrals(&atoms, 0, 6, 6).unwrap();
        let sector = Sector::solve(6, 6, &ints.h1, &ints.eri, ints.constant).unwrap();
        let prep = sector_circuit::preparation(&sector.amplitudes).unwrap();
        let circuit = &prep.circuit;
        let unused: Vec<_> = (0..1usize << circuit.num_qubits)
            .filter(|i| !prep.addresses.contains(i))
            .collect();
        let output = circuit.run_readout_prefix(circuit.steps.len());
        assert!(output.diagnostics.is_empty());
        let state = QuantumState::from_evolved_vector(
            circuit.num_qubits,
            output.final_state_vector.unwrap(),
        )
        .unwrap();
        let SectorSupport::Physical { norm } = sector_support(&state, &prep.addresses, &unused)
        else {
            panic!("Final gate state leaked outside the determinant basis");
        };
        // PySCF 2.10, neutral linear H6 at 1 Å spacing, STO-3G RHF/CASCI(6,6);
        // diag(cas.fcisolver.make_rdm1(cas.ci, 6, (3, 3))) in canonical MOs.
        let reference = [
            1.9731236723,
            1.9507900255,
            1.8777429680,
            0.1299376840,
            0.0463966902,
            0.0220089601,
        ];
        let actual = sector_occupations(&state, &sector.masks, &prep.addresses, 6, norm);
        for (value, expected) in actual.iter().zip(reference) {
            assert!((value - expected).abs() < 2e-6, "{actual:?}");
        }
        assert!((actual.iter().sum::<f64>() - 6.).abs() < 1e-11);
    }

    #[test]
    fn h6_full_space_counts_all_six_active_electrons() {
        let patterns: Vec<usize> = (0usize..64).filter(|m| m.count_ones() == 3).collect();
        let masks: Vec<_> = patterns
            .iter()
            .flat_map(|&beta| patterns.iter().map(move |&alpha| alpha | (beta << 6)))
            .collect();
        let addresses: Vec<_> = (0..masks.len()).collect();
        let unused: Vec<_> = (masks.len()..512).collect();
        let mut state = QuantumState::new(9);
        // Equal mixture in the one-body occupation readout: both spin species
        // occupy either orbitals 0..2 or 3..5 in these two determinants.
        state.state_vector[0].re = 1.;
        state.state_vector[399].im = 1.;
        assert_eq!(
            sector_support(&state, &addresses, &unused),
            SectorSupport::Physical { norm: 2. }
        );
        assert_eq!(
            sector_occupations(&state, &masks, &addresses, 6, 2.),
            [1.; 6]
        );
    }

    #[test]
    fn active_electron_counts_follow_both_wire_choices() {
        let mut state = QuantumState::new(2);
        let zero = Default::default();
        for (index, expected) in [[2., 0.], [1., 1.], [1., 1.], [0., 2.]]
            .into_iter()
            .enumerate()
        {
            state.state_vector.fill(zero);
            state.state_vector[index].im = 1.;
            assert_eq!(occupations(&state), Some(expected));
        }
        state.state_vector[0].re = 2.;
        assert_eq!(occupations(&state), Some([1.6, 0.4]));
        state.state_vector.fill(zero);
        assert_eq!(occupations(&state), None);
        state.state_vector[1].re = f32::NAN;
        assert_eq!(occupations(&state), None);
        assert_eq!(occupations(&QuantumState::new(3)), None);
    }
}
