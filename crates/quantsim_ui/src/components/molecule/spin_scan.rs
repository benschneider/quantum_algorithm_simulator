//! Fixed-nuclei H₂ curves from the molecule builder's two-orbital preparations.
use super::{
    model::{self, Atom, Element},
    primary, AMBER, BLUE,
};
use egui::Ui;
use egui_plot::{Legend, Line, LineStyle, Plot};

const DISTANCES: [f64; 16] = [
    0.4, 0.5, 0.6, 0.7, 0.74, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0,
];

#[derive(Debug, Default)]
pub(super) struct SpinScan {
    points: Option<Result<Vec<Point>, String>>,
    selected: usize,
}

#[derive(Debug)]
struct Point {
    distance: f64,
    energy: [f64; 2],
    spin_squared: [f64; 2],
}

fn solve(distance: f64) -> Result<Point, String> {
    let atoms = [0., distance].map(|x| Atom {
        element: Element::H,
        xy: [x, 0.],
    });
    let model = model::generate_geometry(&atoms, 0)?;
    let mut point = Point {
        distance,
        energy: [0.; 2],
        spin_squared: [0.; 2],
    };
    for spin in 0..=1 {
        let (_, energy, spin_squared) = model::frontier_preparation(&model, spin)?;
        point.energy[spin] = energy;
        point.spin_squared[spin] = spin_squared;
    }
    Ok(point)
}

impl SpinScan {
    pub(super) fn show(&mut self, ui: &mut Ui) {
        ui.heading("H₂ spin stretch");
        ui.label("Two electrons in two STO-3G orbitals. Total energies include nuclear repulsion.");
        if self.points.is_none() && primary(ui, "Run bond scan") {
            self.points = Some(
                DISTANCES
                    .iter()
                    .map(|&r| solve(r).map_err(|e| format!("{r:.2} Å — {e}")))
                    .collect(),
            );
            self.selected = DISTANCES.iter().position(|&r| r == 0.74).unwrap();
        }
        let Some(result) = &self.points else { return };
        let points = match result {
            Ok(points) => points,
            Err(error) => {
                ui.colored_label(ui.visuals().error_fg_color, error);
                return;
            }
        };
        let response = Plot::new("molecular_h2_spin_curves")
            .height(220.)
            .allow_drag(false)
            .allow_zoom(false)
            .allow_scroll(false)
            .allow_boxed_zoom(false)
            .allow_axis_zoom_drag(false)
            .x_axis_label("H–H distance (Å)")
            .y_axis_label("Total energy (Eh)")
            .legend(Legend::default())
            .show(ui, |plot| {
                for (spin, (name, color)) in [("Singlet", BLUE), ("Triplet", AMBER)]
                    .into_iter()
                    .enumerate()
                {
                    let curve: Vec<_> = points
                        .iter()
                        .map(|p| [p.distance, p.energy[spin]])
                        .collect();
                    let mut line = Line::new(name, curve).width(2.0_f32).color(color);
                    if spin == 1 {
                        line = line.style(LineStyle::dashed_dense());
                    }
                    plot.line(line);
                    plot.points(
                        egui_plot::Points::new(
                            "",
                            [
                                points[self.selected].distance,
                                points[self.selected].energy[spin],
                            ],
                        )
                        .color(color)
                        .radius(4.0_f32),
                    );
                }
                plot.pointer_coordinate().map(|p| p.x)
            });
        if response.response.clicked() {
            if let Some(x) = response.inner {
                self.selected = DISTANCES
                    .iter()
                    .enumerate()
                    .min_by(|(_, a), (_, b)| (**a - x).abs().total_cmp(&(**b - x).abs()))
                    .unwrap()
                    .0;
            }
        }
        ui.horizontal_wrapped(|ui| {
            ui.label("Bond length");
            egui::ComboBox::from_id_salt("molecular_h2_scan_point")
                .selected_text(format!("{:.2} Å", points[self.selected].distance))
                .show_ui(ui, |ui| {
                    for (i, point) in points.iter().enumerate() {
                        ui.selectable_value(
                            &mut self.selected,
                            i,
                            format!("{:.2} Å", point.distance),
                        );
                    }
                });
        });
        let point = &points[self.selected];
        egui::Grid::new("molecular_h2_spin_readout").show(ui, |ui| {
            for header in ["Spin sector", "Energy (Eh)", "Mean S² (ħ²)"] {
                ui.strong(header);
            }
            ui.end_row();
            for (i, name) in ["Singlet", "Triplet"].into_iter().enumerate() {
                ui.label(name);
                ui.monospace(format!("{:.8}", point.energy[i]));
                ui.monospace(format!("{:.4}", point.spin_squared[i]));
                ui.end_row();
            }
        });
        ui.label(format!(
            "Triplet − singlet gap   {:.8} Eh",
            point.energy[1] - point.energy[0]
        ));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn h2_spin_stretch_agrees_with_pyscf_at_every_distance() {
        use std::fmt::Write;

        let reference = include_str!("../../../tests/data/h2-spin-reference.csv");
        let mut rows = reference.lines().skip(1);
        let mut csv = String::from("r_A,singlet_Eh,triplet_Eh,singlet_s2,triplet_s2\n");
        for distance in DISTANCES {
            let row: Vec<f64> = rows
                .next()
                .unwrap()
                .split(',')
                .map(|x| x.parse().unwrap())
                .collect();
            let [r, singlet, triplet, gap, singlet_s2, triplet_s2] = row[..] else {
                panic!("Invalid PySCF reference row")
            };
            assert_eq!(r, distance);
            let p = solve(distance).unwrap();
            for (name, actual, expected) in [
                ("singlet", p.energy[0], singlet),
                ("triplet", p.energy[1], triplet),
                ("gap", p.energy[1] - p.energy[0], gap),
                ("singlet S²", p.spin_squared[0], singlet_s2),
                ("triplet S²", p.spin_squared[1], triplet_s2),
            ] {
                assert!(
                    (actual - expected).abs() < 1e-7,
                    "{r} Å {name}: {actual} vs {expected}"
                );
            }
            writeln!(
                csv,
                "{r},{:.15},{:.15},{:.15},{:.15}",
                p.energy[0], p.energy[1], p.spin_squared[0], p.spin_squared[1]
            )
            .unwrap();
        }
        assert!(rows.next().is_none());
        if let Some(path) = std::env::var_os("QUANTSIM_H2_SPIN_CSV") {
            std::fs::write(path, csv).unwrap();
        }
    }
}
