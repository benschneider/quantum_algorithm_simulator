//! Paired active-space ground energies for the ruthenium CO₂ hydrogenation step.
use crate::messages::Message;

struct Tier {
    label: &'static str,
    files: [&'static str; 2],
    // FCIDUMP headers in (NELEC, NORB) order.
    spaces: [(u8, u8); 2],
}

const TIERS: [Tier; 3] = [
    Tier {
        label: "6 / 6 orbitals",
        files: [
            "II-highCD-cas6-fb-8e6o.txt",
            "II-III-highCD-cas6-fb-8e6o.txt",
        ],
        spaces: [(8, 6), (8, 6)],
    },
    Tier {
        label: "26 / 29 orbitals",
        files: [
            "II-highCD-cas6-fb-34e26o.txt",
            "II-III-highCD-cas6-fb-38e29o.txt",
        ],
        spaces: [(34, 26), (38, 29)],
    },
    Tier {
        label: "62 / 65 orbitals",
        files: [
            "II-highCD-cas6-fb-70e64o.txt",
            "II-III-highCD-cas6-fb-74e65o.txt",
        ],
        spaces: [(70, 62), (74, 65)],
    },
];

#[derive(Debug, Default)]
struct Estimate {
    energy: String,
    error_mha: String,
}

fn number(s: &str) -> Option<f64> {
    s.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}

fn barrier(energies: [f64; 2], errors_mha: [f64; 2]) -> Option<(f64, f64)> {
    let delta = (energies[1] - energies[0]) * 1000.;
    let error = errors_mha[0] + errors_mha[1];
    (delta.is_finite() && error.is_finite() && errors_mha.iter().all(|e| *e >= 0.))
        .then_some((delta, error))
}

const FRONTIER_DATA: &str = include_str!("../../assets/benchmarks/catalyst-frontier.csv");

fn frontier_result(width: usize) -> Option<([f64; 2], f64)> {
    for row in FRONTIER_DATA.lines().skip(1) {
        let mut values = row.split(',');
        if values.next()?.parse::<usize>().ok()? == width {
            let energies = [number(values.next()?)?, number(values.next()?)?];
            return Some((energies, number(values.next()?)? * 1000.));
        }
    }
    None
}

#[derive(Debug)]
pub(crate) struct ChallengeWindow {
    pub(crate) open: bool,
    tier: usize,
    frontier_width: usize,
    estimates: [[Estimate; 2]; 3],
}

impl Default for ChallengeWindow {
    fn default() -> Self {
        Self {
            open: false,
            tier: 2,
            frontier_width: 12,
            estimates: Default::default(),
        }
    }
}

impl ChallengeWindow {
    pub(crate) fn show(&mut self, ctx: &egui::Context, messages: &mut Vec<Message>) {
        if !self.open {
            return;
        }
        let mut open = true;
        let mut selected = None;
        egui::Window::new("Ruthenium catalyst barrier")
            .open(&mut open)
            .default_width(500.)
            .vscroll(true)
            .show(ctx, |ui| {
                ui.label("How much electronic energy separates Ru intermediate II from transition state II–III on the CO₂-to-methanol pathway?");
                ui.label("Find each fixed-geometry ground energy, including the constant in its FCIDUMP. The target is ΔE = E(II–III) − E(II), within 1 mHa in the largest published pair.");
                ui.horizontal_wrapped(|ui| {
                    ui.hyperlink_to("Catalysis paper", "https://doi.org/10.1103/PhysRevResearch.3.033055");
                    ui.hyperlink_to("von Burg et al. · molecular integrals", "https://doi.org/10.5281/zenodo.4769113");
                    ui.hyperlink_to("CC BY 4.0", "https://creativecommons.org/licenses/by/4.0/");
                });
                ui.separator();
                ui.horizontal_wrapped(|ui| {
                    for (i, tier) in TIERS.iter().enumerate() {
                        ui.selectable_value(&mut self.tier, i, tier.label);
                    }
                });
                let tier = &TIERS[self.tier];
                for (i, label) in ["Intermediate II", "Transition state II–III"].iter().enumerate() {
                    let (electrons, orbitals) = tier.spaces[i];
                    ui.label(format!("{label} · {electrons} active electrons · {orbitals} spatial orbitals · MS2 = 0"));
                    ui.monospace(tier.files[i]);
                }
                if self.tier == 2 {
                    ui.small("The II archive filename says 64o. Its integral header specifies NORB=62.");
                    ui.label("Prepare an occupied determinant → apply controlled molecular evolution for times t, 2t, …, 2²⁷t → inverse Fourier transform → read 28 phase bits.");
                    ui.small("The generated circuit uses 124 occupation wires for II and 130 for II–III, or 152 and 158 wires including the phase register. Fault-tolerant synthesis and error-correction overhead are additional.");
                    ui.horizontal_wrapped(|ui| {
                        for (label, file) in [
                            ("Open II circuit prefix", "ruthenium_ii_full_prefix.json"),
                            ("Open II–III circuit prefix", "ruthenium_ii_iii_full_prefix.json"),
                        ] {
                            if ui.button(label).clicked() {
                                selected = Some(file);
                            }
                        }
                    });
                    ui.small("These templates run the first 150 gates of the logical schedule generated from each FCIDUMP. The checkout commands reproduce that prefix.");
                }
                if self.tier == 0 {
                    ui.horizontal_wrapped(|ui| {
                        for (label, file) in [
                            ("Open II spectrum", "ruthenium_ii.json"),
                            ("Open II–III spectrum", "ruthenium_ii_iii.json"),
                            ("Refine II", "ruthenium_ii_refined.json"),
                            ("Refine II–III", "ruthenium_ii_iii_refined.json"),
                        ] {
                            if ui.button(label).clicked() {
                                selected = Some(file);
                            }
                        }
                    });
                }

                ui.separator();
                ui.heading("Classical results");
                match self.tier {
                    0 => { ui.label("Full configuration interaction · 225 determinants per structure · ΔE = 35.3970194 mHa."); }
                    1 => { ui.label("Frontier CI with 10 orbitals allowed to change occupation gives ΔE = 35.2135580 mHa."); }
                    _ => {
                        ui.label("All active orbitals · CCSD 19.3654 mHa · CCSD(T) 23.9013 mHa.");
                        ui.label("The triples correction shifts the barrier by 4.54 mHa. Its accuracy to 1 mHa remains open.");
                        ui.collapsing("Compare restricted frontier CI", |ui| {
                            ui.horizontal_wrapped(|ui| {
                                ui.label("Frontier orbitals");
                                for width in [0, 2, 4, 6, 8, 10, 12] {
                                    ui.selectable_value(&mut self.frontier_width, width, width.to_string());
                                }
                            });
                            if let Some((energies, delta)) = frontier_result(self.frontier_width) {
                                ui.label(format!("II {:.7} Ha · II–III {:.7} Ha", energies[0], energies[1]));
                                ui.strong(format!("ΔE = {delta:.4} mHa"));
                                ui.small("Orbitals outside the chosen window retain their reference occupations. Each total energy is a variational upper bound.");
                            }
                        });
                    }
                }
                ui.separator();
                ui.heading("Check a pair of estimates");
                ui.label("Enter total energies in hartree (Ha) and justified two-sided absolute error bounds in millihartree (mHa). A variational upper bound alone leaves the lower endpoint unknown.");
                let estimates = &mut self.estimates[self.tier];
                egui::Grid::new(("catalyst_estimates", self.tier)).show(ui, |ui| {
                    ui.label("Geometry");
                    ui.label("Energy (Ha)");
                    ui.label("± bound (mHa)");
                    ui.end_row();
                    for (label, estimate) in ["II", "II–III"].into_iter().zip(estimates.iter_mut()) {
                        ui.label(label);
                        ui.add(egui::TextEdit::singleline(&mut estimate.energy).desired_width(114.));
                        ui.add(egui::TextEdit::singleline(&mut estimate.error_mha).desired_width(72.));
                        ui.end_row();
                    }
                });
                if estimates.iter().all(|e| !e.energy.trim().is_empty() && !e.error_mha.trim().is_empty()) {
                    let result = (|| barrier(
                        [number(&estimates[0].energy)?, number(&estimates[1].energy)?],
                        [number(&estimates[0].error_mha)?, number(&estimates[1].error_mha)?],
                    ))();
                    if let Some((delta, error)) = result {
                        ui.strong(format!("ΔE = {delta:.6} ± {error:.6} mHa"));
                        ui.label(if error <= 1. {
                            "The supplied bounds meet 1 mHa for this pair."
                        } else {
                            "The supplied bounds exceed 1 mHa for this pair."
                        });
                    } else {
                        ui.label("Use finite numbers and nonnegative error bounds.");
                    }
                }
                ui.collapsing("Run from the checkout", |ui| {
                    ui.label("Fetch the verified inputs and inspect the first 150 logical gates for each geometry.");
                    ui.code("python3 examples/catalyst-energy/fetch.py target/catalyst-energy");
                    for filename in tier.files {
                        ui.code(format!("python3 examples/catalyst-energy/full_circuit.py target/catalyst-energy/{filename} --precision 0.0005 --preview 150"));
                    }
                });
            });
        if let Some(file) = selected {
            messages.push(Message::LoadTemplate(file.into()));
        }
        self.open = open && selected.is_none();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn selectable_frontier_results_match_the_two_total_energies() {
        for width in [0, 2, 4, 6, 8, 10, 12] {
            let (energies, delta) = frontier_result(width).unwrap();
            let (difference, _) = barrier(energies, [0., 0.]).unwrap();
            assert!((difference - delta).abs() < 2e-7);
        }
    }

    #[test]
    fn barrier_uses_transition_minus_intermediate_and_adds_absolute_errors() {
        let (delta, error) = barrier([-7318.02, -7318.01], [0.3, 0.7]).unwrap();
        assert!((delta - 10.).abs() < 1e-8);
        assert_eq!(error, 1.);
        assert_eq!(barrier([0., 1.], [-0.1, 0.7]), None);
        assert_eq!(number("inf"), None);
    }
}
