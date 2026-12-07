//! Low-energy S-wave estimate relative to the free proton + neutron threshold.
use egui::Ui;

// Triplet scattering length: Koester & Nistler (1971), tabulated by Babenko
// & Petrov, Table 3. Zero-energy effective range: Daub et al., Sec. V.
const SCATTERING_LENGTH_FM: f64 = 5.414;
const EFFECTIVE_RANGE_FM: f64 = 1.718;
const CAPTURE_MEV: f64 = 2.224_566_14; // GAMS4 capture photon, corrected for recoil.

fn binding_mev(range_fm: f64) -> f64 {
    const HBAR_C_MEV_FM: f64 = 197.326_980_4;
    const PROTON_MEV: f64 = 938.272_09;
    const NEUTRON_MEV: f64 = 939.565_42;
    // Shallow pole: κ - r κ²/2 = 1/a. This root also works for r = 0.
    let a = SCATTERING_LENGTH_FM;
    let kappa = 2. / (a * (1. + (1. - 2. * range_fm / a).sqrt()));
    let reduced_mass = PROTON_MEV * NEUTRON_MEV / (PROTON_MEV + NEUTRON_MEV);
    (HBAR_C_MEV_FM * kappa).powi(2) / (2. * reduced_mass)
}

pub(super) fn show(ui: &mut Ui) {
    ui.heading("Triplet binding energy");
    ui.label("Energy needed to separate the proton and neutron. The estimate comes from their relative motion in the triplet channel.");
    let binding = binding_mev(EFFECTIVE_RANGE_FM);
    egui::Grid::new("deuteron_binding").show(ui, |ui| {
        for (label, value) in [
            ("Scattering length alone", binding_mev(0.)),
            ("Including effective range", binding),
            ("Measured by neutron capture", CAPTURE_MEV),
        ] {
            ui.label(label);
            ui.monospace(format!("{value:.4} MeV"));
            ui.end_row();
        }
    });
    ui.label(format!(
        "The effective-range estimate is {:.1} keV below the measurement ({:.2}%).",
        (CAPTURE_MEV - binding) * 1000.,
        100. * (1. - binding / CAPTURE_MEV)
    ));
    ui.collapsing("Inputs and measurement", |ui| {
        ui.label("Triplet scattering length 5.414 ± 0.005 fm. Zero-energy effective range 1.718 ± 0.025 fm. Varying the range alone by its quoted uncertainty gives 2.178–2.220 MeV.");
        ui.label("This approximation keeps the first two terms of the S-wave scattering expansion. It omits higher-order shape terms and explicit tensor mixing with the D wave.");
        ui.hyperlink_to("Scattering length · Table 3", "https://arxiv.org/pdf/0704.1024");
        ui.hyperlink_to("Effective range · Section V", "https://arxiv.org/pdf/1211.2203");
        ui.hyperlink_to("Measured binding energy · GAMS4", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4878341/");
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shallow_pole_estimates_use_only_scattering_inputs() {
        assert!((binding_mev(0.) - 1.414844).abs() < 1e-6);
        let estimate = binding_mev(EFFECTIVE_RANGE_FM);
        assert!((estimate - 2.198473).abs() < 1e-6);
        assert!((1000. * (CAPTURE_MEV - estimate) - 26.094).abs() < 0.001);
        assert!((binding_mev(EFFECTIVE_RANGE_FM - 0.025) - 2.177814).abs() < 1e-6);
        assert!((binding_mev(EFFECTIVE_RANGE_FM + 0.025) - 2.219695).abs() < 1e-6);
    }
}
