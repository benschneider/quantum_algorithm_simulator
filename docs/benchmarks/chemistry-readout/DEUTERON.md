# Proton and neutron in the deuteron

Open **Experiments → Deuteron**, select a spin state, and choose **Edit in Circuit tab**. The two qubits encode the proton (q0) and neutron (q1). All three spin-1 projections belong to the triplet channel. The spin-0 singlet provides an unbound comparison channel. The S-wave approximation sets orbital angular momentum to zero.

For the two states with zero spin projection, individual up/down measurements give identical probabilities. In the editor, one Z gate reverses their relative phase and takes the coupled-spin readout from 100% triplet to 100% singlet. Intermediate gates prepare a spin state at a fixed encoding. They do not simulate the dynamics of nuclear binding.

## Binding comparison

| Triplet calculation | Positive separation energy (MeV) | Difference from capture (MeV) |
| --- | ---: | ---: |
| Zero-range approximation | 1.41484 | −0.80972 |
| Including the zero-energy effective range | 2.19847 | −0.02609 |
| Measured by neutron capture | 2.22456614(41) | — |

The spatial calculation estimates the shallow bound-state pole of the low-energy neutron–proton scattering amplitude. With triplet scattering length a and effective range r, κ solves κ − rκ²/2 = 1/a. The physical root approaches 1/a as r approaches zero. The binding energy is (ℏcκ)²/(2μc²), where μ is the proton–neutron reduced mass. The circuit independently determines the singlet and triplet probabilities of its current spin state.

The inputs are a = 5.414(5) fm from Koester and Nistler and r = 1.718(25) fm from the zero-energy scattering fit discussed by Daub et al. The latter differs from the mixed effective range inferred using the observed deuteron binding. Holding a fixed and varying r by its stated uncertainty gives 2.178 to 2.220 MeV. This sensitivity omits correlated input errors, higher-order shape terms and explicit S–D mixing. The experimental reference comes from the measured capture photon with the nuclear recoil correction. [Scattering lengths, Table 3](https://arxiv.org/pdf/0704.1024) · [Range and fit correlations, Section V](https://arxiv.org/pdf/1211.2203) · [GAMS4 binding measurement](https://pmc.ncbi.nlm.nih.gov/articles/PMC4878341/)

Run `cargo test --locked -p quantsim_ui --lib deuteron` to check all four preparations, the relative phase, the editor readout after edits and the binding estimates.
