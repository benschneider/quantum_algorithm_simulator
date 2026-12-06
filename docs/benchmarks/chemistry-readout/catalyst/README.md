# Can a treatment that works on one silica support predict the best treatment on another?

2026-12-05 · Retrospective feasibility check for an open catalyst benchmark. All measurements are from prior work. The calculation here uses classical statistics. No Quantsim simulation or new material was tested.

Catalytic removal of ethylene could help preserve certain crops during storage. [Mori et al.](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/89332/220402_Main%20Article.pdf) observed delayed ripening in small storage tests. A useful discovery target would be similar sustained removal with less platinum in humid air. The economic endpoint would be total storage and treatment cost per kilogram of saleable produce, with an untreated control and an existing commercial treatment. Retail prices are outside this test.

## First hurdle

[Satter, Table 3.1, printed p. 67](https://eprints.lib.hokudai.ac.jp/dspace/bitstream/2115/71989/1/SHAZIA_SATTER.pdf#page=74) reports four support treatments for each of two silica families at 1.8 wt% Pt. At 0 °C and 50 ppm inlet ethylene, compare CO₂ yield after 300 minutes. This measures formation of the intended oxidation product. Ethylene disappearance alone can include retention on the surface. Treatment labels in degrees refer to support calcination before use. Table 3.2 repeats some outcomes, so we exclude it. See also [the related journal report](https://academic.oup.com/chemlett/article/47/8/1000/7338572).

Fit on four measurements from one family and predict all four in the other, then reverse the split. Compare the training mean, the yield for the corresponding treatment, and a straight line fitted to yield against measured surface area divided by the reference area in its own family. The area model requires physical characterization of the candidates. The SBA-15 area ratio at 900 °C falls outside the A380 training range. No target yields enter the predictors.

| Predictor | Mean absolute error on SBA-15 | Mean absolute error on A380 | Yield missed on SBA-15 | Yield missed on A380 |
|---|---:|---:|---:|---:|
| Training mean | 4.00 | 3.75 | 8.75 | 2.50 |
| Same treatment | 5.25 | 5.25 | 13.00 | 1.00 |
| Relative area | 6.61 | 3.85 | 13.00 | 7.00 |

All differences are percentage points. Yield missed is the measured best minus the measured yield of the predicted best, averaging uniformly over tied picks. The training mean ties all four. Run `python3 transfer.py` here with Python 3.10 or later to reproduce both splits.

Moving from 800 to 900 °C changes yield by +1 point on A380 and −13 on SBA-15. The observed difference of differences is 14 points. The table gives no replicate uncertainties, so even the ordering on A380 may be unresolved. Two families from one study and outcomes already seen during design provide a diagnostic only. Neither a transferable predictor nor a causal mechanism follows.

## A test worth doing

[Water-resistant Pt sites in hydrophobic mesopores](https://pubs.acs.org/accacs/article/10/22/13257/1386781/Water-Resistant-Pt-Sites-in-Hydrophobic-Mesopores) motivates a hypothesis about water blocking access to platinum. A first Quantsim task could estimate how adding nearby water changes ethylene binding at a small, explicitly defined metal site. Compare the same active-space Hamiltonian against exact diagonalization, then vary the site geometry and active space. Agreement checks the engine. A prediction of material performance would additionally need evidence connecting these local energies to turnover and deactivation on a real surface.

For a Taguchi-style robustness test, fully cross two supports, two treatments and two Pt loadings (eight settings), each in dry and humid conditions (16 cells before controls and replication). This preserves the support-by-treatment interaction. Include a blank and an established catalyst, randomize within day and replicate independent preparations. Score sustained CO₂ production per mass of platinum alongside absolute removal, byproducts and loss of activity. Freeze predictions before an independent family is measured. Report all results, including failures. Establish longevity, food-storage safety and cost before making an application claim.

The [molecular water interaction test](WATER.md) checks the proposed first calculation and compares two Quantsim preparation methods.

[The manganese dioxide spectrum test](MANGANESE.md) compares Quantsim with two measured gas-phase electron detachment energies before attempting a catalyst ranking.
