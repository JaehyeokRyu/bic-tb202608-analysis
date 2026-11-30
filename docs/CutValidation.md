# Cherenkov cut values and validation plots

[English README](../README.en.md) · [한국어 가이드](CutValidation.ko.md)

This guide shows where the analysis reads each cut, how to regenerate the existing Cherenkov diagnostic plots, and what to compare after applying a reviewed cut. Run the example commands from the repository root.

## 1. Find the active values

| Stage | Current condition | Where to read the value |
| --- | --- | --- |
| Bulk electron calibration | CH1 ≥ 60 ADC and CH2 ≥ 40 ADC | `PassCherenkov` in `ElectronTriggers` in [BulkCalibrationInput.h](../support/BulkCalibrationInput.h) |
| SFIL electron calibration | CH1 ≥ 50 ADC and CH2 ≥ 30 ADC | `PassCherenkov` in [Calibration_SFIL.C](../Calibration_SFIL.C) |
| Bulk and Bulk+SFIL electron energy scans | Both channel peaks meet their run-specific thresholds | The `cut_mu_minus_nsigma` column of the two matching `peak` rows in [CherenkovCuts.tsv](../reference/CherenkovCuts.tsv) |
| Bulk scale reference runs | Electron Run 631 uses 60/40, muon Run 734 uses matching without a Cherenkov cut | `bareBulk` in [PrepareEvents.C](../support/PrepareEvents.C) |

Electron calibration and the Bulk scan use the first 20 samples of the Cherenkov waveform for the pedestal. The Bulk+SFIL scan uses the first 30. CH1 reads `FADC_2_0`, and CH2 reads `FADC_2_1`. The thresholds are in peak ADC. Both muon calibrations run without a Cherenkov cut.

For Run 668, the scan uses **42.0668 ADC** for CH1 and **26.3441 ADC** for CH2. These values are in the two `peak` rows. The `integral` rows document integrated-ADC diagnostics. The `fit_mean`, `fit_sigma`, and `nSigma` columns record the fit. Event preparation reads the stored `cut_mu_minus_nsigma` value. This column name serves both the 3σ and 2σ candidates.

The calibration mean-pedestal requirement of `< 100` ADC/sample is in [Calibration_Bulk.C](../Calibration_Bulk.C) and [Calibration_SFIL.C](../Calibration_SFIL.C). It is separate from the Cherenkov peak cut. The 90 ADC/sample flag in the Bulk `PedestalAudit.tsv` is for reporting.

## 2. Regenerate the existing diagnostic figures

The first ROOT macro fills histograms from Cherenkov waveforms in `RunNNNNN.root`. The second reads those histograms and produces the Gaussian fit panels and a candidate cut table.

```bash
DATA="/path/to/event-built"
QA="results_cutQA"

root -l -b -q "qa/CherenkovPeakVsIntegral.C(\"$DATA\",\"$QA/distributions\")"
root -l -b -q "qa/CherenkovGaussianCuts.C(\"$QA/distributions/CherenkovPeakVsIntegral.root\",\"$QA/fits\")"
```

| Plot | Example output | What to look at |
| --- | --- | --- |
| CH1/CH2 peak and integrated ADC distributions | `distributions/Run00668_PeakVsIntegratedADC.pdf` | Identify the pedestal and signal regions in each observable. |
| Per-channel peak versus integrated ADC | `distributions/Run00668_PeakIntegralCorrelation.pdf` | Check how the two observables move together for the same entries. |
| Gaussian fit and threshold | `fits/Run00668_GaussianCuts.pdf` | Compare the blue distribution, red fit, and dashed green cut. The candidate values are in `fits/CherenkovGaussianCuts.tsv`. |

[CherenkovPeakVsIntegral.C](../qa/CherenkovPeakVsIntegral.C) reads by entry up to the size of the shorter tree and uses up to the first 30 samples for the pedestal. For the supplied runs with adequate waveform length, it uses 30 samples. The peak is the maximum of `pedestal - sample`. The integral sums that quantity across the waveform. These panels describe the Cherenkov response before selection. The QA list includes Run 780 to inspect its Cherenkov response, and the combined energy scan excludes it. To extend this diagnostic set, keep the `runs` and `energies` arrays in both macros aligned. [CherenkovGaussianCuts.C](../qa/CherenkovGaussianCuts.C)

The candidate is $\mu-3\sigma$ from the electron signal peak. The historical QA rule records $\mu-2\sigma$ if the 3σ result is negative. Review `fit_status` and the curve against the signal region. A failed fit can leave legacy seed values for diagnosis. The macros write candidates to `fits/`. The analysis reads the separate `reference/CherenkovCuts.tsv` file.

## 3. Compare the results after a reviewed edit

Save a baseline using the current settings first.

```bash
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_cut_base")'
```

For a scan-threshold edit, update `cut_mu_minus_nsigma` for the reviewed run's CH1 and CH2 `peak` rows. Calibration-threshold edits require recalculating the corresponding constants. Use a different output directory for the trial.

```bash
git diff -- reference/CherenkovCuts.tsv
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_cut_trial")'
diff -u results_cut_base/Events/run_counts.tsv results_cut_trial/Events/run_counts.tsv
diff -u results_cut_base/Energy/BulkFits.tsv results_cut_trial/Energy/BulkFits.tsv
diff -u results_cut_base/Energy/CombinedFits.tsv results_cut_trial/Energy/CombinedFits.tsv
```

- **Event counts.** In the combined scan's `run_counts.tsv`, `CKpass` counts triggers passing the two thresholds. `completeEvents` counts events that also have the required readouts and pass the completeness checks. In the Bulk-only scan, see `selected` and `complete` in `BulkFits.tsv`. Equal counts can still describe different events. To check identity, compare the per-run `trigger` branches in the `Events/` ROOT files.
- **Spectra and fits.** Check `fitStatus` or `status`, `valid`, the mean, σ, and resolution. The energy-dependent plots are in each run's `Figures/`. Review the passing fraction and resolution together. A passing fraction alone cannot establish particle purity.

To overlay one energy spectrum, read the two saved histograms at the ROOT prompt. This example uses the electron-derived SFIL constants for the combined Run 782 result.

```cpp
TFile base("results_cut_base/Energy/CombinedSpectra.root");
TFile trial("results_cut_trial/Energy/CombinedSpectra.root");
auto *before = base.Get<TH1>("hEnergy_bulkPed10PlusSFIL_e_Run782");
auto *after = trial.Get<TH1>("hEnergy_bulkPed10PlusSFIL_e_Run782");
TCanvas c("cutCheck", "Run 782 cut comparison", 900, 650);
before->SetTitle("Run 782 Bulk+SFIL;Energy (MeV);Events");
before->SetStats(false);
after->SetStats(false);
before->SetLineColor(kBlack);
before->SetLineWidth(2);
after->SetLineColor(kRed);
after->SetLineStyle(2);
after->SetLineWidth(2);
before->SetMaximum(1.1 * std::max(before->GetMaximum(), after->GetMaximum()));
before->Draw("hist");
after->Draw("hist same");
TLegend leg(0.65, 0.74, 0.88, 0.88);
leg.AddEntry(before, "Baseline cuts", "l");
leg.AddEntry(after, "Trial cuts", "l");
leg.Draw();
c.SaveAs("results_cut_trial/Run00782_CutComparison.pdf");
```

The overlay shows the original event counts. Match the run and reconstruction method when making this comparison.
