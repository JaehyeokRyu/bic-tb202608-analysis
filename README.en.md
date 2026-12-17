# BIC August 2026 beam-test analysis

[한국어](README.md)

This ROOT/C++ analysis derives channel calibration constants and measures energy resolution for the BIC Bulk calorimeter and SFIL6/7. To follow the analysis for the first time, trace one channel from its waveform to its integrated ADC and calibration constant, then trace one event from its channel energies to the fitted energy resolution.

[Run the analysis](#2-run-the-full-analysis) · [Choose a fit model](#choose-a-fit-model) · [Bulk peak NPe](#8-bulk-peak-npe)

## 1. Before running

- Use ROOT 6 with C++17 support. Check the active installation with `root-config --version`. This repository was tested with ROOT 6.40.02 on macOS.
- Supply the **event-built** files, such as `Run00628.root`. Give the directory explicitly or use the default `data/` directory. Keep the experimental ROOT files alongside your checkout.
- The expected ROOT objects are the `BIC_<MID>_<CID>` waveform trees and the two Cherenkov trees `FADC_2_0` and `FADC_2_1`. The waveforms use `wave_length` and `wave_data`. The scan preparation matches records using `trig_number`. File names use a zero-padded run number such as `Run00628.root`.
- [maps/](maps/) holds the dated mapping headers. [reference/](reference/) holds the run lists, Cherenkov thresholds, simulation inputs, and established QA references. Each calibration builds its data histograms directly from run waveforms.

The default workflow uses 35 distinct run files. Several runs serve more than one purpose.

| Purpose | Electron runs | Muon runs |
| --- | --- | --- |
| Bulk calibration, rows 1–3 | 628, 631, 632 | 737, 734, 735 |
| SFIL6 calibration, layers 1–5 | 775, 776, 777, 771, 770 | 767, 766, 765, 768, 769 |
| SFIL7 calibration, layers 1–5 | 762, 761, 758, 759, 760 | 738, 737, 734, 735, 736 |

| Energy scan | Run and beam energy |
| --- | --- |
| Bulk only | 676 / 0.5, 674 / 1, 670 / 2, 668 / 3, 677 / 4 GeV |
| Bulk + SFIL6 + SFIL7 | 778 / 0.5, 779 / 1, 781 / 2, 782 / 3, 786 / 4 GeV |
| Separate Bulk + SFIL check | 815 / 3 GeV |
| Exclusion audit | `Run00780.root` is read to check the empty required channel trees. Its events are excluded from the scan. |

## 2. Run the full analysis

From the repository directory, point the first argument to the location of your event-built files.

```bash
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results")'
```

At a ROOT prompt, the equivalent command is

```text
.x RunAnalysis.C("/path/to/event-built","results")
```

The first argument is the input directory. The second is the output directory. With `.x RunAnalysis.C` and no arguments, both paths are relative to the working directory, with input in `data/` and output in `results/`. Rerunning with the same output name replaces the generated files. Use names such as `results_cutA` and `results_cutB` to keep multiple trials. The run prints `Output folder` at the start and `DONE` when all stages have finished.

### Choose a fit model

Pass `"gaussian"` or `"crystalball"` as the fifth argument to `RunAnalysis.C`. The default is Gaussian. The two empty arguments select the default Bulk and SFIL calibration run lists.

```bash
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_gaussian","","","gaussian")'
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_crystalball","","","crystalball")'
```

Each output directory contains `Energy/BulkFits.tsv` and `Energy/CombinedFits.tsv` with the resolution values. The energy-scan plots are in `Figures/`.

## 3. Run and read one stage at a time

Run the following in a terminal, using a common output directory for all six commands.

```bash
DATA="/path/to/event-built"

root -l -b -q "Calibration_Bulk.C(\"$DATA\",\"study/Bulk\")"
root -l -b -q "Calibration_SFIL.C(\"$DATA\",\"study/SFIL\")"
root -l -b -q "support/PrepareEvents.C(\"$DATA\",\"study/Events\",\"study/SFIL\")"
root -l -b -q 'BulkResolution.C("study")'
root -l -b -q 'SumResCalc.C("study")'
root -l -b -q 'support/PlotResults.C("study")'
```

| Stage | What to find in the code | Inputs and outputs |
| --- | --- | --- |
| Bulk constants | Waveform loop and `simulated / measured` in [Calibration_Bulk.C](Calibration_Bulk.C) | Run ROOT and Bulk MC → `Bulk/Calibration.root`, `Bulk/Constants.tsv`, `BulkElectron.dat`, and `BulkMuon.dat` |
| SFIL constants | Positive ADC spectrum and `0.5 * simulated / measured` in [Calibration_SFIL.C](Calibration_SFIL.C) | Run ROOT and SFIL MC references → `SFIL/Calibration.root`, `SFIL/Constants.tsv`, `SFILElectron.dat`, and `SFILMuon.dat` |
| Event preparation | Trigger matching, Cherenkov selection, and waveform checks in [PrepareEvents.C](support/PrepareEvents.C) | Scan runs and SFIL constants → integrated ADC, SFIL energies, and counts in `Events/` |
| Bulk-only scan | `energy += weights[ch] * adc[ch]` in [BulkResolution.C](BulkResolution.C) | Bulk constants and prepared events → `Energy/BulkFits.tsv`, `BulkSpectra.root`, and `Scales.tsv` |
| Bulk + SFIL scan | `bulk + sfilElectron` and `bulk + sfilMuon` in [SumResCalc.C](SumResCalc.C) | Scale, constants, and matched events → `Energy/CombinedFits.tsv` and `CombinedSpectra.root` |
| Figures | Graph construction in [PlotResults.C](support/PlotResults.C) | Tables and spectra → PDF, PNG, and ROOT files in `Figures/` |

The calibration ROOT files are produced by the first two commands. The preparation stage creates the event files consumed by the two resolution macros. [RunAnalysis.C](RunAnalysis.C) runs these same stages in order.

## 4. What the code calculates

### Waveform to integrated ADC

For one readout in one event, take the average of samples 0–9 as the pedestal $p_{10}$. Sum the signal from samples 20–50, including both endpoints.

$$
Q = \sum_{i=20}^{50}(w_i-p_{10}) = \sum_{i=20}^{50}w_i-31p_{10}
$$

[IntegrateADC.h](IntegrateADC.h) uses the expression on the right. Bulk calibration subtracts the pedestal sample by sample in its event loop. Energy sums retain the signs of the corrected channel integrals.

### Integrated ADC to channel constants

For Bulk electrons, use the mean of the data ADC spectrum and the mean MC energy. For Bulk muons, use the Landau MPV of each spectrum. The Bulk constant is $C=\mathrm{MC}/\mathrm{data}$. Each row is compared to the middle MC cell in the same physical column.

For SFIL, form the calibration spectrum from positive corrected ADC integrals. Use the mean for electron data and the Landau MPV for muon data. Each readout uses $C=0.5\times\mathrm{MC}/\mathrm{data}$, with the MC value from [SFILMC.tsv](reference/SFILMC.tsv). The macros show the mean pedestal checks and the existing handling of the unplugged Bulk column 6 −X readout.

Bulk electron calibration selects matching triggers with Cherenkov peak thresholds CH1 ≥ 60 and CH2 ≥ 40. SFIL electron calibration uses the same entry in the Cherenkov and BIC trees and requires CH1 ≥ 50 and CH2 ≥ 30. Both muon calibrations use their defined entries without a Cherenkov cut. The energy scan uses the per-run `peak` rows in [CherenkovCuts.tsv](reference/CherenkovCuts.tsv).

### Channel energies to resolution

For the 30 active Bulk readouts, calculate $E_{\mathrm{Bulk}}=g\sum_i C_iQ_i$. The Bulk-only scan compares electron-derived channel constants, muon-derived channel constants, and uniform weighting. Run 668 at 3 GeV anchors the final scale to the electron MC reference. Runs 631 and 734 supply the reference data distributions for the uniform-weight calculation.

For Bulk + SFIL, compare the Bulk component with $E_{\mathrm{Bulk}}+E_{\mathrm{SFIL}}$ on the same selected events. Both combined variants use the same electron-derived Bulk constants and the same Bulk scale. The `_e` and `_mu` suffixes identify the source of the SFIL constants. The scan beam is electron data in both cases. [CombinedExtract.C](support/engines/CombinedExtract.C) shows the weighted arithmetic sum for the 20 SFIL readouts.

The energy resolution is the fitted core $\sigma/\mu$. Choose the default Gaussian or a Crystal Ball fit with a low-energy tail. [FitEnergy.h](FitEnergy.h) contains the fit windows and uncertainty calculation. The TSV field `resolution` is a ratio, and the figures use percent. The `mean/E_beam` figures show the energy response.

Both fits use the same events, histograms, and Gaussian-derived 3 GeV energy scale. The Crystal Ball fit follows the 2025 CERN convention. It uses the histogram mean ± 2.5 RMS, clipped to the axis limits, and fits the low-energy tail parameters $\alpha$ and $n$ freely. The resolution uses the core $\sigma/\mu$ and the existing propagation of the two parameter errors. A failed fit is recorded in `Energy/*Fits.tsv` with its run, method, status, and `valid=False`. Its resolution fields are blank.

For the 13,922 selected Bulk events in the 3 GeV electron Run 668, the electron-derived calibration gives 8.56 ± 0.08% with Gaussian and 6.79 ± 0.12% with Crystal Ball.

## 5. Three checks to try yourself

1. Pick one valid channel in `Bulk/Constants.tsv`. Divide `simReference` by `dataReference` and find the corresponding `constant` in the table and in `BulkElectron.dat` or `BulkMuon.dat`. The DAT key is `detector z y side`.
2. Open `Run00782/events` in `Energy/CombinedSpectra.root`. For one event, add `bulkPed10MeV` and `sfElectronMeV` and compare the sum to `totalElectronMeV`. Repeat with the muon-derived SFIL constant case.
3. Pick a Run 782 fit row in `Energy/CombinedFits.tsv`. Divide `sigma` by `mean` and compare it to `resolution`. Multiply by 100 to check the value shown in the figure.

As a reference for the default settings, the Run 782 3 GeV sample gives 10.99% for the Bulk component, 5.69% for Bulk + SFIL with electron-derived SFIL constants, and 5.80% with muon-derived SFIL constants.

## 6. Change a run or save a separate trial

- **Calibration runs.** For a replacement run recorded under the same setup, change the `run` column in [BulkRuns.tsv](reference/BulkRuns.tsv) or [SFILRuns.tsv](reference/SFILRuns.tsv). To use another TSV, pass the Bulk list as the third argument of `RunAnalysis.C` and the SFIL list as the fourth. An empty string uses the corresponding default list.
- **Bulk scan points.** Add one `{run, beam energy in GeV}` row to [BulkScanRuns.h](BulkScanRuns.h). Event preparation and the resolution macro read the same list. The plot x-axis follows the highest included Bulk energy. Supply the matching run ROOT, mapping, and both Cherenkov `peak` thresholds. The 3 GeV Run 668 row supplies the current scale.
- **Combined scan points.** The run list is written in [SumResCalc.C](SumResCalc.C), [PrepareEvents.C](support/PrepareEvents.C), [CombinedExtract.C](support/engines/CombinedExtract.C), and [MatchedExtract.C](support/engines/MatchedExtract.C). Keep these lists aligned when extending the combined scan.
- **Cut trials.** The [Cherenkov cut guide](docs/CutValidation.md) shows where to edit a value, how to regenerate the peak, integral, and Gaussian-fit plots, and how to compare event counts and energy spectra. Give each trial a distinct output directory as the second argument.

```bash
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_trial","BulkRuns_trial.tsv","")'
```

### Common messages

| Message | What to check |
| --- | --- |
| `Cannot read ... RunNNNNN.root` | The input directory, run list, and zero-padded file name |
| `Bulk run needs both peak cuts` | CH1 and CH2 `peak` rows for that run |
| `Missing ROOT object BIC_...` | The tree name and dated mapping for the run |
| `RunAnalysis has not completed` | This is the status in `Validation.txt`. Check the first stage error in the terminal and rerun using the same output name. |

Keep the event-built data and generated results locally. The ROOT files tracked here supply the simulation inputs and the MC profile required by the plotting code. `reference/ControlBulk.dat` is used for the raw-sum closure check during event preparation. The final resolution uses Bulk constants calculated by the current run.

## 7. Delay wire chambers (DWC)

Reproduce the three-point calibration and beam centering, then draw the chamber positions from the same `data/RunNNNNN.root` used by the scan. Pass the prepared event file to inspect DWC coordinates for the same triggers as the energy analysis. [DWC calibration guide](docs/DWCCalibration.md)

## 8. Bulk peak NPe

[CalcBulkNPe.C](CalcBulkNPe.C) reads the run ROOT file. For each waveform, it subtracts the mean of samples 0–9 from the peak in samples 20–50 and divides by the single-photoelectron peak ADC height. Pass a different value as the second argument if it changes. The `integratedADC` branch stores the integral in ADC units.

```bash
root -l -b -q 'CalcBulkNPe.C(668,1.333,"/path/to/event-built","results_npe")'
```

[SumBulkNPe.C](SumBulkNPe.C) matches `Run00668_PeakNPe.root` to the triggers in `BulkEvents.root` from the Bulk energy analysis. Its output, `Run00668_PeakNPeEvents.root`, has one row per selected event with `npeByReadout[30]`, `npeByModule[15]`, and `totalNPe`. The `geometry` tree gives the readout order. The module index is `3*z+y`. Each module sum adds the counts from both readout ends.

The command below uses the default analysis output directory `results/`. For another output directory, point the third argument to its `Events/BulkEvents.root`.

```bash
root -l -b -q 'SumBulkNPe.C(668,"results_npe","results/Events/BulkEvents.root")'
```
