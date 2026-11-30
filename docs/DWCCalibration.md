# Delay wire chamber calibration

[English README](../README.en.md) · [한국어 가이드](DWCCalibration.ko.md)

Run the commands from the BIC repository root. Refit the calibration and alignment from the original `Run_NNNNN_FADC_3.dat` and `Run_NNNNN_FADC_4.dat` files in `data_dwc/`. To apply the constants to a scan run and draw its positions, use the same `data/RunNNNNN.root` input as [RunAnalysis.C](../RunAnalysis.C). Change the paths in the commands if your files are stored elsewhere.

## 1. Calibrate from three known positions

DWC1 is read out by FADC3 and DWC2 by FADC4. The four channels are L, R, U, D, in that order. The code averages samples 1–80 for the pedestal and searches samples 100–260 for the negative pulse peak. It interpolates the first crossing of 20% of that peak. The timing differences are $t_R-t_L$ for X and $t_U-t_D$ for Y.

[DWC_FADC_3PointCalibration.C](../qa/dwc/DWC_FADC_3PointCalibration.C) finds the slope (mm/ns) and offset (mm) for each axis from the measured timing differences at LU, C, and RD.

| Chamber | LU (−30, +30) mm | C (0, 0) mm | RD (+30, −30) mm |
| --- | --- | --- | --- |
| DWC1 | 721 | 722 | 723 |
| DWC2 | 718 | 719 | 720 |

```bash
RAW="data_dwc"
CAL="results_dwc_calibration"
root -l -b -q "qa/dwc/DWC_FADC_3PointCalibration.C(1,721,722,723,\"$RAW\",\"$CAL\")"
root -l -b -q "qa/dwc/DWC_FADC_3PointCalibration.C(2,718,719,720,\"$RAW\",\"$CAL\")"
```

Run both commands in order with the same output directory. The slopes and offsets for both chambers go into `DWC_calibration_constants.txt`. Each `DWC*_FADC_3point_*.root` holds the timing histograms and graphs such as `g_DWC1_X`. The historical estimator uses the signal peak and falls back to a local weighted mean if its Gaussian fit fails. Review the fit and the three-point graph before adopting a new set of constants.

## 2. Center the beam with an alignment run

[DWC_FADC_Alignment.C](../qa/dwc/DWC_FADC_Alignment.C) takes the negative average of each calibrated coordinate as its alignment offset. The historical electron reference is Run 876, and the muon reference is Run 766. The second argument labels the beam energy in the filename. The third is `1` for electrons or `0` for muons.

```bash
RAW="data_dwc"
CAL="results_dwc_calibration"
root -l -b -q "qa/dwc/DWC_FADC_Alignment.C(876,5,1,\"$CAL/DWC_calibration_constants.txt\",\"$RAW\")"
root -l -b -q "qa/dwc/DWC_FADC_Alignment.C(766,5,0,\"$CAL/DWC_calibration_constants.txt\",\"$RAW\")"
```

The position is $\text{position} = \text{slope} \times \Delta t + \text{offset} + \text{alignment}$. The alignment defines the beam center from the chosen reference run. The archived base, electron, and muon constants are in [reference/dwc](../reference/dwc). Reruns write their results separately in `results_dwc_calibration/`.

## 3. Draw positions from the event-built run ROOT

[DWC_FADC_DrawCalibrated.C](../qa/dwc/DWC_FADC_DrawCalibrated.C) reads `FADC_3_0`–`FADC_3_3` and `FADC_4_0`–`FADC_4_3` and joins their waveforms by `trig_number`. Its default constants have zero alignment. Pass the electron or muon constants file explicitly to apply that alignment.

```bash
DATA="data"
ELECTRON="reference/dwc/DWC_calibration_constants_Energy_5_Type_electron.txt"
root -l -b -q "qa/dwc/DWC_FADC_DrawCalibrated.C(668,\"$DATA\",\"results_dwc\",\"$ELECTRON\")"
```

The optional fifth argument specifies a prepared event file. The output follows that run's `events/trigger` order and row count. Use `BulkEvents.root` for the Bulk-only scan and `EnergyResponses.root` for Bulk+SFIL. Here `results/` is the output directory of the main analysis.

```bash
DATA="data"
ELECTRON="reference/dwc/DWC_calibration_constants_Energy_5_Type_electron.txt"
root -l -b -q "qa/dwc/DWC_FADC_DrawCalibrated.C(668,\"$DATA\",\"results_dwc_bulk\",\"$ELECTRON\",\"results/Events/BulkEvents.root\")"
root -l -b -q "qa/dwc/DWC_FADC_DrawCalibrated.C(782,\"$DATA\",\"results_dwc_combined\",\"$ELECTRON\",\"results/Events/EnergyResponses.root\")"
```

- `RunNNNNN_DWC.pdf` shows the XY profiles of both chambers and their X and Y correlations.
- In `RunNNNNN_DWC.root`, the `events` tree records the trigger, both chamber statuses, and positions in mm. With no fifth argument it uses every trigger found in the DWC channels.
- Chamber status `0` is good, `1` is missing a channel trigger, `2` is ambiguous due to a duplicate, and `3` is an invalid timing. A chamber with unavailable coordinates gets `NaN` while the event row stays in the tree. Each XY plot uses good coordinates from its own chamber. The cross-chamber plots require both.

This stage pairs DWC coordinates with the existing energy-analysis events for QA. Before enabling a position or track cut in the main analysis, choose the observable and window, agree on how to handle missing or ambiguous coordinates, and compare event counts and resolution with the baseline.

## Comparison with the 14 September 2026 slides

- The DWC calibration slides in `TB_ana_14Sep_JRyu` show the same three positions and 20% leading-edge threshold. The peak-search range shown there is **samples 140–260**. The current [DWCTiming.h](../qa/dwc/DWCTiming.h) uses **samples 100–260**.
- The beam-centering figures show 5 GeV electron Run 876 and 5 GeV muon Runs 765–769. The muon alignment constants in this repository record Run 766 as their source.
- The Run 876 correlation slide includes a comparison before the correlation cut. Determine the position or correlation window for the current scan from its own data.
