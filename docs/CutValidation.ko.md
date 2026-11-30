# Cherenkov 컷 값과 검증 그림

[한국어 README](../README.md) · [English guide](CutValidation.md)

이 문서는 현재 컷을 어디서 읽는지, 기존 Cherenkov 진단 그림을 어떻게 다시 그리는지, 검토한 값을 적용한 뒤 무엇을 비교하는지 설명한다. 예제 명령은 저장소 최상위 폴더에서 실행한다.

## 1. 실제로 쓰는 숫자 찾기

| 단계 | 현재 조건 | 숫자를 확인할 곳 |
| --- | --- | --- |
| Bulk 전자 캘리브레이션 | CH1 ≥ 60 ADC 및 CH2 ≥ 40 ADC | [BulkCalibrationInput.h](../support/BulkCalibrationInput.h)의 `ElectronTriggers` 안 `PassCherenkov` |
| SFIL 전자 캘리브레이션 | CH1 ≥ 50 ADC 및 CH2 ≥ 30 ADC | [Calibration_SFIL.C](../Calibration_SFIL.C)의 `PassCherenkov` |
| Bulk, Bulk+SFIL 전자 에너지 스캔 | 런별 CH1과 CH2 `peak` 값을 둘 다 통과 | [CherenkovCuts.tsv](../reference/CherenkovCuts.tsv)에서 `run`과 `channel`이 맞고 `variable`이 `peak`인 두 행의 `cut_mu_minus_nsigma` |
| Bulk 스케일용 기준 런 | 전자 Run 631은 60/40, 뮤온 Run 734는 Cherenkov 컷 없이 매칭 | [PrepareEvents.C](../support/PrepareEvents.C)의 `bareBulk` |

전자 캘리브레이션과 Bulk 스캔의 peak는 Cherenkov 파형 앞 20샘플로 pedestal을 계산한다. Bulk+SFIL 스캔은 앞 30샘플을 쓴다. CH1은 `FADC_2_0`, CH2는 `FADC_2_1`이며 단위는 peak ADC다. 두 뮤온 캘리브레이션은 Cherenkov 컷 없이 진행한다.

예를 들어 Run 668의 스캔에서 쓰는 값은 CH1 **42.0668**, CH2 **26.3441** ADC다. 컷 표에서 이 숫자는 같은 런의 `peak` 두 행에 있다. `integral` 행은 적분 ADC를 볼 때 쓰는 진단값이다. `fit_mean`, `fit_sigma`, `nSigma`는 값을 구한 기록이고, 이벤트 준비는 저장된 `cut_mu_minus_nsigma` 값을 읽는다. 이 열 이름은 3σ 후보와 2σ 후보 모두에 사용한다.

캘리브레이션의 평균 pedestal 조건 `< 100` ADC/sample은 [Calibration_Bulk.C](../Calibration_Bulk.C)와 [Calibration_SFIL.C](../Calibration_SFIL.C)에 있다. 이것은 Cherenkov peak 컷과 별개다. Bulk의 `PedestalAudit.tsv`에 기록하는 90 ADC/sample 값은 보고용이다.

## 2. 기존 검증 그림 다시 그리기

이전에 쓰던 두 ROOT 매크로로 `RunNNNNN.root`의 Cherenkov 파형을 먼저 히스토그램에 채우고, 그 히스토그램으로 Gaussian fit 그림과 컷 후보 표를 만든다.

```bash
DATA="/path/to/event-built"
QA="results_cutQA"

root -l -b -q "qa/CherenkovPeakVsIntegral.C(\"$DATA\",\"$QA/distributions\")"
root -l -b -q "qa/CherenkovGaussianCuts.C(\"$QA/distributions/CherenkovPeakVsIntegral.root\",\"$QA/fits\")"
```

| 보고 싶은 그림 | 예제 출력 | 읽는 방법 |
| --- | --- | --- |
| CH1/CH2의 peak와 적분 ADC 분포 | `distributions/Run00668_PeakVsIntegratedADC.pdf` | 두 판독량에서 pedestal과 신호 영역이 어디에 보이는지 본다. |
| 채널별 peak–적분 ADC 상관 | `distributions/Run00668_PeakIntegralCorrelation.pdf` | 같은 채널의 두 판독량이 어떤 이벤트에서 같이 움직이는지 확인한다. |
| Gaussian fit과 컷 위치 | `fits/Run00668_GaussianCuts.pdf` | 파란 분포, 빨간 fit, 초록 점선 컷을 비교한다. 런별 후보는 같은 폴더의 `CherenkovGaussianCuts.tsv`에 저장된다. |

[CherenkovPeakVsIntegral.C](../qa/CherenkovPeakVsIntegral.C)는 두 트리 중 짧은 쪽까지 같은 entry를 읽고, 앞 최대 30샘플의 평균을 pedestal로 사용한다. 파형 길이가 충분한 기본 런에서는 30샘플을 쓴다. peak는 `pedestal - sample`의 최댓값, 적분 ADC는 그 값의 전체 파형 합이다. 이 그림과 fit은 컷을 적용하기 전의 Cherenkov 분포를 보여준다. 기본 목록의 Run 780은 여기서 Cherenkov 응답을 확인하는 데 쓰인다. 결합 에너지 스캔에서는 Run 780을 기존대로 제외한다. QA 런을 늘릴 때는 위 매크로와 [CherenkovGaussianCuts.C](../qa/CherenkovGaussianCuts.C)의 `runs`와 `energies` 목록을 함께 맞춘다.

Gaussian 컷 후보는 전자 신호 peak를 찾은 뒤 $\mu-3\sigma$로 계산한다. 기존 QA 방식은 이 값이 음수일 때 $\mu-2\sigma$를 기록한다. `fit_status`가 0인지와 fit 선이 실제 신호 peak를 설명하는지 같이 확인한다. 실패한 fit에서 남는 초기 추정값은 진단용이다. 후보 표는 `fits/`에 생성되며 분석용 `reference/CherenkovCuts.tsv`는 별도로 읽힌다.

## 3. 검토한 컷을 적용하고 결과 비교하기

스캔 컷을 바꾸려는 경우 먼저 기존 설정의 결과를 `results_cut_base/`에 저장한다.

```bash
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_cut_base")'
```

검토한 런의 CH1·CH2 `peak` 행에서 `cut_mu_minus_nsigma`를 수정한다. 예제는 에너지 스캔 컷에 대한 것이며, 위 표의 전자 캘리브레이션 컷을 바꾸려면 해당 상수부터 다시 계산한다. 기준과 다른 출력 폴더를 주면 두 결과를 같이 볼 수 있다.

```bash
git diff -- reference/CherenkovCuts.tsv
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_cut_trial")'
diff -u results_cut_base/Events/run_counts.tsv results_cut_trial/Events/run_counts.tsv
diff -u results_cut_base/Energy/BulkFits.tsv results_cut_trial/Energy/BulkFits.tsv
diff -u results_cut_base/Energy/CombinedFits.tsv results_cut_trial/Energy/CombinedFits.tsv
```

- **이벤트 수.** 결합 스캔의 `run_counts.tsv`에서 `CKpass`가 컷을 통과한 수이고, `completeEvents`는 필수 readout까지 갖춘 이벤트 수다. Bulk 단독은 `BulkFits.tsv`의 `selected`와 `complete` 열을 본다. 이벤트 수가 같아도 구성은 달라질 수 있으므로 같은 집합인지 확인할 때는 `Events/` ROOT의 런별 `trigger`를 비교한다.
- **분포와 fit.** `fitStatus` 또는 `status`, `valid`, 평균, σ와 분해능을 비교한다. 에너지별 결과 그림은 각 결과의 `Figures/`에 들어간다. 통과율과 분해능을 같이 보되, Cherenkov 통과율만으로 입자 순도를 판단하지 않는다.

한 런의 에너지 분포를 겹쳐 보려면 ROOT 프롬프트에서 저장된 두 히스토그램을 연다. 아래는 Run 782의 Bulk+SFIL 전자 유래 상수 예시다.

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

두 선은 원래 이벤트 수로 표시된다. 분포를 만든 런, 에너지 방법과 기준 컷을 먼저 맞춘 뒤 비교한다.
