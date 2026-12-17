# BIC 2026년 8월 빔 테스트 분석

[English](README.en.md)

이벤트 빌드가 끝난 ROOT 파일에서 BIC Bulk와 SFIL6·7의 캘리브레이션 상수를 계산하고 에너지 분해능을 구한다. 처음 코드를 보는 사람은 **한 채널의 파형 → 적분 ADC → 캘리브레이션 상수 → 한 이벤트의 에너지 → 분해능** 순서로 따라가면 된다.

[전체 실행](#2-전체-실행) · [피팅 함수 선택](#피팅-함수-선택) · [Bulk peak NPe](#8-bulk-peak-npe)

## 1. 실행 준비

- C++17을 지원하는 ROOT 6을 사용한다. ROOT 실행 파일이 잡혀 있는지 `root-config --version`으로 확인한다. 이 저장소의 실행은 macOS에서 ROOT 6.40.02로 검증했다.
- 이벤트 빌드가 완료된 `Run00628.root` 같은 파일이 필요하다. 경로는 아래에서 인자로 준다. 기본 이름은 `data/`이며, 실데이터 파일은 저장소와 별도로 관리한다.
- 필요한 ROOT 구조는 채널별 파형 트리 `BIC_<MID>_<CID>`와 Cherenkov 트리 `FADC_2_0`, `FADC_2_1`이다. 파형은 `wave_length`, `wave_data`로 읽고, 트리 간 이벤트 매칭에는 `trig_number`를 사용한다. 런 628의 파일 이름은 `Run628.root`가 아니라 앞에 0을 채운 `Run00628.root`다.
- [maps/](maps/)에는 날짜별 채널 매핑 헤더가 있다. [reference/](reference/)에는 런 목록, Cherenkov 컷, MC 입력과 기존 QA 기준값이 있다. MC 입력과 데이터 입력은 역할이 다르다. 데이터 캘리브레이션 스펙트럼은 매번 런 파일의 파형에서 만든다.

기본 설정으로 전체 실행할 때 필요한 런은 아래와 같다. 겹치는 런을 한 번씩 세면 총 35개 파일이다.

| 용도 | 전자 런 | 뮤온 런 |
| --- | --- | --- |
| Bulk 캘리브레이션, 행 1–3 | 628, 631, 632 | 737, 734, 735 |
| SFIL6 캘리브레이션, 레이어 1–5 | 775, 776, 777, 771, 770 | 767, 766, 765, 768, 769 |
| SFIL7 캘리브레이션, 레이어 1–5 | 762, 761, 758, 759, 760 | 738, 737, 734, 735, 736 |

| 에너지 스캔 | 런과 빔 에너지 |
| --- | --- |
| Bulk 단독 | 676 / 0.5, 674 / 1, 670 / 2, 668 / 3, 677 / 4 GeV |
| Bulk + SFIL6 + SFIL7 | 778 / 0.5, 779 / 1, 781 / 2, 782 / 3, 786 / 4 GeV |
| Bulk + SFIL 별도 확인 | 815 / 3 GeV |
| 분석 제외 확인 | Run00780.root. 필수 채널의 빈 트리 상태를 QA에서 확인하므로 파일은 필요하다. |

## 2. 전체 실행

저장소 폴더에서 터미널 명령을 실행한다. `/path/to/event-built`를 본인의 데이터 폴더로 바꾼다.

```bash
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results")'
```

ROOT 프롬프트를 이미 열었다면 다음과 같이 실행한다.

```text
.x RunAnalysis.C("/path/to/event-built","results")
```

첫 번째 인자는 입력 ROOT 파일들이 있는 폴더다. 두 번째 인자는 결과 폴더다. 인자를 생략하고 `.x RunAnalysis.C`로 실행하면 현재 폴더 아래 `data/`를 읽고 `results/`에 쓴다. 같은 출력 이름으로 연속 실행하면 분석이 생성하는 파일을 덮어쓴다. 여러 컷 조건을 보관할 때는 `results_cutA`, `results_cutB`처럼 출력 이름을 직접 지정한다. 시작할 때 표시되는 `Output folder`와 마지막 `DONE`으로 저장 위치와 완료 여부를 확인한다.

### 피팅 함수 선택

`RunAnalysis.C`의 다섯 번째 인자에 `"gaussian"` 또는 `"crystalball"`을 준다. 생략하면 Gaussian을 사용한다. 아래의 빈 인자 두 개는 기본 Bulk와 SFIL 캘리브레이션 런 목록을 사용한다는 뜻이다.

```bash
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_gaussian","","","gaussian")'
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_crystalball","","","crystalball")'
```

각 결과 폴더의 `Energy/BulkFits.tsv`와 `Energy/CombinedFits.tsv`에 분해능이 기록되고, `Figures/`에 에너지별 분해능 그림이 생성된다.

## 3. 한 단계씩 실행하며 코드 읽기

아래 명령은 터미널에서 실행한다. `study/`는 이 예제의 공통 출력 폴더다.

```bash
DATA="/path/to/event-built"

root -l -b -q "Calibration_Bulk.C(\"$DATA\",\"study/Bulk\")"
root -l -b -q "Calibration_SFIL.C(\"$DATA\",\"study/SFIL\")"
root -l -b -q "support/PrepareEvents.C(\"$DATA\",\"study/Events\",\"study/SFIL\")"
root -l -b -q 'BulkResolution.C("study")'
root -l -b -q 'SumResCalc.C("study")'
root -l -b -q 'support/PlotResults.C("study")'
```

| 단계 | 코드에서 볼 부분 | 읽고 쓰는 파일 |
| --- | --- | --- |
| Bulk 상수 | [Calibration_Bulk.C](Calibration_Bulk.C)의 파형 루프와 `simulated / measured` | 런 ROOT + Bulk MC → `Bulk/Calibration.root`, `Bulk/Constants.tsv`, `BulkElectron.dat`, `BulkMuon.dat` |
| SFIL 상수 | [Calibration_SFIL.C](Calibration_SFIL.C)의 양의 적분값과 `0.5 * simulated / measured` | 런 ROOT + SFIL MC 기준값 → `SFIL/Calibration.root`, `SFIL/Constants.tsv`, `SFILElectron.dat`, `SFILMuon.dat` |
| 이벤트 준비 | [PrepareEvents.C](support/PrepareEvents.C)의 trigger 매칭, Cherenkov 컷, 파형 길이 검사 | 에너지 스캔 런 + SFIL 상수 → `Events/`의 적분 ADC, SFIL 에너지 및 이벤트 수 |
| Bulk 단독 | [BulkResolution.C](BulkResolution.C)의 `energy += weights[ch] * adc[ch]` | Bulk 상수와 준비한 Bulk 이벤트 → `Energy/BulkFits.tsv`, `BulkSpectra.root`, `Scales.tsv` |
| Bulk + SFIL | [SumResCalc.C](SumResCalc.C)의 `bulk + sfilElectron`과 `bulk + sfilMuon` | 스케일, 상수, 매칭된 이벤트 → `Energy/CombinedFits.tsv`, `CombinedSpectra.root` |
| 그림 | [PlotResults.C](support/PlotResults.C)의 그래프 생성 | 표와 스펙트럼 → `Figures/` 아래 PDF, PNG, ROOT |

`Calibration.root`는 해당 캘리브레이션의 출력이다. 에너지 스캔을 준비하면서 생성한 `Events/`의 ROOT 파일을 다음 단계에 넘긴다. [RunAnalysis.C](RunAnalysis.C)는 위 명령을 순서대로 호출한다.

## 4. 분석에서 실제로 계산하는 것

### 파형에서 적분 ADC까지

한 이벤트의 한 채널에서 샘플 0–9의 평균을 pedestal $p_{10}$으로 잡고, 샘플 20–50을 양 끝 포함해 합한다.

$$
Q = \sum_{i=20}^{50}(w_i-p_{10}) = \sum_{i=20}^{50}w_i-31p_{10}
$$

[IntegrateADC.h](IntegrateADC.h)에서 두 번째 형태를 확인할 수 있다. Bulk 캘리브레이션은 코드에서 샘플마다 pedestal을 빼고 더한다. 스캔 에너지 합산에서는 보정 ADC의 부호를 유지한다.

### 적분 ADC에서 상수까지

Bulk의 전자 캘리브레이션은 데이터 ADC 분포의 평균과 MC 에너지 평균을 사용한다. 뮤온은 두 분포의 Landau MPV를 사용한다. Bulk 상수는 $C=\mathrm{MC}/\mathrm{data}$다. 비교하는 MC 모듈은 같은 물리적 열의 가운데 셀이다.

SFIL은 양의 보정 ADC로 만든 분포에서 전자 평균과 뮤온 Landau MPV를 사용한다. 각 readout에 적용하는 상수는 $C=0.5\times\mathrm{MC}/\mathrm{data}$다. [SFILMC.tsv](reference/SFILMC.tsv)에 대응하는 MC 기준값이 있다. 각 캘리브레이션 트리의 평균 pedestal 검사와 기존 Bulk 6번째 열 −X 미연결 채널 처리는 코드에 표시돼 있다.

Bulk 전자 캘리브레이션은 Cherenkov CH1 ≥ 60, CH2 ≥ 40을 동시에 통과한 trigger를 사용한다. SFIL 전자 캘리브레이션은 같은 entry에 있는 두 Cherenkov 파형에 CH1 ≥ 50, CH2 ≥ 30을 적용한다. 두 뮤온 캘리브레이션은 Cherenkov 컷 없이 각자 정의된 입력을 사용한다. 에너지 스캔의 기준은 런별 [CherenkovCuts.tsv](reference/CherenkovCuts.tsv)의 `peak` 행이다.

### 상수에서 에너지와 분해능까지

Bulk는 활성 30개 readout에 대해 $E_{\mathrm{Bulk}}=g\sum_i C_iQ_i$를 계산한다. 단독 스캔에서는 전자 상수, 뮤온 상수, 균일 가중치를 비교한다. Run 668의 3 GeV 데이터와 전자 MC 기준에서 최종 스케일을 정한다. Run 631·734는 균일 가중치의 기준 분포 계산에 사용한다.

Bulk+SFIL 스캔에서는 같은 이벤트에서 Bulk 성분과 $E_{\mathrm{Bulk}}+E_{\mathrm{SFIL}}$을 비교한다. 결합 결과의 Bulk 부분은 전자 유래 상수와 동일한 $g$를 공통으로 사용한다. `_e`와 `_mu`는 SFIL 상수의 출처를 구분한다. 에너지 스캔의 빔은 두 경우 모두 전자다. [CombinedExtract.C](support/engines/CombinedExtract.C)의 SFIL 루프에서 20개 SFIL readout의 $C_iQ_i$ 합을 확인할 수 있다.

분해능은 에너지 히스토그램을 피팅해 구한 중심부 $\sigma/\mu$다. 기본 Gaussian과 저에너지 꼬리를 포함하는 Crystal Ball 중 하나를 고를 수 있다. [FitEnergy.h](FitEnergy.h)에 피팅 범위와 오차 계산이 있다. TSV의 `resolution`은 비율이고 그림은 %로 표시한다. `mean/E_beam` 그림에서 비교하는 값은 검출기 에너지 응답이다.

두 함수에 같은 이벤트, 히스토그램과 Gaussian으로 정한 3 GeV 에너지 스케일을 사용한다. Crystal Ball은 2025년 CERN 분석과 같이 히스토그램 평균 ± 2.5 RMS에서 축 범위 안의 구간을 피팅한다. 저에너지 쪽 꼬리의 $\alpha$와 $n$은 자유 파라미터이며, 분해능은 중심부 $\sigma/\mu$다. 오차는 기존과 같이 $\mu$와 $\sigma$의 피팅 오차를 전파해 구한다. 피팅에 실패한 런과 방법은 `Energy/*Fits.tsv`의 상태와 `valid=False`로 확인한다. 해당 분해능 수치는 빈 칸으로 둔다.

Bulk 전자 캘리브레이션의 3 GeV Run 668에서 같은 13,922개 이벤트를 피팅한 예는 Gaussian 8.56 ± 0.08%, Crystal Ball 6.79 ± 0.12%다.

## 5. 직접 따라가 볼 세 가지

1. `Bulk/Constants.tsv`에서 `valid` 채널 한 줄을 골라 `simReference / dataReference`를 계산한다. 같은 채널의 `constant`와 `BulkElectron.dat` 또는 `BulkMuon.dat`의 해당 위치를 확인한다. DAT의 키는 `detector z y side`다.
2. ROOT에서 `Energy/CombinedSpectra.root`의 `Run00782/events`를 연다. 이벤트 한 개에서 `bulkPed10MeV + sfElectronMeV`를 직접 계산해 `totalElectronMeV`와 비교한다. 뮤온 상수 결과도 같은 방식으로 확인할 수 있다.
3. `Energy/CombinedFits.tsv`에서 Run 782의 한 방법을 골라 `sigma / mean`을 계산한다. `resolution`과 비교한 뒤 100을 곱해 그림의 % 값과 맞춰본다.

이 리포지토리의 기본 설정으로 검증한 Run 782의 3 GeV 예시에서 같은 이벤트의 Bulk 성분은 10.99%, Bulk+SFIL 전자 상수는 5.69%, Bulk+SFIL 뮤온 상수는 5.80%였다.

## 6. 런이나 출력 이름 바꾸기

- **캘리브레이션 런 교체.** 같은 설정의 런이면 [BulkRuns.tsv](reference/BulkRuns.tsv) 또는 [SFILRuns.tsv](reference/SFILRuns.tsv)의 `run` 열을 바꾼다. 기존 설정을 별도로 쓰려면 복사한 TSV 경로를 `RunAnalysis.C`의 세 번째(Bulk)와 네 번째(SFIL) 인자로 준다. 기본 목록을 쓸 자리는 `""`로 둔다.
- **Bulk 스캔 점 추가.** [BulkScanRuns.h](BulkScanRuns.h)에서 `{런 번호, 빔 에너지(GeV)}` 한 줄을 추가한다. 준비와 분해능 계산이 목록을 함께 읽고 Bulk 그림의 x축도 맞춰진다. 해당 런의 파일, 연결에 맞는 매핑, 두 `peak` 컷이 필요하다. 현재 스케일에 쓰는 Run 668의 3 GeV 행은 남긴다.
- **Bulk+SFIL 스캔.** 현재 런 목록은 [SumResCalc.C](SumResCalc.C), [이벤트 준비](support/PrepareEvents.C), [SFIL 추출](support/engines/CombinedExtract.C), [매칭 Bulk 추출](support/engines/MatchedExtract.C)에 명시돼 있다. 모두 같은 런을 사용한다.
- **컷 변경과 검증.** 숫자를 읽는 위치, 기존 peak·integral·Gaussian fit 그림을 그리는 ROOT 명령, 변경 전후의 이벤트 수와 에너지 분포 비교는 [Cherenkov 컷 가이드](docs/CutValidation.ko.md)에 정리했다. 시험 조건을 비교할 때는 두 번째 인자로 서로 다른 출력 폴더 이름을 준다.

```bash
root -l -b -q 'RunAnalysis.C("/path/to/event-built","results_trial","BulkRuns_trial.tsv","")'
```

### 메시지에서 확인할 것

| 메시지 | 확인할 위치 |
| --- | --- |
| `Cannot read ... RunNNNNN.root` | 첫 번째 인자의 데이터 폴더와 런 목록, 파일명의 0 채움 |
| `Bulk run needs both peak cuts` | 해당 런의 `peak` 행 두 개와 채널 번호 1·2 |
| `Missing ROOT object BIC_...` | 해당 런의 트리 이름과 날짜별 매핑 헤더 |
| `RunAnalysis has not completed` | `Validation.txt` 상태다. 터미널에서 먼저 나온 단계 오류를 확인하고 같은 이름으로 다시 실행할 수 있다. |

실데이터 파일과 생성한 분석 결과는 로컬에서 관리한다. 저장소에 포함된 ROOT 파일은 실행에 쓰는 MC 입력과 MC 프로파일이다. `reference/ControlBulk.dat`는 이벤트 준비 중 기존 raw Bulk 합을 대조하는 QA 기준이며, 최종 분해능은 이번 실행에서 계산한 Bulk 상수를 사용한다.

## 7. 와이어챔버 (DWC)

3점 보정과 빔 중심 얼라인을 다시 계산하고, 같은 `data/RunNNNNN.root`에서 DWC 위치를 그릴 수 있다. 기존 에너지 분석의 trigger 목록을 넘기면 같은 이벤트에 대한 DWC 좌표도 확인할 수 있다. [DWC 캘리브레이션 가이드](docs/DWCCalibration.ko.md)

## 8. Bulk peak NPe

[CalcBulkNPe.C](CalcBulkNPe.C)는 런 ROOT에서 파형마다 샘플 0–9의 평균을 빼고, 샘플 20–50의 peak 높이를 1 p.e.당 peak ADC인 `1.333`으로 나눈다. 다른 값을 쓰려면 두 번째 인자를 바꾼다. `integratedADC`는 ADC 단위로 기록한다.

```bash
root -l -b -q 'CalcBulkNPe.C(668,1.333,"/path/to/event-built","results_npe")'
```

[SumBulkNPe.C](SumBulkNPe.C)는 위에서 만든 `Run00668_PeakNPe.root`와 기존 에너지 분석이 준비한 `BulkEvents.root`를 같은 trigger로 맞춘다. 원래 Bulk에서 선택한 이벤트마다 `npeByReadout[30]`, `npeByModule[15]`, `totalNPe`를 `Run00668_PeakNPeEvents.root`의 `events` 트리에 기록한다. readout 순서는 `geometry` 트리에서 확인할 수 있고, 모듈 인덱스는 `3*z+y`다. 모듈 NPe는 양쪽 readout의 합이다.

아래 명령은 전체 분석을 기본 `results/`에 실행한 경우다. 다른 결과 폴더를 썼다면 세 번째 인자를 해당 폴더의 `Events/BulkEvents.root`로 바꾼다.

```bash
root -l -b -q 'SumBulkNPe.C(668,"results_npe","results/Events/BulkEvents.root")'
```
