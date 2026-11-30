# 와이어챔버(DWC) 캘리브레이션

[한국어 README](../README.md) · [English guide](DWCCalibration.md)

명령은 BIC 저장소 최상위 폴더에서 실행한다. DWC 상수를 만들거나 얼라인을 다시 구할 때는 `data_dwc/`의 원본 `Run_NNNNN_FADC_3.dat`, `Run_NNNNN_FADC_4.dat`를 쓴다. 스캔 런에서 상수를 적용해 그림을 그릴 때는 [RunAnalysis.C](../RunAnalysis.C)와 같은 `data/RunNNNNN.root`를 읽는다. 다른 폴더에 데이터가 있으면 아래 명령의 경로를 바꾼다.

## 1. 위치를 알고 있는 세 점에서 상수 구하기

DWC1은 FADC3, DWC2는 FADC4다. 각 모듈의 네 채널은 L, R, U, D 순서다. 앞쪽 1–80번 샘플로 pedestal을 구하고, 100–260번 샘플에서 음의 펄스 peak를 찾는다. 펄스가 peak의 20%에 처음 도달하는 시점을 두 샘플 사이에서 선형 보간한다. X는 $t_R-t_L$, Y는 $t_U-t_D$다.

[DWC_FADC_3PointCalibration.C](../qa/dwc/DWC_FADC_3PointCalibration.C)는 LU, C, RD에서 측정한 시간차를 이용해 각 축의 slope(mm/ns)와 offset(mm)을 구한다.

| 챔버 | LU (−30, +30) mm | C (0, 0) mm | RD (+30, −30) mm |
| --- | --- | --- | --- |
| DWC1 | 721 | 722 | 723 |
| DWC2 | 718 | 719 | 720 |

```bash
RAW="data_dwc"
CAL="results_dwc_calibration"
root -l -b -q "qa/dwc/DWC_FADC_3PointCalibration.C(1,721,722,723,\"$RAW\",\"$CAL\")"
root -l -b -q "qa/dwc/DWC_FADC_3PointCalibration.C(2,718,719,720,\"$RAW\",\"$CAL\")"
```

두 명령을 같은 출력 폴더에서 순서대로 실행하면 두 챔버의 결과가 `DWC_calibration_constants.txt` 한 파일에 들어간다. 각 챔버의 `DWC*_FADC_3point_*.root`에는 시간차 히스토그램과 `g_DWC1_X` 같은 보정 직선용 그래프가 들어간다. 시간차 분포에서는 신호 peak 중심을 쓰며, 매크로에는 Gaussian fit이 실패했을 때 주변 bin의 가중 평균을 쓰는 기존 방식이 포함돼 있다. 결과를 채택할 때는 각 점의 fit과 그래프를 확인한다.

## 2. 기준 빔 런에서 중심 얼라인 구하기

[DWC_FADC_Alignment.C](../qa/dwc/DWC_FADC_Alignment.C)는 보정된 X·Y의 평균에 음의 부호를 붙여 얼라인 오프셋을 만든다. 예전 전자 기준은 Run 876, 뮤온 기준은 Run 766이다. 두 번째 인자는 파일명에 쓰는 빔 에너지, 세 번째 인자는 전자 `1`, 뮤온 `0`이다.

```bash
RAW="data_dwc"
CAL="results_dwc_calibration"
root -l -b -q "qa/dwc/DWC_FADC_Alignment.C(876,5,1,\"$CAL/DWC_calibration_constants.txt\",\"$RAW\")"
root -l -b -q "qa/dwc/DWC_FADC_Alignment.C(766,5,0,\"$CAL/DWC_calibration_constants.txt\",\"$RAW\")"
```

위치는 $\text{position} = \text{slope} \times \Delta t + \text{offset} + \text{alignment}$로 계산한다. 얼라인은 선택한 기준 빔의 중심을 정의한다. [reference/dwc](../reference/dwc)에는 기존에 보관한 무얼라인·전자·뮤온 상수 세 파일이 있다. 상수를 다시 만들면 `results_dwc_calibration/`에 별도로 생성된다.

## 3. 공통 런 ROOT에서 mm 분포 그리기

[DWC_FADC_DrawCalibrated.C](../qa/dwc/DWC_FADC_DrawCalibrated.C)는 `FADC_3_0`–`FADC_3_3`, `FADC_4_0`–`FADC_4_3`의 파형을 읽고 `trig_number`로 연결한다. 기본 상수 파일은 얼라인 0인 3점 보정본이다. 얼라인을 적용하려면 전자 또는 뮤온 상수 파일을 직접 지정한다.

```bash
DATA="data"
ELECTRON="reference/dwc/DWC_calibration_constants_Energy_5_Type_electron.txt"
root -l -b -q "qa/dwc/DWC_FADC_DrawCalibrated.C(668,\"$DATA\",\"results_dwc\",\"$ELECTRON\")"
```

마지막 인자로 이벤트 준비 결과를 주면, 그 런의 `events/trigger` 순서와 개수를 그대로 따라간다. Bulk 단독은 `BulkEvents.root`, Bulk+SFIL은 `EnergyResponses.root`를 준다. 예제의 `results/`는 본 분석에 사용한 출력 폴더다.

```bash
DATA="data"
ELECTRON="reference/dwc/DWC_calibration_constants_Energy_5_Type_electron.txt"
root -l -b -q "qa/dwc/DWC_FADC_DrawCalibrated.C(668,\"$DATA\",\"results_dwc_bulk\",\"$ELECTRON\",\"results/Events/BulkEvents.root\")"
root -l -b -q "qa/dwc/DWC_FADC_DrawCalibrated.C(782,\"$DATA\",\"results_dwc_combined\",\"$ELECTRON\",\"results/Events/EnergyResponses.root\")"
```

- `RunNNNNN_DWC.pdf`는 DWC1·DWC2 XY와 두 챔버의 X·Y 상관을 보여준다.
- `RunNNNNN_DWC.root`의 `events`는 trigger, 두 챔버의 상태, X·Y(mm)를 저장한다. 다섯 번째 인자를 생략하면 DWC 채널에 나타난 전체 trigger를 사용한다.
- 챔버 상태 `0`은 정상, `1`은 필요한 trigger 누락, `2`는 중복, `3`은 시간 계산 실패다. 좌표를 정할 수 없는 챔버는 `NaN`으로 기록하고 그 이벤트 행은 보관한다. XY는 해당 챔버가 정상일 때 채우고, 챔버 간 상관은 두 챔버가 모두 정상일 때 채운다.

이 단계는 에너지 분석 이벤트에 DWC 좌표를 짝지어 보는 QA다. 위치나 궤적 컷을 본 분석에 연결할 때는 먼저 같은 trigger에서 볼 변수와 컷 범위를 정하고, 누락·중복·시간 계산 실패 처리와 컷 전후 이벤트 수 및 분해능을 확인한다.

## 4. 상관 컷과 위치 컷 시험하기

[DWC_CutQA.C](../qa/dwc/DWC_CutQA.C)는 3절에서 본 분석의 이벤트 목록을 넘겨 만든 DWC ROOT를 읽는다. 같은 실행에서 만든 에너지 분석 출력 폴더와 DWC ROOT를 준다. 결과는 네 번째 인자로 지정한 QA 폴더에 저장한다.

```bash
root -l -b -q 'qa/dwc/DWC_CutQA.C(782,"results","results_dwc_combined/Run00782_DWC.root","results_dwc_cuts")'
root -l -b -q 'qa/dwc/DWC_CutQA.C(782,"results","results_dwc_combined/Run00782_DWC.root","results_dwc_cuts_wide",8,12)'
```

맨 뒤 두 인자는 mm 단위의 상관 컷과 위치 컷이다. 기본 상관 컷은 `|x2-x1| ≤ 5`와 `|y2-y1| ≤ 5`를 모두 요구한다. 기본 위치 컷은 두 챔버의 X·Y 네 좌표를 각각 `±10 mm` 안에서 고른다. 2024년 시험에 사용한 숫자를 2026년 검증의 시작값으로 둔다. [2024 논문 §2.5, Fig. 6](https://arxiv.org/pdf/2604.22647#page=8)

TSV는 전체 에너지 이벤트, DWC 두 대가 모두 유효한 이벤트, 상관 컷만, 위치 컷만, 두 컷 동시 적용의 다섯 경우를 비교한다. DWC 유효 표본을 기준으로 한 통과율도 함께 들어간다. 기존 에너지 방법과 Gaussian fit을 사용하며, fit 상태와 분해능 `σ/μ`를 기록한다. PDF의 첫 장은 컷 경계, 두 번째 장은 면적을 1로 정규화한 에너지 분포다. ROOT의 `decisions` 트리에서 전체 이벤트의 두 챔버 상태와 컷 결과를 볼 수 있다. Bulk 단독 Run 668을 보려면 첫 인자를 `668`로 바꾸고 `results_dwc_bulk/Run00668_DWC.root`를 준다.

Bulk 단독 PDF의 에너지 축은 본 분석의 `BulkSpectra.root`와 같은 3 GeV MC 정규화 전 축이다. TSV의 평균과 폭에는 기존 정규화를 적용한다.

## 2026년 9월 14일 발표 자료와 비교

- `TB_ana_14Sep_JRyu`의 DWC 캘리브레이션 슬라이드에는 같은 세 위치와 20% leading edge 기준이 나온다. 발표 자료의 peak 탐색 범위는 **140–260번**이고, 현재 [DWCTiming.h](../qa/dwc/DWCTiming.h)의 범위는 **100–260번**이다.
- 빔 중심 확인 그림에는 전자 5 GeV Run 876과 뮤온 5 GeV Run 765–769가 나온다. 이 저장소의 뮤온 얼라인 상수 파일에는 상수를 구한 런이 Run 766으로 기록돼 있다.
- 발표 자료의 Run 876 상관 그림에는 컷 적용 전 비교가 있다. 현재 스캔에 쓸 위치·상관 컷의 윈도우는 스캔 데이터에서 별도로 확인한다.
