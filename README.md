# Hodoscope Analysis

Hodoscope 관련 `intADC` ROOT 파일을 정리해 둔 폴더입니다.

## Folder layout

- `data/`
  - 이미 ROOT 파일로 변환된 hodoscope 분석 입력 파일
- `macros/`
  - ROOT 파일의 peak 후보 탐색, multi-Gaussian fit, tail fit 등 후처리 매크로
- `outputs/`
  - 매크로 실행 결과 그림, ROOT output, 요약 파일
  - `outputs/runs/run_*/`
    - run별 분석 결과. 앞으로 새 run은 이 구조로 저장합니다.
- `notes/`
  - 출장/작업 메모, PNFS run listing 정리

## Data

- `data/intADC_14408_14409_14410.root`
  - ROOT file version: 62806
  - Size: about 125 KB
  - Main object: `TTree peakADC`
  - Entries: 10094

## Tree structure

```text
peakADC
  peakADC1/D
  peakADC2/D
  peakADC3/D
```

## Quick check

```bash
cd /home/OvO/root_practice/examples/hodoscope_analysis
root -l data/intADC_14408_14409_14410.root
```

ROOT prompt:

```cpp
peakADC->Print();
peakADC->Scan("*", "", "", 10);
peakADC->Draw("peakADC1");
peakADC->Draw("peakADC2");
peakADC->Draw("peakADC3");
```

## Recommended: Run-by-run analysis

새 run은 `analyze_run.C` wrapper로 실행하는 것을 권장합니다. 입력 파일 이름에서 run 번호를 읽어
`outputs/runs/run_.../` 아래에 multi-Gaussian, Gaussian+Landau-tail, peak distance,
추가 parameter test 결과를 모두 분리 저장합니다.

```bash
cd /home/OvO/root_practice/examples/hodoscope_analysis
root -l -b -q 'macros/analyze_run.C("data/intADC_14451_14452_14453.root")'
```

Output layout:

```text
outputs/runs/run_14451_14452_14453/
  multi_gaussian/
    multi_gaussian_fits.root
    multi_gaussian_summary.txt
    peak_distances/
  gaussian_plus_tail/
    gaussian_plus_tail_fits.root
    gaussian_plus_tail_summary.txt
    peak_distances/
  parameter_addition_test/
    parameter_addition_test.root
    parameter_addition_test_summary.txt
```

다른 run에도 같은 명령으로 바로 적용할 수 있지만, 현재 peak 초기값과 fit range는
`intADC_14408_14409_14410.root` 기준으로 조정되어 있습니다. 새 run의 `chi2/ndf`가 크게 나오거나
peak 위치가 많이 밀려 보이면 `fit_multi_gaussian.C`, `fit_gaussian_plus_tail.C`의 초기 peak 위치와
tail 설정을 run별로 다시 조정해야 합니다.

run별 설정은 다음 파일에서 관리합니다.

```text
macros/hodoscope_fit_config.h
```

새 run을 튜닝할 때는 fit 매크로 본문을 직접 고치지 말고, 이 파일의
`multiGaussianConfigsForRun()` 또는 `gaussianPlusTailConfigsForRun()`에 run label별 설정을 추가합니다.
예를 들어 `intADC_14451_14452_14453.root`는 자동으로
`run_14451_14452_14453` label을 사용합니다.

```cpp
if (runLabel == "run_14451_14452_14453") {
  return {
    // 이 run에 맞춘 peak 위치, fit range, tail 위치
  };
}
```

각 summary 파일에는 사용한 run config label이 기록됩니다.

## Step 1: Peak candidate search

Multi-Gaussian fit을 바로 하기 전에 각 채널의 histogram을 그리고 peak 후보 위치를 먼저 찾습니다.

```bash
cd /home/OvO/root_practice/examples/hodoscope_analysis
root -l -b -q macros/find_peak_candidates.C
```

Output:

```text
outputs/peak_candidates/peakADC1_candidates.png
outputs/peak_candidates/peakADC2_candidates.png
outputs/peak_candidates/peakADC3_candidates.png
outputs/peak_candidates/peak_candidates_summary.txt
```

현재 후보 탐색은 fit이 아니라 histogram bin의 local maximum을 찾는 방식입니다.
후보가 너무 촘촘하게 나오면 다음 multi-Gaussian 단계에서 가까운 후보를 병합하거나,
물리적으로 의미 있는 peak만 골라 initial mean 값으로 사용해야 합니다.

## Step 2: Multi-Gaussian fit

Step 1 후보를 바탕으로 각 채널을 Gaussian 여러 개의 합으로 fit합니다.

```bash
cd /home/OvO/root_practice/examples/hodoscope_analysis
root -l -b -q macros/fit_multi_gaussian.C
```

Output:

```text
outputs/multi_gaussian/peakADC1_multigaus.png
outputs/multi_gaussian/peakADC2_multigaus.png
outputs/multi_gaussian/peakADC3_multigaus.png
outputs/multi_gaussian/multi_gaussian_fits.root
outputs/multi_gaussian/multi_gaussian_summary.txt
```

ROOT 파일로 저장된 결과를 다시 열어볼 수 있습니다.

```bash
root -l outputs/multi_gaussian/multi_gaussian_fits.root
```

ROOT prompt:

```cpp
.ls
peakADC1->cd();
.ls
peakADC1_canvas->Draw();
peakADC1_hist->Draw();
peakADC1_total_fit->Draw("same");
```

현재 fit은 다음 초기 peak 위치를 사용합니다.

```text
peakADC1: 13.9, 37.1, 67.2, 95.0, 122.8, 157.6, 183.1
peakADC2: 11.8, 31.3, 56.1, 75.6, 102.2
peakADC3: 27.9, 49.1, 64.6, 82.9, 102.6
```

Step 1은 peak 후보를 넉넉하게 찾기 때문에, 작은 local maximum이나 너무 가까운 후보가
포함될 수 있습니다. Multi-Gaussian fit에서는 그 후보를 모두 쓰지 않고 일부를 제외하거나
병합했습니다. 특히 뒤쪽의 넓은 Gaussian은 독립 peak라기보다 tail/background 성분처럼
보일 수 있으므로, 최종 해석 전에는 plot을 보고 peak 개수와 fit range를 다시 조정해야 합니다.

현재 `fit_multi_gaussian.C`는 plot range와 fit range를 분리합니다.

```text
peakADC1 plot: 220 bins, -80 to 430; fit: 220 bins, -80 to 430
peakADC2 plot: 402 bins, -60 to 330; fit: 170 bins, -40 to 125
peakADC3 plot: 351 bins, -70 to 240; fit: 170 bins, -40 to 110
```

`multi_gaussian_fits.root` 안에는 넓은 표시용 histogram과 좁은 fit용 histogram이 둘 다 저장됩니다.
`peakADC2`와 `peakADC3`는 plot histogram의 bin width를 fit histogram과 거의 같게 맞춰서,
fit 함수를 넓은 plot 위에 overlay했을 때 높이 스케일이 어긋나지 않게 했습니다.

```text
peakADC2_plot_hist
peakADC2_fit_hist
peakADC2_total_fit
peakADC2_canvas
```

Fitted Gaussian mean 사이의 거리를 표시한 그림도 만들 수 있습니다.

```bash
cd /home/OvO/root_practice/examples/hodoscope_analysis
root -l -b -q macros/draw_peak_distances.C
```

Output:

```text
outputs/multi_gaussian/peak_distances/peakADC1_peak_distances.png
outputs/multi_gaussian/peak_distances/peakADC2_peak_distances.png
outputs/multi_gaussian/peak_distances/peakADC3_peak_distances.png
outputs/multi_gaussian/peak_distances/peak_distances_summary.txt
```

## Alternative: Gaussian peaks + Landau tail

넓은 마지막 Gaussian이 독립 peak처럼 보이지 않고 high-side tail/background처럼 보일 때는
peak Gaussian들과 tail 성분을 분리해서 fit할 수 있습니다.

```bash
cd /home/OvO/root_practice/examples/hodoscope_analysis
root -l -b -q macros/fit_gaussian_plus_tail.C
```

Output:

```text
outputs/gaussian_plus_tail/peakADC1_gaus_tail.png
outputs/gaussian_plus_tail/peakADC2_gaus_tail.png
outputs/gaussian_plus_tail/peakADC3_gaus_tail.png
outputs/gaussian_plus_tail/gaussian_plus_tail_fits.root
outputs/gaussian_plus_tail/gaussian_plus_tail_summary.txt
```

`fit_gaussian_plus_tail.C`도 plot range와 fit range를 분리합니다.

```text
peakADC1 plot: 220 bins, -80 to 430; fit: 220 bins, -80 to 430
peakADC2 plot: 402 bins, -60 to 330; fit: 170 bins, -40 to 125
peakADC3 plot: 351 bins, -70 to 240; fit: 170 bins, -40 to 110
```

`gaussian_plus_tail_fits.root` 안에도 표시용 histogram과 fit용 histogram이 따로 저장됩니다.

```text
peakADC2_plot_hist
peakADC2_fit_hist
peakADC2_total_fit
peakADC2_canvas
peakADC2_landau_tail_5
```

현재 비교:

```text
pure Gaussian:
  peakADC1 chi2/ndf = 1.389
  peakADC2 chi2/ndf = 1.159
  peakADC3 chi2/ndf = 1.374

Gaussian + Landau tail:
  peakADC1 chi2/ndf = 1.319
  peakADC2 chi2/ndf = 1.051
  peakADC3 chi2/ndf = 1.389
```

`peakADC1`, `peakADC2`는 Gaussian+Landau-tail 모델이 더 자연스럽습니다.
`peakADC3`는 Landau tail 위치가 fit range 밖으로 밀려 불안정하게 잡히므로,
현재 상태에서는 pure Gaussian 5개 모델이 더 해석하기 쉽습니다.

## Basic values

```text
peakADC1: entries=10094, min=-59.79, max=394.6, mean=99.4297, rms=52.7735
peakADC2: entries=10094, min=-41.83, max=295.7, mean=76.4271, rms=41.6317
peakADC3: entries=10094, min=-56.45, max=209.31, mean=57.954,  rms=31.6331
```
