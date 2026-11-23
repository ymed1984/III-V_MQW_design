# III-V MQW Design

InP 基板上の InGaAsP / AlGaInAs 多重量子井戸（MQW）活性層を一次設計するための Python スクリプトです。
O-band（1.31 µm 付近）および C-band（1.55 µm 付近）の SOA / LD 活性層を対象とし、組成、ひずみ、量子閉じ込め準位、遷移波長、ひずみバランスを概算します。
既定設定は InGaAsP O-band ですが、組成パラメータを変更することで C-band やその他の波長帯にも対応できます。

- 物理モデルの詳細: [docs/explanation.md](docs/explanation.md)
- 設計入力 JSON の仕様: [docs/design_input.md](docs/design_input.md)
- 校正ガイドライン: [docs/calibration_guideline.md](docs/calibration_guideline.md)

## できること

- InP 基板上で指定ひずみまたは指定モル分率になる InGaAsP / AlGaInAs 組成の算出
- (001) 擬似格子整合層の面内ひずみ・面直ひずみの計算
- 変形ポテンシャルによる HH / LH ひずみ込みバンドギャップの概算
- 一次元有効質量有限井戸による e1 / hh1 / lh1 閉じ込め準位の計算
- e1-hh1 / e1-lh1 遷移波長の概算
- MQW 全体の平均ひずみ、ひずみ厚み積、簡易臨界膜厚の見積もり
- Lumerical MQW 計算へ渡すための `.lsf` 入力断片の生成
- 簡易 k.p による TE/TM 材料ゲインスペクトルの計算
- 校正 JSON を使ったゲイン計算、sweep、簡易 fit
- 設計入力 JSON（`--design-input`）による MQW 構造のファイル管理
- 計算済み設計 JSON（`--design-json`）の読み込み・再利用
- バンド端、波動関数、サブバンド分散、ゲインスペクトルの PNG 可視化

## 主なスクリプト

| スクリプト | 役割 |
| --- | --- |
| `src/BasicMQWDesign.py` | MQW 構造、組成、ひずみ、有限井戸準位、遷移波長、Lumerical `.lsf` の一次設計 |
| `src/CriticalFilmStress.py` | 単層の二軸膜応力と簡易臨界膜厚の見積もり |
| `src/MQWGainDesign.py` | 簡易 k.p サブバンドと TE/TM 材料ゲインスペクトルの単発計算 |
| `src/MQWGainSweep.py` | キャリア密度、井戸幅、ひずみ、`qc`、線幅などの sweep |
| `src/FitCalibration.py` | 目標ピーク波長、ピークゲイン、FWHM から校正 JSON を生成 |
| `src/CompareSpectrum.py` | 計算スペクトルと外部基準スペクトルの peak / FWHM / RMSE 比較 |
| `src/calibration.py` | 校正 JSON の読み込み、検証、CLI override 解決 |
| `src/metrics.py` | peak、FWHM、補間 gain、RMSE などのスペクトル指標 |
| `src/spectrum_io.py` | ゲインスペクトル CSV の読み書きと波長範囲フィルタ |
| `src/spectrum_compare.py` | 予測スペクトルと参照スペクトルの比較ロジック |
| `src/kp_solver.py` | 4×4 k.p サブバンド・波動関数ソルバー |
| `src/gain.py` | TE/TM 材料ゲインスペクトル計算 |
| `src/json_utils.py` | NumPy 配列等の JSON シリアライズヘルパー |
| `src/visualization.py` | ゲイン、バンド図、波動関数、サブバンド分散、sweep summary の描画 |

## 1300 nm EAM の TE 吸収と消光比

`src/MQWEAMDesign.py` は 300 K、弱い入射光、一様電界を仮定し、MQW 全体の電界下のサブバンドから TE/TM 吸収を計算します。材料・ひずみに基づくバンド端に静電ポテンシャルを加え、閉じ込め状態の光学遷移を面内波数で積分します。励起子は遷移端の下に置いたガウス型共鳴で近似します。計算式、実装との対応、1260–1360 nm の再現例は [EAM の物理モデルと計算実装](docs/eam_physics.md) に、今後の拡張は [EAM 設計計画](EAM_design.md) にまとめています。

電界を直接指定する例です。既存の計算済み構造は `--design-json` でも読み込めます。

```bash
uv run python -B src/MQWEAMDesign.py --design-input tests/fixtures/ingaasp_oband_input.json \
  --fields-kv-cm 0 30 60 --out-dir out/eam_fields
```

端子電圧から評価する例です。内蔵電位 1 V と有効空乏層厚 400 nm は試算用の仮定です。井戸幅を変更する間、この例では同じ電圧–電界換算を使います。

```bash
uv run python -B src/MQWEAMDesign.py --design-input tests/fixtures/ingaasp_oband_input.json \
  --well-widths-nm 5.5 6 6.5 --vbi-V 1 --depletion-nm 400 --out-dir out/eam_example
```

- **電圧と電界**。既定は DC −0.75 V、1.5 Vpp。動的 ER は 0 V と −1.5 V の定常透過率比、静的 ER は −0.75 V と −5 V の比です。一様空乏層の換算では電界を +z 向きとします。測定や接合計算から符号付き電界が分かる場合は、`--vf-csv` に `voltage_V,field_kV_cm` の表を渡します。表の範囲外の電圧は未評価になります。
- **吸収の校正**。既定の吸収は井戸総厚で規格化した任意単位です。励起子束縛エネルギー、共鳴の等価幅、線幅 FWHM はそれぞれ `--binding-meV`、`--exciton-weight-meV`、`--fwhm-meV` で設定します。既定の 7、10、12 meV は試算用です。同じ条件で実測材料吸収などに合わせた係数を使う場合は、`--calibration` に JSON を渡します。必須キーは校正出典 `source`、モデル値を cm⁻¹ に換算する正の乗数 `scale_cm`、符号付き電界の適用下限・上限 `field_min_kv_cm` と `field_max_kv_cm` です。
- **デバイス評価**。校正済み吸収と井戸領域の光閉じ込め係数 `--gamma` を指定すると、消光量と ON 時伝搬損失を dB/mm で出力します。`--length-um` で dB 値を計算し、`--background-loss-cm` で共通の背景伝搬損失 [cm⁻¹] を加算できます。目標値、数値格子、採用状態数などの指定は `--help` を参照してください。
- **出力**。`te_absorption.png` は電界別の TE 吸収曲線と 1300 nm の評価点、`spectrum.csv` は TE/TM スペクトル、`summary.json` は動作点、1300 nm の吸収差、ER・IL、準位と局在の診断を収録します。井戸幅掃引では各候補の出力と `candidates.csv` を生成します。
- **適用範囲**。井戸内確率 50% 以上かつ両端の境界領域にある確率が 5% 未満の状態を使い、各井戸の電子・正孔状態の不足を検出します。−5 V では外側障壁の計算厚を 25% 増し、1300 nm でどちらかの偏光の吸収変化が 10% を超える点も未評価にします。これらは数値上の判定基準です。実デバイスへの適用には電界別スペクトル・接合 I–V による検証が必要です。バルク FK、開放境界へのトンネル脱出、高速回路応答はモデルの対象外です。

## 注意

このプログラムは一次設計用の簡易ツールです。
校正済みの 6x6 / 8x8 k.p シミュレータ、自己無撞着 Poisson-Schrödinger 計算、実測 PL / XRD によるエピ校正を置き換えるものではありません。

出力される遷移波長は「ひずみと量子閉じ込めを含めたバンド端遷移の概算値」です。
最終的な利得ピーク、PL ピーク、TE/TM 利得差は Lumerical MQW、nextnano などで再検証してください。
`FitCalibration.py` が生成する校正 JSON も、単一点ターゲットに対する簡易 fit 結果です。実測値または Lumerical スペクトル全体で検証してから設計判断に使ってください。

## 必要環境

- Python 3.12 以上
- uv

依存パッケージは `pyproject.toml` に記載されています。

## セットアップ

```bash
uv sync
```

## テスト

```bash
uv run python -B -m pytest
uv run ruff check src tests README.md docs
```

## 実行例

### CLI 引数で直接指定する場合

既定では InGaAsP 系の O-band 向け候補を計算します。

```bash
uv run python -B src/BasicMQWDesign.py
```

実行すると、既定では次のファイルが `out/` フォルダ内に生成されます。

- `out/ingaasp_design_result.json`
- `out/ingaasp_lumerical_input.lsf`

AlGaInAs 系を計算する場合:

```bash
uv run python -B src/BasicMQWDesign.py --family algainas
```

出力ファイル名を指定する場合:

```bash
uv run python -B src/BasicMQWDesign.py \
  --family ingaasp \
  --json out/ingaasp_custom_design.json \
  --lsf out/ingaasp_custom_lumerical_input.lsf
```

井戸数、井戸幅、障壁幅を変更する場合:

```bash
uv run python -B src/BasicMQWDesign.py \
  --wells 7 \
  --well-nm 6.5 \
  --barrier-nm 9.0
```

### 設計入力 JSON で指定する場合（推奨）

論文やエピ成長レシピから MQW 構造を転記して JSON にまとめ、`--design-input` で渡せます。
モル分率を直接指定するとひずみは自動算出されます。
詳細は [docs/design_input.md](docs/design_input.md) を参照してください。

InGaAsP O-band の例（`my_oband.json`）:

```json
{
  "family": "ingaasp",
  "wells": 5,
  "well_nm": 7.0,
  "barrier_nm": 10.0,
  "well":    { "y_As": 0.567, "x_Ga": 0.1755 },
  "barrier": { "y_As": 0.30,  "x_Ga": 0.1797 }
}
```

InGaAsP C-band の例（`my_cband.json`）:

```json
{
  "family": "ingaasp",
  "wells": 5,
  "well_nm": 6.0,
  "barrier_nm": 10.0,
  "well":    { "y_As": 0.81, "x_Ga": 0.22 },
  "barrier": { "y_As": 0.50, "x_Ga": 0.25 }
}
```

構造設計:

```bash
uv run python -B src/BasicMQWDesign.py --design-input my_cband.json
```

ゲイン計算:

```bash
uv run python -B src/MQWGainDesign.py --design-input my_cband.json
```

キャリア密度 sweep:

```bash
uv run python -B src/MQWGainSweep.py \
  --design-input my_cband.json \
  --sweep carrier-density \
  --start 1e18 --stop 3e18 --points 5
```

### 計算済み設計 JSON を再利用する場合

`BasicMQWDesign.py` が出力する JSON（計算済み DesignDict）を `--design-json` で読み込めます。
構造計算をスキップして直接ゲイン計算へ進みたい場合に使います。

```bash
uv run python -B src/BasicMQWDesign.py --json out/design.json
uv run python -B src/MQWGainDesign.py --design-json out/design.json
```

ひずみや組成を指定する場合:

```bash
uv run python -B src/BasicMQWDesign.py \
  --family ingaasp \
  --well-strain -0.006 \
  --barrier-strain 0.003 \
  --as-well 0.567 \
  --as-barrier 0.30
```

AlGaInAs で Al 分率を指定する場合:

```bash
uv run python -B src/BasicMQWDesign.py \
  --family algainas \
  --al-well 0.14 \
  --al-barrier 0.30
```


## 臨界膜圧(膜応力)の計算スクリプト

別ファイルとして `src/CriticalFilmStress.py` を用意しています。
InP 基板上の単層について、次を算出します。

- 面内ひずみ `eps=(a_sub-a_layer)/a_layer`
- 二軸弾性近似の膜応力 [GPa]
- Matthews-Blakeslee の簡易臨界膜厚 [nm]

実行例 (InGaAsP):

```bash
uv run python -B src/CriticalFilmStress.py \
  --family ingaasp \
  --strain -0.006 \
  --as-frac 0.567 \
  --thickness-nm 7.0 \
  --json out/critical_film_stress.json
```

実行例 (AlGaInAs):

```bash
uv run python -B src/CriticalFilmStress.py \
  --family algainas \
  --strain -0.007 \
  --al-frac 0.14
```

## 簡易 k.p 材料ゲイン計算

`src/MQWGainDesign.py` では、既存の MQW 一次設計結果を使って簡易 k.p 材料ゲインを計算できます。
初期実装はスクリーニング用途のモデルで、伝導帯はスカラー有効質量、価電子帯は軸近似 4x4 Luttinger-Kohn の 1 つの HH/LH Kramers ブロックを 2x2 有限差分 Hamiltonian として解きます。
絶対ゲイン値は `--gain-scale-cm`、線幅、バンドオフセット、材料パラメータの校正に依存します。

```bash
uv run python -B src/MQWGainDesign.py \
  --family ingaasp \
  --carrier-density-cm3 2e18 \
  --temperature 300 \
  --out-json out/gain_result.json \
  --out-csv out/gain_spectrum.csv \
  --plot out/gain_spectrum.png
```

校正ファイルを使う場合:

```bash
uv run python -B src/MQWGainDesign.py \
  --calibration calibrations/ingaasp_oband_example.json \
  --carrier-density-cm3 2e18 \
  --out-json out/gain_calibrated.json \
  --out-csv out/gain_calibrated.csv \
  --plot out/gain_calibrated.png \
  --band-plot out/band_diagram.png \
  --wavefunction-plot out/wavefunctions.png \
  --dispersion-plot out/subband_dispersion.png
```

`calibrations/ingaasp_oband_example.json` は形式確認用の例であり、実測値へ校正済みのパラメータではありません。
CLI で明示した値は校正ファイルより優先され、最終的に使われた値は出力 JSON の `calibration` に保存されます。

主な追加引数:

| 引数 | 意味 | 既定値 |
| --- | --- | --- |
| `--calibration` | 校正 JSON ファイル | なし |
| `--carrier-density-cm3` | 活性井戸体積でのキャリア密度 [cm^-3] | `2e18` |
| `--temperature` | 温度 [K] | `300` |
| `--eg-offset-well-eV` | 井戸層バンドギャップ補正 [eV] | `0` |
| `--eg-offset-barrier-eV` | 障壁層バンドギャップ補正 [eV] | `0` |
| `--dz-nm` | z 方向差分グリッド [nm] | `0.10` |
| `--kt-max-nm` | 面内波数 sweep 上限 [nm^-1] | `0.75` |
| `--kt-points` | 面内波数点数 | `31` |
| `--broadening-eV` | スペクトル線幅 FWHM [eV] | `0.030` |
| `--line-shape` | `lorentzian` または `gaussian` | `lorentzian` |
| `--gain-scale-cm` | 絶対ゲイン校正用スケール | `2400` |
| `--band-plot` | バンド端プロファイル PNG 出力先 | なし |
| `--wavefunction-plot` | `k_t=0` 波動関数 PNG 出力先 | なし |
| `--dispersion-plot` | サブバンド分散 PNG 出力先 | なし |

出力 CSV には `energy_eV`, `wavelength_nm`, `gain_TE_cm-1`, `gain_TM_cm-1` が保存されます。
追加プロットは、バンド端、波動関数の閉じ込め、サブバンド分散の妥当性確認に使います。
指定キャリア密度が面内波数範囲とサブバンド数で表現できる上限に達すると、ゲイン計算はエラーになります。
その場合は `--kt-max-nm` や該当する `--electron-states` / `--hole-states` を増やすか、キャリア密度を下げてください。

### ゲインピークの sweep グラフ

`src/MQWGainSweep.py` では、キャリア密度、井戸幅、ひずみ、`qc`、線幅を振ったときの TE/TM ピーク波長とピークゲインをまとめて出力できます。
既存のピーク推移グラフに加えて、各 sweep 点のゲインスペクトルを「横軸 波長、縦軸 ゲイン」で重ね描きした PNG も出力します。

キャリア密度依存性:

```bash
uv run python -B src/MQWGainSweep.py \
  --sweep carrier-density \
  --start 1e18 \
  --stop 3e18 \
  --points 7 \
  --out-json out/gain_sweep_density.json \
  --out-csv out/gain_sweep_density.csv \
  --plot out/gain_sweep_density_peak.png \
  --spectra-csv out/gain_sweep_density_spectra.csv \
  --spectra-plot out/gain_sweep_density_spectra.png
```

井戸幅依存性:

```bash
uv run python -B src/MQWGainSweep.py \
  --sweep well-nm \
  --values 6.0,6.5,7.0,7.5,8.0 \
  --out-json out/gain_sweep_well.json \
  --out-csv out/gain_sweep_well.csv \
  --plot out/gain_sweep_well_peak.png \
  --spectra-csv out/gain_sweep_well_spectra.csv \
  --spectra-plot out/gain_sweep_well_spectra.png
```

校正ファイルを使った `qc` sweep:

```bash
uv run python -B src/MQWGainSweep.py \
  --calibration calibrations/ingaasp_oband_example.json \
  --sweep qc \
  --values 0.35,0.40,0.45 \
  --reference-csv data/reference_gain.csv \
  --comparison-polarization both \
  --comparison-csv out/gain_sweep_qc_comparison.csv \
  --out-json out/gain_sweep_qc.json \
  --out-csv out/gain_sweep_qc.csv \
  --plot out/gain_sweep_qc_peak.png \
  --spectra-csv out/gain_sweep_qc_spectra.csv \
  --spectra-plot out/gain_sweep_qc_spectra.png
```

井戸歪み依存性:

```bash
uv run python -B src/MQWGainSweep.py \
  --sweep well-strain \
  --values=-0.004,-0.006,-0.008 \
  --out-json out/gain_sweep_strain.json \
  --out-csv out/gain_sweep_strain.csv \
  --plot out/gain_sweep_strain_peak.png \
  --spectra-csv out/gain_sweep_strain_spectra.csv \
  --spectra-plot out/gain_sweep_strain_spectra.png
```

対応している sweep 対象:

```text
carrier-density
well-nm
well-strain
barrier-strain
qc
broadening-eV
```

`--plot` の PNG は上下 2 段のグラフで、上段にピーク波長、下段にピーク材料ゲインを TE/TM 別に表示します。
`--spectra-plot` の PNG は上下 2 段で、TE/TM それぞれのゲインスペクトルを sweep 値ごとに重ね描きします。
`--reference-csv` を指定すると、各 sweep 点のスペクトルを基準 CSV と比較し、`--comparison-csv` に RMSE と peak / FWHM 差分を保存します。
歪みのように負の値を `--values` で渡す場合は、`--values=-0.004,-0.006,-0.008` のように `=` 付きで指定してください。
`--sweep qc` と `--sweep broadening-eV` では、sweep 値が校正ファイルや CLI の固定値より優先されます。
出力 JSON には `calibration`、`sweep`、基準比較を行った場合は `reference_comparison` metadata が保存されます。

### 簡易校正フィット

`src/FitCalibration.py` では、目標 TE ピーク波長、TE ピークゲイン、任意の FWHM に合わせて、最小限の校正 JSON を生成できます。
初期実装では `Eg_offset_well_eV`、`broadening_eV`、`gain_scale_cm` を順に調整します。

```bash
uv run python -B src/FitCalibration.py \
  --calibration-in calibrations/ingaasp_oband_example.json \
  --target-peak-wavelength-nm 1310 \
  --target-te-peak-gain-cm 1200 \
  --target-fwhm-meV 35 \
  --out calibrations/fitted/ingaasp_fit.json
```

生成された校正 JSON は `MQWGainDesign.py --calibration` や `MQWGainSweep.py --calibration` に渡せます。
これは単一点ターゲットへの簡易フィットなので、Lumerical や実測スペクトルで妥当性を確認してから使用してください。
基準スペクトル CSV から target を抽出する場合は、次のように指定できます。

```bash
uv run python -B src/FitCalibration.py \
  --calibration-in calibrations/ingaasp_oband_example.json \
  --reference-csv data/reference_gain.csv \
  --reference-polarization TE \
  --out calibrations/fitted/ingaasp_fit_from_reference.json
```

### 外部スペクトルとの比較

`src/CompareSpectrum.py` では、`MQWGainDesign.py` の CSV と Lumerical / 実測などの基準 CSV を重ね、peak、FWHM、ゲイン RMSE を比較できます。
基準 CSV は `energy_eV`、`wavelength_nm`、`gain_TE_cm-1`、`gain_TM_cm-1` の列を持つ形式にそろえてください。

```bash
uv run python -B src/CompareSpectrum.py \
  --predicted out/gain_spectrum.csv \
  --reference data/reference_gain.csv \
  --polarization both \
  --out-json out/spectrum_comparison.json \
  --out-plot out/spectrum_comparison.png
```

波長範囲を限定する場合は `--wavelength-min-nm` と `--wavelength-max-nm` を指定します。
RMSE は予測波長範囲内にある基準データ点で計算します。該当する点がない場合、外部比較と参照付き sweep はエラーになります。
出力 JSON には TE/TM ごとの predicted / reference 指標、delta、`rmse_gain_cm` が保存されます。

## 主な引数

| 引数 | 意味 | 既定値 |
| --- | --- | --- |
| `--family` | 材料系。`algainas` または `ingaasp` | `ingaasp` |
| `--wells` | 井戸数 | `5` |
| `--well-nm` | 井戸幅 [nm] | `7.0` |
| `--barrier-nm` | 障壁幅 [nm] | `10.0` |
| `--qc` | 伝導帯オフセット比 | 材料系ごとの既定値 |
| `--well-strain` | 井戸層の目標面内ひずみ | 材料系ごとの既定値 |
| `--barrier-strain` | 障壁層の目標面内ひずみ | 材料系ごとの既定値 |
| `--al-well` | AlGaInAs 井戸層の Al 分率 | `0.14` |
| `--al-barrier` | AlGaInAs 障壁層の Al 分率 | `0.30` |
| `--as-well` | InGaAsP 井戸層の As 分率 | `0.567` |
| `--as-barrier` | InGaAsP 障壁層の As 分率 | `0.30` |
| `--eg-offset-well-eV` | 井戸層バンドギャップ補正 [eV] | `0.0` |
| `--eg-offset-barrier-eV` | 障壁層バンドギャップ補正 [eV] | `0.0` |
| `--json` | JSON 出力先 | `out/ingaasp_design_result.json` |
| `--lsf` | Lumerical script 出力先 | `out/ingaasp_lumerical_input.lsf` |

ひずみの符号は次の定義です。

```text
strain = (a_substrate - a_layer) / a_layer
```

このため、負の値は圧縮ひずみ、正の値は引張ひずみです。

## 出力される主な情報

標準出力には、設計候補の要約が表示されます。

```text
family             : 材料系
wells              : 井戸数
well/barrier       : 井戸幅 / 障壁幅
well material      : 井戸層組成
barrier material   : 障壁層組成
well strain        : 井戸層ひずみ
barrier strain     : 障壁層ひずみ
avg stack strain   : MQW 全体の平均ひずみ
DeltaEc/DeltaEv_hh : 伝導帯 / HH 価電子帯側の井戸深さ
e1/hh1/lh1         : 閉じ込め準位
e1-hh1 wavelength  : e1-hh1 遷移波長
e1-lh1 wavelength  : e1-lh1 遷移波長
```

JSON には、材料パラメータ、ひずみ、遷移エネルギー、遷移波長、ひずみバランス、簡易臨界膜厚などが保存されます。

LSF には、Lumerical MQW 計算に渡すための材料構造、層厚、ひずみ、初期キャリア密度掃引などが出力されます。

出力先フォルダが存在しない場合は自動作成されます。

## 既定設計の目安

現時点の既定値では、おおよそ次のような e1-hh1 遷移波長になります。

| 材料系 | 井戸 / 障壁 | e1-hh1 遷移波長の目安 |
| --- | --- | --- |
| `algainas` | 7.0 nm / 10.0 nm | 約 1310 nm |
| `ingaasp` | 7.0 nm / 10.0 nm | 約 1310 nm |

数値は材料パラメータ、バンドオフセット比、井戸幅、ひずみ設定に強く依存します。

## 詳細説明

計算している物理量、近似、式、限界については次を参照してください。

- [docs/explanation.md](docs/explanation.md)
