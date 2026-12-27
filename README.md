# III-V MQW Design

InP 基板上の InGaAsP / AlGaInAs 多重量子井戸（MQW）を設計する Python ツールです。SOA・LD の材料ゲインと、電界吸収型光変調器（EAM）の吸収を、共通の組成・ひずみモデルから計算します。構造計算の既定値は InGaAsP O 帯です。1300 nm EAM の文献比較には AlGaInAs 12 井戸の設計入力を使います。

| 調べたいこと | 参照先 |
|---|---|
| 1300 nm EAM の設計条件、実測比較と誤差 | [Bowers 構造の設計と評価](EAM_design.md) |
| インストールと計算の再現 | [セットアップ](#セットアップ) · [EAM の動作点を再現](#bowers-構造の動作点を再現する) · [構造設計の実行例](#実行例) · [ゲイン計算](#簡易-kp-材料ゲイン計算) |
| 組成・膜厚・SCH・光閉じ込め係数・素子長の指定 | [設計入力 JSON](docs/design_input.md) |
| 材料定数、準位、吸収、消光比の計算式 | [材料とゲイン](docs/explanation.md) · [EAM の物理モデル](docs/eam_physics.md) |
| 測定データを使った校正 | [EAM の吸収校正](docs/calibration_guideline.md#eam-の吸収校正) · [材料ゲインの校正](docs/calibration_guideline.md#1-校正対象) |

## できること

- InP 基板上で指定ひずみまたは指定モル分率になる InGaAsP / AlGaInAs 組成の算出
- (001) 擬似格子整合層の面内ひずみ・面直ひずみの計算
- 変形ポテンシャルによる HH / LH ひずみ込みバンドギャップの概算
- 一次元有効質量有限井戸による e1 / hh1 / lh1 閉じ込め準位の計算
- e1-hh1 / e1-lh1 遷移波長の概算
- MQW 全体の平均ひずみ、ひずみ厚み積、簡易臨界膜厚の見積もり
- Lumerical MQW 計算へ渡すための `.lsf` 入力断片の生成
- 簡易 k.p による TE/TM 材料ゲインスペクトルの計算
- 端子電圧または MQW 電界からの TE/TM 吸収計算と、絶対校正後の消光比・挿入損失の評価
- 開放境界での準束縛状態、複素波動関数、トンネル脱出寿命の計算
- e1–HH1 励起子の束縛エネルギー、振動子強度、トンネル解離の電界依存性の計算
- 複数波長の透過率を使った TE 吸収端・残余線幅・絶対強度の校正と、1300 nm の予測精度の検証
- 校正 JSON を使ったゲイン計算、sweep、簡易 fit
- 設計入力 JSON（`--design-input`）による MQW 構造のファイル管理
- 計算済み設計 JSON（`--design-json`）の読み込み・再利用
- バンド端、波動関数、サブバンド分散、ゲインスペクトルの PNG 可視化

## 主なスクリプト

| スクリプト | 役割 |
| --- | --- |
| `src/BasicMQWDesign.py` | MQW 構造、組成、ひずみ、有限井戸準位、遷移波長、Lumerical `.lsf` の一次設計 |
| `src/CriticalFilmStress.py` | 単層の二軸膜応力と簡易臨界膜厚の見積もり |
| `src/MQWEAMDesign.py` | EAM の電圧・電界・井戸幅掃引、吸収スペクトル、デバイス指標の出力 |
| `src/CalibrateEAMSpectrum.py` | 複数波長の TE 透過率から光学遷移の位置、線幅、吸収倍率、共通損失を推定し、1300 nm を除いた検証も実行 |
| `src/CalibrateEAM.py` | 1300 nm の TE 透過率から吸収倍率を校正し、電圧別の ER・IL を比較 |
| `src/eam_junction.py` | InP 空乏近似による電圧換算と各層の電界 |
| `src/eam_open.py` | 開放境界での複素共鳴と連続状態を含む吸収計算 |
| `src/eam_exciton.py` | 電界ごとの 1s 変分解、振動子強度の比例量、解離率、TE 共鳴線 |
| `src/eam.py` | 有限領域での閉じ込め状態の吸収計算と、両ソルバーの状態追跡 |
| `src/MQWGainDesign.py` | 簡易 k.p サブバンドと TE/TM 材料ゲインスペクトルの単発計算 |
| `src/MQWGainSweep.py` | キャリア密度、井戸幅、ひずみ、`qc`、線幅などの sweep |
| `src/FitCalibration.py` | 目標ピーク波長、ピークゲイン、FWHM から校正 JSON を生成 |
| `src/CompareSpectrum.py` | 計算スペクトルと外部基準スペクトルの peak / FWHM / RMSE 比較 |
| `src/calibration.py` | 材料ゲイン用の校正 JSON の読み込み、検証、CLI override 解決 |
| `src/metrics.py` | peak、FWHM、補間 gain、RMSE などのスペクトル指標 |
| `src/spectrum_io.py` | ゲインスペクトル CSV の読み書きと波長範囲フィルタ |
| `src/spectrum_compare.py` | 予測スペクトルと参照スペクトルの比較ロジック |
| `src/kp_solver.py` | 層構造の格子化、伝導帯の有効質量計算、価電子帯の 2×2 HH/LH ブロック |
| `src/gain.py` | TE/TM 材料ゲインスペクトル計算 |
| `src/json_utils.py` | NumPy 配列等の JSON シリアライズヘルパー |
| `src/visualization.py` | ゲイン、バンド図、波動関数、サブバンド分散、sweep summary の描画 |

## 1300 nm EAM の TE 吸収と消光比

[Tang・Peters・Bowers のハイブリッド Si EAM](https://escholarship.org/content/qt1h8743cw/qt1h8743cw.pdf#page=3) を [AlGaInAs 12 井戸の入力](designs/algainas_eam_1300_input.json) で評価します。井戸 9 nm × 12 と障壁 6 nm × 13 の合計は 186 nm。n 側 SCH 75 nm と p 側 SCH 150 nm を含む i 層は 411 nm です。全井戸の光閉じ込め係数 24% と活性部長 100 µm は [原論文の導波路条件](https://escholarship.org/content/qt1h8743cw/qt1h8743cw.pdf#page=5) を入力値にしています。

### Bowers 構造の動作点を再現する

[セットアップ](#セットアップ)後、リポジトリのルートから実行します。**1300 nm の ER・IL を確認する場合はこの例から始めてください。** [設計 JSON](designs/algainas_eam_1300_input.json) でエピ構造と導波路を、[5 波長校正 JSON](calibrations/algainas_eam_1300_bowers_spectral_te.json) で吸収端、線幅、吸収倍率を指定します。設計 IL に文献の共通損失は自動加算されません。電界は InP 接合の空乏近似で求めます。

```bash
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --solver open --exciton-model variational \
  --inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 \
  --voltages-V 0 -0.75 -2.9 -4 -5 -5.1 \
  --dz-nm 0.025 --kt-max-nm 0.5 --kt-points 101 \
  --wavelength-min-nm 1285 --wavelength-max-nm 1315 --wavelength-points 7 \
  --calibration calibrations/algainas_eam_1300_bowers_spectral_te.json \
  --out-dir out/eam_bowers_epi
```

DC −4 V、2.2 Vpp の ON は −2.9 V、OFF は −5.1 V です。さらに 0 V、DC 自体、固定電圧対の −0.75 V と −5 V を含めたので、次の値を 1 回の実行で照合できます。全点の `points[].status` は `evaluated` になります。

| `summary.json` の項目 | 計算結果 | 意味 |
|---|---:|---|
| `device.TE.dB.on_il` | **3.34 dB** | 設計した素子の ON 時 IL。既定の固定損失は 0 dB |
| `device.TE.propagation_on_il_dB` | 3.34 dB | ON 時の活性部伝搬損失。入出力と共通損失を含まない |
| `device.TE.fixed_loss_dB` | 0 dB | 入力側・出力側の結合損失とその他の共通損失の合計 |
| `device.TE.dB.dynamic_er` | **15.35 dB** | 駆動両端の定常損失の差。高速アイ波形の ER は計算しない |
| `device.TE.dB.static_er` | 18.05 dB | 固定電圧対 −0.75 → −5 V での損失差 |

`field_1300nm.csv` の `propagation_TE_loss_dB` は伝搬損失、`device_TE_loss_dB` は固定損失を含む設計 IL です。`field_1300nm.png` 下段は設計 IL を表示し、固定損失がある場合には伝搬損失も破線で示します。

#### Si と III-V の結合損失を指定する

EPI の比較では **入出力の結合損失とその他の共通損失をそれぞれ 0 dB** とします。設計 JSON の [`device` ブロック](docs/design_input.md#eam-の-device-ブロック)で指定し、個別に CLI で上書きできます。

| 設計 JSON | コマンドライン | 加算箇所 |
|---|---|---|
| `input_coupling_loss_db` | `--input-coupling-loss-db` | 入力側の Si → III-V、1 回 |
| `output_coupling_loss_db` | `--output-coupling-loss-db` | 出力側の III-V → Si、1 回 |
| `common_loss_db` | `--common-loss-db` | 入出力を除く、電圧・長さに依存しないその他の損失 |

次の例は、入力 0.5 dB、出力 0.7 dB を仮定します。設計 IL は **3.34 + 0.5 + 0.7 = 4.54 dB**、ER は 15.35 dB のままです。

```bash
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --solver open --exciton-model variational \
  --inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 \
  --voltages-V 0 -0.75 -2.9 -4 -5 -5.1 \
  --dz-nm 0.025 --kt-max-nm 0.5 --kt-points 101 \
  --wavelength-min-nm 1285 --wavelength-max-nm 1315 --wavelength-points 7 \
  --calibration calibrations/algainas_eam_1300_bowers_spectral_te.json \
  --input-coupling-loss-db 0.5 --output-coupling-loss-db 0.7 \
  --report-reference-il --out-dir out/eam_bowers_coupling_example
```

`--report-reference-il` は [図4](https://escholarship.org/content/qt1h8743cw/qt1h8743cw.pdf#page=6) との比較専用です。指定した場合だけ `device.TE.reference_on_il_dB` と `reference_TE_IL_dB` に、伝搬損失 ＋ 校正ファイルの共通損失 4.976 dB を出力します。この例での参照 ON 時 IL は 8.32 dB です。設計用の 1.2 dB は参照値に加算しません。4.976 dB はテーパー単体の測定値ではないため、設計用の結合損失に転記しないでください。[計算式](docs/eam_physics.md#縦軸とデバイス指標) · [実測との比較](EAM_design.md#5-波長での吸収端と線幅の同時校正)

| 次に調べたいこと | 手順 |
|---|---|
| 同じ構造で DC や振幅を変える | [電圧と電界の指定](#電圧と電界の入力方法)。`--voltages-V` に新しい ON と OFF を含める |
| 図4 の全波長を使った校正と、1300 nm を除いた検証 | [77 電圧の計算と再校正](#5-波長から吸収端と線幅を校正する) |
| 波動関数、トンネル寿命、励起子の寄与 | [未校正の 38 点掃引](#38-点の電圧掃引と励起子の評価) |
| 線幅を 12 meV に固定した単独校正との比較 | [1300 nm 単独校正](#1300-nm-の透過率から吸収を校正する) |
| 応力補償案の比較やエピ構造の変更 | [5 井戸の比較例](#5-井戸の比較例) · [入力値と上書き方法](docs/design_input.md#1300-nm-eam-の入力例) |

### 5 波長から吸収端と線幅を校正する

標準の校正では 1285、1290、1300、1310、1315 nm の 5 波長を使います。[1300 nm の電圧別比較 CSV](docs/data/eam_bowers_voltage_1300nm.csv) と [駆動条件別比較 CSV](docs/data/eam_bowers_drive_1300nm.csv) は、単独校正・5 波長校正・1300 nm を除く 4 波長予測をまとめた保存結果です。校正用の読み取り値、点の選び方、計算の検証は [校正手順](docs/calibration_guideline.md#5-波長による吸収端と線幅の同時校正) にまとめました。

#### 保存した校正値で全電圧を再計算する

0〜−5.8 V の 77 点で評価します。7 点の出力波長には、原図の 5 波長に加えて 1295 nm と 1305 nm が含まれます。

```bash
ref=calibrations/tang_2012_fig4_1300nm.csv
out=out/algainas_eam_1300_bowers_multispectral
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --solver open --exciton-model variational \
  --inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 \
  --voltages-V $(awk -F, 'NR>1 {print $1}' "$ref") \
  --dz-nm 0.025 --kt-max-nm 0.5 --kt-points 101 \
  --wavelength-min-nm 1285 --wavelength-max-nm 1315 --wavelength-points 7 \
  --calibration calibrations/algainas_eam_1300_bowers_spectral_te.json \
  --report-reference-il --out-dir "$out/calibrated"
```

#### 図4 の読み取り値から係数を再推定する

校正用には 1100〜1550 nm の高密度な未校正スペクトルを使います。上の 7 波長の校正済み結果は入力に使えません。次の 8 meV は畳み込み前のガウス幅です。校正後の幅は 29.78 meV です。

```bash
ref=calibrations/tang_2012_fig4_1300nm.csv
out=out/algainas_eam_1300_bowers_multispectral
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --solver open --exciton-model variational --fwhm-meV 8 \
  --inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 \
  --voltages-V $(awk -F, 'NR>1 {print $1}' "$ref") \
  --dz-nm 0.025 --kt-max-nm 0.5 --kt-points 101 \
  --wavelength-min-nm 1100 --wavelength-max-nm 1550 --wavelength-points 901 \
  --out-dir "$out/raw"

uv run python -B src/CalibrateEAMSpectrum.py \
  --raw-dir "$out/raw" --transmission-csv "$ref" \
  --other-wavelengths-csv calibrations/tang_2012_fig4_other_wavelengths.csv \
  --source "Tang, Peters and Bowers (2012), Opt. Express 20, 11529, Fig. 4, TE, doi:10.1364/OE.20.011529" \
  --vpp 2.0 2.2 --out-dir "$out"
```

`$out` 直下が 5 波長の結果、`$out/without_1300` が 1300 nm をすべて除いた 4 波長からの予測です。各ディレクトリに校正ファイル `calibration.json`、全波長の `spectral_comparison.csv`、1300 nm の `comparison_1300nm.csv` と PNG、駆動条件別の `drive_1300nm.csv` ができます。`used_in_fit` は実際の校正点です。`both_held_out` は駆動両端の 1300 nm の値をともに校正から除いた行を示します。

再推定後の直接計算では、上の `--calibration` に `"$out/calibration.json"` または `"$out/without_1300/calibration.json"` を指定し、出力先を分けます。`raw/` は校正前のスペクトル、`calibrated/` は保存した係数による直接計算です。比較用の画像と集計 CSV は [設計資料](EAM_design.md) に保存してあり、CLI 実行時には上書きされません。

### 逆バイアスとトンネル脱出

ここからは光学補正と吸収倍率を省き、既定のガウス幅 12 meV で物理モデルの影響を調べます。5 波長校正では線幅と遷移位置も変わるため、以下の相対吸収に倍率だけを掛けても校正後の結果にはなりません。

[大信号測定の条件](https://escholarship.org/content/qt1h8743cw/qt1h8743cw.pdf#page=7) から、DC −4 V、2.2 Vpp が接合に対称に加わると仮定します。`--exciton-model variational` を選ぶと、各井戸の e1–HH1 直接励起子を電界ごとに計算します。リポジトリのルートで次のコマンドを実行すると、駆動両端と DC の 3 点を確認できます。

```bash
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --solver open --exciton-model variational \
  --inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 \
  --voltages-V -2.9 -4 -5.1 --dz-nm 0.025 --kt-points 101 \
  --out-dir out/eam_bowers_3points
```

| 接合電圧 | MQW 平均電界 [kV/cm] | 1300 nm の TE 吸収 [a.u.] |
|---|---:|---:|
| −2.9 V（ON） | 102.01 | 0.00013172 |
| −4.0 V（DC） | 127.87 | 0.00075729 |
| −5.1 V（OFF） | 153.56 | 0.00710724 |

縦軸は井戸総厚 108 nm で規格化した相対吸収です。OFF から ON を引いた吸収差は **0.006976 a.u.** です。吸収の校正を省略した場合、ER・IL の dB 値は `summary.json` で `null` になります。[結果の読み方と励起子項の影響](EAM_design.md#2-1300-nm-での電圧応答)

#### 38 点の電圧掃引と励起子の評価

```bash
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --solver open --exciton-model variational \
  --inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 \
  --voltages-V 0 -0.25 -0.5 -0.75 -1 -1.25 -1.5 -1.75 -2 -2.25 -2.5 -2.75 -2.9 \
    -3 -3.25 -3.5 -3.75 -4 -4.25 -4.5 -4.75 -4.9 -4.95 -5 -5.05 -5.1 -5.15 \
    -5.2 -5.25 -5.3 -5.35 -5.4 -5.45 -5.5 -5.55 -5.6 -5.75 -6 \
  --dz-nm 0.025 --kt-max-nm 0.5 --kt-points 101 \
  --wavelength-min-nm 1200 --wavelength-max-nm 1360 --wavelength-points 641 \
  --out-dir out/algainas_eam_1300_bowers_exciton
```

振動子強度比は、掃引内で電界の絶対値が最も小さい点を基準とします。上の 3 点では −2.9 V、38 点では 0 V が基準です。[束縛エネルギー、振動子強度、解離幅の計算式](docs/eam_physics.md#電界依存の直接励起子)

- `--exciton-model` の既定値は `fixed` です。上のコマンドで `variational` を `fixed` に変更し、出力先を `out/algainas_eam_1300_bowers_open` にすると束縛エネルギー 7 meV、等価幅 10 meV の計算を再現できます。複素波動関数の保存には `--save-wavefunctions` を追加します。
- 連続吸収だけのスペクトルが必要な場合は `--exciton-model fixed --exciton-weight-meV 0` で別ディレクトリに出力します。`variational` では 1300 nm の励起子と連続吸収の内訳を 1 回で得られます。残余ガウス幅は両モデルとも `--fwhm-meV 12` が既定です。

| 出力 | まず確認する量 |
|---|---|
| `summary.json` | 各点の `status`、実効設定、`voltage_pairs_V`、`delta_absorption_at_1300`、校正後の ER・IL |
| `fields_by_layer.csv` | 空乏近似での電圧降下、MQW 平均・井戸・障壁・SCH の電界 |
| `field_1300nm.csv` と同名の PNG | 固定波長の TE 吸収。下段は未校正時に $\Gamma_{\rm wells} L A_{\rm TE}$、校正時に固定損失を含む設計 IL [dB] |
| `spectrum.csv`、`te_absorption.png` | TE/TM の波長依存性と TE の図 |
| `excitons.csv`、`exciton_summary.csv` | `variational` の井戸別と電界別の結果。束縛エネルギー、共鳴波長、振動子強度、解離幅・寿命、1300 nm の TE 吸収の内訳 |
| `poles.csv`、`wavefunctions.npz` | e1・HH1 の共鳴位置、脱出幅、寿命。NPZ は `--save-wavefunctions` 指定時の複素包絡関数（38 点で約 100 MB） |

### 1300 nm の透過率から吸収を校正する

以下は線幅を 12 meV に固定した 1300 nm 単独校正を再現する手順です。

[1300 nm の曲線](calibrations/tang_2012_fig4_1300nm.csv) だけを使うと DC −4 V、2.2 Vpp で ER 22.00 dB、ON 時 IL 5.35 dB となります。[単独校正の比較結果](EAM_design.md#1300-nm-の実測透過率による校正) · [校正式と限界](docs/calibration_guideline.md#bowers-構造の透過率による校正)

[単独校正の係数](calibrations/algainas_eam_1300_bowers_te.json) を使うには、[6 点の動作例](#bowers-構造の動作点を再現する) の `--calibration` を `calibrations/algainas_eam_1300_bowers_te.json` に差し替え、参照 IL を比較するときは `--report-reference-il` を付けて出力先を変更します。

次の例では [読み取りデータ](calibrations/tang_2012_fig4_1300nm.csv) の電圧を使って未校正の 77 点を計算し、校正係数と比較表を再生成します。最初のコマンドでは `--calibration` を指定しません。

```bash
ref=calibrations/tang_2012_fig4_1300nm.csv
out=out/algainas_eam_1300_bowers_calibrated
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --solver open --exciton-model variational \
  --inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 \
  --voltages-V $(awk -F, 'NR>1 {print $1}' "$ref") \
  --dz-nm 0.025 --kt-max-nm 0.5 --kt-points 101 \
  --wavelength-min-nm 1299 --wavelength-max-nm 1301 --wavelength-points 3 \
  --out-dir "$out/raw"

uv run python -B src/CalibrateEAM.py \
  --summary "$out/raw/summary.json" --transmission-csv "$ref" \
  --source "Tang, Peters and Bowers (2012), Opt. Express 20, 11529, Fig. 4, TE 1300 nm, doi:10.1364/OE.20.011529" \
  --vpp 2.0 2.2 --out-dir "$out"
```

| 生成ファイル | 内容 |
|---|---|
| `calibration.json` | 吸収倍率、適用電界範囲、参照損失、校正条件、未使用点での IL 誤差 |
| `comparison_1300nm.csv` と同名の PNG | 印加電圧ごとの吸収係数、IL、0 V 基準の ER、実測との比較 |
| `drive_1300nm.csv` | 2.0 / 2.2 Vpp の各 DC バイアスにおける ON 時 IL・準静的 ER と実測曲線からの値 |

### 電圧と電界の入力方法

次の 4 通りから一つを選びます。`--solver` を省略すると `--inp-doping-cm3` の場合は `open`、それ以外は `confined` を使います。`open` は MQW の平均電界を層の誘電率に応じて分配し、`confined` は一様電界を与えます。

| 入力 | 用途 |
|---|---|
| `--inp-doping-cm3 ND NA` | n、p 側の SCH に隣接する InP の濃度 [cm⁻³] から電圧を換算。Bowers 構造の基準条件 |
| `--vf-csv FILE` | `voltage_V,field_kV_cm` の表を線形補間。表の範囲外は未評価 |
| `--vbi-V VBI --depletion-nm D` | 内蔵電位と有効厚を固定した簡易換算 |
| `--fields-kv-cm 0 30 60` | 電界 [kV/cm] を直接指定。電圧列は空欄。0 kV/cm では電界による傾きがゼロ。Bowers 構造の 0 V では平均 33.03 kV/cm |

電圧入力時に `--voltages-V` を省くと、駆動両端（DC ± Vpp/2）と固定の比較点（−0.75 V、−5 V）を計算します。DC 自体も評価するときは一覧に含めます。駆動の CLI 既定値は DC −0.75 V、1.5 Vpp です。`--voltages-V` を指定した場合、一覧にない電圧は自動では追加されません。

### 一様電界でのバンドギャップ補正の比較

```bash
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --solver confined --fields-kv-cm 0 10 20 30 40 50 --dz-nm 0.125 --kt-max-nm 0.5 --kt-points 51 \
  --wavelength-min-nm 1160 --wavelength-max-nm 1340 --wavelength-points 721 \
  --out-dir out/algainas_eam_1300_bowers_c0
```

補正なしの計算では `--eg-bowing-c0-eV 0` を追加し、出力先を変更します。[補正前後の波長と評価条件](EAM_design.md#四元混晶の補正)を参照してください。開放境界の結果と比較するときは、電界分布や面内分散の近似も変わることに注意してください。

### 5 井戸の比較例

[AlGaInAs の応力補償案](designs/algainas_eam_1300_5qw_input.json) では、両側の SCH を CLI から追加します。閉じ込め係数 5% と長さ 100 µm はこの入力の設定です。

```bash
uv run python -B src/MQWEAMDesign.py \
  --design-input designs/algainas_eam_1300_5qw_input.json \
  --sch-nm 100 --sch-al 0.35 --solver confined --fields-kv-cm 0 30 60 \
  --out-dir out/eam_algainas_5qw
```

[InGaAsP の例](tests/fixtures/ingaasp_oband_input.json) では、内蔵電位 1 V と有効厚 400 nm を仮定し、同じ電圧換算で井戸幅を掃引します。`candidates.csv` に候補ごとの比較を保存します。

```bash
uv run python -B src/MQWEAMDesign.py --design-input tests/fixtures/ingaasp_oband_input.json \
  --well-widths-nm 5.5 6 6.5 --vbi-V 1 --depletion-nm 400 --out-dir out/eam_example
```

[光閉じ込めと長さの上書き](docs/design_input.md#eam-の-device-ブロック) · [吸収の絶対校正と適用範囲](docs/calibration_guideline.md#eam-の吸収校正) · [数値収束と検証範囲](docs/eam_physics.md#数値収束と検証範囲)

## 注意

このプログラムは一次設計用の簡易ツールです。
校正済みの 6x6 / 8x8 k.p シミュレータ、自己無撞着 Poisson-Schrödinger 計算、実測 PL / XRD によるエピ校正を置き換えるものではありません。

`BasicMQWDesign.py` が出力する遷移波長は、ひずみと量子閉じ込めを含めた単一井戸のバンド端遷移の概算値です。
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
uv run ruff check .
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
ゲイン計算や EAM 計算で同じ材料定数と層厚を再利用する場合に使います。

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


## 臨界膜厚と膜応力の計算スクリプト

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

ゲイン計算に使う主な引数を以下に示します。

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

以下は `BasicMQWDesign.py` の構造設計用引数です。EAM の電圧・電界条件は [入力方法](#電圧と電界の入力方法) を参照してください。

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
| `--eg-bowing-c0-eV` | AlGaInAs 四元混晶の補正係数 [eV]。設計入力に値があればその値を使用 | `0.0` |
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

`BasicMQWDesign.py` で材料系だけを指定した場合の単一井戸の目安です。Bowers 構造には専用の設計入力を使います。

| 材料系 | 井戸 / 障壁 | e1-hh1 遷移波長の目安 |
| --- | --- | --- |
| `algainas` | 7.0 nm / 10.0 nm | 約 1310 nm |
| `ingaasp` | 7.0 nm / 10.0 nm | 約 1310 nm |

数値は材料パラメータ、バンドオフセット比、井戸幅、ひずみ設定に強く依存します。

## 詳細説明

[材料・ひずみ・ゲインの物理モデル](docs/explanation.md) · [EAM の物理モデル](docs/eam_physics.md) · [校正ガイドライン](docs/calibration_guideline.md)
