# MQW 設計入力ファイル（design-input JSON）

`--design-input` は、組成、膜厚、井戸数などの入力値を指定します。モル分率を直接指定すれば、コードが InP 上の面内ひずみを算出します。複数のスクリプトで同じ構造を共有し、電圧や計算格子は実行ごとに CLI で選べます。

## 1300 nm EAM の入力例

[AlGaInAs 12 井戸の設計入力](../designs/algainas_eam_1300_input.json) の内容を示します。InGaAsAl、InGaAlAs、InAlGaAs、AlGaInAs はここでは同じ四元混晶を指し、コード上の識別子は `algainas` です。

```json
{
  "family": "algainas",
  "eg_bowing_c0_eV": -1.17065313,
  "wells": 12,
  "well_nm": 9.0,
  "barrier_nm": 6.0,
  "well": {"x_Al": 0.187, "y_Ga": 0.2409},
  "barrier": {"x_Al": 0.290, "y_Ga": 0.2412},
  "sch": {"n_nm": 75.0, "p_nm": 150.0, "x_Al": 0.283, "y_Ga": 0.1831},
  "device": {
    "gamma_wells": 0.24,
    "length_um": 100,
    "common_loss_db": 0.0,
    "input_coupling_loss_db": 0.0,
    "output_coupling_loss_db": 0.0
  }
}
```

| 変更したい量 | 指定する場所 | Bowers 構造の値 |
|---|---|---|
| 井戸数、井戸・障壁の厚さと組成 | `wells`、`well_nm`、`barrier_nm`、`well`、`barrier` | 12 井戸、9 nm / 6 nm。障壁数は自動で 13 |
| SCH の膜厚と組成 | `sch`。n 側と p 側の組成は共通 | n 側 75 nm、p 側 150 nm |
| ギャップ補正とバンドオフセット比 | `eg_bowing_c0_eV` と `qc` | −1.17065313 eV、`qc` は AlGaInAs の既定値 0.65 |
| 光閉じ込め係数と素子長 | `device`。EAM の `--gamma` と `--length-um` で個別に上書きできる | 全井戸で 0.24、100 µm |
| 結合損失・共通損失 | [`device` の固定損失](#eam-の-device-ブロック) | Si → III-V、III-V → Si、その他の共通損失は各 0 dB |
| InP のドーピング、バイアス、ソルバー | [EAM の実行時引数](../README.md#bowers-構造の動作点を再現する) | `--inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 --solver open` |
| 励起子と残余線幅 | [電界依存の直接励起子](eam_physics.md#電界依存の直接励起子) | `--exciton-model variational`。未校正時の既定は 12 meV。5 波長校正時は `--fwhm-meV` を省略し JSON の 29.78 meV を使う。`open` で井戸ごとに束縛エネルギー、振動子強度、解離率を計算 |
| 比較用の固定値モデル | `--exciton-model fixed`（既定） | `--binding-meV 7 --exciton-weight-meV 10`。両引数は `fixed` 専用 |
| 吸収の絶対値と有効電界範囲 | [EAM 専用の校正 JSON](calibration_guideline.md#eam-の吸収校正) | 相対吸収の計算では省略。図4との比較には [Bowers の 5 波長 TE 校正](../calibrations/algainas_eam_1300_bowers_spectral_te.json) を使用。光学遷移に +2.63 meV を加える |

設計 JSON のトップレベルには[一覧のキー](#トップレベル)を使います。ドーピングや印加電圧は EAM の実行時に指定します。数値に単位は付けず、ひずみと光閉じ込め係数は割合で入力します。例えば圧縮 1% は `-0.01`、光閉じ込め 24% は `0.24` です。

### 設計値と校正値の指定順序

[6 点の再現例](../README.md#bowers-構造の動作点を再現する)は、構造と光学応答の指定を次の順で処理します。

1. `--design-input` から材料定数と積層を生成します。計算済みの `--design-json` を使う場合は、その中の材料定数と積層を再利用します。`--eg-bowing-c0-eV` は構造計算の入力です。
2. `device.gamma_wells` と `device.length_um` を読み込みます。指定した `--gamma`、`--length-um` がそれぞれ優先されます。校正 JSON の同名の値は校正条件の記録に使われ、設計入力の省略値を埋める機能はありません。
3. `--inp-doping-cm3`、`--voltages-V` などで電圧と電界の対応を指定します。`--dc-V` と `--vpp` は ON と OFF の電圧を決めます。電圧一覧を指定した場合は両端を一覧に含めてください。条件に合う点がない指標は `null` です。
4. `--calibration` で EAM 用の JSON を読み込みます。5 波長校正では `--solver open --exciton-model variational` を使います。`edge_shift_meV` と `fwhm_meV` は校正 JSON から反映されます。`--fwhm-meV` に丸めた値を指定すると保存値と一致せずエラーになるため省略します。

| 使用例 | 設計入力 | 光学補正と使用範囲 |
|---|---|---|
| Bowers 構造の Fig. 4 との照合 | [12 井戸](../designs/algainas_eam_1300_input.json)、Γ = 24%、100 µm | [5 波長校正](../calibrations/algainas_eam_1300_bowers_spectral_te.json)。TE、MQW 平均電界 33.03〜169.82 kV/cm、端子電圧 0〜−5.8 V |
| 同じ構造の光学補正前の物理検討 | 同じ 12 井戸 | `--calibration` を省略。材料の四元混晶補正は有効なまま。相対吸収を a.u. で出力 |
| 低バイアス向けの応力補償案 | [5 井戸](../designs/algainas_eam_1300_5qw_input.json)、Γ = 5%、100 µm | [一様電界での比較例](../README.md#5-井戸の比較例)では光学補正を省略。12 井戸用の校正精度はこの構造では未確認 |

## 基本構造の入力例

### InGaAsP（In₁₋ₓGaₓAsᵧP₁₋ᵧ）

```json
{
  "family": "ingaasp",
  "wells": 5,
  "well_nm": 7.0,
  "barrier_nm": 10.0,
  "well": {
    "y_As": 0.567,
    "x_Ga": 0.1755
  },
  "barrier": {
    "y_As": 0.30,
    "x_Ga": 0.1797
  }
}
```

### AlGaInAs（AlₓGaᵧIn₁₋ₓ₋ᵧAs）

```json
{
  "family": "algainas",
  "wells": 5,
  "well_nm": 7.0,
  "barrier_nm": 10.0,
  "well": {
    "x_Al": 0.14,
    "y_Ga": 0.34
  },
  "barrier": {
    "x_Al": 0.30,
    "y_Ga": 0.24
  }
}
```

## フィールド一覧

### トップレベル

| キー | 型 | 必須 | 説明 |
|---|---|---|---|
| `family` | string | いいえ | `"ingaasp"` または `"algainas"`。省略時 `"ingaasp"` |
| `wells` | int | いいえ | 量子井戸数。省略時 5 |
| `well_nm` | float | いいえ | 井戸幅 [nm]。省略時 7.0 |
| `barrier_nm` | float | いいえ | 障壁幅 [nm]。省略時 10.0 |
| `qc` | float | いいえ | 伝導帯オフセット比 ΔEc/ΔEg。省略時は InGaAsP 0.40、AlGaInAs 0.65 |
| `eg_bowing_c0_eV` | float | いいえ | AlGaInAs 四元混晶のバンドギャップ補正係数 $C_0$ [eV]。省略時は 0.0 |
| `eg_offset_well_eV` | float | いいえ | 井戸バンドギャップ補正 [eV]。省略時 0.0 |
| `eg_offset_barrier_eV` | float | いいえ | 障壁バンドギャップ補正 [eV]。省略時 0.0 |
| `well` | object | いいえ | 井戸層の組成（下記参照） |
| `barrier` | object | いいえ | 障壁層の組成（下記参照） |
| `sch` | object | いいえ | AlGaInAs SCH の n 側・p 側の膜厚と共通組成 |
| `device` | object | いいえ | EAM の光閉じ込め係数、導波路方向の素子長、入出力の結合損失と共通損失 |

### AlGaInAs 四元混晶のバンドギャップ補正

`family` が `algainas` のとき、井戸・障壁・両側 SCH の各組成に対し、300 K の無ひずみ直接ギャップを次式で計算します。

$$
E_g = E_{g,\mathrm{pair}} + C_0 x_{\mathrm{Al}} y_{\mathrm{Ga}} z_{\mathrm{In}},
\qquad z_{\mathrm{In}}=1-x_{\mathrm{Al}}-y_{\mathrm{Ga}}.
$$

$E_{g,\mathrm{pair}}$ は従来の二元材料の線形補間に三元混晶のボーイングを加えた値です。組成のどれかが 0 なら四元混晶の補正は消えます。指定した井戸・障壁の `eg_offset_*` はこの後に加算し、ひずみ、バンド端、閉じ込め準位を計算します。

[Bowers 構造の入力](../designs/algainas_eam_1300_input.json) の $C_0=-1.17065313$ eV は、[Yong らの式 (6d)](https://eprints.gla.ac.uk/34801/1/fulltext.pdf#page=4) を使い、同論文が比較した [InP 格子整合、Al 分率 0.30、300 K の実測値 1.180 eV](https://eprints.gla.ac.uk/34801/1/fulltext.pdf#page=7) に本コードの従来値 1.212131 eV を合わせた暫定値です。格子整合から求めた Ga 分率は 0.17390446、In 分率は 0.52609554 です。ひずみのある層への適用は外挿であり、MQW の PL ピークは係数決定に使っていません。

`BasicMQWDesign.py` と `MQWEAMDesign.py` では `--design-input` に `--eg-bowing-c0-eV 0` を加えると、入力ファイルを変更せずに補正前の結果を再現できます。計算済みの `--design-json` は既に補正された材料値をそのまま使います。Lumerical 用の LSF は組成とひずみを出力し、バンドギャップには Lumerical 側の材料データベースを使います。

Bowers 構造の 300 K での計算値を示します。無ひずみの値は `summary.json` の `design.well.Eg_eV`、`design.barrier.Eg_eV`、`design.sch.material.Eg_eV` に対応します。ひずみ込みの HH ギャップは各層の組成から [`strain_shifts_001`](../src/BasicMQWDesign.py) で求めました。

| 層 | 無ひずみ、補正前 [eV] | 無ひずみ、補正後 [eV] | 補正後のひずみ込み HH [eV] |
|---|---:|---:|---:|
| 井戸 | 0.98453 | 0.95436 | 0.96414 |
| 障壁 | 1.25914 | 1.22075 | 1.20649 |
| SCH | 1.17655 | 1.14416 | 1.14590 |

材料のギャップから光学遷移を求めるには、閉じ込め、電界によるシフト、励起子の効果も考慮します。[補正前後の遷移波長](../EAM_design.md#四元混晶の補正)

### EAM の device ブロック

`"device": {"gamma_wells": 0.24, "length_um": 100}` は、全井戸を合わせた光閉じ込め係数 24% と素子長 100 µm を指定します。モード計算で係数を求める場合、導波路断面全体を分母、井戸層だけを足し合わせた領域を分子に取ります。`gamma_wells` の範囲は 0 より大きく 1 以下、`length_um` は正の値です。各値は独立に省略でき、EAM の `--gamma` と `--length-um` でそれぞれ上書きできます。

`gamma_wells` は全井戸を合計した光モードとの重なりで、障壁と SCH は分子から除きます。`poles.csv` の `e1_well_fraction` と `hh1_well_fraction` は、それぞれ一つの準束縛状態が対象の井戸内に持つ規格化重みです。両者は別の量です。光閉じ込め係数や長さを変えると、同じ材料吸収でも伝搬損失と ER が変わります。[導波路損失への換算](eam_physics.md#縦軸とデバイス指標)

#### 結合損失とその他の共通損失

| `device` 内のキー | 意味 | 既定値 | CLI の上書き |
|---|---|---:|---|
| `input_coupling_loss_db` | Si → III-V の入力側結合損失 | 0 dB | `--input-coupling-loss-db` |
| `output_coupling_loss_db` | III-V → Si の出力側結合損失 | 0 dB | `--output-coupling-loss-db` |
| `common_loss_db` | 上記 2 項以外の固定損失 | 0 dB | `--common-loss-db` |

各値は 0 以上の有限な数値で、単位は dB です。入力と出力が同じ値なら両方に片側分を指定します。片側だけを指定すると、もう一方はその側の JSON 値または既定の 0 dB のままです。CLI での明示的な 0 も優先します。各損失は TE/TM に共通で、素子長や井戸数では乗算しません。`--background-loss-cm` のみが長さに比例する分布損失 [cm⁻¹] です。

[指定例](../README.md#si-と-iii-v-の結合損失を指定する)の設定値は `summary.json` の `settings`、固定損失の合計は `device.TE.fixed_loss_dB` で確認できます。`--design-input` と計算済みの `--design-json` のどちらでも同じ指定ができます。光学校正ファイルの `reference_offset_dB` は設計入力の既定値にはなりません。

### ハイブリッド Si EAM のエピ構造

[1300 nm 用入力](../designs/algainas_eam_1300_input.json) は、Tang・Peters・Bowers（2012）の Fig. 1 にある III-V 層を参照しています。表は p 側から Si 接合面への順で、ドーピングの単位は cm⁻³ です。[Optics Express 20, 11529–11535, Fig. 1](https://escholarship.org/content/qt1h8743cw/qt1h8743cw.pdf#page=3)

| 層 | 材料 | 膜厚 | ドーピング |
|---|---|---:|---|
| p コンタクト | In₀.₅₃Ga₀.₄₇As | 100 nm | p 1×10¹⁹ |
| p クラッド | InP | 1500 nm | p 2×10¹⁸ → 1×10¹⁸ |
| p 側 SCH | In₀.₅₃₃₉Al₀.₂₈₃Ga₀.₁₈₃₁As | 150 nm | 意図的添加なし |
| MQW 障壁 | In₀.₄₆₈₈Al₀.₂₉Ga₀.₂₄₁₂As | 6 nm × 13 | 意図的添加なし |
| MQW 井戸 | In₀.₅₇₂₁Al₀.₁₈₇Ga₀.₂₄₀₉As | 9 nm × 12 | 意図的添加なし |
| n 側 SCH | p 側と同じ組成 | 75 nm | 意図的添加なし |
| n コンタクト | InP | 110 nm | n 3×10¹⁸ |
| 超格子 | In₀.₈₅Ga₀.₁₅As₀.₃₂₇P₀.₆₇₃ / InP | (7.5 + 7.5) nm × 2 | n 3×10¹⁸ |
| 接合層 | InP | 10 nm | n 3×10¹⁸ |

計算格子の +z は n 側から p 側へ向かいます。n 側 SCH、障壁、（井戸・障壁）×12、p 側 SCH の合計は 411 nm です。`--inp-doping-cm3 3e18 1e18` では、さらに両側の InP 空乏層の電圧降下を見積もります。`--solver open` は両端障壁を含む MQW 186 nm を差分化し、SCH に解析的な外向き波・減衰波を接続します。材料吸収の規格化には井戸の総厚 108 nm を使います。組成から InP に対するひずみを計算し、圧縮を負、引張を正とします。[電圧換算と開放境界](eam_physics.md#電圧から層別電界への換算)

この組成に対するモデルの面内ひずみは、井戸 −0.3015%、障壁 +0.3984%、SCH −0.0516% です。二軸応力×膜厚の和は MQW のみで +0.22 N/m、両側の SCH を含めると −11.80 N/m です。井戸の光閉じ込め係数 24% は論文中の導波路に対する宣言値です。光の伝搬方向の長さ 100 µm を使うと、$\Gamma L = 0.0024$ cm になります。[原論文 Fig. 3 と本文](https://escholarship.org/content/qt1h8743cw/qt1h8743cw.pdf#page=5)

`sch` には両側の正の膜厚 `n_nm`、`p_nm` と、共通の Al 分率 `x_Al`、Ga 分率 `y_Ga` を指定します。EAM の `--sch-nm` と `--sch-al` を併用すると、両側を同じ厚さの InP 格子整合 SCH で上書きします。構造計算の `strain_balance` は MQW の集計です。EAM の `field_region` は SCH を含めた応力×膜厚と MQW 単独の値を記録します。

`--sch-nm 100 --sch-al 0.35` は [AlGaInAs 5 井戸案](../designs/algainas_eam_1300_5qw_input.json) 用です。12 井戸入力に追加すると、文献の非対称 SCH が両側 100 nm の格子整合 SCH に置き換わり、電圧分配と応力も変わります。

### InGaAsP の well / barrier ブロック

| キー | 型 | 説明 |
|---|---|---|
| `y_As` | float | As モル分率 $y$。省略時はファミリーデフォルト |
| `x_Ga` | float | Ga モル分率 $x$。省略時はひずみターゲットから逆算 |
| `strain` | float | ひずみターゲット $\varepsilon_\parallel$。`x_Ga` を指定すると組成が優先される |

### AlGaInAs の well / barrier ブロック

| キー | 型 | 説明 |
|---|---|---|
| `x_Al` | float | Al モル分率 $x$。省略時はファミリーデフォルト |
| `y_Ga` | float | Ga モル分率 $y$。省略時はひずみターゲットから逆算 |
| `strain` | float | ひずみターゲット $\varepsilon_\parallel$。`y_Ga` を指定すると組成が優先される |

## 組成指定モード

| モード | 指定する項目 | ひずみ | 典型用途 |
|---|---|---|---|
| **全モル分率指定** | `y_As` + `x_Ga`（または `x_Al` + `y_Ga`） | 自動算出 | エピ成長レシピの検証 |
| **片方 + ひずみ** | `y_As` + `strain`（または `x_Al` + `strain`） | 指定値 | 従来どおりの設計探索 |
| **片方のみ** | `y_As` のみ（または `x_Al` のみ） | デフォルト値 | 最小入力 |

## 使用例

### MQWEAMDesign.py

同じ Bowers 構造を複数回使う場合は、次のように材料パラメータを計算してから読み込めます。`--design-json` には最初のコマンドが生成する `design.json` を渡します。EAM の `summary.json` は設定・結果をまとめた別形式です。

```bash
uv run python -B src/BasicMQWDesign.py \
  --design-input designs/algainas_eam_1300_input.json \
  --json out/eam_structure/design.json --lsf out/eam_structure/stack.lsf

uv run python -B src/MQWEAMDesign.py \
  --design-json out/eam_structure/design.json \
  --solver open --exciton-model variational \
  --inp-doping-cm3 3e18 1e18 --dc-V -4 --vpp 2.2 \
  --voltages-V -2.9 -4 -5.1 --dz-nm 0.025 --kt-points 101 \
  --calibration calibrations/algainas_eam_1300_bowers_spectral_te.json \
  --report-reference-il --out-dir out/eam_structure/response
```

[6 点の再現例](../README.md#bowers-構造の動作点を再現する)から ON・DC・OFF の 3 点だけを選びます。`summary.json` の `device.TE.dB.on_il` は 3.34 dB、文献比較用に追加出力した `device.TE.reference_on_il_dB` は 8.32 dB、`device.TE.dB.dynamic_er` は 15.35 dB です。固定電圧対を省いているため、`device.TE.dB.static_er` は `null` です。井戸幅掃引 `--well-widths-nm` と補正係数の上書き `--eg-bowing-c0-eV` には `--design-input` を使います。EAM の井戸幅掃引では、同じ井戸数と材料で厚さだけを変えます。`--inp-doping-cm3` の換算は候補ごとに更新され、指定した `gamma_wells` と `length_um` はそのまま使われます。

### BasicMQWDesign.py

```bash
uv run python -B src/BasicMQWDesign.py \
  --design-input tests/fixtures/ingaasp_oband_input.json \
  --json out/design.json \
  --lsf out/design.lsf
```

### MQWGainDesign.py

```bash
uv run python -B src/MQWGainDesign.py \
  --design-input tests/fixtures/ingaasp_oband_input.json \
  --calibration calibrations/ingaasp_oband_example.json
```

### MQWGainSweep.py

キャリア密度または線幅の sweep と組み合わせ可能です。

```bash
uv run python -B src/MQWGainSweep.py \
  --design-input tests/fixtures/ingaasp_oband_input.json \
  --sweep carrier-density \
  --start 1e18 --stop 3e18 --points 5
```

> `MQWGainSweep.py` で `--design-input` または `--design-json` を使う場合の掃引対象は `carrier-density` と `broadening-eV` です。ゲイン計算で井戸幅やひずみを掃引する場合は構造を CLI 引数で指定してください。

## `--design-input` と `--design-json` の違い

| | `--design-input` | `--design-json` |
|---|---|---|
| ファイル内容 | 設計**入力パラメータ**（組成・層厚） | 計算済み **DesignDict** 全体 |
| 処理 | `design_default()` を呼んで構造を計算 | 計算済み結果をそのまま使用 |
| ファイルサイズ | 小（10〜15 行） | 大（数百行） |
| 用途 | 構造候補の管理・入力 | 同一構造の再計算高速化 |

## サンプルファイル

EAM の設計は `designs/` に、ゲインと基本動作を確認する例は `tests/fixtures/` にあります。

| ファイル | 内容 |
|---|---|
| [algainas_eam_1300_input.json](../designs/algainas_eam_1300_input.json) | Bowers 構造、12 井戸、非対称 SCH、光閉じ込め 24% |
| [algainas_eam_1300_5qw_input.json](../designs/algainas_eam_1300_5qw_input.json) | 応力補償の初期案、5 井戸、光閉じ込め 5%。SCH は CLI で追加 |
| `tests/fixtures/ingaasp_oband_input.json` | InGaAsP O-band（~1.31 µm） |
| `tests/fixtures/ingaasp_cband_input.json` | InGaAsP C-band（~1.55 µm） |
| `tests/fixtures/suzuki2018_cband_input.json` | Suzuki, JJAP 57, 094101 (2018) Table I の C-band MQW |
