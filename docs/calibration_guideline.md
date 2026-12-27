# EAM の吸収と材料ゲインの校正ガイドライン

EAM の弱いプローブ光に対する吸収と、SOA・LD のキャリア注入時のゲインでは、比較する測定値も校正ファイルも異なる。実行するスクリプトに対応する手順を使う。

| 計算 | 主な比較データ | 絶対値の換算 |
|---|---|---|
| [EAM の吸収](#eam-の吸収校正) | 電圧別 TE/TM 吸収、透過スペクトル、接合 C–V | `MQWEAMDesign.py --calibration` の `scale_cm` |
| [材料ゲイン](#1-校正対象) | 注入密度別ゲイン、PL、Lumerical MQW の計算 | `MQWGainDesign.py`、`MQWGainSweep.py` の `gain_scale_cm` |

## EAM の吸収校正

[Bowers 構造](../EAM_design.md)の基準は、開放境界と電界依存の 1s 励起子を使った 5 波長校正である。いずれの校正でも Γ は全井戸で 0.24、素子長は 100 µm、参照 Si 導波路に対する光パワー透過率 [dB] の符号を反転したものを IL とする。

| 目的 | 使うプログラムとデータ | 校正対象 |
|---|---|---|
| 補正済みの動作点を再現 | [MQWEAMDesign.py の実行例](../README.md#bowers-構造の動作点を再現する) と [5 波長 JSON](../calibrations/algainas_eam_1300_bowers_spectral_te.json) | 設計用固定損失の既定は 0 dB。文献比較には `--report-reference-il` を追加 |
| 5 波長を同時に校正 | [CalibrateEAMSpectrum.py](../src/CalibrateEAMSpectrum.py)、未校正の `summary.json`・`spectrum.csv` と図4の 2 ファイル | 光学遷移の補正、残余ガウス幅、吸収倍率、共通損失 |
| 1300 nm の予測精度を確認 | 同じ実行で生成する `without_1300/` | 1300 nm を除いた 4 波長で同じ 4 変数を再推定 |
| 1300 nm 単独校正と比較 | [CalibrateEAM.py](../src/CalibrateEAM.py)、未校正の `summary.json` と 1300 nm の曲線 | 線形状を固定し、0 V を基準に倍率と共通損失を求める |

この校正で直接制約できるのは各電圧の全損失と損失差である。共通損失に含まれる接続・散乱損失と、0 V の井戸吸収を個別に測定した値はない。吸収係数の絶対値は、同じ光閉じ込め係数、素子長、波長・電圧に共通の損失を仮定したモデル上の推定値である。

### 5 波長による吸収端と線幅の同時校正

[図4 の実測曲線](https://escholarship.org/content/qt1h8743cw/qt1h8743cw.pdf#page=6)を [1300 nm の CSV](../calibrations/tang_2012_fig4_1300nm.csv) と [1285、1290、1310、1315 nm の CSV](../calibrations/tang_2012_fig4_other_wavelengths.csv) に分けて保存した。どちらも電圧 [V] と符号付きの規格化透過率 [dB] を含む。後者は波長 [nm] が列名。全波長で同じ座標変換を使用した。

#### 原図の読み取り

論文 PDF `oe-20-10-11529.pdf` の 5 ページ目（誌面 p. 11533）から、図4の埋め込み画像（355 × 276 画素）を元の解像度で取り出した。左上の画素中心を $(0,0)$ とし、軸線および灰色のグリッド線の中心から $x=39.7872-51.2769 V$、$y=11.6709+6.73414 D$ を得た。$V$ は負の逆バイアス [V]、$D$ は図の透過率 [dB] の符号を反転した IL [dB]。

1300 nm（赤）は凡例を除いた各列で $R-\max(G,B)$ が最大の行の上下 3 画素を調べ、この値が 20 以上の画素を同じ値で重み付けして中心を求めた。列間は線形補間し、0 V は軸と重なるため先頭の有効列を使った。右端の外挿は避けて −5.8 V までとした。縦 1 画素は約 0.15 dB、横 1 画素は約 0.020 V。両軸 1 画素のずれを見込むと、読み取りの感度は平坦部で約 0.2 dB、急峻部で約 0.4 dB。これは図の解像度の目安で、測定自体の信頼区間ではない。[入力 CSV](../calibrations/tang_2012_fig4_1300nm.csv) は計算の再現用に小数第 3 位を保存した。同じ曲線から抽出したため 77 点は独立した反復測定ではない。

- 青・緑・赤には各色の強度から他の 2 色の最大値を引いた値を使う。シアンには $\min(G,B)-R$、マゼンタには $\min(R,B)-G$ を使う。各列の最大値の上下 3 画素のうち、色の差が 20 以上の画素で重心を求める。1310 nm は 1315 nm と重なりやすく、色の差の最大値が 45 未満の列を欠測とした。欠測をまたぐ補間はしない。
- 電圧点は 0〜−5.8 V の 77 点。補助点が高電界側に多いため、フィットは 0.1 V 刻みの 59 点に限った。1310 nm で 77 点中 15 点、59 点中 13 点を除外した。従って 5 波長では 282 点、1300 nm を全て除く検証では 223 点に同じ重みを与えた。1300 nm の CSV にある `role` は単独校正にだけ使う。複数波長の校正では電圧と波長から使用点を決める。

#### エネルギー軸での校正式

[CalibrateEAMSpectrum.py](../src/CalibrateEAMSpectrum.py) は、残余ガウス幅（半値全幅） $W_0=8$ meV であらかじめ計算した TE スペクトル $A_0(E,V)$ を使用する。$E=hc/\lambda$ を meV で表し、面積 1 のガウス関数 $G$ で次のように追加の広がりだけを与える。

$$
\sigma_{\rm add}^2=\frac{W^2-W_0^2}{8\ln 2},\qquad
D_{\rm calc}(E,V)=B+KS\,[A_0(\cdot,V)*G_{\sigma_{\rm add}}](E-\Delta E).
$$

$D$ は参照 Si 導波路に対する IL、$K=(10/\ln 10)\Gamma_{\rm wells}L_{\rm cm}$。$\Delta E>0$ は光学遷移を高エネルギー側へ移す。励起子と連続吸収を同じ量だけ動かす。ガウス幅 $W$ は補正後の残余幅であり、元の幅に重ねてそのまま加えると二重計上になる。ローレンツ幅は各電界・各井戸の値を保持する。

1. 1100〜1550 nm を 0.5 nm 刻みで計算し、不等間隔の光子エネルギー軸に変換した。台形則の重みと正規化したガウス核で畳み込む。
2. $\Delta E$ を −24〜+24 meV、$W$ を 8.5〜45 meV で探索する。各試行で吸収倍率 $S$ と共通損失 $B$ を線形最小二乗で推定し、全波長・全使用電圧での IL 残差の二乗和を最小化する。初期値を 4 通り変え、最小の解を採用した。波長ごとの倍率、0 V の固定、電圧軸の補正は使っていない。
3. [5 波長の補正値](../calibrations/algainas_eam_1300_bowers_spectral_te.json) は $\Delta E=+2.633$ meV、$W=29.780$ meV、$S=3.8012\times10^5$ cm⁻¹/a.u.、$B=4.976$ dB。1300 nm を除外した場合は、+3.008 meV、30.269 meV、$3.8558\times10^5$ cm⁻¹/a.u.、4.936 dB。いずれも同じ素子の TE 透過率からの有効値である。
4. それぞれの JSON を `MQWEAMDesign.py` に渡し、収束した幅とエネルギー補正で開放系の計算をやり直した。5 波長 × 77 電圧で、畳み込みによる計算と直接計算の IL の最大差はどちらも 0.0001 dB 未満。これは数値計算の一致度であり、図の読み取り誤差やモデル誤差は含まない。

**解釈上の注意**　例として −4 V の平均 1s 共鳴は 1279.46 nm から 1275.99 nm に移る。一方で線幅の増加が長波長側の吸収を増やす。補正は 5 波長の透過率に合う実効的な吸収端と広がりを表す。四元混晶のバンドギャップ、井戸幅のばらつき、散乱寿命、電圧と電界の対応はこの測定だけでは分離できない。材料側の `eg_bowing_c0_eV` を変更するとポテンシャルと固有状態が変わるため、その条件で光学補正を再評価する。1285〜1315 nm の範囲外、TM、別のエピ構造や導波路では再検証が必要になる。

[比較図と ER・IL の結果](../EAM_design.md#5-波長での吸収端と線幅の同時校正) · [実行例](../README.md#5-波長から吸収端と線幅を校正する)

#### 評価点と誤差の集計

残差を $r_i=IL_{{\rm calc},i}-IL_{{\rm Fig.4},i}$ とし、表の RMS は $\sqrt{\sum_i r_i^2/N}$ で求める。各波長で欠測値を除き、読めた各点の重みは同じとした。5 波長を一括評価した誤差と、1300 nm のみの誤差は母数が異なる。

| `calibration.json` の項目 | 5 波長校正 | 1300 nm を除く 4 波長校正 |
|---|---:|---:|
| `fit_count` と `fit_IL_rmse_dB`。校正に使った全波長の点 | 282 点、0.852 dB | 223 点、0.879 dB |
| `check_count` と `check_IL_rmse_dB`。校正に使わなかった 1300 nm の点 | 18 点、0.685 dB | 77 点、0.779 dB |
| `IL_rmse_1300nm_dB`。1300 nm の全 77 点 | 0.704 dB | 0.779 dB |

- `spectral_comparison.csv` には `used_in_fit` と実測・計算の IL が並ぶ。実測欄が空白の行は欠測で、検証にも使わない。
- `comparison_1300nm.csv` の `role` は各校正での区分。`ER_0V_*` は 0 V からの追加損失である。5 波長校正では 0 V の IL も残差を持ち得る。
- `drive_1300nm.csv` は駆動両端のデータがそろう組だけを使う。2.0 Vpp で 47 組、2.2 Vpp で 39 組。`both_held_out` は両端とも校正に使用しなかった場合に真になる。DC −4 V、2.2 Vpp の両端は、5 波長校正では使用点、4 波長校正では未使用点である。

同じ実測図から得た数値なので、4 波長からの予測は同一素子での波長方向の検証である。新しいエピ構造や別素子の誤差を保証するものではない。[3 種の校正を同じ電圧で比較](data/eam_bowers_voltage_1300nm.csv) · [駆動条件別の比較](data/eam_bowers_drive_1300nm.csv)

### Bowers 構造の透過率による校正

以下は 1300 nm のみを使い、ガウス幅と光学遷移の位置を固定した対照計算である。

対象は [Tang, Peters & Bowers, Optics Express 20, 11529–11535 (2012)](https://doi.org/10.1364/OE.20.011529) の図4、1300 nm の赤線である。計算は井戸のみの閉じ込め係数 0.24、長さ 100 µm、`open` と `variational`、残余ガウス幅 12 meV を使用した。[比較結果と図](../EAM_design.md#1300-nm-の実測透過率による校正) · [再計算コマンド](../README.md#1300-nm-の透過率から吸収を校正する)

#### 絶対値を推定する仮定

井戸吸収係数を $\alpha_{\rm well}(V)=S A(V)$ と置き、$A$ はシミュレーションの TE 相対吸収、$B$ は電圧に依存しない損失の合計 [dB] とする。$K=(10/\ln 10)\,\Gamma_{\rm wells}L=0.0104231$ dB·cm。参照 Si 導波路で規格化した IL の計算値は $D_{\rm calc}(V)=B+K S A(V)$ となる。図4 の $D(0)$ で基準を固定し、−1〜−5 V の整数 5 点で次の最小二乗解を求める。

$$
x_i=K[A(V_i)-A(0)],\quad y_i=D(V_i)-D(0),\qquad
S=\frac{\sum_i x_i y_i}{\sum_i x_i^2},\quad B=D(0)-K S A(0).
$$

- **倍率と損失。** $S=3.0253\times10^5$ cm⁻¹/a.u.、$B=4.939$ dB。0 V でもモデルの井戸吸収は 0.921 cm⁻¹ あり、IL に約 0.010 dB を与える。$B$ はこの素子についてまとめて推定した値で、他の素子長に比例させない。図4 だけでは井戸のゼロ点吸収とテーパーなどの個別損失を分離できない。
- **同定できる量。** 電圧依存損失が井戸だけに由来するなら、図4から $\Delta\alpha(V)=[D(V)-D(0)]/K$ を直接求められる。例えば −4 V で約 1,098 cm⁻¹、モデルでは約 228 cm⁻¹。各電圧で別の倍率を当てていないため、立ち上がりのずれが残る。
- **校正点への依存。** $x_i^2/\sum x_i^2$ は −5 V で 98.6%。0 V を固定したまま 0.5 V 刻みで −5.5 V までの 11 点を使うと $S=3.0832\times10^5$（+1.9%）。この倍率に替えても −4 V 近傍の大きな残差は解消しない。校正に使わなかった 71 点の IL 誤差の RMS は標準の 5 点校正で 4.39 dB。
- **比較範囲。** 本校正で実測と照合したのは 1300 nm の TE、0〜−5.8 V（MQW 平均 33.03〜169.82 kV/cm）。−5 V より逆バイアスが大きい領域は校正点の外側である。`MQWEAMDesign.py` は数値上、全波長と両偏光に同じ倍率を掛ける。別の波長、TM、他の構造では校正精度が未確認である。

[CalibrateEAM.py](../src/CalibrateEAM.py) は、`role` が `reference` の 0 V と `fit` の点だけを使って校正する。`check` は検証用。シミュレーションの電圧が不足する場合はエラーにし、計算点を補間して埋めない。`ER_0V_*` は 0 V 基準の消光量、`drive_1300nm.csv` の `ER_*` は一定振幅での準静的な消光比である。`both_held_out` が真の行は ON と OFF の両方が検証用の点である。

### 新しい試料で測定値と照合する順序

| 順序 | 確認する量 | 比較方法と残差の読み方 |
|---|---|---|
| 1. 試料と光モード | 組成、厚さ、ひずみ、素子長、全井戸の光閉じ込め係数 | XRD や成長記録を[設計 JSON](design_input.md#1300-nm-eam-の入力例)と照合。実試料の導波路で井戸だけの重なりを求める。文献の 24% は同じ断面を仮定した入力値 |
| 2. 電圧から電界への換算 | 暗状態の C–V、I–V、接合に届く電圧 | 寄生容量と直列抵抗を確認し、空乏層の厚さと電圧分配を点検。独立に得た平均電界があれば `--vf-csv` で比較。0 V にも内蔵電界がある |
| 3. 材料と遷移エネルギー | 低電界の吸収端、PL、HH・LH の分離 | 温度・励起条件をそろえ、複数組成または井戸幅で $C_0$ と `qc` の寄与を分ける。PL 1247 nm だけから吸収端や絶対吸収を決めない |
| 4. 励起子と線幅 | 電圧別のピーク位置、面積、長波長側の裾、1300 nm の吸収差 | `variational` の `excitons.csv` から位置、振動子強度の比例量、解離幅を比較。残余の `--fwhm-meV` は低電界で推定し、同じ値で高電界を検証する |
| 5. 絶対強度と別条件での検証 | 複数電圧での材料吸収または伝搬損失 | 下式で `scale_cm` を求め、校正から除いた電圧で TE/TM スペクトル、1300 nm の吸収差、ER・IL の残差を確認する |

ピークの面積は光子エネルギー軸で連続吸収分を差し引いて比較する。波長軸を積分する場合は変換係数 $hc/\lambda^2$ を掛ける。振動子強度の比は同じ基準電界を使う。解離幅は Voigt 線のローレンツ成分の全幅であり、測定した全幅と直接比較するときは残余ガウス幅も畳み込む。解離幅が束縛エネルギーに近いと単独の励起子線の分離が難しいため、連続吸収を含むスペクトル全体でも比較する。

`--binding-meV` と `--exciton-weight-meV` は比較用の `fixed` に限って有効である。両モデルで励起子の面積の規格化と対象遷移が異なるので、校正倍率を別途検証する。高電界の残差が光パワーにも依存する場合は、光生成キャリアによる遮蔽や発熱も確認する。

### 導波路の測定値から校正係数を求める

測定した光パワー伝搬損失を $D(V)$ [dB] とする。入出力の結合損失や受動区間の損失を取り除き、活性部長 $L$ を cm に直す。井戸の光閉じ込め係数を $\Gamma_{\rm wells}$、背景損失を $\alpha_{\rm bg}$ [cm⁻¹] とすると、井戸材料の吸収係数は

$$
\alpha_{\rm well}(V)=
\frac{D(V)\ln(10)/(10L)-\alpha_{\rm bg}}{\Gamma_{\rm wells}}.
$$

同じ波長と偏光で結合・背景損失がバイアスによらず一定なら、2 電圧の差から倍率を見積もれる。$\Delta D=D(V_{\rm OFF})-D(V_{\rm ON})$、$\Delta A=A(V_{\rm OFF})-A(V_{\rm ON})$ と置くと

$$
S=\frac{\ln(10)\,\Delta D}{10\,\Gamma_{\rm wells} L\,\Delta A},
\qquad \alpha_{\rm well}=S A.
$$

$S$ が `scale_cm` である。$\Delta A$ がゼロに近い組は倍率の推定に不向きである。差分からは共通損失が消えるため、ON 時の IL には背景損失の独立な評価が必要になる。高速アイ波形の ER には電極・測定系の応答が含まれるので、この式には同一条件の定常測定を使う。[実装上の ER・IL の定義](eam_physics.md#縦軸とデバイス指標)

### EAM 専用の校正ファイル

[`load_scale`](../src/MQWEAMDesign.py) は次の 4 キーを必須とする。実測で係数が決まるまでは `--calibration` を省略し、相対吸収を保存する。

| キー | 入力 |
|---|---|
| `source` | 空でない文字列。試料 ID、測定条件、基準データの所在等を記録 |
| `scale_cm` | 正の有限値。相対吸収を cm⁻¹ に変換する共通の乗数 |
| `field_min_kv_cm` | 適用できる MQW 平均電界の下限 [kV/cm] |
| `field_max_kv_cm` | 適用できる上限 [kV/cm]。下限以上の値 |

`edge_shift_meV` と `fwhm_meV` は対で指定する。後者は正の半値全幅。これらを含む JSON には `--solver open --exciton-model variational` を使い、`--fwhm-meV` を省略する。矛盾した幅を明示した場合はエラーになる。両キーを含まない従来の JSON では、シフトは 0、ガウス幅は CLI の値（既定 12 meV）となる。

**設計 IL と文献比較用 IL は別々に計算する。** `MQWEAMDesign.py --calibration` 単独では、校正ファイルの `reference_offset_dB` を設計 IL に加えない。設計 IL には [入出力の結合損失とその他の固定損失](design_input.md#結合損失とその他の共通損失)を加算する。3 項とも既定は 0 dB。校正プログラムが作成する実測比較表は、引き続き実測から推定した共通損失を含む。

`--report-reference-il` を指定した場合だけ、伝搬損失に `reference_offset_dB` を足した文献比較値を別欄に出す。設計時の固定損失はこの欄に重ねない。参照損失を含む TE・1300 nm の校正ファイル、同じ素子長、閉じ込め係数、ソルバー、励起子モデル、および `--background-loss-cm 0` が必要であり、条件が一致しなければこの指定はエラーになる。[出力と式](eam_physics.md#縦軸とデバイス指標)

校正 JSON の `wavelength_nm=1300` は参照 IL の出力波長、`fit_wavelengths_nm` は校正に使った波長の一覧である。光学補正と倍率には電界範囲の判定があり、全電圧の結果を取得するには `points[].status` を確認する。参照 IL の出力条件を満たしても、設計 JSON の組成・膜厚や素子の同一性までは自動照合されない。

## 材料ゲインの校正手順

以下の第 1〜7 節は `MQWGainDesign.py` と関連するゲイン計算用である。`FitCalibration.py` が生成する JSON や `calibrations/` のゲイン用サンプルはこの経路で使う。遷移波長、スペクトル幅と TE/TM 傾向、絶対ゲインの順に照合する。

## 1. 校正対象

### 1.1 遷移波長

最初に合わせる量は e1-hh1 遷移波長または gain / absorption / PL のピーク波長である。

主に効くパラメータ:

- 井戸層・障壁層のバンドギャップ `Eg`
- 伝導帯オフセット比 `qc`
- ひずみ変形ポテンシャル `ac`, `av`, `b`
- 有効質量と Luttinger parameter
- 実効井戸幅

推奨基準データ:

- Lumerical MQW の e1-hh1 遷移または gain peak
- nextnano などの k.p 計算結果
- 低注入 PL peak
- 吸収端

注意:

- PL peak は Stokes shift、温度、注入密度の影響を受ける。
- PL だけで band offset や有効質量を一意に決めることはできない。

### 1.2 TE/TM 比

次に TE/TM の相対傾向を合わせる。
圧縮ひずみ井戸では HH が上がり、TE が優勢になることが期待される。

主に効くパラメータ:

- HH/LH splitting
- ひずみ量
- 価電子帯変形ポテンシャル `b`
- `gamma1`, `gamma2`, `gamma3`
- valence band mixing の扱い
- 井戸幅

比較対象:

- Lumerical MQW の TE/TM gain
- TE/TM absorption
- 偏波分解 PL

見るべき指標:

- `peak_TE / peak_TM`
- 同一波長での `gain_TE - gain_TM`
- キャリア密度 sweep に対する TE/TM 傾向

### 1.3 スペクトル幅

ピーク高さを合わせる前に、スペクトル幅を合わせる。

主に効くパラメータ:

- `--broadening-eV`
- 線幅関数 `--line-shape`
- キャリア密度
- 温度
- 不均一広がり

初期値の目安:

- `--broadening-eV 0.020` から `0.050`
- まずは `lorentzian`
- PL の不均一広がりが強い場合は `gaussian` も比較する

### 1.4 絶対ゲイン

最後に絶対ゲイン値を合わせる。

主に効くパラメータ:

- `--gain-scale-cm`
- `--broadening-eV`
- 遷移行列要素
- active volume の定義
- carrier density の定義
- confinement factor

実測 modal gain と比較する場合は、材料ゲインと modal gain の関係を分けて扱う。

```text
g_modal = Gamma * g_material - alpha_i
```

ここで `Gamma` は光閉じ込め係数、`alpha_i` は内部損失である。
`Gamma` と `alpha_i` が不明なまま `gain_scale_cm` を調整すると、材料ゲインではなくデバイス損失まで吸収した経験係数になる。

## 2. 推奨校正順序

### Step 1: 入力構造を完全に揃える

基準データとツール側で、以下を一致させる。

- 材料系
- 井戸数
- 井戸幅
- 障壁幅
- 井戸組成
- 障壁組成
- 井戸ひずみ
- 障壁ひずみ
- 温度
- キャリア密度
- 線幅
- TE/TM の定義

論文やエピ成長レシピから構造を再現する場合は、`--design-input` JSON でモル分率を直接指定するのが確実である。
詳細は [design_input.md](design_input.md) を参照。

```bash
# 例: Suzuki JJAP 2018 Table I の C-band MQW を再現
uv run python -B src/MQWGainDesign.py \
  --design-input tests/fixtures/suzuki2018_cband_input.json \
  --energy-min-eV 0.70 --energy-max-eV 0.90
```

Lumerical MQW と比較する場合は、同じ構造を `BasicMQWDesign.py` の `.lsf` 出力と照合する。

### Step 2: e1-hh1 遷移波長を合わせる

まず `BasicMQWDesign.py` と `MQWGainDesign.py` の低 `k_t` 遷移を確認する。

確認項目:

- e1-hh1 遷移波長
- e1-lh1 遷移波長
- 井戸幅を広げたときの長波長化
- 圧縮ひずみを強めたときの HH/LH 分裂

ずれの原因候補:

- 波長が全体に短い、または長い: `Eg` モデルを疑う
- 井戸幅依存性が合わない: 有効質量または band offset を疑う
- e1-hh1 と e1-lh1 の間隔が合わない: ひずみ、`b`、Luttinger parameter を疑う

この段階では `--gain-scale-cm` は触らない。

### Step 3: `qc` と band offset を確認する

既存実装では、伝導帯井戸深さを `qc` で近似している。
遷移波長と井戸幅依存性が合わない場合は、`qc` を sweep する。

例:

```bash
uv run python -B src/MQWGainDesign.py --qc 0.35
uv run python -B src/MQWGainDesign.py --qc 0.40
uv run python -B src/MQWGainDesign.py --qc 0.45
```

判断:

- `qc` を上げると電子閉じ込めが強くなり、電子準位が変化する。
- 1 点のピーク波長だけで `qc` を決めない。
- 複数の井戸幅または複数の組成で同じ `qc` が使えるか確認する。

### Step 4: ひずみ依存性と TE/TM 傾向を合わせる

井戸ひずみを数点振り、TE/TM の変化を見る。

例:

```bash
uv run python -B src/MQWGainDesign.py --well-strain -0.004
uv run python -B src/MQWGainDesign.py --well-strain -0.006
uv run python -B src/MQWGainDesign.py --well-strain -0.008
```

確認項目:

- 圧縮ひずみで TE が強くなるか
- e1-hh1 と e1-lh1 の分離が基準データと近いか
- TM gain が過大または過小でないか

TE/TM が合わない場合の優先確認:

1. ひずみ定義と符号
2. `b_eV`
3. `gamma1`, `gamma2`, `gamma3`
4. valence mixing モデル

### Step 5: スペクトル幅を合わせる

ピーク位置が合った後で、`--broadening-eV` を調整する。

例:

```bash
uv run python -B src/MQWGainDesign.py --broadening-eV 0.020
uv run python -B src/MQWGainDesign.py --broadening-eV 0.030
uv run python -B src/MQWGainDesign.py --broadening-eV 0.050
```

判断:

- ピーク幅が狭すぎる場合は `broadening-eV` を増やす。
- ピーク幅が広すぎる場合は `broadening-eV` を減らす。
- PL に合わせる場合は不均一広がりが入りやすい。
- gain spectrum に合わせる場合は測定条件の温度・注入密度を確認する。

### Step 6: carrier density sweep を確認する

絶対ゲイン校正前に、キャリア密度に対する傾向を確認する。

例:

```bash
uv run python -B src/MQWGainSweep.py \
  --calibration calibrations/ingaasp_oband_example.json \
  --sweep carrier-density \
  --values 1e18,1.5e18,2e18,3e18 \
  --out-json out/gain_sweep_density.json \
  --out-csv out/gain_sweep_density.csv \
  --plot out/gain_sweep_density_peak.png \
  --spectra-csv out/gain_sweep_density_spectra.csv \
  --spectra-plot out/gain_sweep_density_spectra.png
```

確認項目:

- キャリア密度を上げると gain peak が増えるか
- 透明キャリア密度の目安が基準データと極端にずれていないか
- ピーク波長のシフトが不自然でないか
- `--spectra-plot` の波長軸上で、スペクトル全体の横移動とピーク形状が自然か

### Step 7: 最後に `gain_scale_cm` を合わせる

ピーク波長、TE/TM 傾向、スペクトル幅、carrier density 依存性が概ね合った後で、`--gain-scale-cm` を調整する。

例:

```bash
uv run python -B src/MQWGainDesign.py --gain-scale-cm 1800
uv run python -B src/MQWGainDesign.py --gain-scale-cm 2400
uv run python -B src/MQWGainDesign.py --gain-scale-cm 3000
```

注意:

- 1 点の peak gain だけで合わせない。
- 複数の carrier density で同じ `gain_scale_cm` が使えるか確認する。
- 実測 modal gain と合わせる場合は `Gamma` と `alpha_i` を別途扱う。

`gain_scale_cm` の候補をまとめて比較する場合は、`MQWGainSweep.py` ではなく単発計算を複数回行う。
これは `gain_scale_cm` がピーク高さをほぼ線形に変える校正係数であり、波長依存性の sweep よりも基準データとの残差評価として扱う方がよいためである。

### Step 8: 簡易 fit で校正 JSON を生成する

ピーク波長、スペクトル幅、ピークゲインの目標値がある場合は、`FitCalibration.py` で校正 JSON を生成できる。
初期実装では、次の順序で最小限のパラメータだけを合わせる。

```text
Eg_offset_well_eV -> broadening_eV -> gain_scale_cm
```

例:

```bash
uv run python -B src/FitCalibration.py \
  --calibration-in calibrations/ingaasp_oband_example.json \
  --target-peak-wavelength-nm 1310 \
  --target-te-peak-gain-cm 1200 \
  --target-fwhm-meV 35 \
  --out calibrations/fitted/ingaasp_fit.json
```

生成された JSON には `reference` と `fit_result` が保存される。
ただし、これは単一点ターゲットに対する簡易 fit であり、複数の carrier density、井戸幅、または Lumerical / 実測スペクトル全体で再確認してから使う。
基準スペクトル CSV から target を抽出する場合は、`--reference-csv` と `--reference-polarization` を指定する。

```bash
uv run python -B src/FitCalibration.py \
  --calibration-in calibrations/ingaasp_oband_example.json \
  --reference-csv data/reference_gain.csv \
  --reference-polarization TE \
  --out calibrations/fitted/ingaasp_fit_from_reference.json
```

### Step 9: スペクトル全体で比較する

校正 JSON を適用した後は、`CompareSpectrum.py` で基準スペクトルとの残差を確認する。
基準 CSV は `energy_eV`、`wavelength_nm`、`gain_TE_cm-1`、`gain_TM_cm-1` の列を持つ形式にそろえる。

```bash
uv run python -B src/CompareSpectrum.py \
  --predicted out/gain_spectrum.csv \
  --reference data/reference_gain.csv \
  --polarization both \
  --out-json out/spectrum_comparison.json \
  --out-plot out/spectrum_comparison.png
```

確認項目:

- TE/TM peak wavelength の差
- TE/TM peak gain の差
- FWHM の差
- `rmse_gain_cm`

peak だけが合っていても RMSE が大きい場合は、線幅、キャリア密度、TE/TM 定義、基準データの材料ゲイン換算を再確認する。

また、`MQWGainSweep.py --reference-csv` を使うと、各 sweep 点を基準スペクトルと比較し、RMSE 最小の候補を `reference_comparison.best` として保存できる。

```bash
uv run python -B src/MQWGainSweep.py \
  --calibration calibrations/ingaasp_oband_example.json \
  --sweep qc \
  --values 0.35,0.40,0.45 \
  --reference-csv data/reference_gain.csv \
  --comparison-polarization both \
  --comparison-csv out/gain_sweep_qc_comparison.csv
```

## 3. 基準データ別の使い方

### 3.1 Lumerical MQW

最初の校正基準として最も扱いやすい。

合わせる項目:

- 層構造
- 組成
- ひずみ
- 温度
- carrier density
- 線幅
- TE/TM 定義

比較順:

1. e1-hh1 / e1-lh1 遷移
2. TE/TM gain spectrum のピーク波長
3. TE/TM 比
4. carrier density sweep
5. 絶対 gain scale

### 3.2 PL

主に遷移波長の校正に使う。

注意:

- PL peak は gain peak と一致しない場合がある。
- 励起強度依存性を確認する。
- 温度を揃える。
- Stokes shift を考慮する。

PL だけで絶対ゲインを校正しない。

### 3.3 吸収スペクトル

ゲインモデルの遷移エネルギーと TE/TM 選択則の確認に有用である。電圧別の EAM 透過率や吸収から絶対強度を求める場合は、[EAM の吸収校正](#eam-の吸収校正)を参照する。

見る項目:

- absorption edge
- e1-hh1 / e1-lh1 の分離
- TE/TM absorption 比

### 3.4 実測 modal gain

最終的な絶対値校正に使う。

必要な追加情報:

- optical confinement factor `Gamma`
- internal loss `alpha_i`
- active volume
- 注入電流から carrier density への変換
- 温度
- waveguide mode の TE/TM 定義

材料ゲインへ戻して比較する場合:

```text
g_material = (g_modal + alpha_i) / Gamma
```

## 4. 最小限の校正パラメータ

最初から多くの自由度を持たせると、物理的に意味のある校正になりにくい。
初期段階では次に限定する。

```text
Eg_offset_well_eV
Eg_offset_barrier_eV
qc
broadening_eV
gain_scale_cm
```

校正 JSON では次のように指定する。
O-band 用と C-band 用のサンプルが `calibrations/` に用意されている。

```json
{
  "name": "ingaasp_oband_example",
  "description": "Example only; not calibrated to measured data.",
  "band": {
    "qc": 0.4,
    "Eg_offset_well_eV": 0.0,
    "Eg_offset_barrier_eV": 0.0
  },
  "gain": {
    "broadening_eV": 0.03,
    "line_shape": "lorentzian",
    "gain_scale_cm": 2400.0
  }
}
```

実行例:

```bash
uv run python -B src/MQWGainDesign.py \
  --calibration calibrations/ingaasp_oband_example.json \
  --carrier-density-cm3 2e18 \
  --out-json out/gain_calibrated.json \
  --out-csv out/gain_calibrated.csv \
  --plot out/gain_calibrated.png
```

CLI 引数で同じ値を明示した場合は、CLI が校正ファイルより優先される。

```bash
uv run python -B src/MQWGainDesign.py \
  --calibration calibrations/ingaasp_oband_example.json \
  --gain-scale-cm 3000
```

この場合、`gain_scale_cm` は校正ファイル中の値ではなく `3000` が使われる。
適用された値と CLI override の有無は、出力 JSON の `calibration` に保存される。

`MQWGainSweep.py` でも同じ校正ファイルを使用できる。

```bash
uv run python -B src/MQWGainSweep.py \
  --calibration calibrations/ingaasp_oband_example.json \
  --sweep qc \
  --values 0.35,0.40,0.45 \
  --out-json out/gain_sweep_qc.json \
  --out-csv out/gain_sweep_qc.csv \
  --plot out/gain_sweep_qc_peak.png \
  --spectra-csv out/gain_sweep_qc_spectra.csv \
  --spectra-plot out/gain_sweep_qc_spectra.png
```

`--sweep qc` と `--sweep broadening-eV` では、sweep 値が校正ファイルや CLI の固定値より優先される。
sweep JSON には、校正ファイル由来の base 設定と、sweep 対象がどの校正フィールドを上書きしているかが保存される。

必要になった場合だけ追加する候補:

```text
ac_scale
av_scale
b_scale
gamma_scale
effective_well_width_nm
effective_barrier_width_nm
```

## 5. ずれ方ごとの診断

### 5.1 peak wavelength が全体にずれる

優先して確認するもの:

1. `Eg` モデル
2. 井戸組成
3. 実効井戸幅
4. `qc`

### 5.2 井戸幅依存性が合わない

優先して確認するもの:

1. 電子有効質量
2. HH/LH 有効質量
3. band offset
4. 有限井戸境界条件

### 5.3 TE/TM 比が合わない

優先して確認するもの:

1. ひずみ符号
2. `b_eV`
3. Luttinger parameter
4. valence band mixing

### 5.4 peak 幅が合わない

優先して確認するもの:

1. `broadening_eV`
2. `line_shape`
3. 温度
4. carrier density

### 5.5 peak 高さだけが合わない

最後に確認するもの:

1. `gain_scale_cm`
2. optical confinement factor
3. internal loss
4. active volume
5. carrier density 換算

## 6. 推奨する校正ログ

校正ごとに、最低限以下を記録する。

```text
date
reference_data
material_family
wells
well_nm
barrier_nm
well_composition
barrier_composition
well_strain
barrier_strain
temperature_K
carrier_density_cm3
qc
broadening_eV
line_shape
gain_scale_cm
peak_TE_gain_cm-1
peak_TE_wavelength_nm
peak_TM_gain_cm-1
peak_TM_wavelength_nm
notes
```

将来的には、このログを CSV または JSON として保存し、校正セットを再利用できるようにする。

## 7. 基本方針

校正の順序は次を守る。

```text
遷移波長 -> 井戸幅依存性 -> ひずみ依存性 / TE-TM -> スペクトル幅 -> 絶対ゲイン
```

`gain_scale_cm` は最後に触る。
最初から `gain_scale_cm` で合わせると、バンドギャップ、band offset、ひずみ、線幅の誤差をすべて吸収してしまい、他条件への外挿性が落ちる。
