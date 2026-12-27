# MQW EAM の物理モデルと計算実装

[MQWEAMDesign.py](../src/MQWEAMDesign.py) は 300 K、弱い入射光、低注入を仮定して TE/TM 吸収スペクトルを計算する。成長方向の電界によって電子と正孔のエネルギー、空間分布、光学遷移強度が変化する。これが計算の対象とする量子閉じ込めシュタルク効果（QCSE）である。[Miller ほかの実験と理論](https://doi.org/10.1103/PhysRevB.32.1043)

[校正後の動作点を再現](../README.md#bowers-構造の動作点を再現する) · [−4 V の計算例](#電圧から-eril-までの計算例) · [Bowers 構造の結果と比較図](../EAM_design.md) · [縦軸とデバイス指標](#縦軸とデバイス指標) · [出力ファイルの読み方](#出力ファイルと確認手順)

## 計算の流れとソルバーの選択

1. [設計入力](design_input.md) を [BasicMQWDesign.py](../src/BasicMQWDesign.py) で材料定数に変換する。四元混晶のギャップ補正、ひずみシフト、バンドオフセットを適用し、[kp_solver.py](../src/kp_solver.py) の `build_profile_from_design` で井戸・障壁・SCH を格子に展開する。
2. [eam_junction.py](../src/eam_junction.py) と [MQWEAMDesign.py](../src/MQWEAMDesign.py) で電圧を MQW 平均電界に変換する。平均電界を直接指定する場合は電圧換算を省く。
3. 以下のいずれかの方法で波動関数と偏光別吸収を計算する。各電界で波長グリッドに 1300 nm を含め、同じ波長で吸収を比較する。
4. [光学遷移の補正と線幅](#光学遷移の補正と線幅の使い分け)を含む校正 JSON を指定した場合は、手順 3 の吸収をその条件で計算する。最後に吸収倍率で cm⁻¹ に換算し、光モードの閉じ込め係数と長さから伝搬損失を求める。
5. [デバイス指標](#縦軸とデバイス指標)では駆動両端の伝搬損失の差を ER とする。設計 IL には指定した固定損失を加える。図4 と比較する参照 IL は別途出力できる。

| 項目 | `--solver open` | `--solver confined` |
|---|---|---|
| 主な用途 | Bowers 構造の電圧掃引、高電界での流出 | 一様電界の比較、低電界の閉じ込め準位 |
| 成長方向 | 全 MQW の両端に SCH の解析解を接続 | SCH を指定した場合は SCH まで含めた有限領域 |
| 電界 | MQW 平均を保ち、各層の電束密度を一定とする | 全領域で一様 |
| 面内分散 | 井戸内質量で近似した HH・LH 独立の放物線 | 各面内波数で 2 成分の HH–LH 混合を計算 |
| 吸収 | 各井戸に射影したスペクトル関数を積分。準束縛状態と連続状態を含む | 局在基準を満たす電子・正孔状態の組を積算 |
| 準位の診断 | 面内波数ゼロの e1・HH1 の複素極、脱出幅、寿命 | 固有値、井戸内・端部の確率、遷移強度 |

`--inp-doping-cm3` 使用時の既定は `open`、その他の既定は `confined`。両手法では境界条件、電界分布、面内分散、光学遷移の積算方法も異なる。両者の差からトンネル脱出だけの寄与を取り出すことはできない。

## 電圧から層別電界への換算

座標の正方向は n 側から p 側へ向かう成長方向とする。$V=V_p-V_n$ なので逆バイアスは負、電界 $F=-d\phi/dz$ は正となる。平均電界の分母は両端の障壁を含む MQW 厚で、SCH の電圧降下は分子から除く。

### InP の空乏近似

Bowers 構造の `--inp-doping-cm3 3e18 1e18` は [Tang、Peters、Bowers の Fig. 1](https://escholarship.org/content/qt1h8743cw/qt1h8743cw.pdf#page=3) の SCH 隣接部を、n 側 $N_D=3\times10^{18}$、p 側 $N_A=10^{18}$ cm⁻³ の一様な InP で近似する。300 K で完全電離、暗状態、SCH と MQW に正味電荷なしと仮定する。InP の $E_g=1.344$ eV、$N_c=5.7\times10^{17}$、$N_v=1.1\times10^{19}$ cm⁻³ と規格化 Fermi–Dirac 積分を使う。$F_{1/2}(\eta_n)=N_D/N_c$、$F_{1/2}(\eta_p)=N_A/N_v$ を反転すると、$V_{\rm bi}=E_g/q+(k_BT/q)(\eta_n+\eta_p)=1.370815$ V となる。ここで $E_g/q$ はギャップの電圧換算値である。[InP の状態密度定数、Lim 表 3.5](https://hdl.handle.net/2027.42/176595)

各層の絶対誘電率を $\epsilon_j$、膜厚を $d_j$、電気素量を $q$ とする。SI 単位に変換して次式の正の根である電束密度 $D$ を求める。第 1 項は両側 SCH、井戸、両端を含む障壁の電圧降下、第 2 項は両側 InP 内の三角形の電界分布を積分した電圧降下である。

$$
V_{\rm bi}-V = D\sum_{j\in i}\frac{d_j}{\epsilon_j}
 + \frac{D^2}{2 q\epsilon_{\rm InP}}\left(\frac{1}{N_D}+\frac{1}{N_A}\right),
\qquad
F_j=\frac{D}{\epsilon_j},\quad
\bar F_{\rm MQW}=\frac{\sum_{j\in\mathrm{MQW}}d_j F_j}{\sum_{j\in\mathrm{MQW}}d_j}.
$$

−4 V での電圧降下は MQW 2.3783 V、両側 SCH 2.9054 V、InP 空乏層 0.0871 V。MQW 平均は 127.87 kV/cm、井戸は 125.78 kV/cm、障壁は 130.76 kV/cm になる。0 V でも MQW 平均電界は 33.03 kV/cm ある。開放境界では、この平均値から $D$ 一定となるよう層別電界を復元し、電子と正孔のポテンシャルに反映する。外部の電界表も同じ平均値の定義で入力する。背景ドーピング、界面電荷、光生成キャリアの遮蔽、直列抵抗、RF 電圧分配は含まない。[電圧換算の実装](../src/eam_junction.py)

Bowers 構造では井戸 108 nm、障壁 78 nm なので、$\bar F_{\rm MQW}=(108 F_{\rm well}+78 F_{\rm barrier})/186$ である。表の電界の単位は kV/cm で、計算結果の `fields_by_layer.csv` から読み取れる。

| 印加電圧 [V] | MQW 平均 | 井戸 | 障壁 | SCH |
|---:|---:|---:|---:|---:|
| 0 | 33.03 | 32.49 | 33.78 | 33.36 |
| −2.9 | 102.01 | 100.35 | 104.32 | 103.02 |
| −4.0 | 127.87 | 125.78 | 130.76 | 129.13 |
| −5.1 | 153.56 | 151.05 | 157.03 | 155.07 |
| −6.0 | 174.45 | 171.60 | 178.40 | 176.18 |

### 外部の換算表・簡易換算・直接指定

- `--vf-csv` は `voltage_V,field_kV_cm` の 2 列を線形補間する。表の範囲外は未評価になる。電圧値の重複は認めない。
- `--vbi-V` と `--depletion-nm` は $\bar F_{\rm MQW}[\mathrm{kV/cm}]=10^4(V_{\rm bi}-V)/d_{\rm eff}[\mathrm{nm}]$ を使う。内蔵電位 1 V、有効厚 400 nm の例では 0 V で 25 kV/cm、−1.5 V で 62.5 kV/cm になる。
- `--fields-kv-cm` は符号付きの MQW 平均電界を直接与える。0 kV/cm は静電ポテンシャルの傾きがない状態を指定する。

`open` はどの入力方法でも、格子上で $F(z)\propto 1/\epsilon(z)$ とし、MQW 内平均が指定値になるように規格化する。`confined` と `--inp-doping-cm3` を併用した場合、`fields_by_layer.csv` は電圧換算に使った層別電界を示し、実際に波動関数へ与える電界は MQW 平均で一様となる。

### 共通のエネルギー基準

材料とひずみから得た局所ギャップを $E_{g,j}(z)$ とする。電子のポテンシャルは無電界で $U_e^0=q_c(E_{g,\rm HH}-\min_z E_{g,\rm HH})$ と置く。電界を kV/cm、位置を nm、エネルギーを eV で表すと

$$
U_e(z)=U_e^0(z)+10^{-4}\int^z F(z')\,dz'+C,\qquad
U_{h,j}(z)=E_{g,j}(z)-U_e(z),\quad j\in\{\mathrm{HH},\mathrm{LH}\}.
$$

`open` では電界による電子のエネルギーシフトが MQW 内平均でゼロになるよう $C$ を選ぶ。`confined` では積層中心を原点に $10^{-4}Fz$ を加える。電子と正孔の固有エネルギーの**和**が光学遷移に対応し、基準の定数 $C$ は相殺される。単一粒子のエネルギーが負でも、この基準での値として解釈する。

## 開放境界での準束縛状態とトンネル脱出

### 全井戸での複素エネルギーと波動関数

[開放境界ソルバー](../src/eam_open.py) は、全 MQW の位置依存質量ハミルトニアンをセル中心で差分化し、界面で $\psi$ と $(1/m)\partial_z\psi$ を接続する。両端障壁の外側は、SCH の線形ポテンシャルがそのまま続くと仮定する。外向きにポテンシャルが上昇する側は減衰する Airy 関数 Ai、下降する側は外向きの Bi + i Ai を用い、対数微分を端の自己エネルギー $\Sigma$ に変換する。無電界では減衰波または外向き平面波を使う。SCH 指定がない構造では外側の障壁材料を延長する。実際の SCH と InP の境界からの再反射は含めない。[複素エネルギーによる MQW 共鳴の解析、Wagner & Mizuta](https://eprints.soton.ac.uk/266240/1/paper_17.pdf)

$$
G^R(E)=[E-H-\Sigma_L(E)-\Sigma_R(E)]^{-1},\qquad
E_{\rm pole}=E_r-i\Gamma_{\rm esc}/2,\qquad
\tau_{\rm esc}=\hbar/\Gamma_{\rm esc}.
$$

面内波数ゼロで各井戸の局所基底状態 $u$ から探索を始め、$1/(u^T G^R u)$ の複素零点を求める。極での $G^R u$ の方向から e1 と HH1 の複素包絡関数を得る。外向き共鳴の規格化は有限の MQW 内で $\int_{\rm MQW}|\psi|^2 dz=1$ と定義する。寿命は共鳴の確率がトンネル流出によって減衰する時定数である。散乱、再捕獲、再結合や電極までの走行は含まない。計算上の幅が 10⁻¹¹ eV 以下の場合は寿命を空欄とする。弱電界の結合した井戸では複数の初期状態から同じ極に収束し得る。井戸番号は探索の起点を表す。

例えば −4 V の第 6 井戸の e1 では $\Gamma_{\rm esc}=1.444$ meV、$\hbar\simeq0.6582$ meV·ps から $\tau_{\rm esc}\simeq0.456$ ps となる。12 井戸の寿命の中央値 0.345 ps とは集計範囲が異なる。`poles.csv` の `pair_escape_fwhm_meV` は同じ井戸から探索した e1 と HH1 の脱出幅の和である。吸収スペクトルのピークに対する実測 FWHM とは区別する。

### 準束縛状態と連続状態から吸収を積算する

`OpenBand.spectral` は、井戸 $w$ に射影した遅延グリーン関数から、電子・重い正孔（HH）・軽い正孔（LH）のスペクトル関数 $-\operatorname{Im}G^R_{b,w}/\pi$ を求める。各井戸の局所的な遷移を表すため、井戸内の正規直交余弦基底 8 個に射影する。全 MQW の伝搬は残し、異なる井戸の光学強度を加算する。井戸間の光学振幅の干渉は省く。

残余ガウス幅の分散を電子・正孔に半分ずつ配分し、平滑化後のスペクトル行列を $\mathcal A_{b,w}$ と書く。数値積分では積分路を複素エネルギーの上半面へずらし、その変位をガウス核側で補正する。正孔帯 $j$ との結合スペクトルを

$$
P_{j,w}(E)=\int dE'\,\operatorname{Tr}\left[
\mathcal A_{e,w}(E')\,\mathcal A_{j,w}(E-E')\right]
$$

と定義する。$E=hc/\lambda$、$\beta_j=(\hbar^2/2)(1/m_{e,xy}+1/m_{j,xy})$ とし、$E_b$ を励起子束縛エネルギー、$W_X$ を等価幅とする。実装では $E_b$ と $W_X$ を meV から eV に換算する。従来の `--exciton-model fixed` での偏光 $p$ の相対吸収は [`open_spectrum`](../src/eam_open.py) で次のように求める。

$$
A_p(E)=\frac{1}{d_{\rm wells}}\sum_{w,j} s_{p,j}
\left[
\int_0^{k_{\max}} k_t\, P_{j,w}(E-\beta_j k_t^2)\,dk_t
+\frac{W_X}{2\beta_j}P_{j,w}(E+E_b)
\right].
$$

- $d_{\rm wells}$ は全井戸の厚さ。偏光係数 $(s_{p,\rm HH},s_{p,\rm LH})$ は TE で $(1,1/3)$、TM で $(0,4/3)$。
- 第 1 項は両モデルに共通する連続吸収で、面内運動を台形則で積分する。`fixed` の第 2 項は励起子の現象論的な近似で、結合スペクトルを低エネルギー側へ $E_b$ だけずらす。電界とともに $P$ は変わるが、$E_b$、$W_X$、残余ガウス幅は各掃引中一定である。
- `fixed` では `poles.csv` に記録する e1・HH1 は代表的な共鳴の診断に使う。吸収計算は LH や単一の極に分離しにくい連続状態も含む。トンネル脱出幅は $G^R$ に入っているので、追加の寿命幅は重ねない。

| 引数 | 既定値 | 用途 |
|---|---:|---|
| `--exciton-model` | `fixed` | `open` では `variational` を指定して電界依存の 1s 励起子を計算できる |
| `--binding-meV` | 7 meV | `fixed` 専用。励起子項のエネルギーシフト $E_b$ |
| `--exciton-weight-meV` | 10 meV | `fixed` 専用。励起子項の等価幅 $W_X$。0 でこの項だけを除く |
| `--fwhm-meV` | 12 meV | ガウス型の半値全幅。遷移での標準偏差は $\mathrm{FWHM}/\sqrt{8\ln 2}$ |

### 電界依存の直接励起子

`--solver open --exciton-model variational` は、各井戸の e1–HH1 の **1s 直接励起子**を TE に加える。[実装](../src/eam_exciton.py)では、上式の連続吸収（第 1 項）を HH・LH ともに残し、固定値の第 2 項を下記の共鳴に置き換える。TM は LH の連続吸収のみとなる。LH や高い準位の独立した励起子線は扱わない。AlGaInAs/InP の EAM で連続吸収と励起子を分けて評価した例として [Photonics 9, 564 の式 (5)〜(8) と図 4](https://www.mdpi.com/2304-6732/9/8/564) がある。

#### 1. 束縛エネルギーと半径

[Tütken ほかの InGaAs/InP・InGaAs/InGaAsP MQW の変分法](https://bdt.semi.ac.cn/download/0.3792671956473551.pdf#page=2)を参考に、電界ごとに求めた成長方向の波動関数と面内の相対運動を分離する。井戸 $w$ を起点とする e1 と HH1 の極の包絡関数を、それぞれ井戸と左右の障壁の半分ずつを含む 1 周期で再規格化し、$u_e,u_h$ とする。外向き波の遠方の裾を局所的な束縛状態の確率に含めないための近似である。保存する `wavefunctions.npz` の規格化は従来どおり MQW 全域である。

$$
\Psi_w(z_e,z_h,\rho)=u_e(z_e)u_h(z_h)\phi_a(\rho),\qquad
\phi_a(\rho)=\sqrt{\frac{2}{\pi a^2}}e^{-\rho/a}.
$$

$\rho$ は面内の電子・正孔間距離、$a$ は試行半径。井戸の面内換算質量 $\mu$ と静的比誘電率 $\epsilon_r$ を用い、$\beta=\hbar^2/(2\mu)$、$g=e^2/(4\pi\epsilon_0\epsilon_r)$ とする。クーロン引力を成長方向の確率密度で平均し、二次元フーリエ変換で次式を得る。角括弧は $|u_e|^2|u_h|^2$ による平均で、$q$ は面内波数である。

$$
\mathcal E_w(a)=\frac{\beta}{a^2}
-g\int_0^\infty
\frac{\langle\exp(-q|z_e-z_h|)\rangle_w}
     {[1+(qa/2)^2]^{3/2}}\,dq,\qquad
E_{b,w}=-\min_{a>0}\mathcal E_w(a),\qquad
E_{X,w}=\operatorname{Re}(E_{e1,w}+E_{HH1,w})-E_{b,w}.
$$

格子上の両確率の相互相関から $|z_e-z_h|$ の分布を求め、$q=(2g/\beta)\tan\theta$ と置き、64 点の Gauss–Legendre 積分と一次元最小化を使う。電子・正孔を同一平面に閉じ込めた極限では $a=\beta/g$、$E_b=g^2/\beta$ を再現する。Bowers 入力では $\epsilon_r=13.664$、0 V の平均半径は 19.77 nm、−5.1 V では 24.04 nm である。誘電率の界面差による鏡像電荷と、引力による $u_e,u_h$ 自体の再配置は含めない。

#### 2. 振動子強度と共鳴面積

[Sivalertporn ほかの式 (26)](https://arxiv.org/pdf/1111.4911#page=5) に基づき、Bloch 双極子を一定と仮定する。電子・正孔の座標が一致するときの振幅から、振動子強度に比例する量 $S_w$ を求める。光学積分は連続吸収と同じく井戸内だけで行う。$E_{\rm ref}$ は井戸材料のひずみ込み HH ギャップで、電界に依存しない。

$$
I_w=\int_{\rm well\ w}u_e(z)u_h(z)\,dz,\qquad
S_w=\frac{E_{X,w}}{E_{\rm ref}}|I_w|^2\,\frac{2}{\pi a_w^2}.
$$

`oscillator_proxy_nm2_inv` は $S_w$ [nm⁻²]。絶対振動子強度に必要な Bloch 双極子の大きさは省いた。`oscillator_relative` は各点の井戸平均を、評価済みのうち MQW 平均電界の絶対値が最小の点の井戸平均で割った値である。0 V を含む Bowers 構造の掃引では **0 V（33.03 kV/cm）** が基準になる。掃引範囲が異なる場合は `reference_field_kV_cm` を確認する。光モードの閉じ込め係数 24% はこの式に含めない。

#### 3. 電界解離と線形状

[Sivalertporn ほかの式 (28) 直後のトンネル寿命](https://arxiv.org/pdf/1111.4911#page=10)に倣い、電子または正孔が先に井戸から出ると対が解離すると近似する。各電界で得た複素極の全幅から解離率と寿命を求める。$\hbar=0.658212$ meV·ps であり、両幅が数値分解能以下なら計算上の率は 0、寿命は空欄とする。

$$
\Gamma_{{\rm dis},w}=\Gamma_{e1,w}+\Gamma_{HH1,w},\qquad
k_{{\rm dis},w}=\Gamma_{{\rm dis},w}/\hbar,\qquad
\tau_{{\rm dis},w}=1/k_{{\rm dis},w}.
$$

残余ガウス標準偏差 $\sigma$ とトンネル解離のローレンツ半値半幅 $\Gamma_{\rm dis}/2$ から、エネルギー積分が 1 の Voigt 関数 $V$ を作る。実装は幅と光子エネルギーを eV に統一する。

$$
A_{\rm TE}(E)=A_{\rm TE}^{\rm cont}(E)
+\frac{2\pi}{d_{\rm wells}}\sum_w S_w\,
V(E-E_{X,w},\sigma,\Gamma_{{\rm dis},w}/2).
$$

$2\pi$ は二次元の状態和 $d^2k/(2\pi)^2$ を連続吸収の $k\,dk$ の規格化にそろえる係数。励起子線は極の実部から独立に組み立てるので、解離幅を一度だけ与える。幅が大きいと同じ面積でもピークは低く、裾は大きくなる。連続吸収には既に流出が含まれる。追加の寿命幅や生存確率は掛けない。

**適用範囲。** 文献から採用したのは計算方法である。[Sivalertporn ほか](https://doi.org/10.1103/PhysRevB.85.045207) の対象は異なる材料の結合井戸で、Bowers 構造の高電界側は同論文が計算した 100 kV/cm を超える。独立脱出近似はクーロン相関を含む二粒子の複素極、熱解離、散乱、再捕獲を解いていない。$\Gamma_{\rm dis}/E_b\gtrsim 1$ は孤立した共鳴としての扱いに注意する目安で、解離確率や消滅条件ではない。弱電界で複数の探索が同じ極に収束する場合も、井戸ごとの独立な直接遷移という近似に限界がある。連続状態のクーロン増強、井戸間の光学干渉、障壁・SCH のバルク Franz–Keldysh 吸収は省略した。[Bowers 構造での感度](../EAM_design.md#どの電圧対を比較するか) · [量子井戸とバルクの電界吸収](https://doi.org/10.1103/PhysRevB.33.6976)

### 光学遷移の補正と線幅の使い分け

[5 波長の同時校正](calibration_guideline.md#5-波長による吸収端と線幅の同時校正)では、上の連続吸収と直接励起子の両方に共通のエネルギー補正 $\Delta E$ と残余ガウス幅 $W$ を適用する。光子エネルギー $E$ での評価は、元の遷移に対し $E-\Delta E$ で吸収を評価することに相当する。正の補正は共鳴を短波長側に移す。

$$
E^{\rm opt}_{X,w}=\operatorname{Re}(E_{e1,w}+E_{HH1,w})-E_{b,w}+\Delta E,
\qquad
\sigma=W/\sqrt{8\ln 2}.
$$

`unshifted_exciton_eV` は補正前の $E_{X,w}$、`exciton_eV` と `exciton_nm` は補正後の線中心である。振動子強度 $S_w$ には補正前のエネルギーを用いる。線中心と幅を動かしても、各励起子の積分面積、単一粒子の極、波動関数、束縛エネルギー、トンネル脱出幅は保持する。

| 量 | 12 井戸での値 | 適用箇所 |
|---|---|---|
| 四元混晶補正 $C_0$ | −1.17065313 eV | 各材料の無ひずみギャップに $C_0 x_{\rm Al}y_{\rm Ga}z_{\rm In}$ を加算。ポテンシャルと波動関数に影響する |
| 光学遷移の補正 $\Delta E$ | +2.633 meV | スペクトルのエネルギー軸。全井戸・全電圧に共通 |
| 残余ガウス幅 $W$ | 5 波長校正は 29.780 meV、未校正の既定は 12 meV | 励起子の Voigt 線と連続吸収の広がり。校正用の入力スペクトルだけは 8 meV で生成する |
| ローレンツ全幅 $\Gamma_{{\rm dis},w}$ | 電圧と井戸によって変わる | 電子と HH の脱出幅の和。Voigt 関数にはその半分を渡す |

残余ガウス幅には材料の不均一性、散乱、モデル化の誤差が重なり得る。29.780 meV をそのまま $\hbar/\tau$ に代入して解離寿命を推定することはできない。`variational` の直接励起子は TE の e1–HH1 だけであり、TM は連続吸収のみである。コードは光学補正と倍率を TM にも適用するが、図4 と照合したのは TE である。

## 縦軸とデバイス指標

厚さと長さは次のように使い分ける。電界の平均には MQW **186 nm**、材料吸収の規格化には井戸総厚 **108 nm**、光の伝搬損失には導波路方向の長さ **100 µm = 0.01 cm** を使う。井戸の光閉じ込め係数 $\Gamma_{\rm wells}$ は入力値で、電子・正孔の波動関数からは計算しない。

| 出力 | 未校正 | [絶対校正](calibration_guideline.md#eam-の吸収校正) 後 |
|---|---|---|
| `spectrum.csv` と `te_absorption.png` | 相対材料吸収 $A_p$ [a.u.] | $\alpha_p=$ `scale_cm` $\times A_p$ [cm⁻¹] |
| `field_1300nm.png` 上段 | 1300 nm の $A_{\rm TE}$ | 1300 nm の $\alpha_{\rm TE}$ |
| 同図下段。光閉じ込めと長さの指定時 | $\Gamma_{\rm wells} L A_{\rm TE}$ [a.u.·cm] | 設計 IL [dB]。固定損失が正の場合は伝搬損失も併記 |
| `summary.json` の `device` | ER・IL は `null` | 電圧対・閉じ込めがあれば dB/mm、さらに長さがあれば dB |

光パワーに対する背景損失係数 $\alpha_{\rm bg}$ [cm⁻¹] は `--background-loss-cm` で指定する。偏光 $p$ の素子内部の透過率と伝搬損失は

$$
T_p(V)=\exp\{-L[\Gamma_{\rm wells}\alpha_p(1300\,\mathrm{nm},V)+\alpha_{\rm bg}]\},
\qquad D_p(V)=-10\log_{10}T_p(V).
$$

固定損失 $C$ と設計 IL を次式で定義する。単位はいずれも dB。

$$
\begin{aligned}
C &= C_{\rm in}+C_{\rm out}+C_{\rm common},\\
IL_{\rm design,p}(V)&=D_p(V)+C,\\
IL_{\rm ref,TE}(V)&=D_{\rm TE}(V)+B_{\rm ref}.
\end{aligned}
$$

$C_{\rm in}$ は Si → III-V、$C_{\rm out}$ は III-V → Si の結合損失である。$C_{\rm common}$ はこの 2 項を除く固定損失。[設計入力](design_input.md#結合損失とその他の共通損失)の既定はすべて 0 dB とする。各項は入力値であり、テーパーのモード変換を解く計算は含まない。両端に同じ結合損失を指定した場合は 2 回分が入る。いずれも電圧や長さによらず、TE/TM に同じ値を使う。

| `field_1300nm.csv` の列 | `summary.json` での ON 時の値 | 含む損失 |
|---|---|---|
| `propagation_TE_loss_dB` | `device.TE.propagation_on_il_dB` | $D_{\rm TE}$。井戸吸収と長さに比例する背景損失 |
| `device_TE_loss_dB` | `device.TE.dB.on_il` | $D_{\rm TE}+C$。EPI 設計で使う IL |
| `reference_TE_IL_dB` | `device.TE.reference_on_il_dB` | $D_{\rm TE}+B_{\rm ref}$。`--report-reference-il` 指定時の文献比較専用 |

$B_{\rm ref}$ は参照 Si 導波路で規格化した図4の透過率から推定した共通損失である。5 波長校正では 4.976 dB、1300 nm 単独校正では 4.939 dB。入出力のテーパーや散乱などを含み得る。[文献比較の出力条件](calibration_guideline.md#eam-専用の校正ファイル)を満たす場合に、設計値 $C$ と独立に計算する。$C+B_{\rm ref}$ として加算しない。

| 指標 | 定義 | Bowers 構造の比較 |
|---|---|---|
| `dynamic_er` | $D_p(V_{\rm OFF})-D_p(V_{\rm ON})$。$V_{\rm ON/OFF}=V_{\rm DC}\pm V_{\rm pp}/2$ | ON −2.9 V、OFF −5.1 V |
| `static_er` | $D_p(-5\,\mathrm{V})-D_p(-0.75\,\mathrm{V})$ | DC と振幅の設定によらず電圧対は固定 |
| `on_il` | $D_p(V_{\rm ON})+C$ | −2.9 V での設計 IL。`dB_per_mm.on_il` は伝搬損失率のみ |

電圧に依存しない固定損失と背景損失は、ER の差分で相殺される。負の ER は指定した光 ON と OFF の透過率の大小が逆転したことを示す。`dynamic_er` は二つの定常解を使う準静的な推定で、高速アイ波形の応答は計算しない。[デバイス指標の実装](../src/MQWEAMDesign.py)

### 電圧から ER・IL までの計算例

[6 点の再現例](../README.md#bowers-構造の動作点を再現する)に `--report-reference-il` を追加し、−4 V を追う。以下は 5 波長で校正した 12 井戸の TE、1300 nm の値である。第 6 井戸の例、12 井戸で積算した吸収、導波路の損失の順に読む。

| 計算段階 | −4 V の値と計算方法 | 照合する出力 |
|---|---|---|
| 電圧分配 | 内蔵電位込みの 5.371 V のうち MQW に 2.378 V がかかる。186 nm で割ると平均 127.87 kV/cm | `fields_by_layer.csv` の `V_MQW`、`field_kV_cm` |
| 複素極 | 第 6 井戸で電子と HH の極の実部の和は 0.973185 eV。各脱出幅は 1.444、0.438 meV で合計 1.882 meV | `poles.csv` の `e1_hh1_eV`、`pair_escape_fwhm_meV` |
| 直接励起子 | 同じ井戸で束縛 4.161 meV を引くと 0.969024 eV。光学補正 +2.633 meV を加えた線中心は 0.971657 eV、1276.01 nm | `excitons.csv` の `unshifted_exciton_eV`、`exciton_eV`、`exciton_nm` |
| 吸収 | 12 井戸を足した TE の励起子寄与 0.00236437 と連続吸収 0.00043817 の和に倍率 380,122 cm⁻¹/a.u. を掛けると、約 1,065 cm⁻¹ | `exciton_summary.csv` の `TE_1300_au` と `field_1300nm.csv` の `alpha_TE_cm-1` |
| 伝搬と参照損失 | 井戸吸収を光閉じ込め 0.24、長さ 0.01 cm で換算すると伝搬損失 11.104 dB。共通損失 4.976 dB を加えた IL は 16.079 dB | `field_1300nm.csv` の `propagation_TE_loss_dB`、`reference_TE_IL_dB` |

表中の値は個別に丸めている。DC −4 V は駆動の中心で、ON は −2.9 V、OFF は −5.1 V である。背景損失を 0 としたとき、校正済みの値から直接計算すると

$$
\begin{aligned}
K &= (10/\ln 10)\times 0.24\times 0.01
   =0.0104231\ \mathrm{dB\,cm},\\
IL_{\rm ref,ON} &= B_{\rm ref}+K\alpha_{\rm ON}
   \simeq 4.976+0.0104231\times320.4=8.32\ \mathrm{dB},\\
ER &= K(\alpha_{\rm OFF}-\alpha_{\rm ON})
   \simeq 0.0104231(1792.8-320.4)=15.35\ \mathrm{dB}.
\end{aligned}
$$

設計 ON 時 IL は固定損失の既定値で 3.34 dB。入力 0.5 dB、出力 0.7 dB、その他 0 dB の例では 4.54 dB になる。どちらも参照 ON 時 IL は 8.32 dB、ER は 15.35 dB である。

`--max-il-db` に対する `device.TE.meets_target.on_il` は設計 IL で判定する。ER の目標から求める `minimum_length_um` は固定損失の影響を受けない。`il_at_minimum_length_db` はこの長さでの伝搬損失に $C$ を 1 回加えた値になる。相対吸収 [a.u.] には dB を加算せず、校正前の ER・IL は `null` のままである。

## 有限領域での閉じ込め状態

伝導帯は位置依存有効質量の一次元有限差分ハミルトニアンで解く。対角項には面内運動エネルギー $\hbar^2 k_t^2/(2m_{xy})$ も入る。価電子帯は HH と軽い正孔（LH）の 2 成分を扱い、$\gamma_2 k_t^2$ に比例する結合項で混合させる。全井戸の波動関数を同じ格子で解くため、障壁内への染み出しと井戸間の結合が計算に入る。既定の空間刻みは 0.1 nm、面内波数は 0–0.5 nm⁻¹ の 81 点である。[ハミルトニアンと固有値ソルバー](../src/kp_solver.py)

### 遷移の強さ

同じ面内波数の電子包絡関数と正孔状態の HH、LH 成分の重なりをそれぞれ $I_{\rm HH}$、$I_{\rm LH}$ とする。例えば $I_{\rm HH}=\int\psi_e^*(z)\psi_{h,\rm HH}(z)\,dz$ である。実装の相対遷移強度は

$$
S_{\rm TE}=|I_{\rm HH}|^2+\tfrac13|I_{\rm LH}|^2,\qquad
S_{\rm TM}=\tfrac43|I_{\rm LH}|^2.
$$

同じ電界でも HH 主体の遷移は TE に強く現れる。電界によって電子と正孔の分布が井戸の反対側へ寄ると、重なりが小さくなり、共鳴の高さも変わる。したがって固定波長での吸収変化には、共鳴の位置と強度の両方が効く。[偏光別遷移強度の実装](../src/eam.py)

### サブバンドの連続吸収と励起子共鳴

光子エネルギーは $E=hc/\lambda$ とする。偏光 $p$ の相対吸収のうち、面内運動によって連続的に分布する成分は、実装上は次の積分を台形則で評価したものである。

$$
A_{p,\rm cont}(E,F)=\frac{1}{d_{\rm wells}}
\sum_{ij}\int_0^{k_{\max}} k_t\,dk_t\;
S_{p,ij}(k_t,F)\,g_\sigma\!\left(E-E_{e,i}(k_t,F)-E_{h,j}(k_t,F)\right).
$$

$d_{\rm wells}$ は井戸厚の合計、$g_\sigma$ はエネルギー軸で面積 1 のガウス関数。和には各 $k_t$ で局在判定を通った状態対が入る。ここでの「連続」は面内波数に由来する。成長方向に障壁から逃げる電子の連続状態は別の物理である。

さらに各状態対について、$k_t=0$ の遷移端から束縛エネルギー $E_b$ だけ低い位置に 1s 励起子を近似する共鳴を加える。ピークの面積は、同じ状態対の偏光別強度、面内の換算質量から得る二次元結合状態密度に比例する係数、励起子の等価幅の積で決める。束縛エネルギーと線幅は掃引中一定で、電界依存性は各状態の準位、質量の期待値、波動関数の重なりから入る。既定値は試算用パラメータである。[吸収スペクトルの実装](../src/eam.py)

有限障壁では電子波動関数が障壁内に染み出す。現行の有限領域ソルバーはこの広がりを計算し、各状態について全井戸内の確率が **0.5 以上**、両端近傍（各端から通常の障壁厚の 1/4 まで）の合計確率が **0.05 未満**の状態を吸収計算に採用する。さらに $k_t=0$ で、採用状態の各井戸内確率を状態について合計する。この和がどれかの井戸で電子または正孔について 0.5 を下回ると、その動作点は未評価となる。この和は複数状態の和なので 1 を超えることもある。[局在判定と井戸ごとの集計](../src/eam.py)

### 一様電界での比較例

リポジトリのルートで次のコマンドを実行する。O 帯サンプルの井戸（In₀.₈₂₄₅Ga₀.₁₇₅₅As₀.₅₆₇P₀.₄₃₃）を 5.5 nm に設定し、10 nm の障壁と交互に配置する。井戸 5 層・障壁 6 層、MQW 総厚は 87.5 nm。ここでは電界を直接与えるため、接合の内蔵電位と空乏層厚は入力不要である。[元の設計入力](../tests/fixtures/ingaasp_oband_input.json)

```bash
uv run python -B src/MQWEAMDesign.py \
  --design-input tests/fixtures/ingaasp_oband_input.json \
  --solver confined --well-widths-nm 5.5 --fields-kv-cm 0 25 43.75 62.5 \
  --wavelength-min-nm 1260 --wavelength-max-nm 1360 --wavelength-points 201 \
  --out-dir out/eam_te_1260_1360
```

| MQW 内電界 [kV/cm] | 吸収端付近の TE 共鳴 [nm] | 1300 nm の TE 吸収 [a.u.] |
| ---: | ---: | ---: |
| 0 | 1292.5 | 0.03607 |
| 25 | 1293.5 | 0.03908 |
| 43.75 | 1295.5 | 0.04192 |
| 62.5 | 1298.5 | 0.04396 |

共鳴波長は CSV の 0.5 nm 刻みの点から、吸収端近傍の局所最大を読み取った値である。電界を 0 から 62.5 kV/cm に上げると共鳴は長波長側に 6 nm 動き、1300 nm での吸収は約 22% 増える。これは同一規格化での**材料吸収の変化率**であり、透過光パワーの消光比への換算には[絶対校正と導波路条件](#縦軸とデバイス指標)が必要になる。

## 数値収束と検証範囲

[5 波長校正](calibration_guideline.md#5-波長による吸収端と線幅の同時校正)では、校正用の畳み込みと、校正値で開放系を解き直した結果を 5 波長 × 77 電圧で照合した。参照 IL の最大差は 0.0001 dB 未満。一方、同じ 77 点で図4の 1300 nm の値に対する IL の誤差は RMS 0.70 dB である。前者は二つの計算手順の一致度、後者は実測曲線に対する再現性を示す。

以下の数値収束は**光学補正前、残余ガウス幅 12 meV** の結果である。[38 点の Bowers 計算](../README.md#38-点の電圧掃引と励起子の評価)は格子幅 0.025 nm、面内波数 0〜0.5 nm⁻¹ の 101 点、波長 1200〜1360 nm の 641 点とした。以下の比較では基準の値に対する相対変化を示す。

### 電界依存の 1s モデル

- **格子幅**を 0.025 nm から 0.0125 nm に半減して全 38 点を再計算した。1300 nm の TE 吸収は −2.9、−4、−5.1 V でそれぞれ +0.102%、−0.220%、−0.118%。ON–OFF の吸収差は 0.006976 から 0.006967 a.u. に変わり、変化率は −0.122%。どちらも 38 点中の最大は −5.30 V だった。
- **極の選択**に敏感なのは −5.5 V。第 3〜5 井戸の HH1 探索で収束先が変わり、各井戸の遷移エネルギーが約 1.2〜2.6 meV 動いた。この点では平均束縛エネルギーが −0.56%、平均振動子強度が −4.67%、平均解離幅が −4.10%、TE 吸収が −3.16% 変わった。残りの 37 点の TE 吸収の最大変化は 0.322%。
- **クーロン積分と接続面**は 0、−1.25、−1.5、−2.9、−4、−5.1、−5.3、−5.5、−6 V で確認した。積分点数を 64 から 128 に増やしたときの TE 吸収変化は 0.000002% 未満、接続面を SCH 内に 5 nm 移した場合は 0.030% 未満だった。
- **局所規格化の仮定**を変え、井戸と両隣の障壁各 3 nm から、井戸と両隣の障壁各 6 nm に計算範囲を広げると、ON–OFF の吸収差は 0.006176 a.u.（−11.5%）となった。これは局所状態の定義に対する感度で、格子の離散化誤差とは分けて扱う。

### 従来の固定値モデル

以下の表は、比較用の `fixed` で 0、−2.9、−4、−5.1、−6 V の 5 点について、条件を一つずつ変えたときの 1300 nm の TE 吸収の最大相対変化である。

| 変更した数値条件 | 最大変化 |
|---|---:|
| 成長方向の格子幅 0.025 → 0.0125 nm | 0.036% |
| 両端の接続面を SCH 内へ 5 nm 移動 | 0.00031% 以下 |
| 井戸ごとの射影基底 8 → 12 個 | 0.049% 以下 |
| 単一粒子のエネルギー窓の片幅 0.32 → 0.45 eV | 0.00001% 以下 |
| 単一粒子のガウス標準偏差あたりの標本数 3 → 5 | 0.0011% 以下 |
| 面内波数の点数 101 → 201 | 0.039% 以下 |

格子細分化による井戸平均脱出幅の変化は、5 点の最大値で電子が約 0.26%、HH が約 0.94% だった。表のエネルギー窓、射影基底数、標本数、接続位置は `open_spectrum` の引数である。これらは同じ物理モデルの数値収束を評価する量で、実デバイスに対する誤差には材料組成、電圧分配、励起子、光モードの不確かさも含まれる。

### 動作点の判定

- 電圧指定で −5 V を含めた場合、`open` では両側の SCH があれば接続面を最大 5 nm 移動する。`confined` では両端の障壁を 25% 厚くして再計算する。どちらかの偏光で 1300 nm の吸収の相対変化が 10% を超える、または再計算で局在条件を失うと未評価になる。
- V–F 表や吸収校正範囲の外にある点は評価しない。`points[].status` を確認する。未評価の値と吸収ゼロを区別する。
- [自動テスト](../tests/test_eam.py)では単一有限井戸の無電界解と外向き流束、二次元 1s の解析解、Bowers 構造の電圧収支・波動関数の規格化・励起子の電界依存性、有限領域での対称性、ER の符号と長さ依存性を確認している。校正では既知のガウス線から 1300 nm を除外し、真のエネルギー補正・全幅と除外した波長での吸収を復元できることも確認している。

## 出力ファイルと確認手順

[6 点の再現例](../README.md#bowers-構造の動作点を再現する)は `out/eam_bowers_epi/`、[5 波長校正後の 77 点](../README.md#保存した校正値で全電圧を再計算する)は `out/algainas_eam_1300_bowers_multispectral/calibrated/` に出力する。`summary.json` で `unit`、`solver.edge_shift_meV`、`solver.fwhm_meV`、`calibration`、評価できた電圧と `voltage_pairs_V` を確認し、異なる計算条件の CSV を混ぜないようにする。

[未校正の 38 点掃引](../README.md#38-点の電圧掃引と励起子の評価)の出力先は `out/algainas_eam_1300_bowers_exciton/`。従来の固定値モデルは `out/algainas_eam_1300_bowers_open/` に分けた。井戸幅掃引では `candidate_1/` などに候補ごとの結果が入り、`candidates.csv` の `TE_on_il_dB` が設計 IL、`TE_propagation_on_il_dB` が伝搬損失、`fixed_loss_dB` が固定損失となる。

| ファイル | 読み取れる量 |
|---|---|
| `summary.json` | `settings` は実行時設定、`design` は材料と構造、`points` は各電圧の計算状態・準位・吸収。`voltage_pairs_V` は差分の電圧対、`delta_absorption_at_1300` は OFF から ON の吸収を引いた値 |
| `fields_by_layer.csv` | `--inp-doping-cm3` 使用時の電界と電圧降下、両側の空乏層幅 |
| `spectrum.csv`、`te_absorption.png` | 評価できた電圧・電界での TE/TM スペクトルと TE の図 |
| `field_1300nm.csv`、`field_1300nm.png` | 1300 nm の TE 吸収と電界。電圧を指定していない場合は電圧列が空欄 |
| `poles.csv` | `open` の井戸別 e1・HH1 の極の実部、脱出幅、寿命、当該井戸内の重み。`e1_hh1_eV` は励起子補正前の両極の実部の和 |
| `excitons.csv` | `variational` の評価済み井戸ごとの束縛エネルギー、半径、共鳴位置、重なり、振動子強度の比例量、解離幅・率・寿命、1300 nm の励起子寄与 |
| `exciton_summary.csv` | 各電界での井戸平均、寿命の中央値、基準電界と振動子強度比、解離幅が束縛エネルギー以上の井戸数、1300 nm の TE 吸収の内訳。両励起子 CSV の吸収は光学遷移の補正と線幅を反映した倍率適用前の a.u.。全体の `TE_1300_au` に `scale_cm` を掛けると井戸吸収係数となる |
| `wavefunctions.npz` | `open` で `--save-wavefunctions` 指定時の複素配列 `electron`、`hh`。軸は `field_kV_cm` 昇順、n 側からの井戸順、`z_nm` 順 |

隣接する電界での状態の対応づけには、波動関数の重なりの絶対値二乗を使う。`previous_index` と `overlap_squared` は診断用で、吸収値の決定には使わない。[状態追跡の実装](../src/eam.py)

### 第 6 井戸の複素波動関数を読む

次の例は [38 点の掃引](../README.md#38-点の電圧掃引と励起子の評価)に `--save-wavefunctions` を付けて実行した場合に使える。`poles.csv` の井戸番号は 1 始まり、NumPy 配列は 0 始まりである。NPZ には電界を軸として保存するため、対応する動作点を `summary.json` から選ぶ。座標原点は SCH を含む積層の中央、保存範囲は MQW 内である。

```python
import json
from pathlib import Path

import numpy as np

root = Path("out/algainas_eam_1300_bowers_exciton")
summary = json.loads((root / "summary.json").read_text())
point = next(p for p in summary["points"] if p["voltage_V"] == -4.0)
assert point["status"] == "evaluated"
with np.load(root / "wavefunctions.npz") as data:
    (i,) = np.flatnonzero(np.isclose(data["field_kV_cm"], point["field_kV_cm"]))
    z = data["z_nm"]
    dz = z[1] - z[0]
    x = z - z[0] + dz / 2  # n 側の MQW 端からの距離 [nm]
    for band in ("electron", "hh"):
        density = np.abs(data[band][i, 5]) ** 2
        inside = (x >= 81) & (x < 90)
        print(band, dz * density.sum(), dz * density[inside].sum())
```

全域の積分はそれぞれ 1、対象井戸内の積分は電子で約 0.734、重い正孔で約 0.718 になる。81〜90 nm はこの構造の第 6 井戸の範囲であり、膜厚を変えた場合は積層から求め直す。

[設計資料の比較図](../EAM_design.md#2-1300-nm-での電圧応答)は固定値モデルとの比較や井戸別の寿命の集計を含む。`exciton_response.png`、`line_sensitivity.csv`、`convergence.csv`、従来の `bias_summary.csv`、`bias_response.png`、`wavefunctions.png` は追加集計で、通常の CLI で生成するファイルは上表のとおりである。
