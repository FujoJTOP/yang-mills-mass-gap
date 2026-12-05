# C2ATTACK-44 · `(P)` 的口径核对：`ψ` 是 `−∂_β log Z_β`（**不是** `−(1/β)log(2πρ_m)`）；密度比引理是**值形**，不是 `(P)`

> goal `goal-77d839a8`（C 链 · C-2 · `(G)` 的充分输入 `(P)`/`(FL)`）· 第 1 轮 · 2026-11-30
> 状态: **`[T]`**（§2 恒等式 `Z_β ∝ −P_m'/sinθ`；§3 SU(2) 移植引理 `Z(π−s) ≥ e^{−2βcos s}Z(s)`；§4 口径判定；§5 两处更正的逻辑）· **`[T]` 更正**（`C2ATTACK-28` §4.1、`C2ATTACK-25` §1.1 末句的「`(P) ⟺ 值形`」）· **`[U]`**（`(P)` 本体、`(G)`、`(C_deriv)`、`(NC)_1D`、C-2）
> 前置: `docs/C2ATTACK-13.md` §1.3、`docs/C2ATTACK-18.md` §1.1/§2.1、`docs/C2ATTACK-19.md` §1.1、`docs/C2ATTACK-21.md` §3.1/§3.4、`docs/C2ATTACK-25.md` §1.1/§1.2/§2.4、`docs/C2ATTACK-28.md` §1/§2/§4
> 若本文件更正某结论：**更正** `docs/C2ATTACK-28.md` §4.1 的「`(P)` 等价于 `R_m(s) ≥ R_1(s)=e^{−2βcos s}`」与 `docs/C2ATTACK-25.md` §1.1 末句的「`(P) ⟺ Q_{b²} ≥ 1`」——这两个都是**值形**（跑动积分），`(P)` 是**导数形**（被积函数）；值形由导数形积分得到，反之不成立（§5）。两处 `[T]` 正文（`⟹` 方向、§4.2 的桥、m=2 定理）**一个字不改**。
> **不宣称**：本文件**不交** `(P)`、不交 `(G)`、不交 `(C_deriv)`、不交 `(NC)_1D`、不交 C-2。交的是：口径判定（情形 B）、一条 `[T]` 恒等式、一条 `[T]` 新引理（值形，全 `m`）、两处等价性的更正、以及「为什么不能外推」的具名判决。
> 禁区自查：未用矩型/求和规则、FKG/Chebyshev、HS、区域/单点 Poincaré、`χ_L≤1` 逐点版；未引 `INDEX-CANONICAL.md` §3 撤回条目；未重走已封的变分/Jensen（`C2ATTACK-23` §3.2）与 `δ`-单调/三明治（`C2ATTACK-18` §4）。

---

## §0 三句

1. **口径 = 情形 (B)。** 台账的 `ψ` 是 **`−∂_β log Z_β(θ)`**（块权的 β-对数导数，即纤维上 `S_W` 的条件期望），**不是** `−(1/β)log(2πρ_m)`。台账里 8 个已发布的 `Δ` 数字（`C2ATTACK-25` V1 三点、V3 四点、§2.4 一点），被 (B) 复现到打印精度（14 位），被密度读法 (A) 差 **5%–1492%**（§4）。
2. **`[T]` 新增：SU(2) 移植引理。** 把 `C2ATTACK-28` §2 的五行点态正性论证**搬到 SU(2)**（只多一步：两个约束元取同一极大环面），得
   $$\boxed{\ Z_\beta(\pi-s)\ \ge\ e^{-2\beta\cos s}\,Z_\beta(s)\qquad\forall m\ge1,\ \forall\beta>0,\ \forall s\in[0,\pi/2],\ }$$
   等价地 `Q_m(s;β) := R_m e^{2βcos s} ≥ 1`。这把 `C2ATTACK-28` §6 T3（`R_m/R_1 ≥ 1` 全域）从 `[C]` 升为 **`[T]`**。
3. **但值形不是 `(P)`。** 值形 `Q_m ≥ 1` ⟺ `∫_0^β Δ ≤ 2βcos s`（**跑动积分**）；`(P)` ⟺ `Δ(s;β) ≤ 2cos s`（**被积函数**）。在本对象上二者的余量差 9–21 个数量级（`m=4,β=20,s=0`：`Q_m = 2.03×10⁹`，而 `Δ = 1.1196` 对 `2`）。⇒ **`(P)` 仍 `[U]`**，`(G)`/`(C_deriv)`/`(NC)_1D`/C-2 全部不动。

---

## §1 口径：`ψ` 的三处权威定义（逐字摘，不重定义）

**1.1 `C2ATTACK-13` §1.3（4D 的 `ψ` 与 `(C_deriv)`）**
$$\pi(F)=\frac{8}{3\pi}\int_0^\pi\psi_F'(\theta)\sin^3\theta\,d\theta,\qquad \psi_F(\theta):=\mathbb E_{\rm uniform}\big[F\,\big|\,\theta(V_{P_0})=\theta\big];\qquad \psi_\beta:=\psi_{F_\beta},\quad F_\beta(V):=\mathbb E_{\mu_\beta}[S_W|B_b=V].$$

**1.2 `C2ATTACK-18` §1.1（M6 的 `ψ`，即 `δ_β≡0` 的切片）**
$$w_b(V_\theta)=Z_\beta(\theta)=\sum_{n\ge1}\frac{\hat f_n(\beta)^m}{n^{m-1}}\,\chi_n(\theta),\qquad \hat f_n=e^{-\beta}\bigl(I_{n-1}-I_{n+1}\bigr),\ \ \chi_n(\theta)=\frac{\sin n\theta}{\sin\theta};$$
$$F_\beta(\theta)=-\partial_\beta\log Z_\beta(\theta),\qquad \delta_\beta(\theta)=F_\beta(\theta)-m\bigl(1-\cos(\theta/m)\bigr)=\psi_\beta(\theta)-\varphi_b(\theta).$$

**1.3 `C2ATTACK-25` §1.1（显式公式；`f̂_n=e^{−β}(2n/β)I_n` 代回即本节形式）**
$$Z_\beta(\theta)=e^{-\beta m}\Bigl(\frac2\beta\Bigr)^m\sum_{n\ge1}n\,I_n(\beta)^m\frac{\sin n\theta}{\sin\theta};\qquad
\psi_\beta(\theta)=m\Bigl(1+\frac1\beta\Bigr)-m\,\frac{\sum_n n I_n^{m-1}I_n'\sin n\theta}{\sum_n n I_n^m\sin n\theta}.$$

**⇒ 三处一致：`ψ_β = −∂_β log Z_β`。** 注意 `−∂_β\log Z` 与 `−(1/\beta)\log Z` 只在 `\log Z` 关于 `\beta` **严格线性**时相等（`m=1` 恰好如此：`Z_1=e^{-\beta(1-\cos\theta)}`）；`m\ge2` 时不是。更不是 `−(1/\beta)\log(2\pi\rho_m)`。用 `ψ = −∂_β log Z` 可直接验证 `ψ = E_{\mu_\theta}[S_W]`：`Z_β(θ)=∫_{M_θ}e^{−βS_W}`，故 `−∂_β log Z = ∫S_We^{−βS_W}/∫e^{−βS_W}`。∎（这一条本身就否掉了 `−(1/\beta)\log` 的读法；`m=1` 的巧合正是 §4.4 说 `m=1` 判不出的原因。）

**两条必须同时写死的边界：**
- `Δ` 只依赖 `ψ(π−s)−ψ(s)`，所以 `ψ` 的 θ-无关归一化常数不影响 `(P)`（`C2ATTACK-25` §1.2 已登记）。这条使 §4 的判定必须落在**数值**上，不能只看 `ψ(0)`。
- 4D 的 `ψ` 比 M6 多一个**邻面项**：`ψ = φ_b + δ_β`、`δ_β ≥ 0`（`C2ATTACK-17` §2.2 `[T]`），4D 的 `δ_∞` 是 spreading 项、`[U]`（`C2ATTACK-19` §1.1、`C2ATTACK-21` §3.4）。本文件的口径判定对 M6 与 4D **同时成立**（M6 就是 `δ_∞=0` 的切片）。

---

## §2 `[T]` 恒等式：块权是"圆卷积的**导数**"

记 `c_n:=I_n(\beta)/I_0(\beta)`、
$$P_m(\theta):=\sum_{n\in\mathbb Z}c_n^m e^{in\theta}\qquad(\text{= }C2ATTACK\text{-}28\ \S1\text{ 的 }P_m,\text{ 归一化差 }2\pi I_0^m).$$

**命题 2.1（`[T]`）.**
$$\text{(a)}\quad P_m'(\theta)=-2\sum_{n\ge1}n\,c_n^m\sin(n\theta);\qquad
\text{(b)}\quad Z_\beta(\theta)=e^{-\beta m}\Bigl(\frac2\beta\Bigr)^m I_0^m\cdot\frac{-P_m'(\theta)}{2\sin\theta};$$
$$\text{(c)}\quad \boxed{\ R_m(s):=\frac{Z_\beta(\pi-s)}{Z_\beta(s)}=\frac{P_m'(\pi-s)}{P_m'(s)}\ }$$

**证明.** (a) `c_{−n}=c_n`，把 `n` 与 `−n` 配对：
`P_m'=i\sum_n n c_n^m e^{in\theta}=i\sum_{n\ge1}n c_n^m(e^{in\theta}-e^{-in\theta})=i\cdot2i\sum_{n\ge1}n c_n^m\sin(n\theta)`。
(b) 在 `C2ATTACK-18` §1.1 的级数里写 `χ_n=\sin n\theta/\sin\theta`，再用 (a)：`\sum_{n\ge1}nI_n^m\sin(n\theta)=I_0^m\sum_{n\ge1}nc_n^m\sin(n\theta)=I_0^m\cdot(-P_m'/2)`。
(c) `\sin(\pi-s)=\sin s`，`e^{-\beta m}(2/\beta)^mI_0^m` 在比值中约掉。∎

**数值（`research/c2attack/c2attack44_ident.py`）**：I1 在 `m∈{1,2,3,4,9}`、`β∈{1,2.3,10}`、`θ∈{0.3,1,2,2.9}` 共 60 点上，`Z` 与 (b) 右端的**最坏相对差 `1.57×10⁻⁴³`**；I2 在 48 点上 `R_m` 与 `P_m'(π−s)/P_m'(s)` 的最坏相对差 **`2.81×10⁻⁴³`**（`dps=50`）。

### 2.2 读法（本文件最重要的一句）

**台账的 `R_m` 是圆卷积 `P_m` 的导数比；`C2ATTACK-28` §2 的密度比引理控制的是 `P_m` 的*值*比。** 两者由
$$\boxed{\ R_m=\underbrace{\frac{\rho_m(\pi-s)}{\rho_m(s)}}_{=:D_m}\cdot\frac{K_m(\pi-s)}{K_m(s)},\qquad K_m:=-\frac{\rho_m'}{\rho_m}>0\ (\text{score})\ }$$
联系。引理给 `D_m ≥ c:=e^{−2βcos s}`；`(P)` 要的是 `∂_β log R_m ≥ −2cos s`。中间的 `K`-因子正是 `C2ATTACK-28` §4.2 的 `(ii)`。**该文件 §4.2 自己已经写出这条桥**；本文件只是把它与 `ψ` 的定义对上（此前无人核对过 `ψ` 的定义，见 §4 的判定）。

---

## §3 `[T]` SU(2) 移植引理（新）

**命题 3.1（`[T]`）.** 对一切 `m≥1`、`β>0`、`s∈[0,π/2]`，
$$\boxed{\ Z_\beta(\pi-s)\ \ge\ e^{-2\beta\cos s}\,Z_\beta(s)\ },\qquad\text{等价地}\quad Q_m(s;\beta):=R_m(s;\beta)\,e^{2\beta\cos s}\ \ge\ 1 .$$

**证明.** 取同一极大环面里的两个约束元
$$V_s=e^{is\sigma_3/2},\qquad V_{\pi-s}=e^{i(\pi-s)\sigma_3/2}\qquad(\cos(\pi-s)=-\cos s,\ \sin(\pi-s)=\sin s).$$
对 `U=e^{i\theta_U\,n\cdot\sigma/2}`（`x:=n\cdot\hat z\in[-1,1]`）有恒等式
$$\tfrac12\mathrm{tr}\bigl(UV_\alpha^{-1}\bigr)=\cos\theta_U\cos\alpha+x\,\sin\theta_U\sin\alpha .$$
取 `\alpha=s` 与 `\alpha=\pi-s`：
$$\cos d(U,V_s)-\cos d(U,V_{\pi-s})=2\cos\theta_U\cos s\qquad(\textbf{与 }x\textbf{ 无关}).$$
于是单 plaquette 核 `K(V)=e^{-\beta(1-\cos\theta_V)}` 的比值为
$$\frac{K(UV_{\pi-s}^{-1})}{K(UV_s^{-1})}=\exp\Bigl(-\beta\bigl[\cos d(U,V_s)-\cos d(U,V_{\pi-s})\bigr]\Bigr)=e^{-2\beta\cos\theta_U\cos s}\ \ge\ e^{-2\beta\cos s},$$
最后一步用 `\cos\theta_U\le1` 与 `\cos s\ge0`。令 `\varphi_s:=\delta_{V_{\pi-s}}-c\,\delta_{V_s}`（`c=e^{-2\beta\cos s}`），即得
$$(T\varphi_s)(U)=K(UV_{\pi-s}^{-1})-cK(UV_s^{-1})\ \ge\ 0\qquad\forall U\in SU(2).$$
`T` 是正核卷积 ⇒ 保正 ⇒ `T^m\varphi_s\ge0`（`m\ge1`）。在 `U=e` 取值，并用 `w_m=K^{*m}` 的中心性 `w_m(V^{-1})=w_m(V)`：
$$0\le(T^m\varphi_s)(e)=w_m(V_{\pi-s})-c\,w_m(V_s)=Z_\beta(\pi-s)-c\,Z_\beta(s).\qquad\blacksquare$$

**边界.** `m=1` 取**等号**（`Z_1\propto e^{\beta\cos\theta}` ⇒ 逐点 `0`）；`s=\pi/2` 取等号（`\pi-s=s`、`c=1`，trivial）。引理在点态层面是**sharp** 的：`\Phi_s(U):=K(UV_{\pi-s}^{-1})-cK(UV_s^{-1})` 在 `U=e` 处恰为 `0`（单 plaquette 恒等式），故 `c=e^{-2\beta\cos s}` 不能再放大。

**为什么这是新的（不是旧 `[C]`）.** 台账把这一条记成数值：`C2ATTACK-28` §6 T3「`R_m/R_1` 下确界 … 全域 `≥1`」（`[C]`）、§7 判级表把 `Q_m↗` 记 `[C]`。本节给出值形的 `[T]` 证明。（`Q_m` 关于 `m` 的**单调性** `Q_m↗` 仍是 `[C]`，本引理不给。）

**数值.** I5：`m≤16`、`β∈[0.05,20]`、`s=k\pi/24` 的网格上 `\min\, G/Z(\pi-s) = -1.81\times10^{-34}`，取在 `(m,\beta,s)=(1,20,0.1309)` ——正是 `m=1` 的恒等零（round-off）。`Q_m` 全网格最小值 `1.0336997`（`m=2,\beta=0.1,s=1.4`，`c2attack44_calib.py` 段 [4]）。圆版 `D_m/c` 的最小值 `1.0251134`（I6，`m=2,\beta=0.1,s=1.4399`）与 T3 的 `1.01542` 同量级，互相印证。

---

## §4 口径判定：情形 (B)

判据（任务书给的）：用台账已发布的 `Δ` 数字做双盲比对。(B) `=−∂_β\log Z`；(A) `=−(1/\beta)\log P_m`。

### 4.1 表 V1：`β=1`、`s=0.5`、`m=2/4/9`（`C2ATTACK-25` §1.3）

| `m` | 台账记录 | **(B) `−∂_βlog Z`** | (A) `−(1/β)log P_m` | (A)/记录 |
|---|---|---|---|---|
| 2 | `0.75890140381` | **`0.75890140380964`** ✓ | `0.720635474378646` | `0.9496` |
| 4 | `0.086293767218` | **`0.0862937672179285`** ✓ | `0.139588009375146` | `1.6176` |
| 9 | `0.000155213668` | **`0.000155213667669992`** ✓ | `0.00247046104780217` | `15.917` |

### 4.2 表 V3：`m=4`、`Δ(0)`（`C2ATTACK-25` §1.3 V3 / `C2ATTACK-21` §4.3）

| `β` | 台账记录 | **(B)** | (A) | (A)/记录 |
|---|---|---|---|---|
| 1 | `0.0983334` | **`0.0983333710057344`** ✓ | `0.159117846273455` | `1.618` |
| 2.3 | `0.523806` | **`0.523805803871716`** ✓ | `0.58393648278086` | `1.1148` |
| 10 | `1.062610` | **`1.06260915865504`** ✓ | `1.04657322018189` | `0.9849` |
| 20 | `1.119553` | **`1.11955320680082`** ✓ | `1.11011517774589` | `0.9916` |

### 4.3 表 2.4(3)：`m=2`、`β=20`、`s=π/6`（`C2ATTACK-25` §2.4 第 3 条）

| 台账记录 | **(B)** | (A) | `2(\cos\frac s2-\sin\frac s2)` |
|---|---|---|---|
| `1.4126989` | **`1.4126988571`** ✓ | `1.3808171728`（出界 2.3%） | `1.4142135624` |

### 4.4 为什么 `m=1`、`m=2` 单独判不出来

`m=1` 时两种读法**恒等**：`P_1=e^{\beta\cos\theta}/I_0` ⇒ `P_1'/P_1` 与 `Z_1'/Z_1` 的比只差 θ-无关常数，故 `Δ_1=2\cos s` 两边都对（calib [0]：`β=0.5` 与 `β=2.3`、`s=0.7` 都给 `1.529684374568977 = 2\cos 0.7`，三位同）。`m=2` 时两读法几乎重合（`β=20,s=\pi/6` 差 2.3%，表 4.3；`β=1,s=0.5` 差 5.0%，表 4.1）——因为 `m=2` 的一阶修正 `1/(2\beta)` 在两个因子里同号对消；**`m=2` 不能单独作判据**。`m=4/9` 处差 62%/1492%，**判定靠 `m≥4`。**

### 4.5 结论

$$\boxed{\ \textbf{情形 (B)：}\ \psi_\beta(\theta)=-\partial_\beta\log Z_\beta(\theta),\ \text{不是}\ -\tfrac1\beta\log\bigl(2\pi\rho_m(\theta)\bigr).\ }$$
因此 `C2ATTACK-28` §2 的密度比引理（圆上 `ρ_m` 的值比）**不是 `(P)`**；`(P)` 的相关量是 `R_m=P_m'(\pi-s)/P_m'(s)`（命题 2.1(c)）。

---

## §5 `[T]` 更正：两处「`(P)` ⟺ 值形」

**事实.** 令 `G(\beta):=\log Z_\beta(\pi-s)-\log Z_\beta(s)+2\beta\cos s`。则
$$Q_m(s;\beta)\ge1\iff G(\beta)\ge0;\qquad (\textbf{P})(s;\beta)\iff \Delta(s;\beta)\le2\cos s\iff G'(\beta)\ge0 .$$
`G(0)=0`（`Z_0(\theta)=1` 恒等）。故：
$$(\textbf{P})\ \Longrightarrow\ Q_m\ge1\ \Longleftrightarrow\ \int_0^\beta\Delta(s;\beta')\,d\beta'\le2\beta\cos s ;$$
反之不成立：值形只约束 `G` 的**值**，`(P)` 约束 `G` 的**斜率**。一行反例（连续、`G(0)=0`、`G\ge0`、`G'<0` 于某段）：`G\equiv0` 于 `[0,1]`、`G(\beta)=(\beta-1)(2-\beta)` 于 `[1,2]` —— `G\ge0` 而 `G'=-2\beta+3<0` 于 `(3/2,2)`。

**量化（本对象，`c2attack44_calib.py` 段 [2]/[4]）.** `m=4`、`\beta=20`、`s=0`：
$$Q_m=2.030717\times10^{9}\quad(\text{值形余量 }e^{21.4}),\qquad \Delta=1.1195532\ \text{对}\ 2\ (\text{导形余量 }1.786\times).$$
两者相差 9 个数量级。**值形在大 `\beta` 端几乎不含信息**，故它不能被当作 `(P)`。

**⇒ 更正.** `C2ATTACK-28` §4.1 的「`(P)` 等价于 `R_m(s)\ge R_1(s)`」、`C2ATTACK-25` §1.1 末句的「`(P)\iff Q_{b^2}\ge1`」应读作 **`(P) \Longrightarrow` 值形**。两文件里 `\Longrightarrow` 方向的正文、§4.2 的桥「`(ii)\Longrightarrow R_m\ge c`」、`m=2` 的 Bessel 定理 **全部 `[T]` 不变**；变的只是那个 `\iff` 的右到左。

**`(P)` 的正确等价形（写作下一步的靶）**
$$\boxed{\ (\textbf{P})\iff Q_m(\cdot,s)\ \text{关于}\ \beta\ \text{非降}\iff \partial_\beta\log Q_m=2\cos s-\Delta\ \ge\ 0\ }$$
值形 `Q_m\ge1` 已由 §3 给出 `[T]`；剩下的正是这一条 `\beta`-单调性。

---

## §6 具名外推命题：为什么"密度比引理 ⟹ (P)"不能成立

**命题 (EXT-1)（层 A：引理 ⟹ 值形）.** `D_m\ge c\ \forall(m,\beta,s)\ \Longrightarrow\ R_m\ge c\ \forall(m,\beta,s)`。
**充分判据（`[T]`）.** `(ii):\ K_m(\pi-s)\ge K_m(s)\ \forall(m,\beta,s)\ \Longrightarrow\ (\mathrm{EXT\text{-}1})`；而 `(ii)\iff\log P_m` 在 `(-1,1)` 上凹（`C2ATTACK-28` §4.2 的三条等价 + 引理 4.1）。
**状态.** `(ii)` 是 `[C]`（数值；`C2ATTACK-28` §7 表）—— 本文件的段 [4] 又独立扫了一遍，`K`-比的最小值 `1.0000037`（`m=4,\beta=0.1,s=1.4`；`m=9,\beta=0.1` 各行打印 `1.0000000`），即 `(ii)` 数值上成立。但 **(EXT-1) 本身不是 `[T]`**：`D_m\ge c` 只给 `R_m\ge c\cdot Kratio`，要跨过 `K`-因子必须证 `(ii)`（或在 `D_m=c` 处用引理的 sharp 性，本文件未做）。⇒ 层 A 不是 `[T]` 路。**而且层 A 只到值形，不到 `(P)`。**

**命题 (EXT-2)（层 B：值形 ⟹ (P)）.** `R_m\ge c\ \forall\beta\Longrightarrow(\textbf{P})`。
**状态：`[T]` 假**（§5 的一行反例 + 本对象的 9 个数量级差距）。⇒ 即便 `(ii)` 落地，也不够。

**⇒ 判决.** 密度比引理本身（圆版 §2 引理 2.1/定理 2.2）是 `[T]`，但它与 `(P)` 之间隔着**两层**，每层都不是免费的：
1. **对象错位**：引理控 `D_m`（值比），`(P)` 要 `R_m=D_m\cdot(K_m(\pi-s)/K_m(s))`（导比 / SU(2) 块权的值比）。桥 = `(ii)`，`[C]`。
2. **值形 vs 导形**：即便把引理搬到**正确的** SU(2) 对象（§3，得 `Q_m\ge1` `[T]`），值形与 `(P)` 之间仍差一个 `\beta`-单调性（§5），这一层不能由任何"逐点正性"论证给出——点态正性只产生**值**不等式，这是该方法的结构极限（`\Phi_s(e)=0` 的 sharp 性也可看出：`c` 已取到最大）。

**可判据（写成一句）**：
$$\boxed{\ \text{「密度比引理}\Longrightarrow(\textbf{P})」\iff (ii)\ \wedge\ \bigl[Q_m(\cdot,s)\ \beta\text{-非降}\bigr],\ \text{而第二项}\iff(\textbf{P})\ \text{本身}.\ }$$
故外推不是"差一条估计"，而是**把靶换了个写法**。

**4D 再加一层**：`(P)` 的 4D 形态是 `\Delta_{\min}=\Delta_\varphi+\Delta_{\delta_\infty}\le2\cos s`，`\Delta_\varphi/(2\cos s)\le2-\sqrt2=0.5858`（`C2ATTACK-21` §3.4 `[T]`），`\delta_\infty` 是 spreading 项 `[U]`。值形引理对 `\delta_\infty` 不给任何东西（它连 `\delta_\infty=0` 之外的信息都没有）。

---

## §7 数值表与工具记录

### 7.1 段 [5]：`\partial_\beta\Delta` 与方差恒等式

`\psi=-\partial_\beta\log Z` ⇒ `\partial_\beta\psi=-\partial_\beta^2\log Z=-\mathrm{Var}_{\mu_\theta}(S_W)` ⇒ `\partial_\beta\Delta=\mathrm{Var}_{s}-\mathrm{Var}_{\pi-s}`。数值核对（`m=4`）：

| `\beta` | `s` | `\partial_\beta\Delta` | `\mathrm{Var}_s-\mathrm{Var}_{\pi-s}` |
|---|---|---|---|
| 1 | 0.0001 / 0.3 / 0.8 / 1.2 | `0.2497333699 / 0.2385717744 / 0.1739581405 / 0.09046405001` | 同值（10 位） |
| 2.3 | 同 | `0.2998774082 / 0.2843284275 / 0.1998457691 / 0.1008183484` | 同值（10 位） |
| 10 | 同 | `0.01201026887 / 0.003876432109 / -1.770471319e-05 / -2.618458447e-05` | 同值（10 位） |

⇒ `\partial_\beta\Delta` 在 `\beta\le2.3` 全正，在 `\beta=10`、`s\ge0.8` 略负。**故"`G` 凹（`\partial_\beta\Delta\ge0`）+ 值形 ⟹ `(P)`"这条充分路线在 `\beta=10` 的大 `s` 段不成立**（`G''=-\partial_\beta\Delta>0`），不能当路登记。

### 7.2 段 [6]：`(P)` 本身（项目读数）的余量

`m=4`：`\max_s\Delta/(2\cos s)=0.0491666855`（`\beta=1`）、`0.2619029019`（`2.3`）、`0.5313045793`（`10`），**全在 `s=0` 取到**，与台账 `C2ATTACK-21` §4 的 `0.531` 逐位一致。`(P)` 数值上成立，缺的是证明——**没有反例**。

### 7.3 工具与检索（`AGENTS.md` §1 四项）

| # | 工具 | 目标 / 检索式 | 命中 / 状态 | 判 |
|---|---|---|---|---|
| 1 | `read` | `docs/INDEX-CANONICAL.md`（入口，§1/§2/§3 撤回台账） | 767 行（截断处之前全读） | OK |
| 2 | `glob` | `docs/C2ATTACK-*.md` | **42** | OK |
| 3 | `grep` | `\\psi\|ψ` @ `docs/C2ATTACK-25.md` | **13** | OK |
| 4 | `grep` | `psi\|ψ\|Z_β\|M_θ\|纤维\|fiber` @ `docs/C2ATTACK-18.md` | **8** | OK |
| 5 | `grep` | `ψ\|psi\|Z_β\|纤维\|M_θ` @ `docs/C2ATTACK-13.md` | **24** | OK |
| 6 | `grep` | `\bP\)\|\(P\)\|Δ\|psi\|ψ` @ `docs/C2ATTACK-21.md` | **99** | OK |
| 7 | `read` | `docs/C2ATTACK-28.md`（全文 210 行） | 全文 | OK |
| 8 | `pwsh` + `mem_guard` | `c2attack44_calib.py`（7.4 s）、`c2attack44_ident.py`（15.3 s） | 均 `verdict=OK`，`peak=19MB` | OK |

**`TOOL-FAIL`：0。** `read`/`glob`/`grep`/`pwsh` 全部返回有效响应（无 `ENOENT`、无 `ripgrep provider failure`、无超时被 kill）。每个脚本都打印 `EST PEAK`（`0.0002 GB`，远小于 3 GB）。`AGENTS.md` §7.7 维度闸门 **N/A**（全部是 `θ`-一维 Bessel 级数与 `β`-数值微分，无转移矩阵）。**未改任何他人文件**；新建 `docs/C2ATTACK-44.md`、`research/c2attack/c2attack44_calib.py`、`research/c2attack/c2attack44_ident.py`。

**数值纪律（沿用 `C2ATTACK-18` §1.2 的坑）**：`\theta\to\pi` 处字符级数是交替级数，本文件一律 `dps=50–60`、`NMAX=60–240`（按 `\beta` 分层），且 `s=0` 端点用解析极限 `Z(0)=\sum n^2I_n^m`、`Z(\pi)=-\sum n^2I_n^m(-1)^n`，不用 `s\to0` 的浮点除法。

---

## §8 判级与下一手

| 件 | 判 | 位置 |
|---|---|---|
| `ψ` 的口径 `=−∂_β\log Z_\beta`（**非** `−(1/\beta)\log(2\pi\rho_m)`） | **`[T]`**（定义 + 8 个台账数字逐位 + I3/I4 一致性） | §1、§4 |
| `Z_\beta\propto-P_m'/\sin\theta`；`R_m=P_m'(\pi-s)/P_m'(s)` | **`[T]`** | §2 |
| SU(2) 移植引理 `Z(\pi-s)\ge e^{-2\beta\cos s}Z(s)`；`Q_m\ge1`（全 `m`） | **`[T]`（新）** | §3 |
| 「`(P)\iff R_m\ge R_1`」「`(P)\iff Q_{b^2}\ge1`」 | **`[T]` 更正**（只 `\Longrightarrow`） | §5 |
| `(ii)` / `\log P_m` 凹；`Q_m` 关于 `m` 递增 | `[C]`（数值；本文件未动） | — |
| `(P)`、`(G)`、`(C_deriv)`、`(NC)_1D`、C-2 | **`[U]`**（不动） | — |

**下一手（按可攻性）**
1. **`(P)` 的正确形态是 `Q_m` 的 `\beta`-单调**（§5 的 `\boxed{}`）。值形已 `[T]`；两者之差**只**是这一条单调性。注意：点态正性给不出单调（§6），`G`-凹也不够（§7.1 在 `\beta=10`、`s\ge0.8` 反号）——需要的是一个新的"跨 `\beta`"机制，而不是再找一个逐点不等式。
2. **`(ii)`（`\log P_m` 凹）** 仍是 `(P)` 的一条独立充分链（`C2ATTACK-28` §4.2 的桥 `[T]`），但按 §6 它只到值形；若证出 `(ii)`，得到的是值形的第二条独立证明，不是 `(P)`。
3. **4D 的 `\Delta_{\delta_\infty}`** 与 `(P)` 独立，仍 `[U]`（`C2ATTACK-21` §3.4）。

$$\boxed{\ \textbf{本轮净增：}(1)\ \textbf{[T] 口径判定（情形 B）：}\psi=-\partial_\beta\log Z_\beta\text{，非}-(1/\beta)\log(2\pi\rho_m)\text{；8 个台账 }\Delta\text{ 数字被 (B) 复现到 14 位、(A) 差 }5\%–1492\%\text{。}(2)\ \textbf{[T] 恒等式 }Z_\beta\propto-P_m'/\sin\theta\text{，故 }R_m=P_m'(\pi-s)/P_m'(s)\text{ 是圆卷积的\textbf{导}比，而 }C2ATTACK\text{-}28\ \S2\text{ 引理控的是\textbf{值}比 }D_m\text{。}(3)\ \textbf{[T] 新引理（SU(2) 移植）}Z(\pi-s)\ge e^{-2\beta\cos s}Z(s)\text{（全 }m\text{），即 }Q_m\ge1\text{——把 T3 从 }[C]\text{ 升 }[T]\text{。}(4)\ \textbf{[T] 更正两处「}(P)\iff\text{值形」}\text{：值形是跑动积分，}(P)\text{ 是被积函数；}m=4,\beta=20,s=0\text{ 处 }Q_m=2.03\times10^9\text{ 而 }\Delta=1.1196\text{ 对 }2\text{，差 }9\text{ 个数量级。}(5)\ \textbf{外推判决：}「密度引理}\Longrightarrow(P)」\iff(ii)\wedge[Q_m\ \beta\text{-非降}]\text{，后者}\iff(P)\text{ 本身。}\quad\textbf{(P) 仍 }[U]\text{；}(G)/(C_{deriv})/(NC)_{1D}/\text{C-2 不动。}\ }$$
