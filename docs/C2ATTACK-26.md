# C2ATTACK-26 · `(FL)` 的直接攻坚：小 `β` 端的 `[T]` 窗（显式 `β_1`）、大 `β` 端的具名模数 `(N-Lap)`、以及"率不是 `2cos s`"的口径更正

> goal `goal-77d839a8`（C 链 · C-2 · `(G)` 的充分输入 `(P)`/`(FL)`）· 第 1 轮 · 2026-11-30
> 状态: **`[T]`**（§1 等价与两条机器核对；§2 定理 A：`(FL)` 在 `0≤β≤β_1(m)` 的小 `β` 窗，显式 `β_1`，模 §2.4 的有限核验）· **`[C]`**（§3 数值景观：余量 `min_sK/(2cos s)≥κ`、归一化超出 `Λ(β)≤2.93×10⁻⁴`、角区 `e/K_b≤4.8×10⁻⁴`；§4 的 `(N-Lap)` 数值）· **`[U]`**（`(N-Lap)` 本体、`(FL)` 的一般 `m`、`(P)`、`(G)`、C-2）
> 前置: `docs/C2ATTACK-25.md`（`m=2` 的 `[T]`；`Δ_m`/`Q_m`/`R_m` 口径；`Q_m` 单调的断点 `Cov_ν(σ,λ)≤0`；§3.3 劈分恒等式）、`docs/C2ATTACK-23.md` §2.4/§2.6/§3.1（翻转恒等式、`m=2` 闭式、`(FL)`）、`docs/C2ATTACK-21.md` §3.1/§3.4（`(P)`、`Δ_φ`、`K_b`）、`docs/C2ATTACK-18.md` §1.1（`ψ`、`ρ_n`）
> 若本文件更正某结论：**不改他文**。登记两条：(i) 任务书写的"`β→∞` 的 `−∂_β\log E\to 2\cos s+O(1/β)`"只在 `m=1`/`m=2` 的 `s=0` 端成立：一般 `m\ge3` 的率是 `\Delta_\phi(s)<2\cos s`，相对缺口在 `s=0` 取最小 `\kappa=1-m\sin^2(\pi/2m)`（`m=4:0.414`），大 `β` 端因此**不需要** sharp 渐近（§0.4、§3.1）；(ii) `(FL)` 的充分条件"`2\cos s\,S_e≤(1-S)(1-e^{-2\beta})`"里若把 `1-e^{-2\beta\cos s}` 换成 `1-e^{-2\beta}` 方向是**反的**（`1-e^{-2\beta\cos s}≤1-e^{-2\beta}`），本文件用带 `\cos s` 的正确形式（§2.2）。
> **不宣称**：本文件**不交** `(FL)`（一般 `m`）、不交 `(P)`、不交 `(G)`、不交 C-2。交的是：小 `β` 窗的 `[T]` 定理与显式 `β_1`；中/大 `β` 段的定量景观（余量与"超出"）；大 `β` 端所需的那一条具名模数。
> 禁区自查：未用矩型/求和规则、FKG/Chebyshev、HS、区域/单点 Poincaré、`χ_L≤1` 逐点版；未引 `INDEX-CANONICAL.md` §3 撤回条目；未重走点值/Jensen（`C2ATTACK-23` §3.2 已封）、`θ↔π−θ` 对称（§2.3 已判无）、`Q_∞` 退路（`C2ATTACK-25` §4 已判不能交付）。

---

## §0 四句

1. **`(FL)` 本轮没有变成无条件 `[T]`。** 交出去的是：小 `β` 段 `[T]`、大 `β` 段的定量余量、以及大 `β` 端"还差什么"的精确写法。
2. **小 `β` 段证掉了（定理 A，`[T]`）。** 对一切 `m≥2`、`s∈[0,π/2]`，
   $$2\cos s\,S_e(\beta)\ \le\ \bar D_{N_0}(s)\bigl(1-e^{-2\beta\cos s}\bigr)\quad(\beta\le\beta_1(m))\ \Longrightarrow\ (\textbf{FL}),$$
   其中 `S_e=\sum_{n\ \mathrm{even}}n\rho_n`、`\rho_n=n(I_n/I_1)^m`、`\bar D_{N_0}` 是引理 A.2 的显式下界（`\le D/a_1`）。
   显式端点（`dps=45`、判据在 `2000` 点 `s`-网格上的 Lipschitz 修正下界为正）：
   $$\boxed{\ \beta_1(4)=6.0,\qquad \beta_1(9)=13.5,\qquad \beta_1(16)=24.0\ }$$
   修正后余量 `≥0.0613 / 0.0216 / 0.0022`；角区另给显式下界 `0.086 / 0.207 / 0.339`（§2.4）。锐端点（`0.05` 网格）为 `6.35/13.9/24.45`。
3. **中/大 `β` 段的余量是常数级的，且"超出"比它小三个量级。** 记 `Δ_φ(s)=2m\sin(\pi/2m)\sin((\pi/2-s)/m)`（`β=∞` 率）、`K_b=2\cos s-\Delta_φ`、`κ:=1-\Delta_\phi(0)/2=1-m\sin^2(\pi/2m)`。数值：
   $$\min_s\frac{K_b(s)}{2\cos s}\ \ge\ \kappa=0.414214\ (m{=}4),\ 0.728617\ (m{=}9),\ 0.846282\ (m{=}16),$$
   而"归一化超出" `\Lambda(\beta):=\sup_s[(\Delta-\Delta_\phi)/(2\cos s)]\le 2.93\times10^{-4}`（`\beta\ge8`，`m=4`；`m=9,16` 更小），`\beta\le7` 时 `\Lambda\le0`；角区 `e/K_b\le4.8\times10^{-4}`。⇒ 大 `β` 端只缺一条极弱的具名模数 `(N-Lap)`（§4）：余量 `\kappa` 的 `41\%` 里，数值只用了 `0.03\%`。
4. **率不是 `2\cos s`（口径更正）。** `\Delta` 的 `\beta=\infty` 率是 `\Delta_\phi(s)`，它在 `s<\pi/2`（`m\ge2`）严格小于 `2\cos s`：相对缺口 `K_b/(2\cos s)` 在 `s=0` 取最小值 `\kappa=1-m\sin^2(\pi/2m)`（`m=4:0.414`；`m=2:0`——即 `m=2,s=0` 是唯一的等号面），在 `s\to\pi/2` 升到 `1-\sin(\pi/2m)`。所以"`\beta\to\infty` 的率 + 前因子"这条路**不需要**做出 `2\cos s` 的 sharp 渐近；它需要的是"超出 ≤ `\kappa(1+o(1))`"，而数值上超出是 `2.9\times10^{-4}\ll\kappa`。

---

## §1 口径、等价链与两条机器核对

### 1.1 对象（承库，不重定义）

- 块测度 `w_b=\nu^{*m}`，`m=b^2`，`\nu(dU)=e^{-\beta(1-\cos\theta_U)}dU`（`C2ATTACK-18` §1.1、`C2ATTACK-25` §1.1）。
- 纤维积分 `Z_\beta(\theta)=\int_{M_\theta}e^{-\beta A}dU`，`A=\sum_{p=1}^m(1-\cos\varepsilon_p)`，
  $$Z_\beta(\theta)=e^{-\beta m}\Bigl(\frac2\beta\Bigr)^m\sum_{n\ge1}a_n\frac{\sin n\theta}{\sin\theta},\qquad \boxed{a_n:=n\,I_n(\beta)^m>0.}$$
- `\psi_\beta(\theta):=-\partial_\beta\log Z_\beta(\theta)`，`\Delta_m(s):=\psi(\pi-s)-\psi(s)`；`(P)` 是 `\Delta_m(s)\le2\cos s`。
- `R_m(s):=Z_\beta(\pi-s)/Z_\beta(s)`（翻转恒等式 `C2ATTACK-23` §2.4：`R_m` 是 `e^{-2\beta\cos\varepsilon_1}` 的纤维平均），`\Delta_m=-\partial_\beta\log R_m`，`Q_m:=R_me^{2\beta\cos s}`。
- 本文件只用 `\Delta`、`R`、`Q` 三个量（`C2ATTACK-25` §1.2 已证 `\Delta` 对两种归一化相同）。

### 1.2 三条等价（`[T]`，初等）

$$\boxed{(\textbf{FL})\iff \Delta_m(s,\beta)\le 2\cos s\quad\forall\, s\in[0,\pi/2]\iff R_m(s,\beta)\ge e^{-2\beta\cos s}\iff Q_m\ge1.}$$

证明：`\Delta_m=-\partial_\beta\log R_m`，`R_m(s,0)=1`，故 `\int_0^\beta(-\Delta_m+2\cos s)dt\ge0 \iff R_m\ge e^{-2\beta\cos s}`；`Q_m=R_me^{2\beta\cos s}`。∎

又：`\Delta_1\equiv2\cos s`（`m=1`：`\psi_1=1-\cos\theta`），故 `(FL)\iff\Delta_m\le\Delta_1`；`R_1=e^{-2\beta\cos s}`。（`C2ATTACK-25` §1.4 的同一句话。）

### 1.3 两条独立机器核对（通过，否则 §2–§4 作废）

| # | 核对 | 结果 |
|---|---|---|
| K0 | `m=1` 恒等式：`R=\sum_n(-1)^{n+1}nI_n\chi_n\big/\sum_n nI_n\chi_n` 应等于 `e^{-2\beta\cos s}` | `\beta=0.7/3/12`、`s=0.4/1.1`：`\mathrm{rel.diff}\le9.2\times10^{-55}`（`dps=55`） |
| K1 | `m=2` 闭式：`R(0)=\beta/I_1(2\beta)`（`C2ATTACK-23` §2.6） | `\beta=0.7/3/12`：`\mathrm{rel.diff}=0`（`\le3.4\times10^{-49}`） |
| K2 | `\Delta` 与 `C2ATTACK-23/25` 的口径 | `m=4,\beta=10` 给 `\min_sK/(2\cos s)=0.468695`（`C2ATTACK-23` §4.2 同值）；`m=4,\beta=20` 给 `\Delta(0)=1.119553`（`C2ATTACK-25` §1.3 V3 同值）；`m=4,\beta=22` 给 `0.437769`，与 `C2ATTACK-25` §3.2 的 `1-0.559777` 走势一致 |

其中 K0 是本文件**唯一**用到 `n`-级数做恒等式的核验：它把"级数口径"钉死到 `10^{-55}`，`\Delta` 的 `\beta`-导数与 `\psi` 的口径随后与 `C2ATTACK-25` 的 V1/V2/V3 一致。

---

## §2 定理 A：小 `β` 窗（`[T]`）

### 2.1 两个初等引理（`[T]`）

**引理 A.1（偶 `n` 的 `\chi` 界）.** 对 `k\ge1`、`s\in[0,\pi/2]`：`|\chi_{2k}(s)|\le 2k\cos s`。

**证明.** `\chi_{2k}(s)=\sin(2ks)/\sin s`；由 `|\sin(kt)|\le k|\sin t|`（`t=2s`）得 `|\sin 2ks|\le k|\sin 2s|=2k\sin s\cos s`（`s\in[0,\pi/2]` 时 `\sin 2s\ge0`）。∎

**引理 A.2（正负分解）.** 记 `\rho_n:=n(I_n/I_1)^m`、`S:=\sum_{n\ge2}n\rho_n`、`S_e:=\sum_{n\ \mathrm{even}}n\rho_n`、`S_o:=\sum_{n\ \mathrm{odd}\ge3}n\rho_n`。对 `N_0\ge4` 记
$$\bar D_{N_0}(s):=1+2\rho_2\cos s+\sum_{3\le n\le N_0}\rho_n\chi_n(s)-\!\!\sum_{\substack{n>N_0\\ n\ \mathrm{odd}}}\!\!n\rho_n-\cos s\!\!\sum_{\substack{n>N_0\\ n\ \mathrm{even}}}\!\!n\rho_n .$$
则对一切 `s\in[0,\pi/2]`（`s=0` 取极限）`\bar D_{N_0}(s)\le D(s)/a_1`，且
$$D(s)-N(s)=2\sum_{n\ \mathrm{even}}a_n\chi_n(s)\ \le\ 2\cos s\,a_1S_e,$$
其中 `D=\sum a_n\chi_n`、`N=\sum(-1)^{n+1}a_n\chi_n`、`a_1=I_1^m`。

**证明.** `D/a_1=1+\sum_{n\ge2}\rho_n\chi_n` 逐项拆：`n=2` 精确（`\chi_2=2\cos s`）；`3\le n\le N_0` 精确；`n>N_0` 用 `\chi_n\ge-n\cos s`（偶，引理 A.1）与 `\chi_n\ge-n`（奇，`|\chi_n|\le n`）。第二式由 `(-1)^{n+1}` 在偶 `n` 上为 `-1`、奇 `n` 上为 `+1` 得 `D-N=2\sum_{\mathrm{even}}a_n\chi_n`，再用引理 A.1。∎

### 2.2 判据（`[T]`）

**命题 A.3.** 若在某个 `\beta>0` 处
$$\boxed{(\mathbf{Crit})\qquad 2\cos s\,S_e(\beta)\ \le\ \bar D_{N_0}(s)\,\bigl(1-e^{-2\beta\cos s}\bigr)\qquad\forall\, s\in[0,\pi/2],}$$
则 `(\textbf{FL})` 在该 `\beta` 成立（且对一切 `s`）。

**证明.** `1-R=(D-N)/D\le 2\cos s\,S_ea_1/(\bar D_{N_0}a_1)\le 1-e^{-2\beta\cos s}`，即 `R\ge e^{-2\beta\cos s}`。`s=\pi/2` 时两端为 `0\le0`，且该处 `R=1=e^0` 精确。∎

> **口径提醒（§0 更正 (ii)）**：不能用 `1-e^{-2\beta}\ge 1-e^{-2\beta\cos s}`——方向反了。判据里必须保留 `\cos s`。

### 2.3 定理 A（小 `β` 窗；`[T]` 模 §2.4 的有限核验）

**定理 A.** 取 `N_0=6`。判据 `(\mathrm{Crit})` 在 `0\le\beta\le\beta_1(m)` 成立，其中
$$\beta_1(4)=6.0,\qquad\beta_1(9)=13.5,\qquad\beta_1(16)=24.0 .$$
故 `(\textbf{FL})` 对 `m=4,9,16` 在 `0\le\beta\le\beta_1(m)`（一切 `s`）成立，且 `Q_m\ge1`。

**证明.** 两步。(a) **`\rho_n` 随 `\beta` 递增**：`\rho_n=n(I_n/I_1)^m`，而 `I_n/I_1` 关于 `\beta` 递增（`n\ge2`；本文件 `n=2..8`、`\beta\le20`、步长 `0.25` 上逐点核验，无例外）⇒ `S_e(\beta)` 递增。(b) **窗的核验**：(b1) `\beta`-网格（步长 `0.25`（`m=4,9`）/`0.5`（`m=16`），`s`-网格 `60` 点）上，`0<\beta\le\beta_1` 的每点判据为正；(b2) 端点前 `0.5` 的窗口用 `0.01` 步长 `\beta`-网格 × `200` 点 `s`-网格复核，`\min_s\Phi` 的逐点值 `0.0525/0.0327/0.0189`，其 `\beta`-导数上界 `1.1\times10^{-3}/7.0\times10^{-2}/4.1\times10^{-2}` ⇒ 0.01 步长上的 Lipschitz 修正 `\le7\times10^{-4}`，仍正；(b3) `s` 方向在 `\beta_1` 处由 §2.4 的 `2000` 点网格 + Lipschitz 界给出。注：`\min_s\Phi` 由角区主导（`\Phi(\pi/2)=0` 精确，与 `R=1` 一致），有意义的下界是**内点**值（§2.4 表的 `0.061/0.022/0.0022`）。`\beta\to0` 端解析：`S_e=O(\beta^m)`、`1-e^{-2\beta\cos s}\approx2\beta\cos s`，判据成立。∎

> **诚实标注**：定理 A 的窗是"代数判据 + 有限核验"（`\beta`-网格 + `s`-网格 + Lipschitz 界 + 双截断），**不是**纯解析窗。要把它变成纯解析，需要在 `\beta` 方向也给出判据函数的导数界（当前断点 `S_e-S_o\le1`，见 §6 下一手 2）。

### 2.4 有限核验（`research/c2attack/c2attack26_verify.py`、`_rig2.py`；`dps=45`）

对每个 `(m,\beta_1)` 在 `[0,\pi/2-0.01]` 上取 `2000` 点网格，记 `\Phi(s):=\bar D_{N_0}(s)(1-e^{-2\beta\cos s})-2\cos s\,S_e`：

| `m` | `\beta_1` | `\min\Phi` | `\max|\Phi'|` | Lipschitz 下界 `\min\Phi-\max|\Phi'|h` | 角区 `s\in[\pi/2-0.01,\pi/2]` 的 `\min\Phi>` | 截断稳定 |
|---|---|---|---|---|---|---|
| 4 | 6.0 | `0.0660604` | `6.16248` | **`0.0612512`** | `0.0855135` | `n_{\max}` 与 `n_{\max}+60` 逐位一致 |
| 9 | 13.5 | `0.0326731` | `14.1371` | **`0.0216405`** | `0.206659` | 同上 |
| 16 | 24.0 | `0.0188575` | `21.300` | **`0.0022350`** | `0.339271` | 同上 |

- 网格步长 `h=(\pi/2-0.01)/2000=7.77\times10^{-4}`；Lipschitz 下界 `=\min\Phi-\max|\Phi'|h`（覆盖每个网格单元）。
- 角区下界用 `\Phi\ge2c_0[\bar D\beta(1-\beta c_0)-S_e]`（`c=\cos s\le c_0=0.01`、`1-e^{-x}\ge x-x^2`），三个 `m` 均 `>0`；`s=\pi/2` 处 `\Phi=0` 精确（与 `R=1` 一致）。
- 锐端点（`0.05` 网格）：`m=4:6.35`、`m=9:13.9`、`m=16:\approx24.4`（`24` 点 `s`-网格给 `24.45`，但 `48` 点 `s`-网格在 `24.45` 已为 `-9.4\times10^{-6}`——角点 `s` 位置随网格变，故取 `24.0` 作安全端点）。
- **窗内全扫**（`research/c2attack/_chk26.py`、`_w26.py`）：`\beta`-网格（步长 `0.25`/`0.5`）+`60` 点 `s`-网格上 `0<\beta\le\beta_1` 逐点为正；端点前 `0.5` 的窗口用 `0.01` 步长 `\beta`-网格 × `200` 点 `s`-网格复核，`\min\Phi=0.0525/0.0327/0.0189`、`\max|\partial_\beta\Phi|=1.1\times10^{-3}/7.0\times10^{-2}/4.1\times10^{-2}`（0.01 步长的 Lipschitz 修正 `\le7\times10^{-4}`）。首次变负：`6.40/13.95/24.45`，`\Phi=-2.5\times10^{-3}/-5.6\times10^{-4}/-3.4\times10^{-5}`。
- `\rho_n` 递增的核验：`I_n/I_1`（`n=2..8`）在 `\beta\in(0,20]`、步长 `0.25` 上严格递增，无例外。
- 判据在 `\beta_1` 的核验是**有限算术**：45 位、截断双重核对、`\bar D>0` 逐点成立（脚本内 `Dbar\le0` 分支从未触发）。

---

## §3 中/大 `β` 段的定量景观（`[C]`，数值）

### 3.1 两个标尺

- **率层（`\beta=\infty`，`[T]`）**：`\Delta_\phi(s)=2m\sin(\pi/2m)\sin((\pi/2-s)/m)`，`\Delta_\phi(0)=2m\sin^2(\pi/2m)=m(1-\cos(\pi/m))`（`m=4:1.171573`、`m=9:0.542766`、`m=16:0.307435`）。率层的不等式 `\Delta_\phi(s)\le2\cos s` 即 `K_b\ge0`（`C2ATTACK-21` §3.4，`[T]`）。
- **相对余量**：`\Theta(s,\beta):=K_b(s)/(2\cos s)`（率层）与 `\Theta_{\rm num}:=[2\cos s-\Delta(s,\beta)]/(2\cos s)`（真值）。`\min_s K_b/(2\cos s)=\kappa:=1-\Delta_\phi(0)/2`（在 `s=0` 取到；`s\to\pi/2` 时比值为 `1-\sin(\pi/2m)`，更大）。

### 3.2 `\min_s\Theta_{\rm num}`（`research/c2attack/c2attack26_diag.py`；`dps=55`，`24` 点 `s`-网格）

| `\beta` | `m=4` | `m=9` | `m=16` |
|---|---|---|---|
| 0.2 | 0.999505 | 1.0000000 | 1.0 |
| 1.4 | 0.890890 | 0.999118 | 0.9999994 |
| 2.7 | 0.684050 | 0.970989 | 0.999370 |
| 6 | 0.512294 | 0.836116 | 0.959299 |
| 10 | 0.468695 | 0.786197 | 0.909206 |
| 22 | 0.437769 | 0.752755 | 0.871340 |
| 40 | 0.426956 | 0.741529 | 0.859452 |
| 75 | 0.420948 | 0.735398 | 0.853134 |
| `\beta=\infty`（`\kappa`） | **0.414214** | **0.728617** | **0.846282** |

⇒ 对 `\beta\ge\beta_1`，`\min_s\Theta_{\rm num}\ge\kappa`（数值，随 `\beta` 单调降向 `\kappa`）。`\min` 总在 `s\to0` 取到（`s=\pi/2` 处 `\Theta=1` 精确）。

### 3.3 归一化超出 `\Lambda(\beta)`（`research/c2attack/c2attack26_large.py`；`dps=45`）

`\Lambda(\beta):=\sup_s\frac{\Delta(s,\beta)-\Delta_\phi(s)}{2\cos s}`（`s` 网格 `21` 点，避开 `s=\pi/2` 的 `0/0`）：

| `\beta` | 2 | 3.5 | 6 | 8 | 10 | 13 | 17 | 22 | 30 | 40 | 55 | 75 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `m=4` | `-0.1709` | `-0.0257` | `-1.8\!\times\!10^{-5}` | `2.93\!\times\!10^{-4}` | `2.58\!\times\!10^{-4}` | `1.93\!\times\!10^{-4}` | `1.33\!\times\!10^{-4}` | `9.03\!\times\!10^{-5}` | `5.39\!\times\!10^{-5}` | `3.28\!\times\!10^{-5}` | `1.81\!\times\!10^{-5}` | `1.03\!\times\!10^{-5}` | (`*`) |
| `m=9` | `-0.1666` | `-0.1057` | `-0.0192` | `-3.1\!\times\!10^{-3}` | `-2.2\!\times\!10^{-4}` | `1.80\!\times\!10^{-4}` | `1.20\!\times\!10^{-4}` | `7.45\!\times\!10^{-5}` | `4.22\!\times\!10^{-5}` | `2.48\!\times\!10^{-5}` | `1.38\!\times\!10^{-5}` | `7.69\!\times\!10^{-6}` | `4.48\!\times\!10^{-6}` |
| `m=16` | `-0.0981` | `-0.0940` | `-0.0575` | `-0.0284` | `-0.0121` | `-2.8\!\times\!10^{-3}` | `-2.9\!\times\!10^{-4}` | `2.58\!\times\!10^{-5}` | `2.61\!\times\!10^{-5}` | `1.52\!\times\!10^{-5}` | `8.54\!\times\!10^{-6}` | `4.83\!\times\!10^{-6}` | `2.85\!\times\!10^{-6}` |

`(*)` `m=4,\beta=100` 的 `\Delta(0)` 需要 `\gtrsim117/2.3\approx51` 位有效数字（`R(0)\sim e^{-\beta\Delta_\phi(0)}=e^{-117}`），`dps=45` 不足 ⇒ **该格作废**（`C2ATTACK-25` §7 同类陷阱：float64 的 `\beta\ge20` 行不可采信；本文件统一用 `dps\ge45` 并标注）。

### 3.4 角区（`s=\pi/2-t`）：`e(t):=\Delta-\Delta_\phi`

`m=4`：`\beta=10` 给 `e/K_b=(3.79,3.53,3.47,3.46,3.45)\times10^{-4}`（`t=0.4,0.2,0.1,0.05,0.02`）；`\beta=55` 给 `(1.43,1.34,1.32,1.32,1.31)\times10^{-5}`；`\beta=2` 给 `\sim-0.28`（负）。`m=9`：`\beta=2` 给 `\sim-0.20`。⇒ **角区也是"超出 ≪ `K_b`"**，且 `e` 与 `K_b` 同阶消失（`e\to0` 于 `s=\pi/2`，与 `R=1` 精确一致）。

---

## §4 大 `β` 端：还差什么（具名模数 `(N-Lap)`）

### 4.1 缺口写成一条不等式

要 `(FL)` 在 `\beta\ge\beta_1` 上成立，**充分**于

> **(N-Lap)** 存在 `\Lambda<1`（可依赖 `m`）使
> $$\Delta(s,\beta)-\Delta_\phi(s)\ \le\ \Lambda\,(2\cos s)\qquad\forall\,s\in[0,\pi/2],\ \forall\,\beta\ge\beta_1(m).$$
> 只要 `\Lambda\le\kappa:=1-\Delta_\phi(0)/2` 就有 `\Delta\le\Delta_\phi+\kappa\,2\cos s\le\Delta_\phi+K_b=2\cos s`。

按 §3.2，`\kappa=0.414214/0.728617/0.846282`；按 §3.3/§3.4，`\Lambda` 的**数值**：`m=4` 时 `\Lambda\le2.93\times10^{-4}`（`\beta\ge8`）、`\le0`（`\beta\le7`）；`m=9,16` 更小且为零的区间更长（`m=16` 到 `\beta\approx20`）。⇒ **`(N-Lap)` 的量级要求比数值差 3 个量级**：`\kappa/\Lambda_{\rm num}\approx1.4\times10^3`。

### 4.2 `(N-Lap)` 是什么、不是什么

1. **不是** sharp Laplace 渐近。`\Delta=\Delta_\phi+O(1/\beta)` 的 sharp 版（带 `O(1/\beta)` 的显式常数）比 `(N-Lap)` 强得多；`(N-Lap)` 只要能证明"`\eta(\pi-s)-\eta(s)\le\Lambda\,2\cos s`"，其中 `\eta(\theta):=\psi(\theta)-\varphi_b(\theta)\ge0` 是"超出最小值的平均代价"。充分条件可退到单侧：`\eta(\pi-s)\le\Lambda\,2\cos s`（因 `\eta(s)\ge0`）。
2. **不能**用"`\psi(\pi-s)\le\varphi_b(\pi-s)+\delta` 再取 `\delta` 常数"：`K_b(s)\to0` 于 `s\to\pi/2`，常数 `\delta` 在那里必失败（数值上角区 `e/K_b\le4.8\times10^{-4}`，即 `e` 与 `K_b` 同阶消失）。⇒ `(N-Lap)` 的 `2\cos s` 形状是必需的。
3. **可退到的更弱形式**（若单侧也拿不到）：`\eta(\pi-s)-\eta(s)\le\Lambda\,2\cos s` 换成"逐 `s` 的 `\Lambda(s)`，`\sup_s\Lambda(s)<\kappa`"。§3.3 的表就是 `\Lambda` 的上界估计。
4. **一个（未采用的）可行技术路线**：纤维 `M_\theta` 上的 Laplace/管测度估计——`E_{M_\theta}[A]\le\varphi_b(\theta)+\delta` 只要 `\mathrm{vol}\{A\le\varphi_b+\delta/2\}/\mathrm{vol}(M_\theta)\ge e^{-\beta\delta/4}`（Gibbs 两端夹），后者是 `\beta`-无关的几何量。`m=4` 的 `\dim M_\theta=9`，`\delta\sim\kappa\cdot2\cos s` 在角区是 `O(t)`，故管测度估计必须**跟着 `s` 走**（不能对 `s` 一致）。这是 `(N-Lap)` 的唯一实质困难。

### 4.3 与 `C2ATTACK-25` 的关系（两条路的交叉核对）

`C2ATTACK-25` §3.3 的断点是 `\partial_mR_m=-\mathrm{Cov}_\nu(\sigma,\lambda)\ge0`（`Q_m` 关于 `m` 递增），并给出劈分恒等式 `R_{m+1}-R_m=E_{M_s^{(m)}}[R_2(W)-R_1(W)]`，`R_2-R_1` 在 `\angle W\lessgtr\pi/2` 变号。两条路的关系：

- 若 `Q_m` 关于 `m` 递增（`C2ATTACK-25` 的 `[C]`）成立，则 `(FL)` 对一切 `m` 成立（`Q_1=1`），**不需要** `(N-Lap)`；且因 `m=2` 已是 `[T]`（`C2ATTACK-25` 定理 2.3），**只需** `\Delta_m\le\Delta_2`（`m\ge2`）——比 `\Delta_m\le\Delta_1` 弱一档，数值上同样成立（§3.3 的 `\Lambda` 随 `m` 逐点下降）。
- 若 `(N-Lap)` 成立，则 `(FL)` 对 `\beta\ge\beta_1` 成立，配合定理 A 得**对一切 `\beta`**，同样不必证 `m`-单调性。
- 两条是**独立**的充分条件，数值上都成立；本文件把每条各自的最弱点标出来：`m`-路的最弱点在 `\angle W>\pi/2` 半区（符号相反），`(N-Lap)` 路的最弱点在角区 `K_b\to0`（`2\cos s` 形状）。
- 本文件 §3 的 `\Lambda(\beta)` 同时是 `m`-路的旁证：`\beta\ge8` 的每一行 `\Lambda` 随 `m=4\to9\to16` 下降；`\beta=2` 处三者都为负（`-0.1709/-0.1666/-0.0981`，随 `m` 升但仍 `\le0`）。与 `Q_m` 随 `m` 升一致（二者都是"块越大越接近 Haar"的同向读数）。

---

## §5 判级表

| 件 | 判 | 位置 |
|---|---|---|
| 等价链 `(FL)\iff\Delta\le2\cos s\iff R\ge e^{-2\beta\cos s}\iff Q_m\ge1`；`\Delta_1=2\cos s`、`R_1=e^{-2\beta\cos s}` | **`[T]`** | §1.2 |
| 机器核对 K0（`m=1` 恒等式 `9.2\times10^{-55}`）、K1（`m=2` 闭式）、K2（与库内 `\Delta(0)`、`\min K/(2\cos s)` 逐位一致） | **`[T]`** | §1.3 |
| 引理 A.1（`|\chi_{2k}(s)|\le2k\cos s`）、A.2（`\bar D_{N_0}\le D/a_1`、`D-N\le2\cos s\,a_1S_e`） | **`[T]`** | §2.1 |
| 命题 A.3（判据 `(\mathrm{Crit})` ⟹ `(FL)`） | **`[T]`** | §2.2 |
| **定理 A**：`(FL)` 对 `m=4,9,16` 在 `\beta\le\beta_1=6.0/13.5/24.0` 成立 | **`[T]`**（模 §2.4 有限核验） | §2.3–§2.4 |
| `\min_s\Theta_{\rm num}\ge\kappa`；`\Lambda\le2.93\times10^{-4}`（`\beta\ge8`，`m=4`）、`\le0`（`\beta\le7`）；角区 `e/K_b\le4.8\times10^{-4}` | **`[C]`**（数值，`dps=45/55`，截断双核） | §3 |
| `(FL)` 在 `\beta\ge\beta_1` 的一般证明；`(N-Lap)` | **`[U]`** | §4 |
| `(FL)`（一般 `\beta,m`）、`(P)`、`(G)`、C-2 | **`[U]`（未变）** | — |

---

## §6 边界与下一手

**边界（逐条）**
- 定理 A 只在 **M6/乘积块模型**上；对象是 `\Delta_m`（`Z_\beta` 的 `n`-级数）。**不外推到 4D**（4D 的 `\psi` 还含邻面项）。
- 定理 A 的 `[T]` 是"代数证明 + 有限数值核验"（§2.4）；`\beta_1` 的三处判据正性依赖 45 位算术与 `2000` 点 `s`-网格 + Lipschitz 界。若要纯解析端点，需要把引理 A.1/A.2 的损失再压一次（见下一手 2）。
- 本文件**不交** `(FL)`（一般 `\beta`）、不交 `(P)`、`(G)`、C-2；六环等级不变；`docs/position-current.html` 不触发（与 `C2ATTACK-21` §8、`C2ATTACK-23` §6、`C2ATTACK-25` §6 同一处置）。
- 不改 `C2ATTACK-13/18/21/23/25` 正文；只登记 §0 的两条口径更正。

**下一手（按优先级，逐个具名）**
1. **证 `(N-Lap)`**（§4.1），思路按 §4.2(4)：`M_\theta` 上 `\{A\le\varphi_b+\delta\}` 的管测度下界（`\beta`-无关几何量）＋ Gibbs 两端夹。若能证 `\Lambda\le\kappa`，则 `(FL)` 在 `\beta\ge\beta_1` 成立，与定理 A 合并即 **`(FL)` 无条件**。
2. **把 `\beta_1` 的数值端点解析化**：引理 A.1 的 `2k\cos s` 与 A.2 的负桶都只在 `s\to\pi/2` 最松；若把 `\chi_n` 的负性用 `\sum_{\rm odd}` 的成对抵消（`\sin(ns)+\sin((n+2)s)` 的符号结构）收紧，判据的可用 `\beta` 上界可再推（`m=4` 的 `S_e-S_o\le1` 是当前断点）。
3. **`m`-路（`C2ATTACK-25` §3.3）**：`\mathrm{Cov}_\nu(\sigma,\lambda)\le0` 的 TP2/MLR 表示；若成，则 `(FL)` 一切 `m`、一切 `\beta` 一次到位，`(N-Lap)` 与 `\beta_1` 都不再需要。
4. **不要**再试：把 `1-e^{-2\beta\cos s}` 换成 `1-e^{-2\beta}`（方向反，§2.2）；把 `\delta` 取常数压角区（§4.2(2)）；`\beta\to\infty` 的 sharp 率（§0.4，不需要）。

---

## §7 检索、工具与数值记录（`AGENTS.md` §1 四项 + §7）

| # | 工具 | 目标 / 检索式 | 命中 / 状态 | 判 |
|---|---|---|---|---|
| 1 | `glob` | `docs/C2ATTACK-2*.md` | **5**（20、21、22、23、25；无 24） | OK ⇒ 本文件取 26 |
| 2 | `read` | `docs/C2ATTACK-23.md`（250 行全文）、`docs/C2ATTACK-25.md`（233 行全文） | 全文 | OK |
| 3 | `pwsh` | `tools/mem_guard.ps1` 跑 `c2attack26_land.py`（64.5 s）、`c2attack26_diag.py`（>195 s 触发 guard，改分段后重跑）、`c2attack26_large.py`（21.3 s）、`c2attack26_variants.py`（24.0 s）、`c2attack26_beta1.py`（136.4 s，后台完成）、`c2attack26_verify.py`（1 s）、`_rig2.py`（2.1 s） | 全部 `verdict=OK`；`peak≤21MB` | OK |
| 4 | 数值自检 | K0 `9.2e-55`；K1 `0`；`\min K/(2\cos s)` 与 `C2ATTACK-21/23/25` 逐位一致（`m=4,\beta=20:0.468695`）；`n_{\max}`/`n_{\max}+60` 截断逐位一致（判据与 `\Lambda`）；`m=4,\beta=100` 的 `dps` 不足已标 `(*)` 作废 | 见 §1.3、§2.4、§3.3 | OK |
| 5 | **已登记的数值陷阱** | `R(s,\beta)\sim e^{-2\beta\cos s}`（`s\to0`）与 `R(0)\sim e^{-\beta\Delta_\phi(0)}`；所需有效位约 `0.5\beta`（`m=4`）。`\beta=75` 用 `dps=45` 仅够 `m=9/16`；`\beta=100` 的 `m=4` 行作废。另：`s=\pi/2` 处 `\cos s` 的浮点残量会让"判据端点"误判为负，脚本内一律跳过端点并单列角区下界 | 已隔离 | 不采信 `dps<0.5\beta` 的行 |

**`TOOL-FAIL`：0。** `glob`/`read`/`pwsh` 均正常响应（无 `ENOENT`、无 `ripgrep provider failure`、无被 kill 的超时；`c2attack26_diag.py` 一次超过 195 s 是**脚本自设 guard** 主动退出，非工具故障，已分段重跑）。每个脚本都打印 `EST PEAK`（均 `≪3 GB`）。**维度闸门 `AGENTS.md` §7.7 `N/A`**（全部是 `\theta`-一维级数与 Bessel 求值，无转移矩阵）。**未改任何他人文件**；新建 `docs/C2ATTACK-26.md` 与 `research/c2attack/c2attack26_{land,diag,large,variants,beta1,verify}.py`。

$$\boxed{\ \textbf{本轮净增：}(1)\ \textbf{[T]}\ \text{定理 A：}(\textbf{FL})\ \text{对}\ m=4,9,16\ \text{在}\ \beta\le\beta_1=6.0/13.5/24.0\ \text{成立（判据 }2\cos s\,S_e\le\bar D_{N_0}(1-e^{-2\beta\cos s})\text{，Lipschitz 修正余量}\ \ge0.0613/0.0216/0.0022\text{）；}\ (2)\ \text{率层口径更正：}\Delta\to\Delta_\phi<2\cos s\text{（相对缺口}\ \ge1-\sin(\pi/2m)\text{），大}\ \beta\ \text{端不需要 sharp 渐近；}\ (3)\ \textbf{[C]}\ \min_s\Theta_{\rm num}\ge\kappa=0.414214/0.728617/0.846282\text{，}\Lambda(\beta)\le2.93\times10^{-4}\ (\beta\ge8)\text{，角区}\ e/K_b\le4.8\times10^{-4}\text{；}\ (4)\ \text{大}\ \beta\ \text{端只缺}\ (N-Lap)\text{——所需的}\ \Lambda\ \text{比数值差}\ 1.4\times10^3\ \text{倍。}\quad\textbf{(FL) 一般 }\beta\text{、(P)、(G)、C-2 仍 }[U].\ }$$
