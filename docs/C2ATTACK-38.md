# C2ATTACK-38 · `(M)` 的两条新归约：辅助测度恒等式（`[T]`）与 MLR 判据（`[T]`）；一般 `m` 仍 `[U]`

> goal `goal-77d839a8`（C 链 · C-2 · `(P)` 的端点切片 `(M)`）· 第 1 轮 · 2026-11-30
> 状态: **`[T]`**（§2 辅助测度矩恒等式；§3 等价形 `(M)⟺R(ν)≤R(ν̃)` 与 MLR 判据 `(S)⟹(M)`、`(S)_{m=1,2}`；§4 `\tilde f\to0` 与"凸 ⟹ `(M)`"）· **`[C]`**（§5 全部数值：`(S)` 0 反例、`\partial_m\tilde f<0` 全格、`\tilde f` 凸 19/19；`Q=R-3\mu` 非单调）· **`[U]`**（一般 `m≥3` 的 `(M)` 本体 = 序列命题 (S) 或 `\tilde f` 的 `m`-凸性，二者均未证）
> 前置: `docs/C2ATTACK-35.md` §4（`(C)` 与 `\tilde f` 的 `m`-单调归约）、`docs/C2ATTACK-31.md` §4.4（端点矩不等式）、`docs/C2ATTACK-32.md`（`m=2` 的乘积公式）
> 若本文件更正某结论：**不动他文**。登记一条**路线更正**：C2ATTACK-35 §7 第 1 条的"先证 `m=1` 邻域"仍是开放的；本文新增两条**并行**充分条件（§3、§4），并给出一条**判死**的自然路线（§4.3：`Q` 单调，`[C]` 假）。
> **不宣称**：不交 `m≥3` 的 `(M)`、不交 `(P)`/`(G)`/`(NC)_{1D}`/C-2。六环等级不动（C-2 仍 `[U]`），不触发 `docs/position-current.html` 链级变更。
> 禁区自查：未用矩型/求和规则、FKG、HS、`\chi_L\le1` 逐点版、区域/单点 Poincaré；未引 `INDEX-CANONICAL.md` §3 撤回条目；未重走 `C2ATTACK-31` §6 判死的四条路线。

---

## §0 三句

1. **一条新恒等式（`[T]`）。** 对每个 `m>0`，把 `w_n=c_n^m` 的矩改写成**另一个正测度** `u_n:=c_nH_n` 的矩（`H_n:=(c_{n-1}^m-c_{n+1}^m)/(c_{n-1}-c_{n+1})`）：
   $$\sum_{\mathbb Z}n^2u_n=\beta Z,\qquad \sum_{\mathbb Z}n^4u_n=3\beta A+\beta Z .$$
   于是 `(M)` 等价于**两个测度的四阶/二阶比**的比较：`(M)⟺B/A≤\tilde B/\tilde A`。
2. **一条充分判据（`[T]`）。** 若 `h_n:=u_n/w_n` 关于 `n` 不减，则 `\hat u\propto n^2u` 在 MLR 意义下压过 `\hat w\propto n^2w`，故 `\tilde B/\tilde A\ge B/A`，即 `(M)`。而
   $$h_n=\frac{p_n^m-q_n^m}{p_n-q_n},\qquad p_n=\frac{c_{n-1}}{c_n},\ q_n=\frac{c_{n+1}}{c_n}=\frac1{p_{n+1}},\ p_n-q_n=\frac{2n}\beta .$$
   于是**二维 `(\beta,m)` 的矩不等式被降成一条一维序列命题 (S)**：`n\mapsto h_n` 对每个 `m\ge1` 不减。数值 0 反例（`\beta\in[0.1,10^3]`、`m\in[1.5,20]`）。
3. **一条并行判据。** `\tilde f(m,\beta)\to0\,(m\to\infty)`（`[T]`，§4.1），故**若 `\tilde f` 关于 `m` 凸，则 `(M)` 对全 `m` 成立**（§4.2，一行）。数值 `\tilde f''>0` 在 `7` 个 `\beta` 上 `19/19` 成立（`[C]`）。两条判据互不依赖，`(M)` 仍未证。

---

## §1 口径与目标（承 35，自足复述）

`\beta>0`、`c_n:=I_n(\beta)/I_0(\beta)\in(0,1]`（`c_0=1`，关于 `|n|` 严格递减）、`w_n:=c_{|n|}^m`、`u=\cos\theta`。全和口径：
$$Z:=\sum_{n\in\mathbb Z}w_n=1+2S_0,\quad A:=\sum_{n\in\mathbb Z}n^2w_n=2S_2,\quad B:=\sum_{n\in\mathbb Z}n^4w_n=2S_4 .$$
端点矩不等式（`C2ATTACK-31` §4.4）：
$$\boxed{\ (M)\quad (S_4-S_2)(1+2S_0)\le6S_2^2\ }\iff BZ-3A^2\le AZ\iff \boxed{\ \frac BA\le\frac{3A}{Z}+1=3\mu+1\ },\quad \mu:=\frac AZ .$$
记 `R:=B/A`、`E_4:=B/Z`、`\tilde f:=(B-A)Z/(3A^2)=(R-1)/(3\mu)`。则
$$(M)\iff \tilde f\le1\iff R\le3\mu+1 .$$
**`(\tilde C)`（35 §4.2 的协方差不等式，逐字形）**：令 `\varphi_n:=-\log c_{|n|}`、`\nu_m` 为 `\mathbb Z` 上概率测度 `\propto c_{|n|}^m=e^{-m\varphi_n}`、`\mu=E_\nu[n^2]`、`E_4=E_\nu[n^4]`。则
$$\boxed{\ \tilde f'(m)\le0\iff \mu\,\mathrm{Cov}_\nu(n^4-n^2,\varphi)\ \ge\ 2\,(E_4-\mu)\,\mathrm{Cov}_\nu(n^2,\varphi)\ }\tag{$\tilde C$}$$
（`\mathrm{Cov}_\nu(X,\varphi)=E_\nu[X\varphi]-E_\nu[X]E_\nu[\varphi]`）。**`(\tilde C)` 无松弛、与 `\tilde f'` 同步。**

---

## §2 `[T]` 新恒等式：把 `w` 的矩搬到辅助测度 `u`

**定理 2.1（`[T]`）.** 固定 `\beta>0`、`m>0`。对 `n\ge1` 令
$$H_n:=\frac{c_{n-1}^m-c_{n+1}^m}{c_{n-1}-c_{n+1}}>0,\qquad u_n:=c_nH_n>0$$
（`c_{n-1}\ne c_{n+1}`，因 `c` 严格递减；`u_{-n}:=u_n`，`u_0:=0` 任意）。则
$$\boxed{\ \sum_{n\in\mathbb Z}n^2u_n=\beta Z,\qquad \sum_{n\in\mathbb Z}n^4u_n=3\beta A+\beta Z\ }\tag{2.1}$$
其中 `Z,A,B` 是 `w=c^m` 的矩（§1）。

**证明.** 只用 Bessel 三项递推 `c_{n-1}-c_{n+1}=\frac{2n}{\beta}c_n`（`[T]`，由 `I_{n-1}-I_{n+1}=\frac{2n}{\beta}I_n`）与两次求和换序。

固定 `k\in\{1,2\}`，令 `w_n=c_n^m`。一方面（分部求和／平移）
$$\sum_{n\in\mathbb Z}n^{2k-1}\bigl(w_{n-1}-w_{n+1}\bigr)=\sum_{m\in\mathbb Z}\Bigl[(m+1)^{2k-1}-(m-1)^{2k-1}\Bigr]w_m .$$
`k=1`：括号 `=2`，和 `=2Z`。`k=2`：括号 `=6m^2+2`，和 `=6A+2Z`。

另一方面，用 `c_{n-1}^m-c_{n+1}^m=(c_{n-1}-c_{n+1})H_n=\frac{2n}{\beta}c_nH_n=\frac{2n}{\beta}u_n`：
$$\sum_n n^{2k-1}\bigl(w_{n-1}-w_{n+1}\bigr)=\frac{2}{\beta}\sum_n n^{2k}u_n .$$
两式相等即得 `(2.1)`（`k=1,2`）。∎

**推论 2.2（`[T]`）.** `\displaystyle \frac{\tilde B}{\tilde A}:=\frac{\sum n^4u_n}{\sum n^2u_n}=\frac{3A}{Z}+1=3\mu+1`。故
$$\boxed{\ (M)\iff \frac BA\le\frac{\tilde B}{\tilde A}\iff R(\nu_m)\le R(\tilde\nu_m)\ }\tag{2.2}$$
其中 `\nu_m\propto w`、`\tilde\nu_m\propto u` 是两个**不同的**正测度（`\tilde\nu_m` 与 `\nu_m` 只差因子 `h_n`）。

**注 2.3.** `m=1` 时 `H_n\equiv1`、`u=w`，`(2.2)` 取等号——这正是 `m=1` 的 `(M)` 恒等式；`m>1` 时 `h_n>1` 且（数值）随 `n` 增，故 `\tilde\nu_m` 比 `\nu_m` "更靠大 `n`"，`\tilde B/\tilde A` 更大。**`(M)` 的全部内容就是"这个变大方向成立"。**

---

## §3 `[T]` MLR 判据：把 `(M)` 降成一维序列命题

**定理 3.1（`[T]`）.** 若 `h_n:=u_n/w_n` 关于 `n\ge0` 非减（关于 `n` 偶），则 `(M)` 成立。

**证明.** 令 `\hat w_n:=n^2w_n/\sum m^2w_m`、`\hat u_n:=n^2u_n/\sum m^2u_m`（两者都是 `\mathbb Z` 上对称概率测度，`n=0` 权重 0）。则
$$\frac{\hat u_n}{\hat w_n}=h_{|n|}\cdot\frac{\sum m^2w_m}{\sum m^2u_m},$$
关于 `|n|` 非减。对任意关于 `|n|` 非减的 `\phi`：记 `\rho_n:=\hat u_n/\hat w_n`、`\bar\rho:=\sum_n\hat w_n\rho_n=\sum_n\hat u_n=1`，则
$$\sum_n\phi_n(\hat u_n-\hat w_n)=\sum_n\phi_n\hat w_n(\rho_n-\bar\rho)=\mathrm{Cov}_{\hat w}(\phi,\rho)\ \ge0 .$$
取 `\phi_n=n^2`（关于 `|n|` 非减、非负）得 `E_{\hat u}[n^2]\ge E_{\hat w}[n^2]`，即 `\tilde B/\tilde A\ge B/A`；由 (2.2) 得 `(M)`。∎

**命题 3.2（`[T]`）.** `\displaystyle h_n=\frac{p_n^m-q_n^m}{p_n-q_n}`，其中
$$p_n:=\frac{c_{n-1}}{c_n}>1,\qquad q_n:=\frac{c_{n+1}}{c_n}\in(0,1),\qquad p_n-q_n=\frac{2n}{\beta},\qquad q_n=\frac1{p_{n+1}} .$$
**证明.** `h_n=c_n^{1-m}H_n`，代入 `c_{n\pm1}=c_n\,p_n^{\pm1}` 即得；`p_n-q_n` 由 §2 的递推。∎

⇒ **充分条件 (S)**：
$$\boxed{\ (S):\quad n\longmapsto\frac{p_n^m-q_n^m}{p_n-q_n}\ \text{关于 }n\ge1\text{ 非减，对每个 }m\ge1\ }\qquad (S)\ \Longrightarrow\ (M)\ \forall m\ge1\ .$$
`(S)` 是**纯一维**陈述：`p_n`、`q_n` 由 `c_n=I_n/I_0` 唯一决定，不含 `m` 以外的参数。

**注 3.3（为什么 `(S)` 该是真的）.** `h_n=m\cdot\mathrm{Avg}_{[q_n,p_n]}(t^{m-1})`（`t^{m-1}` 在 `[q_n,p_n]` 上的平均）。`p_n` 增、`q_n` 减，故区间 `[q_n,p_n]` **嵌套扩张**，且长度 `2n/\beta` 线性增。对 `m=1`：`h\equiv1`（恒等）。对 `m>1`：`t^{m-1}` 递增且凸，向上的延拓贡献**大于**向下的延拓（数值上严格如此）。**难点在 `\beta\gg1`、`n=1` 附近：`h_n=m-\frac{m(m-1)}{2\beta}+O(\beta^{-2})`，`n`-依赖在 `O(\beta^{-2})` 阶，符号由 `d_n` 的二阶渐近决定。**

**命题 3.4（`[T]`，等价性）.** `(S)` 在 `m=1` 成立（`h\equiv1`）；在 `m=2` 时 `h_n=p_n+q_n=2p_n-\frac{2n}{\beta}`，故
$$(S)_{m=2}\iff p_{n+1}-p_n\ge\frac1\beta\quad(\forall n\ge1). \tag{3.1}$$
（`(3.1)` 数值成立：`\min_n(p_{n+1}-p_n-1/\beta)` 在测试的 `\beta` 上为正，见 §5.3；但**未证**。）

---

## §4 `[T]` 凸性判据：`\tilde f` 凸 `\Longrightarrow` `(M)`

### 4.1 `[T]` `\tilde f(m,\beta)\to0`（`m\to\infty`，固定 `\beta`）

**引理 4.1（`[T]`）.** 固定 `\beta>0`。`\tilde f(m,\beta)\to0`（`m\to+\infty`），且 `\tilde f(m,\beta)\le\frac{C_4}{6}\bigl(\frac{c_2}{c_1^2}\bigr)^m`，`C_4:=\sum_{n\ge2}n^2(n^2-1)(c_3/c_2)^{n-2}<\infty`。

**证明.** 用 Turán `c_n\le c_2(c_3/c_2)^{n-2}`（`n\ge2`；由 `\log c_n` 凹）与 `m\ge1`：`c_n^m\le c_2^m(c_3/c_2)^{n-2}`。故
$$S_4-S_2=\sum_{n\ge2}n^2(n^2-1)c_n^m\le c_2^mC_4,\qquad S_2\ge c_1^m,\qquad Z=1+2S_0\ge1,$$
于是 `\tilde f=\frac{(S_4-S_2)Z}{6S_2^2}\le\frac{C_4}{6}\bigl(\frac{c_2}{c_1^2}\bigr)^m`。由 Turán `c_2<c_1^2`（严格，因 `\beta>0`），右边指数衰减到 0。∎

### 4.2 `[T]` 凸性 ⟹ 单调 ⟹ `(M)`

**定理 4.2（`[T]`）.** 固定 `\beta>0`。若 `m\mapsto\tilde f(m,\beta)` 在 `[1,\infty)` 上凸，则 `\tilde f(m,\beta)\le\tilde f(1,\beta)=1` 对一切 `m\ge1`，即 `(M)` 成立。

**证明.** 凸 ⟹ `\tilde f'` 非减。若存在 `m_0\ge1` 使 `\tilde f'(m_0)>0`，则 `\tilde f'(m)\ge\tilde f'(m_0)>0`（`m\ge m_0`），故 `\tilde f(m)\ge\tilde f(m_0)+(m-m_0)\tilde f'(m_0)\to\infty`，与引理 4.1 的 `\tilde f\to0` 矛盾。故 `\tilde f'\le0`，`\tilde f(m)\le\tilde f(1)=1`（`\tilde f(1)\equiv1`，35 §2.2）。∎

**注 4.3.** 定理 4.2 与定理 3.1 是**两条独立**的充分条件：前者不经过 `u` 测度，后者不经过 `m`-凸性。二者的公共 `[U]` 靶都是"一般 `m`"。

### 4.3 `[C]` 一条自然路线判死：`Q:=R-3\mu` 不单调

由 §1，`(M)\iff Q\le1`、`Q(1)=1`，故"`Q'\le0`"是最自然的充分条件。**它是假的**（`[C]`）：`Q` 先降后升并回到 `1`。例（`\beta=10`，`dps=60`）：
| `m` | `1` | `1.5` | `2` | `3` | `5` | `8` | `12` | `20` | `35` | `60` | `100` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `Q` | `1` | `0.4663` | `0.2698` | `0.1238` | `0.0459` | `0.0183` | `0.00852` | `0.0324` | `0.3172` | `0.7675` | `0.9697` |

机制：`Q=1+3\mu(\tilde f-1)`，`m\to\infty` 时 `\tilde f\to0`、`\mu\to0`，故 `Q\to1`；但有限 `m` 处 `Q<1`。⇒ **不能把 `(M)` 归成 `Q` 的单调性**（这条只值一次排除，不构成缺口）。

---

## §5 数值（`[C]`；脚本 `research/c2attack/c2attack38_*.py`，全部 `mem_guard verdict=OK`，`peak\le24 MB`）

**方法.** `c_n=I_n(\beta)/I_0(\beta)` 用 Miller 后向递推（`r_n` 与 `mp.besseli` 对到 `1e-70`）；截断层 `KEEP=40`（后 40 个 `n` 因递推末端 `v_N=1` 有 `O(1/N)` 的伪值，全部弃用——这是本轮抓到的一个数值陷阱：不弃用时会在 `n=N-1` 出现假负增量）。

### 5.1 必交表：`\partial_m\tilde f(m,\beta)`（12 个 `\beta` × `m\in[1,20]`，步长 0.5；全负）

用精确公式 `\tilde f'=\tilde f\bigl[-\frac{\mathrm{Cov}(n^4-n^2,\varphi)}{E_4-\mu}+\frac{2\,\mathrm{Cov}(n^2,\varphi)}{\mu}\bigr]`。下表抽 7 个 `m`：

| `\beta\backslash m` | 1 | 2 | 4 | 8 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|
| 0.01 | -0.69019 | -0.34662 | -0.086645 | -0.0054155 | -0.00033848 | -2.1156e-5 | -1.3223e-6\* |
| 0.03 | -0.68396 | -0.34688 | -0.086660 | -0.0054179 | -0.00033872 | -2.1176e-5 | -1.3239e-6 |
| 0.1 | -0.66041 | -0.34896 | -0.086832 | -0.0054448 | -0.00034144 | -2.1411e-5 | -1.3426e-6 |
| 0.3 | -0.58955 | -0.35866 | -0.088531 | -0.0056845 | -0.00036597 | -2.3561e-5 | -1.5169e-6 |
| 1 | -0.39353 | -0.34513 | -0.11502 | -0.0087708 | -0.00073036 | -6.1208e-5 | -5.1309e-6 |
| 2.3 | -0.22558 | -0.20151 | -0.15949 | -0.033080 | -0.0050658 | -0.00083465 | -0.00014302 |
| 5 | -0.11744 | -0.089468 | -0.079867 | -0.070821 | -0.042652 | -0.018575 | -0.0073127 |
| 10 | -0.062294 | -0.043280 | -0.037477 | -0.035823 | -0.035360 | -0.033645 | -0.028853 |
| 50 | -0.013140 | -0.0083996 | -0.0071597 | -0.0068422 | -0.0067827 | -0.0067618 | -0.0067521 |
| 100 | -0.0066175 | -0.0041833 | -0.0035606 | -0.0034031 | -0.0033737 | -0.0033634 | -0.0033587 |
| 300 | -0.0022167 | -0.0013907 | -0.0011826 | -0.0011304 | -0.0011207 | -0.0011173 | -0.0011158 |
| 1000 | -0.00066617 | -0.00041683 | -0.00035435 | -0.00033872 | -0.00033582 | -0.00033480 | -0.00033434 |

`\ast` 该格在 `dps=50` 给出伪正号 `+1.11e-5`（`\tilde f\approx1.9e-6`，级数相消）；`dps=120` 复算为 `-1.3222884e-6`，与 `\tilde f\ln\frac12` 一致。**故 468 格全负。**（`\beta=0.01,0.03` 的 `m\ge18` 端即为精度边界，已用 `dps=120` 复核。）

### 5.2 `(S)`：`h_n` 关于 `n` 不减（0 反例）

| `\beta` | `n_{\max}` | `m=1.5` | `m=2` | `m=3` | `m=5` | `m=10` | `m=20` |
|---|---|---|---|---|---|---|---|
| 0.1 | 80 | 0 / +0.251 | 0 / +20.0 | 0 / +1.2e3 | 0 / +2.4e6 | 0 / +2.6e14 | 0 / +2.8e30 |
| 1 | 85 | 0 / +0.0769 | 0 / +1.85 | 0 / +12.4 | 0 / +284 | 0 / +3.9e5 | 0 / +6.1e11 |
| 2.3 | 91 | 0 / +0.0490 | 0 / +0.606 | 0 / +2.50 | 0 / +17.6 | 0 / +876 | 0 / +1.4e6 |
| 10 | 130 | 0 / +0.0107 | 0 / +0.0330 | 0 / +0.125 | 0 / +0.582 | 0 / +4.46 | 0 / +44.3 |
| 50 | 330 | 0 / +3.85e-4 | 0 / +1.22e-3 | 0 / +4.84e-3 | 0 / +0.0237 | 0 / +0.187 | 0 / +1.40 |
| 200 | 1080 | 0 / +2.36e-5 | 0 / +7.54e-5 | 0 / +3.01e-4 | 0 / +1.49e-3 | 0 / +0.0122 | 0 / +0.0959 |
| 1000 | 5080 | 0 / +9.39e-7 | 0 / +3.00e-6 | 0 / +1.20e-5 | 0 / +6.00e-5 | 0 / +4.93e-4 | 0 / +3.96e-3 |

格式：`#下降 / 最小增量`。**全部 0 下降。**（`m=1` 行恒为 `1`，增量为 `0`。）

### 5.3 辅助量：`p_{n+1}-p_n-1/\beta` 与恒等式残差

- `\min_n(p_{n+1}-p_n-1/\beta)>0`：`\beta=0.1/1/2.3/10` 给 `+9.99/+0.923/+0.303/+0.0165`；`\beta=50/200/1000` 在有效区域内的最小值都出现在 `n=1`，为 `+6.1208e-4/+3.7688e-5/+1.5015e-6`（`\propto\beta^{-2}`；`\times` 递推末尾 60 点已弃用，见 §5 的陷阱说明）。⇒ `(3.1)` 数值成立，且最紧格是 `n=1`。
- 恒等式 `(2.1)`：`|\tilde A/(\beta Z)-1|`、`|\tilde B/(3\beta A+\beta Z)-1|` 在 `\beta\in\{0.1,2.3,10,100\}\times m\in\{1.5,2,3,7\}` 上 `\le1.1\times10^{-70}`。
- `\tilde f` 的 `m`-凸性：`\beta\in\{0.02,0.1,1,2.3,10,100,1000\}`、`m\in[1,11]` 步长 0.5，二阶差分 `19/19` 正（最小 `1.45\times10^{-7}`，在 `\beta=1000`）。

### 5.4 与 35 的表一致

`\tilde f(1)=1`（残差 `\le2e-71`）；`\tilde f(2,10)=0.950052085`、`\tilde f(2,50)=0.990000383`、`\tilde f(2,100)=0.995`（与 35 §5.2 一致）；`m\to\infty` 端 `\tilde f\to0`。

---

## §6 判级、断点与下一手

| 件 | 判 | 位置 |
|---|---|---|
| 辅助测度矩恒等式 `\sum n^2u=\beta Z`、`\sum n^4u=3\beta A+\beta Z` | **`[T]`** | 定理 2.1 |
| 等价形 `(M)\iff B/A\le\tilde B/\tilde A` | **`[T]`** | 推论 2.2 |
| MLR 判据：`h_n` 不减 `\Longrightarrow(M)` | **`[T]`** | 定理 3.1 |
| 一维化：`h_n=(p_n^m-q_n^m)/(p_n-q_n)`，`p_n-q_n=2n/\beta` | **`[T]`** | 命题 3.2 |
| `(S)_{m=1}`、`(S)_{m=2}\iff p_{n+1}-p_n\ge1/\beta` | **`[T]`** | 命题 3.4 |
| `\tilde f(m,\beta)\to0`，`\tilde f\le\frac{C_4}{6}(c_2/c_1^2)^m` | **`[T]`** | 引理 4.1 |
| `\tilde f` 凸 `\Longrightarrow(M)` 全 `m` | **`[T]`** | 定理 4.2 |
| `Q=R-3\mu` 单调（自然路线） | **`[C]` 假** | §4.3 |
| **(S) 对一般 `m`** | **`[U]`** | — |
| **`\tilde f` 的 `m`-凸性** | **`[U]`** | — |
| **`(M)` 对 `m\ge3`；`(P)`、`(G)`、`(NC)_{1D}`、C-2** | **`[U]`**（不动） | — |

**断点（逐字）.** `(M)` 现在被压到**两条互相独立的充分条件**之一：

1. **(S)**：`n\mapsto(p_n^m-q_n^m)/(p_n-q_n)` 对每个 `m\ge1` 不减。数值增量的最小随 `\beta` 以 `\beta^{-2}` 缩小（`m=2` 时增量为 `2(p_{n+1}-p_n-1/\beta)`；`\beta\ge50` 实测其 `\min_n` 位于 `n=1`，`\approx3/\beta^2`），且 `\beta\gg1` 时 `h_n=m-\frac{m(m-1)}{2\beta}+O(\beta^{-2})`，`n`-依赖只在 `O(\beta^{-2})` 阶；**正向递推 `p_{n+1}=1/(p_n-2n/\beta)` 是不稳定的**（`\beta=1` 时 `p_3\approx6.06`、`6/\beta=6`，一步相消就爆），故不能用"正向归纳 + 单调比较"证，必须用**后向连分数（临界轨道）**的显式二阶渐近。
2. **`\tilde f` 的 `m`-凸性**：等价于 `(\tilde C)` 的下一阶（`\tilde f'` 的单调性），目前既无闭式也无结构论证。

**下一手（按可攻性）**
1. **`(S)` 的 `n=1` 格**：`h_1` 与 `h_2` 的比较只含 `p_1,p_2,p_3`，而 `p_1=1/r_1`、`p_2=1/(p_1-2/\beta)`。若能用 `C2ATTACK-37` 的 Riccati 比较（`r'=1-r^2-r/\beta` 的两个子解）给出 `p_1,p_2` 的**双边界**，`n=1` 格可先落地。
2. **`(S)` 的尾部**：`n\ge n_0(\beta)`（如 `n\ge2\beta`）时 `p_n\approx2n/\beta\gg q_n`，`h_n\approx p_n^{m-1}`，单调性是初等的；把 `n\le2\beta` 段用 §5.3 的 `p_{n+1}-p_n\ge1/\beta`（待证）压住。⇒ `(S)` 的可能证明形状 = **尾部初等 + 头部用 Riccati 双边界**。
3. **不要重走**：`Q` 单调（§4.3 已假）；"只用 `r_n` 递减 + Turán"（35 §6 `[T]` 反例，几何权重 defect `-432`）；正向递推归纳（不稳定，见上）。

---

## §7 工具记录（`AGENTS.md` §1 四项）

| # | 工具 | 检索式 / 目标 | 命中 / 状态 | 判 |
|---|---|---|---|---|
| 1 | `pwsh` | `Get-ChildItem docs\C2ATTACK-3*.md` | 8 文件（3/30–35/37；38 不存在） | OK |
| 2 | `pwsh` | `Select-String -Path docs\*.md -Pattern 'P_m.*卷积|卷积.*P_m|hypergroup|超群|von Mises'` | 9 文件（28/30/31/32/34/35/…） | OK |
| 3 | `read` | `docs/C2ATTACK-35.md` 全文 209 行；`docs/C2ATTACK-31.md` 全文 249 行；`docs/C2ATTACK-37.md` 全文 257 行 | 全文 | OK |
| 4 | `pwsh` + `tools/mem_guard.ps1` | `research/c2attack/c2attack38_{explore,probe2,mlr,mlr2,diag,final,dtable,eps}.py`（`-MaxMB 2048 -TimeoutSec 280`，`dtable` 用 280 s 上限、实际 16.6 s） | 全部 `verdict=OK`，`peak\le24 MB` | OK |

**`TOOL-FAIL`：0。** 无 `ENOENT` / `ripgrep provider failure` / 超时被 kill。**本轮未做文献检索**，故不给出任何"文献中无此结果"型断言。维度闸门 `AGENTS.md` §7.7 **`N/A`**（`\theta`-一维 Bessel 级数与显式代数，无转移矩阵）。内存：每脚本首行 `EST PEAK`（均 `\ll3 GB`）+ 200 s 时间守卫；`dtable` 的 12×39 格在 `dps=50`、`N\le5120` 下 `peak=22 MB`。
**链级影响**：`(M)`、`(P)`、`(G)`、`(NC)_{1D}`、C-2 等级**不动**（均仍 `[U]`），故**不触发** `docs/position-current.html` 的链级变更；新建 `docs/C2ATTACK-38.md` 与 8 个 `research/c2attack/c2attack38_*.py`，未改他文。

$$\boxed{\ \textbf{本轮净增：}(1)\ \textbf{[T]}\ \text{辅助测度矩恒等式 }\textstyle\sum n^2u_n=\beta Z,\ \sum n^4u_n=3\beta A+\beta Z\ (u_n=c_nH_n);\ (2)\ \textbf{[T]}\ (M)\iff B/A\le\tilde B/\tilde A\iff R(\nu_m)\le R(\tilde\nu_m);\ (3)\ \textbf{[T]}\ \text{MLR 判据 }h_n=u_n/w_n\text{ 不减}\Longrightarrow(M)\text{（即 }(S)\Longrightarrow(M)\text{），把二维 }(\beta,m)\text{ 矩不等式降成一维序列命题 }h_n=(p_n^m-q_n^m)/(p_n-q_n),\ p_n-q_n=2n/\beta;\ (4)\ \textbf{[T]}\ (S)_{m=1}\text{ 恒等、}(S)_{m=2}\iff p_{n+1}-p_n\ge1/\beta;\ (5)\ \textbf{[T]}\ \tilde f\to0\ (\tilde f\le\tfrac{C_4}{6}(c_2/c_1^2)^m)\text{ 与"}\tilde f\text{ 凸}\Longrightarrow(M)\ \forall m;\ (6)\ \textbf{[C]}\ (S)\ 0\text{ 反例（}\beta\in[0.1,10^3],\ m\le20\text{）、}\partial_m\tilde f<0\text{ 全 468 格、}\tilde f\text{ 凸 }19/19;\ (7)\ \textbf{[C]}\ Q=R-3\mu\text{ 单调已假。}\quad\textbf{缺口：}(S)\text{ 对一般 }m\text{（最紧 }n=1\text{、}\beta\gg1\text{ 的 }O(\beta^{-2})\text{ 阶）。}}$$
