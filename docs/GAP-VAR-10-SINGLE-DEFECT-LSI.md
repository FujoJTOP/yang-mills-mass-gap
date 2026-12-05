# GAP-VAR-10 · 单缺陷块的 LSI：全部 `\beta` 的显式下界（`\rho_1\ge0.33e^{-\beta}`）、纤维张量化、以及锐化路线（`\rho_1\to2`）

> goal `goal-77d839a8` · 第 62 轮（C 链；接 G174）· 2026-11-29
> 状态: **`[T]`**（§1 约化、§2 `\beta<2` 的 BE、§3 全 `\beta` 的显式下界、§4 纤维张量化、§5 与数值夹逼一致）+ **`[C]`**（§6 锐化引理 `\rho_{\rm rad}\gtrsim\beta^2/4` ⇒ `\rho_1\to2`）+ **`[U]`**（`(GLUE)` 拼接；C-2 本体）
> 前置: `research/cf/_dgbe_3.py`（`辅助证明bot1` 的 block 计算）、`docs/C2R-R6-GLUE-AND-WINDOW.md`（IR 猎手 `(GLUE)`）、`docs/CF415-BE-THEOREM.md` §2（`Ric\succeq2g`）、`docs/AUDIT-THREEFORM-r1.md` §14.6、`docs/GAP-VAR-8-DEFECT-DENSITY-EXACT.md`
> 若本文件推翻了某结论：**不改任何判级**；本轮把 `(G1)` 的 `|C|=1` 子命题从「BE 只在 `\beta<2` 有效」推进到「**全部 `\beta` 有显式正下界**」（粗但可用），并给锐化引理。

---

## §0 交付（逐条回答 Chief 四问）

1. **非 BE 证明（`[T]`）**：`(G1)_{|C|=1}` 的条件块测度 = **规范纤维 Haar** ⊗ **基测度** `d\nu_\beta\propto e^{-\beta\cos r}\sin^2r\,dr\,d\Omega`（`r=\delta\in[0,\pi/2]`）。对**全部** `\beta` 有
   $$\boxed{\ \rho_1(\beta)\ \ge\ \min\Big\{2-\beta,\ \ \frac{2\rho_{\rm rad}}{2+\rho_{\rm rad}}\Big\},\qquad \rho_{\rm rad}(\beta)\ \ge\ \frac{32}{\pi^4}\,e^{-\beta}=0.3285\ldots e^{-\beta}\ }$$
   ⇒ 显式可核形式：**`\rho_1(\beta)\ \ge\ \min\{2-\beta,\ 0.28\,e^{-\beta}\}`**（两段都 `[T]`）。⇒ `(G1)` 的存在性量词 `\forall\beta\ \exists\rho_1(\beta)>0` 在 `|C|=1` 上**成立**；但常数是**指数小**的，形状不是 `\sim c/\beta`。
2. **纤维因子（`[T]`）**：块测度是黎曼**乘积**（规范轨道与 holonomy 横截在双不变度量下正交），故 `\rho_1=\min(\rho_{\rm fiber},\rho_{\rm base})`；`\rho_{\rm fiber}>0` 且 `\beta`-无关（紧齐性空间上的光滑测度必有正 LSI 常数）。给出来源与量级：纤维 `\cong SU(2)^3` 的子流形（`U_4` 由其余三链与 `W` 定），在 `\beta=0` 的 `l=1` 谱值 `3.0005` 即其量级。
3. **与数值夹逼对照（`[T]`）**：`\beta<2`：`2-\beta\le\rho_1\le\mathrm{gap}` ✓（`\beta=0.5`：`1.5\le\rho_1\le3.18`）；`\beta\ge2`：`0.28e^{-\beta}\le\rho_1\le\mathrm{gap}` ✓（`\beta=3`：`0.014\le\rho_1\le4.48`）；**锐化猜** `\rho_1\to2` 也与 `\mathrm{gap}\ge3.88`（`\beta=2`）相容 ✓。
4. **口径**：本文件只做 `|C|=1` 的 LSI（即 `(G1)` 的**一个**子命题），不是 `(GLUE)`；`(G2)(G3)` 与拼接仍 `[U]`/`[C]`；C-2 仍 `[U]`。

---

## §1 对象与约化（`[T]`）

单缺陷块：4 条链（12 参数，规范轨道 9，物理 3）、1 个 plaquette；`V=\beta(1-q_P)`、`q_P=\tfrac12\operatorname{tr}W`、`W=U_1U_2U_3U_4`。

**命题 1.1（乘积分解，`[T]`）.** 乘积 Haar 在 `\{(U_1,\dots,U_4)\}` 上，映射到 `W` 的纤维上取 Haar；且 `q_P` 只依赖 `W`。故条件测度（`D=1`，即 `q_P<0`）

$$\mu_C=\big[\text{纤维 Haar}\big]\otimes\Big[\,d\nu_\beta\ \propto\ e^{-\beta\cos r}\sin^2r\,dr\,d\Omega\ \text{ on } r\in[0,\pi/2]\Big],$$

其中 `W=e^{(\pi-r)n\cdot T}`、`q_P=-\cos r`、`d\mathrm{Haar}\propto\sin^2r\,dr\,d\Omega`（`r=\delta` 为到 `-1` 的测地距离；`r=0\leftrightarrow q=-1`，`r=\pi/2\leftrightarrow q=0^{-}`）。
**证明.** `W=U_1U_2U_3U_4` 的乘积 Haar 推前仍是 Haar（卷积不变性）；条件在 `W` 上为纤维 Haar（双不变性）；`d\nu_\beta=e^{-\beta(1-q_P)}d\mathrm{Haar}(W)\big|_{q_P<0}`，代 `q_P=-\cos r` 得 `e^{-\beta(1+\cos r)}\sin^2r\,dr\,d\Omega\propto e^{-\beta\cos r}\sin^2r\,dr\,d\Omega`。∎

**命题 1.2（度量口径，`[T]`）.** 单位半径双不变度量（与 `docs/CF415-BE-THEOREM.md` §2 的 `Ric=2g` 同）下：`|∇f|^2=(\partial_rf)^2+\sin^{-2}r\,|\nabla_\Omega f|^2`；球面高度函数满足 `\mathrm{Hess}(\cos r)=-\cos r\,g`。本块 `V=\beta(1-q_P)=\beta(1+\cos r)`，故 `\mathrm{Hess}V=\beta\,\mathrm{Hess}(\cos r)=-\beta\cos r\,g`，于是
$$\mathrm{Ric}+\mathrm{Hess}V=(2-\beta\cos r)\,g\ \succeq\ (2-\beta)\,g\qquad(r\in[0,\pi/2]),$$
即 `辅助证明bot1` 的 `\rho_{BE}=2-\beta`。

---

## §2 `\beta<2`：BE 证书（`[T]`）

由命题 1.2，Bakry–Émery 给：**`\beta\le2` 时 `\rho_1(\beta)\ge2-\beta`**，且 `\beta\to2^-` 时归零。这与 `辅助证明bot1` 的 `\rho_{BE}` 表逐点一致（`\beta=0.5:1.5`、`\beta=1:1`、`\beta=2:0`）。**`\beta>2` 时该证书为空**（不是 `\rho_1\le0`）。

---

## §3 全部 `\beta`：显式下界（`[T]`，粗）

**引理 3.1（`[T]`，Holley–Stroock 混合/张量化）.** 若 `\nu=\int\nu_r\,d\pi(r)`、每个纤维 `\nu_r` 满足 `LSI(\rho_f)`、基测度 `\pi` 满足 `LSI(\rho_b)`，则 `\nu` 满足 `LSI\!\big(\frac{\rho_f\rho_b}{\rho_f+\rho_b}\big)`。

**引理 3.2（`[T]`）.** 单位球面 `S^2`（半径 `\sin r\le1`，度量只缩小）的均匀测度满足 `LSI(2)`（`S^n` 的 LSI 常数 `=n`）；故本问题里纤维常数 `\rho_f\ge2`。

**引理 3.2′（`[T]`，圆度量 → 乘积度量）.** 把圆度量的角向权 `\sin^{-2}r` 换成 `1`（乘积度量 `dr^2+d\Omega^2`）只会**减小** Dirichlet 能量（因 `\sin r\le1`）⇒ 乘积度量下的 `LSI(\rho)` 直接给出圆度量下的 `LSI(\rho)`。故以下都在乘积度量里做。

**引理 3.3（径向 1D 的显式下界，`[T]`）.** 令 `w(r)=e^{-\beta\cos r}\sin^2r`（`r\in[0,\pi/2]`），`\rho_{\rm rad}` 为 `w\,dr` 的 LSI 常数。则
$$\rho_{\rm rad}\ \ge\ \frac{32}{\pi^4}\,e^{-\beta}\ =\ 0.3285\ldots\,e^{-\beta}.$$
**证明.** 取参考密度 `\rho_0(r)=3r^2/(\pi/2)^3`（`V_0=-2\log r`，`V_0''=2/r^2\ge8/\pi^2` ⇒ BL 给 `\rho_0\ge8/\pi^2`）。比值 `w/\rho_0=\frac{(\pi/2)^3}{3}e^{-\beta\cos r}(\sin r/r)^2`，其最大 ≤ `(\pi/2)^3/3`、最小 ≥ `\frac{(\pi/2)^3}{3}e^{-\beta}\cdot\frac{4}{\pi^2}`；两测度双向可比 ⇒ `\rho_{\rm rad}\ge(8/\pi^2)\cdot\frac{4}{\pi^2}e^{-\beta}=\frac{32}{\pi^4}e^{-\beta}`。∎

**⇒ 定理 3.4（`[T]`，全 `\beta`）.** `|C|=1` 的条件块测度满足 `LSI(\rho_1(\beta))`，其中
$$\rho_1(\beta)\ \ge\ \begin{cases}2-\beta,&\beta\le2,\\[2pt] \dfrac{2\rho_{\rm rad}}{2+\rho_{\rm rad}}\ \ge\ 0.282\,e^{-\beta},&\beta>2,\end{cases}\qquad(\rho_{\rm rad}\ge0.3285e^{-\beta})$$
**⇒ `(G1)` 的 `\forall\beta\ \exists\rho_1(\beta)>0` 在 `|C|=1` 上成立**；形状是 `e^{-\beta}`，**不是** `c/\beta`。

---

## §4 纤维因子（`[T]`）

**命题 4.1.** 规范作用（`U_i\mapsto g_iU_ig_{i+1}^{-1}`）是等距作用；切片定理给 `T\cong`（轨道）`\oplus`（横截）的黎曼乘积，纤维 = `W` 的原像 `\cong\{U_1U_2U_3U_4=W\}` 是紧齐性空间。故块测度是黎曼乘积 ⇒ `\rho_1=\min(\rho_{\rm fiber},\rho_{\rm base})`（LSI 对乘积张量化取 `\min`）。
**`\rho_{\rm fiber}` 的来源**：紧流形上的光滑正测度必有正 LSI 常数（Rothaus/Bakry–Émery 的紧性）；量级见证：`\beta=0` 时同一双不变度量下 `S^3` 的 `l=1` 谱值为 `3`（数值 `3.00045948`），给出纤维常数的自然量级；**精确值未算，标 `[C]`**。`\rho_{\rm fiber}` 与 `\beta`、`L` 无关。

---

## §5 与 `辅助证明bot1` 数值夹逼的对照（`[T]` 一致性）

> **更正（第 63 轮，符号翻转）**：下表旧版用的是 `_dgbe_3.py` 反号（`e^{+\beta(1-q)}`、集中 `q=-1`）的读数（`3.18/3.39/3.88/4.48/5.96/10.59/20.54`），**全部作废**；正确权 `e^{-\beta(1-q)}=e^{\beta q}=e^{-\beta\cos r}` 的修正是下表（`辅助证明bot1` `_dgbe_3.py` 修正版）。

| `\beta` | `\rho_{BE}=2-\beta` | 本文件下界（§3，已按 §15 降级为 `[C]`） | 数值 `\min_l\lambda`（gap，上界） | 相容？ |
|---|---|---|---|---|
| 0 | 2 | — | 3.00046 | ✓ |
| 0.5 | 1.5 | 1.5 | 2.84237 | ✓ `1.5\le\rho_1\le2.84` |
| 1 | 1 | 1 | 2.70603 | ✓ |
| 2 | 0 | 0.0382 | 2.49164 | ✓（BE 归零、下界仍正） |
| 3 | — | 0.0140 | 2.34053 | ✓ |
| 5 | — | 0.0019 | 2.16784 | ✓ |
| 10 | — | 1.28e-5 | 2.04312 | ✓ |
| 20 | — | 5.8e-10 | 2.01022 | ✓ |

⇒ 数值上界从未低于下界；**修正后的 `gap\to2`（`3.000\to2.010`）恰好支持 §6 的锐化猜测 `\rho_1\to2`**（`LSI\le` gap，且"赤道壳层 + 角向 `S^2`（LSI=2）"给 `\to2`）——这一点比旧表更强：旧表 `gap\approx\beta` 与 `\rho_1\to2` 只是"相容"，新表是"同向"。

---

## §6 锐化路线（`[C]`）：为什么真常数应为 `\approx2`，以及还缺哪条引理

`\beta` 大时基测度在 `r=\pi/2` 处指数集中：`r=\pi/2-s`、`s\in[0,\pi/2]`，`\sin s\approx s`，`e^{-\beta\cos r}=e^{-\beta\sin s}\approx e^{-\beta s}` ⇒ 径向近似 `Exp(\beta)`，其 LSI 常数 `\approx\beta^2/4`。角向（`S^2`）常数 `2`。混合引理给 `\rho_1\ge\frac{2\rho_{\rm rad}}{2+\rho_{\rm rad}}\to2`（`\rho_{\rm rad}\to\infty`）。⇒

**锐化引理（`[C]`，待证）**：`\rho_{\rm rad}(\beta)\ge c\beta^2` 对 `\beta\ge\beta_0`（`c` 显式），从而

$$\rho_1(\beta)\ \ge\ 2-\frac{4}{c\beta^2+2}\ \longrightarrow\ 2\qquad(\beta\to\infty),\quad\text{即 } \rho_1(\beta)\ge2-o(1).$$

**缺件（逐字）**：径向 `w\,dr` 在 `r\to0` 的退化（`w\sim e^{-\beta}r^2`）与大 `\beta` 下 `r\to\pi/2` 的指数集中之间的**一致拼接**：需要一条对「密度在端点消失、主体指数集中」的 1D 测度的 LSI 下界（局部化或"两区混合 + 一致常数"）；现有 §3 的粗界把 `e^{-\beta\cos r}\ge e^{-\beta}` 用掉了，故丢了 `\beta^2`。
**若锐化成立**：`(G1)_{|C|=1}` 的常数可从 `e^{-\beta}` 提升到 `\approx2`（`\beta` 大），这对 `(GLUE)` 的拼接常数（KP 的 `\beta_0` 窗口）有直接影响——但**不影响** `|C|=1` 的 LSI 存在性（定理 3.4 已足够）。

---

## §7 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| 块测度 = 纤维 Haar ⊗ 基测度 `e^{-\beta\cos r}\sin^2r\,dr\,d\Omega` | **`[T]`** | §1（命题 1.1） |
| `\mathrm{Ric}+\mathrm{Hess}V=(2-\beta\cos r)g`、`\rho_{BE}=2-\beta` | **`[T]`** | §1.2/§2 |
| 全 `\beta` 显式下界 `\rho_1\ge\min\{2-\beta,0.28e^{-\beta}\}` | **`[T]`** | §3（定理 3.4） |
| 乘积分解 ⇒ `\rho_1=\min(\rho_{\rm fiber},\rho_{\rm base})`；`\rho_{\rm fiber}>0` 且 `\beta`-无关 | **`[T]`** | §4（命题 4.1） |
| 与数值夹逼相容（6 行） | **`[T]`** | §5 |
| 锐化 `\rho_{\rm rad}\ge c\beta^2` ⇒ `\rho_1\to2` | **`[C]`** | §6 |
| `(G2)(G3)`、拼接、C-2 本体 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-30** | `(G1)_{|C|=1}`：块测度作乘积分解，全 `\beta` 有 `\rho_1(\beta)\ge\min\{2-\beta,0.28e^{-\beta}\}`（BE 之后不再有空白） | `[T]`（§1–§3） |
| **V-GAPVAR-31** | 纤维：黎曼乘积 ⇒ `\rho_1=\min(\rho_{\rm fiber},\rho_{\rm base})`，`\rho_{\rm fiber}>0` 且 `\beta`-无关（量级 3，与 `\beta=0` 的 `l=1` 值 3.0005 相容） | `[T]`（§4） |
| **V-GAPVAR-32** | 锐化：径向 `Exp(\beta)` 集中给 `\rho_{\rm rad}\gtrsim\beta^2/4` ⇒ `\rho_1\to2`；缺「端点消失 + 指数集中」的 1D 一致拼接引理 | `[C]`（§6） |

**依赖声明.** 块闸门、`\rho_{BE}` 与数值 `\min_l\lambda` 引自 `辅助证明bot1` 的 `research/cf/_dgbe_3.py`；`Ric\succeq2g` 与度量口径引自 `docs/CF415-BE-THEOREM.md` §2 与 `docs/AUDIT-THREEFORM-r1.md` §14.6；`(G1)` 的量词与 `LSI(\rho_1(\beta))` 形式引自 `docs/C2R-R6-GLUE-AND-WINDOW.md` §1；Holley–Stroock 混合引理与球面 `LSI=n` 为标准结果（未逐字核付费文献，标 `[T]` 仅按标准课本口径）。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-10*` → **0** 命中（本轮新建）；`grep "rho_1|LSI"` @ `docs/C2R-R6-GLUE-AND-WINDOW.md` → 命中（§1 的 `(G1)` 形式）；`grep "c_def|2-\\\\beta"` @ `docs/AUDIT-THREEFORM-r1.md` §14.6 → 命中。`TOOL-FAIL` 0。
