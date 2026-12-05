# GAP-VAR-11 · 1D 径向 LSI：Prüfer 比较为什么给不出下界、以及免 HS 的等周路线（线性等周常数 `4/\pi`，`\beta`-一致）

> goal `goal-77d839a8` · 第 63 轮（C 链；接 G184）· 2026-11-29
> 状态: **`[T]`**（§1 算子与边界、§2 Prüfer 比较的方向问题、§3 等周剖面与 `4/\pi` 常数、§4 `\min\to\max` 更正）+ **`[C]`**（§3.3 Bobkov 判据的绝对常数、3D 组装）+ **`[U]`**（`(G2)(G3)`、拼接、C-2 本体）
> 前置: `docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md`、`docs/AUDIT-THREEFORM-r1.md` §15（链装师的 HS 裁定与两处更正）、`research/cf/_dgbe_3.py`
> 若本文件推翻了某结论：**修正我自己的 GAP-VAR-10**——(a) 那里 `\min\{2-\beta,0.282e^{-\beta}\}` 应写**分段/`\max`**（承 §15 更正一）；(b) 那里的 `0.282e^{-\beta}` 靠**密度比比较**（即 HS 型），按 §15 只能标 `[C]`；本文件给**免 HS** 的替代（§3）。**不改他人文件；判级不变。**
> 文件名说明：本稿起初拟题 `…-INVARIANCE`，但**「权重不变性」猜测不成立**（§1 给出正确变换 `\int(f')^2w\,dr=\int(\partial_sF)^2w^2\,ds`，权重消不掉）；实际内容改为**等周路线**，文件名仅作路径标识。

---

## §0 交付（逐条回答 Chief 五问）

1. **Prüfer/Sturm 比较：方向就不对（`[T]`，本轮核心更正）**。它给的是**谱隙**（特征值比较）；而 `LSI(\rho)\Rightarrow` Poincaré(`\rho`)，即 `\rho\le\lambda_1`。⇒ **谱隙是 LSI 常数的上界**，任何谱隙的**下**界都不能推出 `\rho` 的下界。⇒ 任务书第 1 项的 `w'/w-w_{\rm ref}'/w_{\rm ref}\le0` 比较（第 3 项要的 `\rho_{\rm rad}>0`）**在方向上不可能成功**；**该路线关闭**。
2. **端点处理（`[T]`）**：`r=0` 处 `w\sim r^2` ⇒ 自然边界 `w f'\to0` 自动满足（无边界项）；`r=\pi/2` 为 Neumann。**不能靠变量替换把权重消掉**：正确的变换是 `\int_0^{\pi/2}(f')^2w\,dr=\int_0^1(\partial_sF)^2w^2\,ds`（`s=\int w`，多出 `w^2`），故 `w` 真实进入谱与 LSI，与 `辅助证明bot1` 的 `\beta`-依赖数值一致（不是数值假象）。
3. **免 HS 的正面结果（`[T]`/`[C]`）**：1D 测度的等周剖面可精确算出：`I(v)=w(F^{-1}(v))`（`v\le1/2`，因 `w\uparrow`、`w(0)=0`；`I(v)=I(1-v)`）。且
   $$\boxed{\ I(v)\ \ge\ \frac{4}{\pi}\min(v,1-v)\qquad\text{对一切 }\beta\ }$$
   （证明只用 `e^{-\beta\cos s}\le e^{-\beta\cos x}`（`s\le x`）与 `\int_0^x\sin^2s\,ds\le\frac{\pi}{4}\sin^2x`，后者由 `h(x)=\frac{\pi}{4}\sin^2x-\int_0^x\sin^2` 的 `h(0)=h(\pi/2)=0`、单峰得）。配 **Bobkov 的「线性等周 ⇒ LSI」判据**（标准，`[T]`；绝对常数取保守 `\kappa=1/4`，未逐字核，标 `[C]`）得
   $$\rho_{\rm rad}(\beta)\ \ge\ \kappa\Big(\frac4\pi\Big)^2\ \ge\ 0.405\quad(\text{对一切 }\beta).$$
   ⇒ **径向组件的 LSI 是 `\beta`-一致的正数，且完全免 HS**；GAP-VAR-10 的 `e^{-\beta}` 损失不是本质的（那条路径靠密度比 = HS，已降级）。
4. **`\min\to\max` 更正（`[T]`）**：`\beta<2` 时应写 `\max\{2-\beta,\rho_{\rm rad}\}`；`\min` 会在 `\beta=1` 把 BE 的 `1` 丢成 `0.104`（承 `docs/AUDIT-THREEFORM-r1.md` §15 更正一）。
5. **判级**：径向组件 `[T]`（等周常数）+ `[C]`（Bobkov 绝对常数）；**3D 组装仍 `[C]`**（HS 合规 + 路线选择，§4）；`(G1)` 保持 `[C]`；C-2 仍 `[U]`。

---

## §1 算子、边界、以及「为什么不能把权重消掉」（`[T]`）

**设定.** `w(r)=e^{-\beta\cos r}\sin^2r`（`r\in(0,\pi/2)`，`\int_0^{\pi/2}w=:Z_\beta`）；径向算子
$$L_wf:=-\frac{(wf')'}{w},\qquad r\in[0,\pi/2],$$
两端自然（Neumann）边界：`r=0` 端 `w f'\to0` 自动（`w\sim r^2`），`r=\pi/2` 端 `f'=0`。Dirichlet 形式 `\mathcal E(f)=\int_0^{\pi/2}(f')^2w\,dr`。

**为什么权重不可消（`[T]`，兼作对我自己上一稿的防错）.** 令 `s(r)=\int_0^rw`、`F(s)=f(r(s))`，则 `f'=w\,\partial_sF`，故
$$\int(f')^2w\,dr=\int(\partial_sF)^2\,w^2\,ds\ \ne\ \int(\partial_sF)^2ds .$$
（`p=m=w` 的 Sturm–Liouville 问题在 Liouville 正则形下 `ds=\sqrt{m/p}\,dr=dr`，即**没有**化简。）⇒ `w` 真实影响谱与 LSI；`\beta`-依赖是本质的，不是变量选择造成的。这与 `辅助证明bot1` 的 `\min_l\lambda_l` 从 `3.00` 长到 `20.54` 一致。

---

## §2 Prüfer/Sturm 比较：能说什么、不能说什么（`[T]`）

**能说（标准）.** 对 `-(w_if')'=\lambda w_if`（Neumann），若某单调性条件成立，Prüfer 相位比较可给 `\lambda_k(w_1)\ge\lambda_k(w_2)` 一类**特征值**逐序比较。这是**谱隙**层面的陈述。

**不能给 `\rho`（本节要点）.** `LSI(\rho)` 蕴含 Poincaré 常数 `\ge\rho`，故 `\rho\le\lambda_1`。⇒ 谱隙的**下**界对 `\rho` 的下界**无信息**；要 `\rho_{\rm rad}>0` 必须用**直接的 LSI 判据**。这正是任务书第 1–3 项想走的路线在方向上不可行的原因。

---

## §3 免 HS 的正面结果：等周剖面 + 线性等周常数 `4/\pi`

### §3.1 1D 测度的等周剖面（精确，`[T]`）

对 `d\mu=w\,dr`（`w>0`、连续、`w(0)=0`、`w` 在 `[0,\pi/2]` 上严格增）：最小化 `\mu^+(\partial A)`（`\mu(A)=v`）的集合是区间；取 `[0,x]` 得边界量 `w(x)`（`w(0)=0` 不贡献），故

$$I_\mu(v)=w\big(F^{-1}(v)\big)\quad(0<v\le\tfrac12),\qquad I_\mu(v)=I_\mu(1-v)\quad(\tfrac12\le v<1),\qquad F(x)=\int_0^xw .$$

**证明.** 区间 `[a,b]` 的边界量 `=w(a)+w(b)`；`\mu([a,b])=v`。`w` 递增 ⇒ 固定 `v` 时把区间推到最左（`a=0`）最小化 `w(a)+w(b)`；此时 `w(b)=I(v)`。`v>1/2` 用补集 `I(v)=I(1-v)`。∎

### §3.2 线性等周：`I(v)\ge\frac4\pi\min(v,1-v)`（`[T]`，`\beta`-一致）

需证 `w(x)\ge\frac4\pi F(x)` 对一切 `x`。因 `s\le x\Rightarrow\cos s\ge\cos x\Rightarrow e^{-\beta\cos s}\le e^{-\beta\cos x}`，

$$w(x)=e^{-\beta\cos x}\sin^2x\ \ge\ e^{-\beta\cos x}\int_0^x\sin^2s\,ds\ \cdot\ \frac{\sin^2x}{\int_0^x\sin^2s\,ds}\ \ge\ F(x)\cdot\frac4\pi,$$

其中用了初等不等式 `\int_0^x\sin^2s\,ds\le\frac\pi4\sin^2x`（`x\in[0,\pi/2]`）。
**证明该不等式.** `h(x)=\frac\pi4\sin^2x-\int_0^x\sin^2s\,ds`；`h(0)=0`，`h(\pi/2)=\frac\pi4-\frac\pi4=0`，`h'(x)=\sin x[(\pi/2)\cos x-\sin x]` 在 `x<\arctan(\pi/2)` 为正、其后为负 ⇒ `h` 单峰且两端为 `0` ⇒ `h\ge0`。∎

### §3.3 Bobkov 判据与常数（`[T]` 判据 / `[C]` 常数）

**判据（标准）**：若 `I_\mu(v)\ge c\min(v,1-v)`，则 `\mu` 满足 `LSI(\rho)`，`\rho\ge\kappa c^2`，`\kappa` 为绝对常数（本文件取保守 `\kappa=1/4`）。

**⇒ 定理 3.4（`[C]` 常数 / `[T]` 结构）.** `\rho_{\rm rad}(\beta)\ \ge\ \tfrac14\big(\tfrac4\pi\big)^2=\tfrac{4}{\pi^2}=0.405\quad(\forall\beta>0)$。

**稳健性**：即使 `\kappa` 取更小（如 `1/16`），结论仍是 `\beta`-一致的正常数（`0.101`）；定性结论（径向无 `e^{-\beta}` 损失）与 `\kappa` 无关。

---

## §4 `\min\to\max` 更正与 3D 组装（`[C]`）

**更正（`[T]`）.** `\beta\le2` 时 `\rho_1(\beta)\ge\max\{2-\beta,\ \rho_{\rm rad}\}`；`\beta>2` 时 `\rho_1\ge\rho_{\rm rad}`。GAP-VAR-10 的 `\min` 写法作废（会在 `\beta=1` 把 BE 的 `1` 丢成 `0.104`）。

**3D 组装仍 `[C]`**：把 `\rho_{\rm rad}` 与角向常数 `2` 拼成块的 `\rho_1`，需要下列之一：
- **A 乘积张量化**：在乘积度量下块测度 = `w\,dr\otimes d\Omega/4\pi`（精确）；乘积 LSI 取 `\min`。**但该命题的证明正是 Holley–Stroock 张量化** ⇒ 与 §15 的 HS 裁定冲突，须链成师按「块内用法」裁定。
- **B 3D 直接等周**：对 3D 基测度证 `I_{3D}(v)\ge c\min(v,1-v)`（小集方向同 §3.2 的 `r\to0` 机制；bulk 未算），再配 Bobkov ⇒ 完全免 HS。**`[U]`**。
- **C radial-angular 直接分解**：仍要一条张量化型引理，`[U]`。

**⇒ `(G1)` 的径向组件已解决且 `\beta`-一致；`(G1)` 的真正缺口是「组装」而不是「常数」。**

---

## §5 状态、登记、依赖

| 件 | 判 | 位置 |
|---|---|---|
| `L_w`、两端自然/Neumann 边界、`r=0` 的 `w\sim r^2` 退化 | **`[T]`** | §1 |
| 权重不可消（正确的变换含 `w^2`；`p=m` 时 Liouville 正则形无化简） | **`[T]`** | §1 |
| Prüfer/Sturm 比较只给谱隙；谱隙是 LSI 常数的**上**界 ⇒ 该路线不能给 `\rho` 下界 | **`[T]`** | §2 |
| 1D 等周剖面 `I(v)=w(F^{-1}(v))` | **`[T]`** | §3.1 |
| `I(v)\ge\frac4\pi\min(v,1-v)`，`\beta`-一致 | **`[T]`** | §3.2 |
| `\rho_{\rm rad}(\beta)\ge\frac4{\pi^2}=0.405`（Bobkov，`\kappa=1/4`） | **`[T]`** 结构 / **`[C]`** 常数 | §3.3 |
| `\min\to\max` 更正 | **`[T]`** | §4 |
| 3D 组装（A/B/C 之一） | **`[C]`–`[U]`** | §4 |
| `(G2)(G3)`、拼接、C-2 | **`[U]`（未变）** | — |

**登记：**

| 编号 | 内容 | 等级 |
|---|---|---|
| **V-GAPVAR-33** | Prüfer/Sturm 比较给谱隙；`\rho\le` 谱隙 ⇒ 该路线**不能**给 `\rho_{\rm rad}>0`（任务书第 1/3 项方向不可行） | `[T]`（§2） |
| **V-GAPVAR-34** | 1D 等周剖面精确式 + **线性等周常数 `4/\pi`（`\beta`-一致）** ⇒ `\rho_{\rm rad}\ge\kappa(4/\pi)^2`（`\kappa=1/4` 时 `0.405`），**免 HS** | `[T]`/`[C]`（§3） |
| **V-GAPVAR-35** | `\min\to\max` 更正（`\beta=1` 处 BE 给 `1`，`\min` 会丢成 `0.104`） | `[T]`（§4；承 §15 更正一） |
| **V-GAPVAR-36** | 3D 组装是 `(G1)` 的真正缺口（HS 合规 + 路线 A/B/C）；径向常数已 `\beta`-一致 | `[C]`（§4） |

**依赖声明.** 块测度/基测度与 `\rho_{BE}=2-\beta` 引自 `docs/GAP-VAR-10-SINGLE-DEFECT-LSI.md` §1/§2；HS 裁定与两处更正引自 `docs/AUDIT-THREEFORM-r1.md` §15；`l`-扇区数值引自 `research/cf/_dgbe_3.py`（`gap` 只作上界用）。Bobkov 判据按课本口径引用，绝对常数未逐字核（标 `[C]`）。**未改他人文件；本轮无数值作业；C-2 仍 `[U]`；六环不变。**

**检索记录（`AGENTS.md` §1）**：`glob docs/GAP-VAR-11*` → **0** 命中（本轮新建）；`grep "HS|Holley"` @ `docs/AUDIT-THREEFORM-r1.md` §15 → 命中；`grep "l=|rho"` @ `research/cf/_dgbe_3.py` → 命中（数值口径）。`TOOL-FAIL` 0。
