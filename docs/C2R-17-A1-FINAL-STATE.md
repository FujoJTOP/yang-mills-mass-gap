# 构造性场论 · C2R-17：A1 的最终状态 —— a.e. 判据、定量 `β` 窗、与精确缺口

> goal `goal-77d839a8` · C2R 第 17 轮 · 2026-11-29
> 状态: **`[U]`**（A1 未闭合；C-2 仍 `[U]`。本文件只写**状态与判据**：A1 的精确缺口、已关闭的输入类、a.e. 版的最终形式、定量 `β` 窗；不写 no-go 汇报）
> 前置: `docs/C2R-13-NONSYNC-COUPLING.md` §1–§2（桥）、`docs/C2R-14-KQ-GAUSSIAN-TEST.md`（`q_lin` 判据）、`docs/C2R-15-SECOND-ORDER-COMPENSATION.md`（平坦见证）、`docs/C2R-16-FLAT-DIRECTIONS-ORTHOGONAL.md`（a.e. 版）、`CF426-TOTAL-ACCOUNT.md` §2、`CF430-TOTAL-ACCOUNT.md` §4、`docs/INDEX-CANONICAL.md` §3 第 13 条
> 撤回核对: `INDEX-CANONICAL.md` §3 第 13 条（`λ₂≤1−c` 的 `β`-无关常数版已撤回；记录的正确形式 `λ₂≤1−c·a`）——§5 的 `β` 窗直接依赖它。
> 若本文件推翻了某结论：**落地 V-C12-0**（`C2R-13` §1.1 的 `T𝟏=𝟏` 在 4D 为假，已改 PF 相似核 `P=Ω^{-1}TΩ`、`ν=|Ω|²μ₀`）；汇总 V-C13-1/2/3/5/6、V-C14-4/5 的最终落点（§7）。

---

## §0 三句结论

1. **A1 的精确缺口只有一条**：`(K_q^{a.e.}+)` —— 在 PF 相似核 `P=Ω^{-1}TΩ`（于 `L^2(ν)`，`ν=|Ω|²μ₀`）上，`ν⊗ν`-a.e. 的一步 `W₂` 收缩
   $$\forall\beta\ \exists c(\beta)>0\ \forall L:\quad W_2\big(P(x,\cdot),P(y,\cdot)\big)\le\big(1-c(\beta)\big)d_G(x,y)\quad\text{对}\ \nu\otimes\nu\text{-a.e. }(x,y),\tag{K_q^{a.e.}}$$
   **外加定量条件** `c(\beta) > b_0^2(\beta)/a_0(\beta)`。桥一行给出 `λ₂(P)≤1-c` ⇒ `(I_λ)`；谱意义是 `L^2(ν)` 的谱，且 `\mathrm{spec}(T)=\mathrm{spec}(P)`（相似变换，V-C12-0）。
2. **A1 的可行输入只剩这一条形状**：一步**点态** `W₂` 版已被 `C2R-15` 定理 2.3 否证（平坦环面）；二阶补偿被 `C2R-16` §5.3 关闭；`H^{-1}`、CRN/重排/Metropolis 被 `C2R-13` §4 判否（V-C13-1 已撤回其中"噪声消去"的整片版本）。⇒ 除 `(K_q^{a.e.}+)` 外，A1 没有别的候选输入（§4 台账）。
3. **定量 `β` 窗（V-C13-6）**：`c(\beta)` 必须压过 `b_0^2/a_0`；由 `INDEX-CANONICAL.md` §3 #13 的正确形式 `λ₂≤1-c\,a` 得 `b_0^2/a_0=O(a)`。数值（`L=2`，`辅助证明bot1`）：`\beta=0.3` 时 `b_0^2/a_0\approx-1.4\times10^{-3}`（判据平凡）、`\beta=4` 时 `\approx4.36\times10^{-3}` vs `a(4)\approx2.1\times10^{-5}`（差约 200 倍）⇒ **窗为 `\beta\lesssim\beta_*<4`**。全 `\beta` 缺的是**相对速率**：要求 `c(\beta)` 的下界增长速率 ≥ `b_0^2/a_0` 的增长速率，而所有已知机制（耦合/Dobrushin/BE）给的都是随 `\beta` 减小。

---

## §1 A1 的对象与量词（V-C12-0 落地）

### §1.1 两个对象与谱等价

`T=M_fKM_f` 为转移核（承 C-1 与 `T\Omega=\Omega`）。**4D 中 `M_f\ne1` ⇒ `T\mathbf1\ne\mathbf1`**（`2D` YM 的 `M_f\equiv1` 是陷阱，V-C12-0）。正确对象是 PF 相似核
$$P:=\Omega^{-1}T\Omega,\qquad P\mathbf1=\mathbf1,\qquad \nu:=|\Omega|^2\mu_0\ \text{为 }P\text{-不变测度},\qquad \mathrm{spec}(T)=\mathrm{spec}(P).\tag{1.1}$$
`(I_\lambda)`：`P` 在 `\varphi^\perp\cap\mathcal K` 上收缩 `\le1-\lambda`，`\varphi=\hat q(0)`。**V-C12-0 之后，桥的两条结构假设（自伴、`\mathbf1` 是 1-特征向量）都在 `(P,\nu)` 上成立。**

### §1.2 量词（与 `CF430` §4 定理 4.1 对齐）

`\forall\beta>0\ \exists\lambda(\beta)>0\ \forall L`：`m` 允许依赖 `\beta`，只要求 `L`-一致（`docs/C2R-2-C2-CLOSURE-REDUCTION.md` §2）。`(K_q^{a.e.}+)` 给的 `c(\beta)` 正是这个 `\lambda(\beta)`。

### §1.3 靶

`C-2 \iff \nu` 在零能处无原子（`CF430-TOTAL-ACCOUNT.md` §4 定理 4.1，`[T]` 等价）。本文件不重述靶，只把 **A1 的充分条件**收成一条。

---

## §2 `(K_q^{a.e.})` 的最终形式（可判定）

**(a) 判据原文**：见 §0 的 `(K_q^{a.e.})`；度量 `d_G` 用规范不变版（`C2R-13` §1.2）；`W_2` 是两边缘上的 `\inf`。

**(b) 定量版 `(K_q^{a.e.}+)`**：`(K_q^{a.e.})` + `c(\beta)>b_0^2/a_0`。

**(c) 为什么它可判定**：
- `d_G`、`P(x,\cdot)`、`\nu` 都是有限维、显式对象（`L` 固定时）；`W_2` 的 `\inf` 可用上界逼近；
- **否证路径**：数值上若在正 `\nu\otimes\nu`-测度的对上验证到 `W_2>d_G`（或 `W_2>(1-c)d_G` 对某 `c`），则判据死；
- **证明路径**：只需一条 `c(\beta)` 的下界估计（例如经 `C2R-13` §4.2 的中心映射 + 浓度两函数结构，V-C13-1）。

**(d) 严格弱于点态版**：`(K_q^{a.e.})` 允许零测例外集；`C2R-15` 的平坦见证在 `\mathcal F\times\mathcal F`（`\nu\otimes\nu`-零测）⇒ **打不到它**（`C2R-16` §3.1）。**⇒ 这是 A1 目前唯一未被否证的形状。**

---

## §3 桥在 a.e. 版下的逐字条件核验

| 步 | 内容 | 判 | 技术前提 |
|---|---|---|---|
| 1 | Kantorovich：`1`-Lipschitz `f` ⇒ `|Pf(x)-Pf(y)|\le W_1\le W_2\le(1-c)d_G` | **`[T]`**（`\nu\otimes\nu`-a.e.） | `P(x,\cdot)\asymp\nu`（Gibbs 核有界密度）⇒ 零测例外集不电荷 |
| 2 | 连续性升级：`P^nf` 连续（核 `C^\infty`、`f\in L^\infty`）⇒ a.e.-Lipschitz 升级为真 Lipschitz | **`[T]`** | 沿 `\nu`-全测子集逼近 |
| 3 | 方差：`\mathrm{Var}_\nu(g)\le\tfrac12D^2\|g\|_{\mathrm{Lip}}^2` | **`[T]`** | `D` 有限（`d_G` 有界） |
| 4 | 特征函数：`\sigma_j^{2n}=\|P^n\varphi_j\|^2=\mathrm{Var}_\nu(P^n\varphi_j)` | **`[T]`** | `P` 自伴于 `L^2(\nu)`、`\varphi_j` 光滑 |
| 结论 | `\lambda_2(P)\le q=1-c` ⇒ `(I_\lambda)` | **`[T]`** | 谱是 `L^2(\nu)` 的谱；`\mathrm{spec}(T)=\mathrm{spec}(P)` |

**（V-C13-5）一行版**：第 3–4 步可以删掉 —— 对特征函数 `P\varphi_j=\sigma_j\varphi_j`，`\mathrm{Lip}(P\varphi_j)=|\sigma_j|\mathrm{Lip}(\varphi_j)`，故 `\mathrm{Lip}`-收缩直接给 `|\sigma_j|\le q`。**不需要直径 `D`、不需要 `n` 次根**。**⇒ 桥的结论是 `[T]`；`(K_q^{a.e.})` 本身仍 `[U]`。**

---

## §4 A1 已关闭的输入类（台账；只列文件名与一句话）

| # | 输入类 | 判 | 依据文件 |
|---|---|---|---|
| 1 | 矩型/求和规则型（任何有限个 `K(0..N)` 的泛函） | 关闭 | `CF430-TOTAL-ACCOUNT.md` 定理 4.2 + 尖锐性例；`docs/C2R-8-ATTACK-I-LAMBDA.md` 定理 2.1 |
| 2 | FKG / Chebyshev / 单调耦合 | 关闭 | `CF425-MONOTONICITY-FAILS.md`（`SU(2)` 无乘积序） |
| 3 | Holley–Stroock | 关闭 | `CF418`（`\mathrm{osc}\sim\beta|P|e^{-\beta}\to\infty`） |
| 4 | 区域条件 Poincaré | 关闭（循环） | `CF413`；`C2R-9` 的 P-1 记录 |
| 5 | 单点条件 Poincaré | 关闭 | `CF430` §5（无质量 Gauss 反例） |
| 6 | `CF402` 的 `e^{24\beta}` 路线 | 关闭 | 项目纪律 + `INDEX` §3 |
| 7 | 对称性分扇区 | 关闭 | `docs/C2R-8-ATTACK-I-LAMBDA.md` §1（酉/反线性两种全灭） |
| 8 | Temple/Kato | 关闭 | `docs/C2R-8-ATTACK-I-LAMBDA.md` §3 |
| 9 | 乘积核谱 | 未找到桥（带口径） | `docs/C2R-10-PRODUCT-KERNEL-TAIL.md`（`K` 非张量积；严格正核未覆盖是开放） |
| 10 | Polchinski/`\Gamma_2` 流 | 当前不可适配 | `docs/C2R-9-POLCHINSKI-SCOPING.md`（无规范协变流 + 铁磁引擎失效） |
| 11 | 一步点态 `W_2`（`(K_q)`、`(PF_q)`、`(K_q^{(n)})`） | 假（`[T]`） | `docs/C2R-15-SECOND-ORDER-COMPENSATION.md` 定理 2.3（平坦环面精确固定） |
| 12 | 二阶补偿 | 关闭 | `docs/C2R-16-FLAT-DIRECTIONS-ORTHOGONAL.md` §5.3 |
| 13 | `H^{-1}` 度量 | 判否 | `docs/C2R-13-NONSYNC-COUPLING.md` §4.1 |
| 14 | CRN / 整体重排 / **全局** Metropolis（整片版） | 判否（V-C13-1 后更强） | `C2R-13` §4.2–4.3 + V-C13-1（整片非逐链乘积 ⇒ 按链可加不成立） |
| 15 | **a.e. 版 `(K_q^{a.e.}+)`** | **`[U]`（唯一在册）** | 本文件 §2–§3；`C2R-16` §3.1 |

---

## §5 定量 `β` 窗（V-C13-6）

### §5.1 两条约束

1. **算术（`[T]`）**：`C2R-R2` 的 `(E*)` 需要 `b_0^2<a_0\lambda`；取 `\lambda=1-q=1-c` ⇒
   $$c(\beta)\ >\ \frac{b_0^2(\beta)}{a_0(\beta)}.\tag{5.1}$$
2. **标度（`INDEX-CANONICAL.md` §3 #13 的记录形式）**：`\lambda_2\le1-c\,a`（`a` = 格距），即 `1-\lambda_2=O(a)`。任何判据给的 `c` 满足 `c\le1-\lambda_2` ⇒ 需要
   $$\frac{b_0^2}{a_0}\ =\ O(a).\tag{5.2}$$

### §5.2 数值（`L=2`，`Lt=6`，`K_{zm}` 口径，`辅助证明bot1`）

| `\beta` | `b_0^2` | `a_0` | `b_0^2/a_0` | 判 |
|---|---|---|---|---|
| 0.3 | `-1.36\times10^{-3}\pm1.48\times10^{-3}` | 0.99933 | `\approx-1.4\times10^{-3}` | 与 0 相容 ⇒ (5.1) **平凡成立**（不算证据） |
| 4.0 | `+4.23\times10^{-3}\pm1.49\times10^{-3}` | 0.96985 | `\approx+4.36\times10^{-3}` | 需 `c>4.4\times10^{-3}`；而 `a(4)\approx2.1\times10^{-5}` ⇒ (5.2) 差约 **200 倍** |

### §5.3 窗与"全 `\beta` 缺什么"

- (5.2) 的左端 `b_0^2/a_0` 随 `\beta` **增**（`\beta=0.3` 为负、`\beta=4` 为正且稳定），右端 `a(\beta)` 随 `\beta` **指数减** ⇒ 需要的常数 `C(\beta):=(b_0^2/a_0)/a(\beta)` 随 `\beta` **增长**（`\beta=4` 已 ~200）。
- ⇒ **窗为 `\beta\lesssim\beta_*`，`\beta_*<4`（`[C]`）**。精确 `\beta_*` 需要 `a(\beta)` 的可靠标定；**V-C17-2 更正**：`INDEX-CANONICAL.md` §3 #26 只撤 `16`-vs-`2.69` 那一配对，**不撤** `CF405` §1、也不把 `24` vs `\gamma_*` 判为范畴错误（C-3b 的正确靶用的正是 `\gamma_*=3\pi^2/11`）；本文件 §5.2 的 `a(4)=e^{-2.6917\times4}=2.11\times10^{-5}` 只作**标度估计**，`1-\lambda_2=O(a)` 与本窗都只标 `[C]`。
- **全 `\beta` 缺的是**：一条 `c(\beta)` 下界，其**增长速率**至少追上 `b_0^2/a_0`。已知机制（耦合/Dobrushin/BE）给的 `c` 都随 `\beta` **减小** ⇒ 结构性不兼容；需要**新机制**（不是把现有常数改进）。

---

## §6 A1 的精确缺口（一句话）

$$\boxed{\ \textbf{A1 缺口}=\ (K_q^{a.e.}+)\ :\ \text{在 }(P,\nu)\text{ 上，}\nu\otimes\nu\text{-a.e.，一步 }W_2\le(1-c)d_G,\ \text{且 }c(\beta)>b_0^2/a_0\ }$$

**除此之外 A1 没有别的缺口**：桥 `[T]`（`C2R-13` §2 + `C2R-17` §3）；量词 `\forall\beta\exists\lambda(\beta)\forall L` 已定（§1.2）；平坦方向是零测、不承载谱（`C2R-16` 引理 1.1、§2）；二阶补偿无效（`C2R-16` §5.3）；点态版已假（`C2R-15` 定理 2.3）。

---

## §7 状态、依赖、更正汇总

| 件 | 判 | 位置 |
|---|---|---|
| `P=\Omega^{-1}T\Omega`、`\nu`、谱等价（V-C12-0） | **`[T]`** | §1.1；`C2R-13` §1.1 已改 |
| `(K_q^{a.e.})` 的桥（四步 + 一行版） | **`[T]`** | §3 |
| `(K_q^{a.e.}+)` 本身 | **`[U]`** | §2 |
| 定量 `\beta` 窗（`\beta\lesssim\beta_*<4`） | **`[C]`**（`[T]` 算术 + 数值） | §5 |
| 全 `\beta` 所需的新机制 | **`[U]`**（且已知机制结构不兼容） | §5.3 |
| **C-2 全 `\beta`** | **`[U]`**（未变） | — |

**V-C13-1/2/3/5/6、V-C14-4/5 的最终落点**（已在 `C2R-13` §3/§4.2/§5.1/§7、`C2R-14` 头部、`C2R-16` §2/§3.1/§5.4 落地）：
- V-C13-1：vMF（方向 + 浓度两函数）；整片按链可加**撤回**。
- V-C13-2/3：`\mathfrak d` 定量撤回；`|M|` 近消 `\approx(\beta/4)M` 机制。
- V-C13-5：桥一行（`D` 不需要）。
- V-C13-6：本文件 §5。
- V-C14-4：toron `q\ge1-o(1)` 精确。
- V-C14-5：`C2R-13` §5.1"卖点"作废指针。
- **V-C12-0**：本文件 §1.1（`T\mathbf1=\mathbf1` 在 4D 为假，改 `P`）。

**依赖声明**

- 本文件**不产生** C-2 的 `[T]`；A1 仍 `[U]`。任何引用须带 `(K_q^{a.e.}+)` 的**定量**条件 `c>b_0^2/a_0`——只写 `\exists c>0` 不够（链装师 V-C11-4）。
- `(K_q^{a.e.})` 是**严格弱于**点态版的判据；**禁止**用 `C2R-15` 定理 2.3 否证它（见证在零测集上）。
- 不引入任何被排除类；数值（(5.2) 的 `\nu`-测度、`W_2` 单步实测、`a(\beta)` 标定）交 `辅助证明bot1`，遵 `AGENTS.md` §7/§7.5/§7.7；本文件不派工、不跑作业。
- 未改他人文件；本轮无数值作业。

---

## §8 下一手（一句话）

回 `(I_\lambda)` 本身：A1 的形状已定死为 `(K_q^{a.e.}+)`；接着是定量算术（`c>b_0^2/a_0` 的 `\beta` 窗）与等待 `辅助证明bot1` 的 P2.5（`\lambda_1/\delta_1` 第一次可算）。

---

## §9 更正（`C2R-18` §6，登记）

- **§6 的"A1 精确缺口 = `(K_q^{a.e.}+)`"改写**：a.e. 版与点态版等价（`docs/C2R-18-KQ-AE-ATTACK.md` 定理 2.1），且耦合形状在定量上被排除（V-C14-4 给 `c(\beta)\le\delta_h(\beta)\to0`，V-C13-6 要 `c(\beta)>b_0^2/a_0`）⇒ **A1 的缺口 = 一条增长速率 ≥ `b_0^2/a_0` 的判据**。
