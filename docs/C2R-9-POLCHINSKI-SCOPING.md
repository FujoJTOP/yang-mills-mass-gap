three-steps MISS P-2 MISS P-3 MISS P-1 MISS # 构造性场论 · C2R-9：**Polchinski / Γ₂ 接口的适配判定** —— 单尺度坍缩回 `CF415`，`χ≤1` 顶不上

> goal `goal-77d839a8` · C2R 第 9 轮 · 2026-11-29
> 状态: **`[U]`**（本文件只做**适配判定与规格**，不含任何新 `[T]`；不宣称 C-2）
> 前置: `docs/REFS-I-LAMBDA-INPUTS.md`（文献官 的检索与对表，§3 的 C4）、`arXiv:2202.02295` 摘要（本轮 `web_fetch` 逐字复核）、`docs/C2R-5-INPUT-SPEC.md` §3、`docs/C2R-8-ATTACK-I-LAMBDA.md` §2、`CF415-BE-THEOREM.md`、`CF421-EXACT-DECOMPOSITION.md`、`CF428-A-IS-SECOND-ORDER.md`、`CF430` 定理 4.2 + 尖锐性例
> 若本文件推翻了某结论：**更正** `docs/REFS-I-LAMBDA-INPUTS.md` §3.2 的读法「susceptibility 有界对全 `β` 已是 `[T]` ⇒ 这条路线的技术假设那一侧在本项目已经备好」——**这是误读**：`χ_L≤1` 不是该判据的 susceptibility（不同泛函），且单独用它就是矩型（§2.2 有直接反例）。文献官 的原文件**未改**，更正在本文件与 `FORK-COORDINATION.md`。

---

## §0 三句判定

1. **接口存在，但当前不可适配**：判据的载体是 **Polchinski 流**，而 4D 非阿贝尔规范场的**规范协变 Polchinski 流**在语料与已发表文献里都**没有**（`REFS-I-LAMBDA-INPUTS.md` §1 检索式 7/10：工具 OK、命中 0）。
2. **若把流坍缩到格点尺度（单尺度），判据就是 Bakry–Émery（Γ₂）**，即本项目的 `CF415`：它只在 `β<1/12` 成立，其假设 `Hess V⪰ρ` 被 `CF421` 的 `H⁻`（负 plaquette 上的负模）**否证**。**⇒ 单尺度化不产生新 β-窗口。**
3. **`χ_L≤1` 不能顶替判据的 susceptibility 假设**：它**蕴含**（不反向等价；P-3 更正）`p=1` 矩界 `∫E^{-1}dν≤1`，而 `CF430` 的尖锐性例恰满足它却无隙。**「`χ≤1` ⇒ 隙」是假命题**，且一旦这样用就落入 `CF430` 定理 4.2 的矩型排除类。

---

## §1 判据的精确陈述（读到哪一层，逐字）

**读到**：arXiv:2202.02295 **摘要全文**（`web_fetch` HTTP 200，2026-11-29）；**正文未逐字核**（本文件不依赖正文的定理号）。摘要逐字（节录）：

> "The continuum `\varphi^4_2` and `\varphi^4_3` measures are shown to satisfy a log-Sobolev inequality **uniformly in the lattice regularisation under the optimal assumption that their susceptibility is bounded**. … The proof uses **a general criterion for the log-Sobolev inequality in terms of the Polchinski (renormalisation group) equation**, a recently proved remarkable correlation inequality for Ising models with general external fields, the Perron–Frobenius theorem, and **bounds on the susceptibilities of the `\varphi^4_2` and `\varphi^4_3` measures obtained using skeleton inequalities**."

**⇒ 结构读出（P-1 更正；据 `docs/REFS-I-LAMBDA-INPUTS.md` §6 的正文级摘引：Theorem 2.1 在 L301–308、Prop 2.4 在 L345–360、Theorem 1.1 在 L148 起式 1.9–1.12；本轮未逐字读源，正文结论只以 `REFS` §6 为据）**：susceptibility **是**该判据的假设——`Theorem 1.1` 给 `\chi\le\bar\chi\Rightarrow\gamma\ge\bar\gamma`（对 `\varepsilon,L` 一致），反向 `\gamma\le1/\chi` ⇒ 该模型类里 **LSI ⟺ susceptibility 有界**。判据形状是「**流上的逐场 Hessian 控制** + `\chi_t` ⇒ LSI」：`\mathrm{Hess}V_t=C_t^{-1}-C_t^{-1}\Sigma_t(\varphi)C_t^{-1}`、`\sup_Y Y^{\!\top}\Sigma_t(\varphi)Y\le\|\Sigma_t(0)\|\le\chi_t` ⇒ `\mathrm{Hess}V_t\succeq C_t^{-1}-\chi_tC_t^{-2}`。**⇒ 结论不是「`\chi` 有界 ⇒ 隙」，而是「流 + 逐场 Hessian 控制 + `\chi_t` ⇒ LSI」；对 4D SU(2) 缺的是「规范协变的 `(C_t,V_t)` + **所有尺度**的 `\chi_t` 族」，`\chi_L\le1` 只顶**物理尺度**那一格。**

**范围**：`d=2,3`、`\varphi^4`、格点正则化一致；**不是 `d=4`，不是规范场**。

---

## §2 三条排除类的核对（逐条，`[T]` 层面）

### §2.1 `CF415`（Bakry–Émery）：**单尺度坍缩就是它**

Bakry–Émery 定理：若 `Hess V ⪰ ρ>0`（即 Γ₂ 条件在**一个**尺度上成立），则 `LSI(2/ρ)`。把 Polchinski 流限制到格点尺度（不跑尺度）时，流判据的 Γ₂ 量就是 `Hess V`，于是：
$$\textbf{Polchinski-Γ}_2\ \big|_{\text{单尺度}}\ \equiv\ \textbf{BE}\ \equiv\ \text{`CF415`}\quad(\text{本项目已有，窗口 } \beta<1/12).$$
而 `CF415` 的假设在一般 `β` 是**假的**：`CF421` 给
$$\mathrm{Hess}V=H^++H^-,\qquad H^+\succeq0,\qquad H^-\ \succeq\ -6\beta\,\#\{q_P<0\}\,g,$$
负 plaquette 的密度 `\le e^{-\beta}`（`CF416`），但 `\#\{q_P<0\}` 随体积增长 ⇒ `H^-` 的负部使 `Hess V⪰ρ>0` 不可能（`ρ` 必须为负）。`CF428` 又证一阶项精确为零 ⇒ 不能靠微扰把 `H^+` 的补偿算出来。
**⇒ 单尺度 Γ₂ = `CF415` + `CF421`，不新。**

**判据的三个关键步在 4D SU(2) 上都没有对应物**（`docs/REFS-I-LAMBDA-INPUTS.md` §6.5）：(a) `\Sigma_t` 逐元非负 + Perron–Frobenius —— `CF425` 已判 `SU(2)` 无乘积序 ⇒ 这一步直接死；(b) Ding–Song–Sun / Griffiths–Simon 关联不等式 —— 铁磁模型专属；(c) `A` 对称正定且非对角 `\le0` —— 规范 Hessian 不定（`CF421`）。

### §2.2 `CF430` 定理 4.2（矩型）：**`χ≤1` 顶不上，且用了就犯规**

本项目的 `χ_L=‖\Gamma_L‖_{2\to2}` 满足（`CF430` 引理 2.1 + 推论 2.2）
$$\chi_L\ \le\ 1\ \Longrightarrow\ \sum_{t\ge0}K(t)=\int E^{-1}\,d\nu\ \le\ 1 .$$
即 **`χ_L≤1` 是一条 `p=1` 矩界**。而 `CF430` 的尖锐性测度
$$K(t)=\frac{6}{\pi^2}\frac{1}{(1+t)^2}\quad\Longleftrightarrow\quad d\nu=\frac{6}{\pi^2}Ee^{-E}dE$$
**恰好取等** `\sum_tK(t)=1`（`\chi=1`），却 `\mathrm{supp}\,\nu=[0,\infty)\ni0`、**无隙**。
$$\boxed{\ \textbf{[T]}\quad \text{`}\chi_L\le1\text{'}\ \not\Longrightarrow\ \text{隙};\qquad \text{把 }\chi_L\le1\text{ 当判据的引擎 }\Rightarrow\ \text{落入 }CF430\text{ 定理 4.2 }\ }$$
**⇒ `REFS-I-LAMBDA-INPUTS.md` §3.2 的「技术假设那一侧已经备好」不成立**：`\varphi^4` 的 susceptibility 是**场**的两点函数和（`\sum_x\langle\varphi_0\varphi_x\rangle`），与本项目的 `\chi_L`（plaquette 通道的算子范数）不是同一个泛函；而且它在原文里是**被 skeleton 不等式证出的输出**，不是可替换的假设。

### §2.3 `CF413`（区域条件 Poincaré）：**不在这一类**

流判据对**整个测度**成立，不需要"给定其余变量"的条件常数；`REFS` §2 的 C3（DS 混合）才是 `CF413` 的文献版，与本判据无关。**⇒ 这一条通过（不犯规）。**

---

## §3 缺的那一条不等式（可核形式）

若坚持走 Γ₂ 路线，在**格点尺度**上唯一需要的输入是
$$\boxed{\ \textbf{(G2)}\qquad \exists\rho(\beta)>0\ \ \forall L:\quad \big\langle A,\ \mathrm{Hess}\,V\,A\big\rangle\ \ge\ \rho(\beta)\,\|A\|^2\quad \forall A\ \ }$$
—— 即 `CF415` 的假设本身。**它被 `CF421` 的 `H^-` 直接否证**（`\#\{q_P<0\}` 随体积增长、密度 `e^{-\beta}` 只控制期望不控制实现），且 `CF428` 说明补偿项没有一阶项 ⇒ 非微扰。

**若改走流版本**，需要的是
$$\boxed{\ \textbf{(G2-flow)}\quad \text{规范协变 }(C_t,V_t)\ +\ \text{逐场 Hessian 下界 }\ \dot C_t\mathrm{Hess}V_t\dot C_t-\tfrac12\ddot C_t\succeq\dot\ell_t\dot C_t\ +\ \text{所有尺度 }\chi_t\ }$$
—— 其**存在性**（规范协变流）在语料与已发表文献里都没有（`REFS` §1 检索式 7/10：0 命中；仅 1 条 Zenodo 自发布，不采信）。**⇒ `(G2-flow)` 不是"再算一步"，而是要先造一整台 RG 机器**（`C-3b` 侧的对象），且造出来也还得证 `(G2)` 的逐尺度版。

---

## §4 量词与窗口

| 路线 | 量词 | 窗口 | 结论强度 |
|---|---|---|---|
| 单尺度 Γ₂ = BE（`CF415`） | `\exists\rho(\beta)>0\ \forall L` | `\beta<1/12`（Wilson） | LSI ⇒ 强于 `(I_\lambda)`；但假设在一般 `\beta` 假 |
| 流版本（`(G2-flow)`） | `\forall\beta>0\ \exists\rho_t(\beta)>0\ \forall L`，逐尺度 | 若成，可覆盖全 `\beta` | LSI（全局，强于 `(I_\lambda)`） |
| `χ_L≤1` 单独 | —— | 全 `\beta` | **不蕴含任何隙**（§2.2 反例） |

- **Γ₂ 若成立，结论是全局 LSI**，**强于** `(I_\lambda)`（余一维、一步）⇒ 作为充分条件是够的。
- **但它不给新的 β-窗口**：单尺度版被 `β<1/12` 卡住；流版本不存在。

---

## §5 适配判定与精确障碍

**判定：当前不可适配（`[U]`）。** 三条精确障碍（文档记录）：

1. **对象缺失**：4D 非阿贝尔规范的规范协变 Polchinski 流不存在（0 命中；自发布不采信）。这是 `C-3b` 侧的对象，不是 C-2 的推论。
2. **单尺度坍缩退化**：坍缩后就是 `CF415`（BE），其假设被 `CF421` 的 `H^-` 否证、且 `CF428` 说不能微扰补偿 ⇒ 无新窗口。
3. **`χ_L≤1` 不能替换 susceptibility 假设**（§2.2）：泛函不同，且单独使用即矩型（尖锐性例直接否证）。**这一条是对 `REFS` §3.2 的更正，必须钉死，否则整条路线会静默地重入被排除类。**

**若仍要做，最小目标（不是本轮任务）**：先把 `\mathrm{SU}(2)` Wilson 测度的**规范不变 Polchinski 流**写成逐尺度可核的形式（含 Peter–Weyl 正性 `CF393` 的对应物、`CF428` 一阶消去的流语言版），再检验逐尺度 `\Gamma_2` 界。**这属于 `C-3b` 侧的构造，不应作为 C-2 的输入**（否则账面上 C-2 依赖 C-3b，成环）。

**⇒ C-2 的缺口不变**：仍是 `(I_\lambda)` 的 `L`-一致版；`REFS-I-LAMBDA-INPUTS.md` 的 C4 从「唯一有接口的新类」降为「唯一有接口、但当前不可适配」。

---

## §6 状态与依赖声明

| 件 | 判 |
|---|---|
| 判据的摘要级陈述与适用范围（`d=2,3`、`\varphi^4`、非规范） | **`[C]`**（摘要逐字；正文未核） |
| 单尺度 Γ₂ ≡ BE ≡ `CF415` | **`[T]`**（BE 是定理；`CF421` 给 `H^-`） |
| `χ_L≤1` **不**蕴含隙（尖锐性例取等） | **`[T]`**（§2.2；`CF430` 定理 4.2 + 尖锐性例） |
| `(G2)` 被 `CF421` 否证、`CF428` 排除微扰补偿 | **`[T]`**（§3） |
| `(G2-flow)` 的对象不存在（语料 + 文献 0 命中） | **`[U]`**（检索侧；按 `AGENTS.md` §1 记 0 命中） |
| **适配判定：不可适配** | **`[U]`**（§5） |
| **C-2 全 `\beta`** | **`[U]`**（未变） |

**依赖声明**：
- 本文件**不**产生 `[T]`；`(I_\lambda)` 仍 `[U]`。
- **更正登记（不改他人文件）**：`docs/REFS-I-LAMBDA-INPUTS.md` §3.2 的「技术假设那一侧已经备好」按 §2.2 更改为「`\chi_L≤1` 不能替换 susceptibility 假设；单独使用即矩型」；该文件 §2 的 C4 行「唯一有接口」保留、「可用」应改「当前不可适配」。已在 `FORK-COORDINATION.md` 追加更正登记。
- **范围澄清（`docs/AUDIT-C2-r33.md` §19）**：`docs/C2R-8-ATTACK-I-LAMBDA.md` 的三条 `[T]` 只排除三类策略，**未**把 `(I_\lambda)` 的证明输入唯一钉死；本文件 §5 的三条障碍同样只到「**当前**不可适配」，不构成「任何非局部输入都不可能」。
- 不重新引入 `CF415` 的 β-窗口主张、`CF413` 的区域条件、`CF430` 定理 4.2 的矩型输入；不碰 C-3b；不动装配。
- 检索状态：`web_fetch` arXiv:2202.02295 **HTTP 200 / 摘要全文**；`REFS` 的 10 条 `web_search` + 1 条 `web_fetch` 均为 OK（其 §1 已登记），本轮未新增检索，未改其结论。
- 未改他人文件；本轮无数值作业。
