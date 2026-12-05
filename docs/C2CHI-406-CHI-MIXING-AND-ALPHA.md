# C2CHI-406：`\chi`-有界 → 隙 的混合缺口、`\alpha` 的判定、以及「隙关闭 ⇒ `\chi` 发散」的反例

> goal `goal-77d839a8` · 第 406 轮（C2CHI 线首件）· 2026-11-29
> 状态: **`[T]`**（§1 的量词与解析性；§3 的 `\alpha` 三引理与反例族；§4 的逆向反例；§5.2/§5.4 的等价与循环）· **`[C]`**（§2/§5/§6 的文献转述与四模型读数）· **`[U]`**（§5.3 的块-壳混合；C-2）
> 前置: `docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §1–§4、`docs/THEOREM-machine-closed.md` §0–§4、`docs/CF79-SUMRULE-MISSTATED.md`、`docs/WORK-B-sumrule-monotonicity.md`、`docs/REFS-FOURINPUT.md` §1.2/§5、`docs/CF413-CIRCULARITY.md`、`docs/AUDIT-NEWMECH-ACID-TEST.md` §2、`docs/AUDIT-FOURINPUT-398.md` §4/§5、`docs/GAP-PROB-SPEC.md`、`docs/INDEX-CANONICAL.md` §3/§8.2
> 撤回核对: `INDEX-CANONICAL.md` §3（31 条）、§8.2（R1–R12）、§13（13 条）逐条核；本文件引用的 `CF430`、`THEOREM-machine-closed`、`CF79`、`WORK-B`、`REFS-FOURINPUT`、`CF413`、`AUDIT-NEWMECH-ACID-TEST`、`AUDIT-FOURINPUT-398` 均不在任一撤回条目中。**未改他人文件。**
> 若本文件推翻了某结论：**不撤回任何定理**；登记三处口径（§2），并给一条**反例**（§4.1）。三处口径是：(i) `\int\chi_Ld\beta=1` 的恒等式对象是 `\sum_BM_{A_0B}`，`\chi_L` 只有 `\int\chi_Ld\beta<1`（`CF79`）；(ii) `\chi_L(\beta)\le1` 的逐点版在库内不是 `[T]`（`WORK-B` 第 386 轮已登记同一障碍）；(iii)「隙关闭 ⇒ `\chi` 发散」是**逆向**命题，在本文件 §4.1 的类内为假。

---

## §0 四句结论

**二选一的落点.** 本文件按 **(A)** 交付：把命题写成「`\chi` 有界 + 空间混合 ⇒ 隙」，并把混合显式写出（§5，含形式/量词/能不能在 Wilson 测度上拿到）。**(B)** 的「必要性」方向不采用为正面结论，而作为**否定面**单列在 §4：它是**逆向**命题（`m=0\Rightarrow\chi=\infty`），有 `[T]` 反例；能用的只有它的逆否（§4.2）。**两条的 α 判定在 §3，且 α 与「混合」的独立性在 §3.7(b) 写死。**

1. **`\alpha` 的符号（本文件的正面判定）.** 在任务书的库内口径（`0\le K(t)\le1/(t+1)` 作 `[T]`）下，`\alpha\ge0`；**严格 `\alpha>0` 当且仅当该 `\beta` 的 `\chi_L(\beta)<\infty`**（累积意义：`\nu([0,\varepsilon])=o(\varepsilon)`）。`\alpha<0` 被 `K(t)\le1/(t+1)` 排除。**`\alpha=0`（纯幂）给对数发散，但它只与逐点 `\chi<\infty` 冲突，与「隙关闭」不冲突**；§3.5 给出显式见证。
2. **「隙关闭 ⇒ `\chi` 发散」不成立，不是「未证」.** `CF430` §4 的尖锐例 `d\nu_*=(6/\pi^2)Ee^{-E}dE` 给 `m=0`、`\chi=1`、`\alpha=1`，且满足 `0\le K\le1/(t+1)`、`\sum_tK=1`。所以 (B) 的**必要性方向**（隙关闭 ⇒ 发散）是**逆向命题**，在 `[T]` 类内为假；能用的只有它的**逆否**（`\chi=\infty` ⇒ 隙关闭），这一条是 `[T]`（§4.2），但它只检测无隙、从不认证有隙。
3. **(A) 只有「能量半边」是可写的，空间半边是靶.** `\chi` 有界 + 空间混合 ⇒ 隙：混合写成 (SM-exp) 时它就是隙的另一写（`CF413`/`NOTE-gap-clustering-reduction`，循环）；写成 (SM-blk)（文献的 block-to-shell 混合）时 4D Wilson 测度**拿不到** `[T]` 版；写成 (SM-reg)（区域/条件 Poincaré）时 `CF413` 已证 `\iff` 隙（循环）且单点为 `CF430` §5 反例。⇒ (A) 不是新输入。
4. **文献纪律.** 没有「`\chi` 有界 ⇒ 隙」的定理。`arXiv:2609.25348` 式 (1.9) 给的是**隙 ⇒ `\chi\le2C^2m_\beta^{-7/4}`**（平面 Ising）；反向所需的混合估计，作者逐字写「does not follow from the critical two-point bound alone」。本文件**不**把它写成「有定理支持」。

---

## §1 对象与量词（先把三件容易混的事钉死）

### §1.1 对象（逐字承 `CF430` §1/§4）

固定取向 `(1,2)`。`q_P=\frac12\operatorname{tr}U_P`；`T=M_fKM_f` 于 `L^2(\mu_0)` 自伴、`T\succeq0`、`T\Omega=\Omega`；`P=\Omega^{-1}T\Omega` 于 `L^2(\nu)`（`\nu=|\Omega|^2\mu_0`）unital、保正、自伴、同谱；`\hat q(0)=\sum_{\vec y}q(0,\vec y)`。

$$K(t):=\sum_{\vec y}\operatorname{Cov}_\mu\big(q_{(0,\vec0)},q_{(t,\vec y)}\big)=\sum_{n\ge1}w_n\lambda_n^t,\qquad w_n=L_s^3\big|\langle\Omega|\hat q(0)|n\rangle\big|^2\ \ge0,\ \lambda_n=e^{-E_n}.$$

$$\nu_{\beta,L}:=\sum_{n\ge1}w_n\delta_{E_n},\qquad \chi_L(\beta):=\sum_{t\ge0}K(t)=\int_0^\infty\frac{d\nu_{\beta,L}(E)}{1-e^{-E}}=M_{A_0A_0}(\beta).$$

（`M_{AB}:=\frac1{L^4}\operatorname{Cov}(Q^{(A)},Q^{(B)})`，`\chi_L=M_{A_0A_0}` 见 `THEOREM-machine-closed.md` §0/§1。）三个 `\chi` 必须分账（`AUDIT-THREEFORM-r1.md` §9.2）：`\chi_{\rm zm}=K(0)`、`S_k=\sum_tK(t)`、`\chi^{({\rm all})}_L=\|\Gamma_L\|_{2\to2}`；本文件只用固定取向的 `\chi_L=S_k=M_{A_0A_0}`。

### §1.2 C-2 与「隙在 `\beta_0` 关闭」

$$(\mathrm{C\text{-}2})_{\rm traj}\qquad \forall\beta>0\ \exists m(\beta)>0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta):\quad \nu_{\beta,L}([0,m(\beta)])=0 .$$

**口径（用户裁定，体积墙；本轮起生效）**：强形 `\forall L` 版必假（`L_0(\beta)` 的显式口径属 `(E1)` 线，见 `docs/C2VW-*.md`），本文件全文凡写 `(\mathrm{C\text{-}2})` 一律按上式**轨迹形**读；`m` 依赖 `\beta`、不依赖 `L`。

热力学极限的谱测度记 `\nu_\beta`（C-3a `[T]` 存在性 + 局部量），`m(\beta):=\inf\operatorname{supp}\nu_\beta=\inf_L m_L(\beta)`。「隙在 `\beta_0` 关闭」= `m(\beta_0)=0`。**量词上必须注意**：`m(\beta_0)=0` 只能是 `L\to\infty` 的现象（§1.3），不是某个固定 `L` 的事实。

### §1.3 `\beta`-线解析性：它给出什么、不给出什么（`[T]`）

**`[T]`（固定 `L` 的解析性）.** `Z(\beta)=\int e^{-\beta\mathcal S}dU` 是 `\beta` 的整函数且 `Z>0`（`\beta\ge0`），故每个矩 `\langle\prod q_{P_i}\rangle=Z^{-1}\int(\prod q_{P_i})e^{-\beta\mathcal S}dU` 在 `(0,\infty)` 上实解析。`K_L(t)(\beta)` 与 `\chi_L(\beta)=\sum_{t=0}^{L_t-1}K_L(t)` 都是这种矩的有限线性组合（`L_t=L`），故 `\beta\mapsto\chi_L(\beta)` 在 `(0,\infty)` 上**实解析**。另一方面，固定 `L` 的谱是离散的、`\lambda_0=1` 单重（PF），故 `\lambda_1(\beta)<1`（每个 `\beta>0`），`m_L(\beta)=-\ln\lambda_1(\beta)>0`；固定 `L` 的隙不会在有限 `\beta` 关闭。

$$\boxed{\ \textbf{[T]}\ \text{固定 }L\text{ 时 }\chi_L(\beta)\text{ 在 }(0,\infty)\text{ 上没有奇点，且 }m_L(\beta)>0\ \Longrightarrow\ \text{不可能有 }\chi_L(\beta)\to\infty\ (\beta\to\beta_0)\ }$$

**⇒ 两件事：** (i) 任务书里的「`\chi_L(\beta)\to\infty` 当 `\beta\to\beta_0`」**只能在 `L\to\infty` 的极限对象上陈述**；固定 `L` 的版本是错的（不是「难」，是解析性禁止）。 (ii) **解析性不能把 `\beta`-积分界换成逐点界**：整函数可以有任意窄的尖峰而积分很小，这条正好是 `WORK-B-sumrule-monotonicity.md` §A–D 的结论（「这些是求和型/积分型；要逐点界，中间必须插一条结构输入」）。⇒ **「用 `\beta`-线解析性代替逐点估计」这条本轮的原始设想，在这一步就不成立。**

### §1.4 三种「`\chi`」不要混

| 符号 | 对象 | 本文件用法 |
|---|---|---|
| `\chi_{\rm zm}=K(0)` | 等时零动量易感率（`\sum_{\vec y}\operatorname{Cov}(q_0,q_{\vec y})`） | 只作归一化 |
| `\chi_L=S_k=\sum_tK(t)` | `\int d\nu/(1-e^{-E})` | **本文件主角** |
| `\chi^{({\rm all})}_L=\|\Gamma_L\|_{2\to2}` | 全取向算子范数 | 只在口径对账时出现 |

---

## §2 口径登记：库内哪条是 `[T]`、哪条是条件

### §2.1 `[T]` 的求和规则：恒等式属于行和，不属于 `\chi_L`

**`[T]`（`THEOREM-machine-closed.md` (2.3) + `CF79-SUMRULE-MISSTATED.md` §2）.** 对每个 `L`、每个 `\beta`：

$$\int_0^\infty\sum_{B\in\mathcal O}M_{A_0B}(\beta)\,d\beta=1,\qquad M_{AB}\ge0\ (\text{Ginibre})\ \Longrightarrow\ \int_0^\infty\chi_L\,d\beta=\int_0^\infty M_{A_0A_0}\,d\beta\le1,$$

且由 `M_{A_0B}>0`（`B\ne A_0`，`CF79` §2 的实测 + Ginibre）**严格** `<1`。

$$\boxed{\ \textbf{[T]}\ \int_0^\infty\chi_L\,d\beta\ <\ 1\ ;\qquad \textbf{恒等式 }=1\textbf{ 属于 }\sum_BM_{A_0B}\ }$$

**⇒ 任务书写的「`\int_0^\infty\chi_Ld\beta=1`」须改为上式**（`CF79` 已登记，本文件只引用，不改他人文件）。

### §2.2 逐点 `\chi_L(\beta)\le1`：库内只有条件版

`THEOREM-machine-closed.md` §4 的末步是「`\int M_{A_0A_0}d\beta\le1` 且 `M_{A_0A_0}\ge0` ⇒ `M_{A_0A_0}(\beta)\le1`」。**这一步不是有效推理**：非负函数积分 `\le1` 可以有任意大的尖峰。`CF79` §4 把它记为「核心不等式不受影响」，但 `CF79` 本身也只重述了**积分**链；逐点结论需要额外的结构输入。

**库内自己的登记（同向）**：`WORK-B-sumrule-monotonicity.md` §A–D 明写「这些是求和型/积分型；要从它们得到逐点界，中间必须插一条结构输入」，两个候选是

- `\chi(\beta)` 不增：`[U]`，且数值**不支持**（`\beta=1.5\to2.0` 上升）；
- `\langle q(x)q(0)\rangle_c\ge0`（非 Abel GKS）：`[U]`，且即使成立也只给 `\le\chi`，无衰减。

`V2-IS-POSITIVE-retraction.md` §6 也把 `v_2\ge0`（`\chi^{\rm fixed}\le1` 的最后一步）记为 `[M]`/`[U]`，不是 `[T]`。

$$\boxed{\ \textbf{本文件口径：}\ (\mathrm{T1})\ \int_0^\infty\chi_Ld\beta<1\ \textbf{ 是 }[T];\qquad (\mathrm{P})\ \chi_L(\beta)\le1\ \forall\beta\ \textbf{ 是条件输入（} [C]\text{ 数值支持，}[U]\text{ 证明）}\ }$$

**任务书的 `\chi_L\le1` 按 `(P)` 读，不按 `[T]` 读。** 本文件两种读法都走一遍；结论相同（§4.5）。

### §2.3 文献：没有「`\chi` 有界 ⇒ 隙」，反向需要空间混合

**（i）Penrose–Lebowitz（DOI `10.1007/BF01614239`）.** 给的是「复 fugacity/场的一个连通**零点自由区**（对足够大周期矩形一致）⇒ 关联函数指数衰减」；是「零点自由区 ⇒ 隙」，**不是**「`\chi` 有界 ⇒ 隙」，也不是「实 `\beta` 轴解析 ⇒ 隙」。正文未逐字核（CMP 付费墙），按 `docs/REFS-FOURINPUT.md` §1.2 的题录+转述引 `[C]`。

**（ii）Borgnia–Chung–Shapiro（arXiv:2609.25348，正文 Theorem 1.1 + 式 (1.9)，经 `docs/REFS-FOURINPUT.md` §1.2 的正文级摘引）.** 平面 Ising 的 `k=1` 矩给

$$\chi_\beta\ \le\ 2C^2\,m_\beta^{-7/4}\qquad(\text{隙 }\Rightarrow\ \chi\text{ 有界；方向是这一个}),$$

反向下界 `L_\beta\ge c/(\beta\ell^{d/2}\sqrt{\chi_\beta})` **额外需要**「separately wired block-to-shell correlation 一致小」的混合估计。作者逐字：

> **“does not follow from the critical two-point bound alone”**（该混合估计不能只由临界两点界推出）。

**⇒ 本文件不得写「`\chi` 有界 ⇒ 隙」；也不得把上式读成「有定理支持」。** 能写的是：

- `[T]`（平凡的逆否）：`\chi=\infty` ⇒ 隙关闭（§4.2）；
- `[C]`（文献，模型特定）：隙 ⇒ `\chi\le2C^2m^{-7/4}`（平面 Ising；无 4D 规范版）；
- `[U]`（本线）：`\chi` 有界 + (SM) ⇒ 隙（§5）。

---

## §3 `\alpha` 的判定（本文件的核心交付）

### §3.1 定义（用累积形式，避免逐点幂律的陷阱）

记 `\alpha\in\mathbb R` 为低能谱测度的消失指数：

$$\nu([0,\varepsilon])\ \asymp\ \varepsilon^{1+\alpha}\quad(\varepsilon\downarrow0)\qquad\Big(\text{等价地 }d\nu/dE\asymp E^{\alpha}\Big).$$

因为逐点幂律可能失效，本文件一律用**累积类**：`\alpha>0` 指 `\nu([0,\varepsilon])=o(\varepsilon)`；`\alpha=0` 指 `\nu([0,\varepsilon])=\Theta(\varepsilon)`；`\alpha<0` 指 `\nu([0,\varepsilon])/\varepsilon\to\infty`。精确判据是 §3.3 的加权积分，不是某个幂。

### §3.2 引理（`\alpha\ge0`，来自 `K(t)\le1/(t+1)`）

**`[T]`（初等）.** 对任意正测度、任意 `\varepsilon\in(0,1]`：

$$K(1/\varepsilon)=\int e^{-E/\varepsilon}d\nu(E)\ \ge\ e^{-1}\nu([0,\varepsilon])\ \Longrightarrow\ \nu([0,\varepsilon])\ \le\ e\,K(1/\varepsilon).$$

若 `K(t)\le1/(t+1)`（`CF430` 定理 3.1，全 `\beta`/全 `L` 的库内 `[T]`），则

$$\nu([0,\varepsilon])\ \le\ e\cdot\frac{\varepsilon}{1+\varepsilon}\ <\ e\varepsilon .$$

$$\boxed{\ \textbf{[T]}\ \nu([0,\varepsilon])=O(\varepsilon)\ \Longrightarrow\ \alpha\ge0;\qquad \alpha<0\ \textbf{被排除（强词：}\nu([0,\varepsilon])/\varepsilon\textbf{ 不可能}\to\infty\textbf{）}\ }$$

**注（口径）.** 这条只用了完全单调性 + `K` 的逐点上界，**不需要** RP/Ginibre。但要注意：`K(t)\le1/(t+1)` 本身在库内的证明经过 `\sum_tK(t)\le1`（`CF430` 定理 3.1 ← 推论 2.3 ← 逐点 `\chi_L\le1`），与 §2.2 的 `(P)` **同源**。⇒ 在任务书的库内口径下它是 `[T]`；在审计口径（只留 `\beta`-积分）下它是**条件**，此时 `\alpha\ge0` 也是条件。**两种读法都不改变 §4 的反例与 §3.5 的边界见证，也不产生 `\alpha\le0` 的 C-2 结论。**

### §3.3 引理（`\alpha>0 \iff` 该 `\beta` 的 `\chi<\infty`；精确判据）

**`[T]`（初等 + 层饼）.** 对 `E\in[0,1]`，`1-e^{-E}\in[E/2,E]`，故 `\chi<\infty\iff\int_{[0,1]}d\nu(E)/E<\infty`。而

$$\frac1E=\int_E^\infty\frac{d\varepsilon}{\varepsilon^2}\ \Longrightarrow\ \int_0^1\frac{d\nu(E)}{E}=\int_0^1\frac{\nu([0,\varepsilon])}{\varepsilon^2}\,d\varepsilon .$$

$$\boxed{\ \textbf{[T]}\quad \chi<\infty\ \iff\ \int_0^1\frac{\nu([0,\varepsilon])}{\varepsilon^2}\,d\varepsilon<\infty\ }$$

**推论（严格正指数）.** 若 `\chi<\infty`，则对 `\varepsilon\downarrow0`：

$$\frac{\nu([0,\varepsilon])}{\varepsilon}\ \le\ \int_{[0,\varepsilon]}\frac{d\nu(E)}{E}\ \longrightarrow\ 0\qquad(\text{控制收敛}),$$

即 `\nu([0,\varepsilon])=o(\varepsilon)`，`\alpha>0`（累积意义）。反向：若 `\nu([0,\varepsilon])\le C\varepsilon^{1+\alpha'}`（`\alpha'>0`），则 §3.3 的积分收敛，`\chi<\infty`。∎

**⇒ 「`\alpha>0`」不是独立假设，它就是逐点 `\chi<\infty` 的累积翻译。** 这一点决定了本轮的全部逻辑：任务书需要的 `\alpha\le0` 与 `\chi<\infty` 是**互斥**的，而 `\chi<\infty` 恰好是「隙」的**必要**条件（§4.2），不是结论。

### §3.4 命题（所有 `\alpha>0` 都可实现，且 `m=0`、`\chi=1`）

**`[T]`（显式族）.** 对每个 `\alpha>0`，取

$$d\nu_\alpha(E)=c_\alpha E^{\alpha}e^{-E}dE,\qquad c_\alpha=\frac{1}{\Gamma(\alpha+1)\zeta(\alpha+1)} .$$

则

$$K_\alpha(t)=c_\alpha\Gamma(\alpha+1)(1+t)^{-(\alpha+1)},\qquad \sum_{t\ge0}K_\alpha(t)=c_\alpha\Gamma(\alpha+1)\zeta(\alpha+1)=1,$$

且 `0\le K_\alpha(t)\le(1+t)^{-1}`（因 `\zeta(\alpha+1)\ge1`、`(1+t)^{-\alpha}\le1`）、`K_\alpha(0)=1/\zeta(\alpha+1)\le1`、低能权 `\nu_\alpha([0,\varepsilon])\lesssim c_\alpha\varepsilon^{1+\alpha}/(1+\alpha)\le\varepsilon`（小 `\varepsilon`）。同时

$$\operatorname{supp}\nu_\alpha=[0,\infty)\ \Longrightarrow\ m=0,\qquad \alpha(\nu_\alpha)=\alpha,\qquad \chi(\nu_\alpha)=1 .$$

**⇒ 两个结论：(i) `\alpha>0` 完全不蕴含隙（反例就是 `\nu_\alpha`）；(ii) `\alpha` 没有上界——每个正实数都能在 `[T]` 类内实现，且都带 `m=0`。** 所以「判 `\alpha` 的符号」在这条路上**最多只能判到 `\alpha\ge0`**；任何正 `\alpha` 都与无隙相容。

### §3.5 边界 `\alpha=0`：对数发散与对数平方修正（本题要的分情形）

**(a) 纯 `\alpha=0` 的显式见证.** 取

$$d\nu_0(E)=\frac12\mathbf 1_{[0,1]}(E)\,dE,\qquad K_0(t)=\frac{1-e^{-t}}{2t}.$$

则 `K_0(0)=\frac12`、`K_0` 完全单调、`\nu_0([0,\varepsilon])=\varepsilon/2`（`\alpha=0`）、`m=0`、且

$$K_0(t)\le\frac1{t+1}\quad\Longleftrightarrow\quad (t+1)(1-e^{-t})\le2t\quad\Longleftrightarrow\quad f(t):=t-1+(t+1)e^{-t}\ge0,$$

而 `f(0)=0`、`f'(t)=1-te^{-t}>0`（`t\ge0`）⇒ 成立。它满足 `K\le1/(t+1)`、完全单调、低能权 `\nu_0([0,\varepsilon])\le\varepsilon`，但

$$\chi(\nu_0)=\int_0^1\frac{dE}{2E}=\infty .$$

**⇒ `\alpha=0` 与 `K\le1/(t+1)` 相容，且给**对数发散**。它违反的是逐点求和规则 `\sum_tK(t)\le1`（即 `(P)`），不是 `K\le1/(t+1)`，也不是「隙关闭」。**这就是任务书第 3 条要的边界判据：`\alpha=0` 时 `\int\chi\,d\beta` 不必矛盾——`\beta`-积分只看见一个零测集上的发散；能矛盾的是逐点 `(P)`。**

**(b) `\alpha=0` 的对数修正：`\alpha=0` 本身不决定 `\int\chi`.** 取密度 `\propto|\log E|^{-2}`：`\nu([0,\varepsilon])\asymp\varepsilon/|\log\varepsilon|^2`，`\alpha=0`，但

$$\int_0^{1/2}\frac{dE}{E|\log E|^2}<\infty\ \Longrightarrow\ \chi<\infty .$$

取密度 `\propto|\log E|^{-1}`：`\nu([0,\varepsilon])\asymp\varepsilon/|\log\varepsilon|`，`\alpha=0`，而 `\int dE/(E|\log E|)=\infty`。**⇒ 边界上必须用 §3.3 的加权积分判据，不能只看幂次 `\alpha=0`。**（任务书第 3 条「`\alpha=0` 时 `\int\chi d\beta` 是否仍矛盾，要给判据」——判据就是 §3.3。）

### §3.6 `\alpha` 的符号汇总表（这是「判定」）

| 零能行为 | `\alpha` | `\chi` | `m` | 与 `K\le1/(t+1)` | 与逐点 `(P)` |
|---|---|---|---|---|---|
| `\nu([0,\varepsilon])\gg\varepsilon` | `<0` | `\infty` | `0`（§4.2 逆否） | **违反**（§3.2 排除） | 违反 |
| `\nu([0,\varepsilon])\asymp\varepsilon`（纯） | `=0` | `\infty`（对数） | `0`（§4.2 逆否） | 相容（§3.5(a)） | **违反** |
| `\nu([0,\varepsilon])=\varepsilon/|\log\varepsilon|^2` | `=0`（有效 `>0`） | **有限** | 可 `0` | 相容 | 相容 |
| `\nu([0,\varepsilon])\asymp\varepsilon^{1+\alpha'}`，`\alpha'>0` | `>0` | 有限 | **可 `0`**（§3.4） | 相容 | 相容 |
| `\mathrm{supp}\,\nu\subset[m,\infty)`，`m>0` | `=\infty`（无零能） | 有限 | `>0` | 相容 | 相容 |

**判定（写死）.**

1. `\alpha<0`：**不可能**（在 `K\le1/(t+1)` 下，§3.2）。
2. `\alpha=0`：**可能**（§3.5(a) 的显式见证满足除 `\sum_tK\le1` 外的全部约束）；它给 `\chi=\infty`。
3. `\alpha>0`：**可能且不蕴含隙**（§3.4 的整族）；它给 `\chi<\infty`。
4. 因此**「隙关闭 ⇒ `\alpha\le0`」为假**：§3.4 的 `\nu_\alpha` 在每个 `\alpha>0` 上都有 `m=0`；§4.1 的尖锐例是 `\alpha=1` 的具体见证。
5. 能成立的方向只有：`\alpha\le0`（更精确地 `\chi=\infty`）⇒ `m=0`（§4.2 的逆否）。**这是「无隙检测器」，不是「隙证明器」。**

### §3.7 `\alpha` 与模型结构的关系；以及它与「混合」的独立性

**(a) `\alpha` 由什么决定（`[T]` 定义 + `[C]` 结构读法）.** `\nu` 的原子是 `(E_n,w_n)`，其中 `w_n=L_s^3|\langle\Omega|\hat q(0)|n\rangle|^2`。`\alpha` 同时取决于两件事：低能**态密度**（`E_n` 在 0 附近的分布、体积因子 `L_s^3`）与**矩阵元**（plaquette 算符与低能态的耦合）。库内的 `[T]` 结构（`T\succeq0`、Ginibre、完全单调、`K\le1/(t+1)`）只给出**形状**约束，不给 `\alpha` 的数值；§3.4 的族表明 `\alpha` 可以是任意正数。⇒ **`\alpha` 不是 `(\beta,L)` 的 `[T]` 函数；它是模型数据。** 要想把 `\alpha` 钉到 `\le0`，需要的是「低能谱权不消失」的模型特定下界；库内没有这种下界（`CF338`/`CF305` 的 atom 问题是另一条线的靶，本文件不评价）。

**(b) 与「混合」的独立性（任务书要求说清）.** `\alpha` 是**能量空间**的性质（`\nu` 在 0 附近），「混合」是**位置空间**的性质（`\mathrm{Cov}(q_0,q_x)` 随 `|x|` 的衰减）。两者互不蕴含：

- `\alpha>0` 且无空间混合：§4.1 的尖锐例（`m=0`，`\alpha=1`）；
- 有隙（空间指数聚类）且 `\alpha` 无低能信息：任何 `\mathrm{supp}\,\nu\subset[m,\infty)` 的模型（`\alpha=\infty` 意义上）；
- `\alpha=0` 且 `\chi=\infty`：§3.5(a)，仍可有任意空间行为（测度层）；
- 空间混合（如 2D YM）不决定 `\alpha` 的数值，只决定「`0` 是否在支撑内」。

$$\boxed{\ \textbf{[T]}\ \alpha\ \text{与 (SM) 是两个独立坐标；}\alpha>0\text{ 不替代 (SM)，(SM) 也不给 }\alpha\text{ 的界}\ }$$

---

## §4 (B) 的逆向主张：反例 + 唯一能用的方向

### §4.1 `[T]` 反例：`m=0` 不必 `\chi=\infty`

取 `CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4 的尖锐性例（该文件同时用它证明「求和规则不能给 C-2」）：

$$d\nu_*(E)=\frac{6}{\pi^2}E\,e^{-E}dE\quad(E\ge0).$$

则

$$K_*(t)=\int e^{-tE}d\nu_*=\frac{6}{\pi^2}\frac{1}{(1+t)^2},\qquad \sum_{t\ge0}K_*(t)=\frac{6}{\pi^2}\zeta(2)=1,$$

`K_*` 完全单调、`0\le K_*(t)\le1/(t+1)`（`6/\pi^2\le1+t`）、`w_n\ge0`、`\lambda_n=e^{-E_n}\in[0,1)`、`m(\nu_*)=0`（支撑 `[0,\infty)`），而

$$\chi(\nu_*)=\int_0^\infty\frac{d\nu_*(E)}{1-e^{-E}}=1< \infty,\qquad \alpha(\nu_*)=1 .$$

$$\boxed{\ \textbf{[T]}\quad m=0\ \wedge\ \chi=1\ \wedge\ \alpha=1\quad\Longrightarrow\quad \text{「隙关闭 ⇒ }\chi\text{ 发散」为假；「隙关闭 ⇒ }\alpha\le0\text{」为假}\ }$$

**⇒ (B) 不能按任务书原稿交付**：它不是「若你能证」的未证命题，而是**逆向命题**，在 `CF430` §1–§3 的 `[T]` 类内**有反例**。这也说明文献里没有「`\chi` 有界 ⇒ 隙」的定理不是遗漏：两条点函数界在结构上就不够（`REFS-FOURINPUT` §5 裁定 1）。

### §4.2 唯一 `[T]` 的方向：隙 ⇒ `\chi` 有界（逆否：`\chi=\infty` ⇒ 隙关闭）

**`[T]`（纯测度论，不需要 RP/Ginibre）.** 若 `\nu([0,m])=0`、`m>0`、`K(0)=\nu([0,\infty))<\infty`，则

$$\chi=\int_{[m,\infty)}\frac{d\nu(E)}{1-e^{-E}}\ \le\ \frac{\nu([m,\infty))}{1-e^{-m}}\ =\ \frac{K(0)}{1-e^{-m}}\ <\ \infty .$$

逆否：`\chi=\infty` ⇒ `\nu` 在任意 `[0,m]` 上有质量 ⇒ `m(\beta)=0`。

$$\boxed{\ \textbf{[T]}\quad m>0\ \Longrightarrow\ \chi<\infty;\qquad \chi=\infty\ \Longrightarrow\ m=0\ }$$

**⇒ 这是 `AUDIT-FOURINPUT-398.md` §5 允许的「否定式」的唯一合法内容**：`\chi\to\infty` 只判「无隙」（`\chi=\infty` ⇒ 隙关闭），**从不**判「有隙」。它与 (B) 的「隙关闭 ⇒ `\chi` 发散」不是同一条：后者是**逆**命题（`m=0\Rightarrow\chi=\infty`），前者是**逆否**（`\chi=\infty\Rightarrow m=0`）。

### §4.3 为什么逆向会失败：隙只约束支撑，不约束可积性

`m>0` 只把 `0` 从支撑中排除；它不规定 `\nu` 在 `m` 附近是原子、`E^\alpha` 还是更快消失。反过来，`m=0` 只把 `0` 放回支撑，`\nu` 仍可像 §4.1 那样以 `E^1` 消失。**「支撑在 0」与「`\int d\nu/E` 发散」是两件不同的事**；任务书把两者等同，是这轮路线死亡的精确位置。

### §4.4 若强行补 `(P)`：逆向更不可能

若把任务书的 `\chi_L(\beta)\le1` 逐点版 `(P)` 当作输入（这是比 `[T]` 强的假设），则每个 `\beta` 都有 `\chi\le1<\infty`；热力学极限由 Fatou（`K\ge0`）给 `\int d\nu_\beta/E\le1`，于是 `\alpha>0`（§3.3）**对所有 `\beta`**，包括任何假想的关闭点。此时「`m=0\Rightarrow\chi=\infty`」的前提与结论直接矛盾，**命题为假**。

**⇒ 两种读法下 (B) 都不成立**：不补 `(P)`，§4.1 的 `[T]` 类反例；补 `(P)`，`\chi` 永有界。**所以 (B) 连「筛选器」都做不成**——它在无隙点上可能静默（§4.1），在有隙点上也不比逆否多给任何东西。

### §4.5 关于「`\{\beta:m>0\}` 是闭集 + 连通 + 小 `\beta`」的收口逻辑

即使 `m=0\Rightarrow\chi=\infty` 成立，要把它变成全 `\beta` 的隙还需要 `\{\beta:m>0\}` 是闭集、`(0,\infty)` 连通、小 `\beta` 段已知。**这三件本文件不评价**（不在本轮交付范围）；但要注意：**第一步已经不成立**（§4.1/§4.4），所以后面的拓扑论证没有启动。

---

## §5 (A)：`\chi` 有界 + 空间混合 ⇒ 隙 —— 混合写清、以及为什么拿不到

### §5.1 命题形状（这是**提议**，不是定理）

$$\textbf{(A)}\qquad (\mathrm{A1})\ \forall\beta\ \exists C(\beta)<\infty\ \forall L:\ \chi_L(\beta)\le C(\beta)\qquad +\qquad (\mathrm{A2})\ \text{空间混合}\qquad\Longrightarrow\qquad \mathrm{(C\text{-}2)} .$$

**文献事实：`(A1)` 单独不成立**（§2.3；`REFS-FOURINPUT` §5 裁定 1：「不可写 `\chi` 有界 ⇒ 隙」）。所以 `(A)` 的全部内容在 `(A2)`。下面把 `(A2)` 的三种可能形式写死，并逐个判「能不能在 Wilson 测度上拿到」。

### §5.2 `(SM-exp)`：全指数聚类 —— 它就是隙（循环）

$$(\mathrm{SM\text{-}exp})\qquad \forall\beta\ \exists C(\beta),\delta(\beta)>0\ \forall L\ \forall f,g\ \text{规范不变局部},\ \operatorname{supp}f\subset A,\operatorname{supp}g\subset B:$$

$$\big|\operatorname{Cov}_\nu(f,g)\big|\ \le\ C(\beta)\,\|f\|_{L^2(\nu)}\,\|g\|_{L^2(\nu)}\,e^{-\delta(\beta)\operatorname{dist}(A,B)} .$$

**量词**：`\delta(\beta)>0`、`C(\beta)<\infty` 可依赖 `\beta`，**不依赖 `L`**；`f,g` 任意（全通道）。**判**：`(SM-exp)` + 各向同性/谱表示 ⇒ `\xi=1/m` 与 `L` 无关，且它是对**任意两侧支撑**成立的全通道聚类 ⇒ 按 `CF413-CIRCULARITY.md` §2 与 `NOTE-gap-clustering-reduction.md`（隙 ⟺ 聚类，`[T]`），`(SM-exp)` **本身蕴含并等价于隙**（而且比 plaquette 通道的 C-2 更强）。

$$\boxed{\ \textbf{[T]}\ (\mathrm{SM\text{-}exp})\ \Longrightarrow\ \mathrm{(C\text{-}2)}\ ;\qquad\text{所以 }(\mathrm{A})\text{ 在 (SM-exp) 下是循环的}\ }$$

**⇒ 这条不能算「新输入」：加入 `(SM-exp)` 等于把靶写进假设。**（`AUDIT-NEWMECH-ACID-TEST.md` §3.5 的 `G1′` 语义等价检查已判同类；`AUDIT-FOURINPUT-398` §5 也把它列入「缺空间混合」。）

### §5.3 `(SM-blk)`：block-to-shell 混合 —— 文献的额外假设，4D Wilson 拿不到

$$(\mathrm{SM\text{-}blk})\qquad \forall\beta\ \exists\eta_\beta:(0,\infty)\to[0,1],\ \eta_\beta(\ell)\to0\ (\ell\to\infty),\ \forall L\ \forall\ell\ \forall\text{块 }B_\ell\subset T^4_L\ \forall\text{边界条件 }\xi,\xi'(\text{在一个键上不同}):$$

$$\big\|\nu(\cdot\,|\xi)-\nu(\cdot\,|\xi')\big\|_{\rm TV}\big(\text{距 }\partial B_\ell\ \ge\ell\text{ 的壳}\big)\ \le\ \eta_\beta(\ell).$$

（或等价的「separately wired block-to-shell correlation 一致小」；`\ell` 是块尺度，不是 `L`。）**量词**：`\eta_\beta` 可依赖 `\beta`，**必须对 `L`、对块位置、对边界条件一致**；**不要求指数率**（`\eta_\beta(\ell)\to0` 即可）。这正是 arXiv:2609.25348 反向不等式额外要的那条（§2.3 的逐字引文）。

**能不能在 Wilson 测度上拿到？**

| 库内最接近的物 | 判 | 依据 |
|---|---|---|
| `(SC)`（`L`-无关空间聚类） | **=隙**（循环） | `GAP-PROB-SPEC.md` §4.3；`CF413` §2；`AUDIT-NEWMECH-ACID-TEST` §3.5 `G1′` |
| `(SC_R)`（区域条件版） | 过 `G1′`，**定量死** | `NEWMECH-8`：`\ell\gtrsim R(d-1)\log L/(c_0a)`，覆盖随 `\beta` 指数缩小 |
| `(DB_blk)`（块 Doeblin） | 陈述 `[T]`，**不能单独胶合** | `NEWMECH-6`/`GAP-PROB-SPEC` §4.1–4.2；块 ⇒ 全局需 `(SC)` |
| 强耦合 Dobrushin/SZZ | `[T]` 但只到 `\beta<1/9` | `CF407`（`N_adj=18` 修正）；那里隙已知，无新窗 |
| DG-BE（条件） | 只覆盖 `\beta>3.045`（`\lambda_\tau\le20`） | `C2R-R13`；中窗 `(1/9,3.045)` 空 |

$$\boxed{\ \textbf{[U]}\quad \text{4D 纯 }SU(2)\text{ Wilson 的 }(\mathrm{SM\text{-}blk})\ \textbf{没有 }[T]\text{ 版本，也没有已知路线；}}\\\textbf{中窗 }(1/9,3.045)\text{ 是所有 }[T]\text{ 覆盖的空洞}\ }$$

**⇒ (A) 的 `(A2)` 拿不到。** 这一格是本轮任务书第 (A) 条要求的「能不能在 Wilson 测度上拿到」的答案：**不能**，且不是因为常数，是因为所有已知的局部/区域混合工具都在 `\beta<1/9` 或 `\beta>3.045`，中间没有小参数。

> **补注（`GAP-PROB-BLK2W` §3）.** 本节的 `(SM-blk)` 是**单键**版（`ξ,ξ'` 只差一个键）。它**不足以**接 `(W_c)`：需换成"总边界影响"版 `(SM-blk-tot)` 且 `\sum_{\ell}\ell^2\bar\eta_\beta(\ell)<\infty`；或把单键版加强到 `\sum\ell^5\eta_1<\infty`。判级不变（4D Wilson 的 `\beta>1/9` 两版都 `[U]`）。见 `docs/GAP-PROB-BLK2W.md`。

### §5.4 `(SM-reg)`：区域/条件 Poincaré —— `CF413` 已证等价于隙（循环）

若把 `(A2)` 写成区域/条件 Poincaré 常数 `c_\Lambda\le c_*`（对一切 `\Lambda`、`L`-一致），则 `CF413-CIRCULARITY.md` §2 的循环性定理给

$$\textbf{[T]}\qquad c_\Lambda\le c_*\ \forall\Lambda\ \Longleftrightarrow\ \text{质量隙}\qquad\big(c_\Lambda\sim R^2/\beta\ \text{软模}\big),$$

即 `(A2)` 与靶**互相蕴含**，不是归约。单点版更弱，但 `CF430` §5 的无质量 Gauss 反例（条件 Poincaré 常数 `=1`、无隙）说明它**结构上不够**。**⇒ 这条是被排除类（`CF413`/`CF430` §5），不能作输入。**

### §5.5 (A) 的裁决

- `(A1)`（逐点 `\chi` 有界）：库内只有积分版 `[T]`（§2.1）；逐点版是条件 `(P)`（§2.2）。
- `(A2)`：三种写法分别是**循环**（`(SM-exp)`、`(SM-reg)`）或**拿不到**（`(SM-blk)`）。
- 即使把 `(A1)` 当输入，`(A2)` 仍是靶；把 `(A2)` 当输入，`(A1)` 自动成立（隙 ⇒ `\chi` 有界，§4.2）⇒ **(A) 没有「更弱」的实例**。

$$\boxed{\ \textbf{(A) 不是新输入：它是「靶 + 靶」，或「靶 + 被排除类」}\ }$$

**与 `\alpha` 的关系**：`(A1)` 的能量内容是 `\alpha>0`（§3.3）；`(A2)` 是空间内容（§3.7(b)）。**`\alpha` 判定得再准，也不产生 `(A2)`；`(A2)` 成立时 `\alpha` 自动 `>0`（因为 `(A2)`⇒隙⇒`\chi<\infty`）。** 两者是「一个必要、一个几乎充分（强于靶）」的错配，不是可以拼成充分条件的两个独立半块。

---

## §6 四模型酸测（判据 `(A1)` 与 `(A1)+(A2)` 各判一遍）

**协议**（`AUDIT-NEWMECH-ACID-TEST.md` §2）：free/M6 **必须失败**、2D YM **必须通过**、单 plaquette `N/A`；三态记 `判据失败/ N/A / 判据通过`；`N/A` 不得记「过」；free/M6 双 `N/A` ⇒ 判别力为零。

### §6.1 判据 `(A1)`（只 `\chi` 有界 ⇒ 隙）

| 模型 | `m` | `\chi` | `\alpha` | 读数 | 必须 |
|---|---|---|---|---|---|
| 无质量自由场（`q_P` 通道） | `0` | **有限**（双粒子阈，`\alpha=6`）`[C]` | `>0` | **判据失败（假阳性）** | 失败 |
| M6（谐振子⊗自由模） | `0` | `\infty`（自由因子，`[C]`） | `<0`（本协议读法） | `N/A`（判据静默，`K\le1/(t+1)` 类外） | 失败 |
| 2D YM | `3g^2/8>0` `[T]` | 有限 | `=\infty`（无零能） | 判据通过（无判别力） | 通过 |
| 单 plaquette | 无标度 | 有限 | `N/A` | `N/A` | `N/A` |

**读数**：`(A1)` 在 free 上把**无隙**判成有隙 ⇒ **直接退回**（协议 §2 的判据：free 被「证明」出正隙 ⇒ 不看其余项）。⇒ `(A1)` 单独被酸测否证。

**自由场读法的免责声明（`[C]`）**：C-2 的观测量是 `q_P=\frac12\operatorname{tr}U_P`（`F^2` 型双线性）。在自由场二次近似下，零动量谱是双粒子连续谱：相对动量 `k`、`E=2|k|`、态密度 `\propto k^2dk`、矩阵元 `\propto k^2` ⇒ `d\nu\propto k^6dk\propto E^6dE`（`\alpha=6`）、`\chi<\infty`。若按基本场 `\varphi`（线性算符）读，`\chi=\infty`、`\alpha=-1/2`；但**那不是 C-2 的通道**。这条读法依赖观测量，**正是判据本身的缺陷**：它没有钉死「哪个 `\nu`」。

### §6.2 判据 `(A)`（`\chi` 有界 + (SM) ⇒ 隙）

| 模型 | `(A1)` | `(A2)` | 读数 | 必须 |
|---|---|---|---|---|
| 无质量自由场 | 成立 | **不成立**（无指数聚类） | `N/A` | 失败 |
| M6 | 不成立（`\chi=\infty`） | 不成立 | `N/A` | 失败 |
| 2D YM | 成立 | 成立 | 判据通过 | 通过 |
| 单 plaquette | 成立（有限） | 不适用 | `N/A` | `N/A` |

**读数**：free 与 M6 都是 `N/A`（机制不适用）⇒ 按协议「两格都是 `N/A` ⇒ 在必须失败一侧判别力为零」；(A) 的判别力全部落在 2D YM 上，而 2D YM 通过只说明「不是假阳性」，不产生 4D 机制。**⇒ (A) 不是机制，是靶的规格。**

---

## §7 死在哪一步、状态、检索核验

### §7.1 死步（写死）

1. **(B) 死于逆向：** `m=0\Rightarrow\chi=\infty` 在 `[T]` 类内**假**（§4.1，`\alpha=1` 的尖锐例）。能用的只有逆否 `\chi=\infty\Rightarrow m=0`（§4.2），它只检测无隙。
2. **(A) 死于混合：** `(A1)` 只是必要条件（且逐点版还没证）；`(A2)` 的三种写法分别循环/拿不到/被排除（§5.2–5.4）。**死点精确是 `(A2)`，不是常数、不是 `\beta` 窗。**
3. **`\alpha` 死于充分性：** `\alpha>0` 与 `m=0` 相容（§3.4 全族），`\alpha` 的符号不能作隙判据；`\alpha\le0` 只在 `\chi=\infty`（无隙）一侧有内容（§3.6）。
4. **`\beta`-解析性死于「不给逐点界」：** 固定 `L` 时 `\chi_L` 解析（无发散，§1.3）；解析性不能把 `\beta`-积分变成逐点界（`WORK-B` §A–D）。**「用 `\beta`-线解析性代替逐点估计」不成立。**

### §7.2 状态

| 件 | 判 |
|---|---|
| `\alpha\ge0`（在 `K\le1/(t+1)` 下） | **`[T]`**（§3.2） |
| `\alpha>0\iff` 该 `\beta` 的 `\chi<\infty`；精确判据 `\int\nu([0,\varepsilon])/\varepsilon^2d\varepsilon<\infty` | **`[T]`**（§3.3） |
| 所有 `\alpha>0` 可带 `m=0,\chi=1` | **`[T]`**（§3.4） |
| `\alpha=0` 显式见证；对数平方修正 | **`[T]`**（§3.5） |
| `m=0` 不必 `\chi=\infty`（尖锐例 `\alpha=1`） | **`[T]`**（§4.1） |
| 隙 ⇒ `\chi` 有界；逆否 `\chi=\infty` ⇒ 无隙 | **`[T]`**（§4.2） |
| 逐点 `\chi_L\le1`（`(P)`） | **`[C]`/`[U]`**（§2.2；库内缺结构输入） |
| `(SM-exp)`/`(SM-reg)` ⟺ 隙 | **`[T]`**（§5.2/§5.4；循环） |
| `(SM-blk)` 的 4D Wilson 版 | **`[U]`**（§5.3；拿不到） |
| C-2 全 `\beta` | **`[U]`（未变）** |
| 六环 | 不变 |

### §7.3 检索执行核验（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/调用 | 状态 | 命中 |
|---|---|---|---|---|
| 1 | `grep` | `block-to-shell\|spatially wired\|空间混合\|spatial mixing\|空间聚类` @ `docs/` | OK | **54**（关键：`AUDIT-FOURINPUT-398.md` L95/L108；`AUDIT-NEWMECH-ACID-TEST.md` L92/L336；`REFS-FOURINPUT.md` L65/L139；`GAP-PROB-SPEC.md` L158/L162；`NEWMECH-7` L17/L47）。`block-to-shell` 本身**只**在 `REFS-FOURINPUT` 的文献引文里出现，4D 规范场库内 **0** 条 |
| 2 | `grep` | `逐点界\|逐点型上界\|积分型\|求和型` @ `docs/` | OK | **72**（关键：`WORK-B-sumrule-monotonicity.md` L14/L43/L47；`CF79` L19/L57；`AUDIT-NEWMECH-ACID-TEST.md` L574） |
| 3 | `read` | `CF430` 173 行全读；`THEOREM-machine-closed` 175 行全读；`WORK-B` 67 行全读；`REFS-FOURINPUT` 170 行全读；`CF413` 124 行全读；`CF79` 97 行全读；`AUDIT-FOURINPUT-398` 134 行全读；`AUDIT-NEWMECH-ACID-TEST` §1–§3（1–96 行） | OK | — |
| 4 | 撤回台账 | `INDEX-CANONICAL.md` §3（31 条）、§8.2（R1–R12）、§13（13 条）逐条对表 | OK | 本文件引用项 **0** 条被撤 |
| 5 | `glob` | `docs/C2CHI-*.md`（落盘前） | OK | **0**（本件为 C2CHI 首件；`AUDIT-FOURINPUT-398` §5 已记「待审」） |

**`TOOL-FAIL`：0。** 本文件没有新的 web 检索：文献结论逐字引自 `docs/REFS-FOURINPUT.md`（文献线第 3 轮，`web_fetch`/Crossref 状态 OK），本文件**未独立重读** arXiv 原文，按 `[C]` 转述引用。

### §7.4 依赖声明与边界

- **未改他人文件**；本文件不撤回任何定理，只登记 `\chi` 的三处口径与一条反例（§2、§4.1）。
- **未用**：矩型/求和规则作**隙的来源**（§2.1 的求和规则只作口径/积分界，不作隙输入）；FKG/Chebyshev；HS；区域/单点条件 Poincaré（只作**被判死/循环**记录）；`CF402` 的 `e^{24\beta}`；Polchinski；`W_2` 点态/a.e.；广延量；`D/G` 解析数据。
- **不碰** C-3b、不碰装配、无数值作业。
- **不交路线评价**：本文件只判 (A)/(B)/`\alpha` 三条陈述与死步；「下一步该攻哪条」由 Chief 定。

$$\boxed{\ \textbf{本轮结论：}\ \alpha\ge0\ \text{（}K\le1/(t+1)\text{ 下）；}\alpha>0\iff\chi<\infty\ ;\quad m=0\ \not\Rightarrow\ \chi=\infty\ (\alpha=1\text{ 反例})\ ;\quad (\mathrm{A})\ \text{的缺件是 (SM-blk)，4D Wilson 拿不到。}\ }$$
