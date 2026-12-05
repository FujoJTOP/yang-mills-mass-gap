# GAP-PROB-BLK2W：`(SM-blk)` 接 `(W_c)` 的最小充分条件

> goal `goal-77d839a8` · 概率线第 2 轮（群内第 407 轮）· 2026-11-29
> 状态: **`[T]`**（§2 定理；§3 单键版不足；§4.2 `β<1/9` 的 `(W_c)`；§1.2 强耦合窗内原始 `(W)` 的初等否证）· **`[C]`**（§4.1 文献对照；§5 四模型读数）· **`[U]`**（`(SM-blk-tot-Σ)` 在 4D Wilson 的 `β>1/9`；`(W_c)` 在 `β>1/9`；C-2 全 `β`）
> 前置: `docs/C2R-R15-C2CLOSE-W-REWRITE.md`（`(W)`→`(W_c)/(W_s)` 的改写与否定）、`docs/C2CLOSE-2-NEIGHBOR-BOUND.md` §3.2/§7、`docs/C2CLOSE-1-CLOSED-SUBSECTOR.md` §3.5、`docs/C2CHI-406-CHI-MIXING-AND-ALPHA.md` §5.3、`docs/CF407-DOBRUSHIN-2-15.md` §5、`docs/AUDIT-CF407-NADJ.md`、`docs/CF413-CIRCULARITY.md`、`docs/GAP-PROB-SPEC.md` §4–§5、`docs/AUDIT-FOURINPUT-398.md` §9、`docs/REFS-FOURINPUT.md` §1.2/§5、`docs/INDEX-CANONICAL.md` §3/§8.2
> 撤回核对: `docs/INDEX-CANONICAL.md` 检索 `C2CLOSE|CF407|CF413|block-to-shell` 命中 **0**（工具 OK）⇒ 本文件未引已撤条目。`CF407` 的 `β<2/15` 按 `docs/AUDIT-CF407-NADJ.md` 改为 `β<1/9`；本文件用 `1/9`、`N_adj=18`。
> 若本文件推翻了某结论：**登记两处口径/判级更正**（不改他人文件）：(i) `docs/C2R-R15-C2CLOSE-W-REWRITE.md` §4 的「没有等时空间衰减的 `[T]`」不成立——`CF407` + 标准 Dobrushin 定理给 `β<1/9` 的**等时空间**指数聚类，故 `(W_c)` 在 `β<1/9` 是 `[T]`（§4.2）；(ii) `docs/C2CHI-406-CHI-MIXING-AND-ALPHA.md` §5.3 的 `(SM-blk)` 是**单键**版；单键 `η→0` 不足以接 `(W_c)`，需总影响版 + 可和（§3）。C-2 判级不变。
> **只作筛选器**：本文件不给 C-2 输入（`(SM-blk-tot-Σ)` 在 4D Wilson 的 `β>1/9` 仍 `[U]`），只把 `(W_c)` 的混合充分条件写准。
> **口径（用户裁定）**：C-2 用轨迹形 `∀β ∃m(β)>0 ∃L₀(β) ∀L≥L₀(β)`（强形 `∀L` 必假）；本文件的 `(W_c)` 是**固定 `β` 的 `∀L` 相关和界**，不是 C-2 的隙式，故不受强形判死影响。

---

## §0 五句结论

1. **原始 `(W)` 已被 `C2R-R15` 否定**：断开部分 `L^3E[q]E[W]` 发散，正确靶是连通版 `(W_c)`（模可和）或更弱的 `(W_s)`（带符号可和）。本文件不复述；§1.2 给一个只在强耦合窗 `β<1/48` 内的初等证明，供窗口对齐（`C2R-R15` 的证明用了 `L→∞` 聚类，窗口不显式）。
2. **最小充分条件（在"只用一个不依赖具体观测量的测度级混合条件"类里）是 `(SM-blk-tot-Σ)`**：总边界影响 `η̄_β(ℓ)` 对 `L`/块位置/边界条件一致、`η̄_β(ℓ)→0`，且 `Σ_{ℓ≥1}ℓ^{2}η̄_β(ℓ)<∞`（`ℓ²` 是**空间** 3 维和的体积因子）。等价地 `η̄_β(ℓ)=O(ℓ^{-3-ε})`。
3. **`[T]` 定理（§2）**：`(SM-blk-tot-Σ) ⇒ (W_c)`，显式 `c(β)=C_0+C_1Σ_{ℓ≥1}ℓ^{2}η̄_β(ℓ)`；取 `R_0=8` 得 `C_0=4\cdot17^3\approx1.97\times10^4`、`C_1=768`（绝对常数，不依赖 `β,L`）。
4. **单键版不够（§3）**：`C2CHI-406` §5.3 的 `(SM-blk)` 是"单键"版；三角不等式只给 `η̄_β(ℓ)≤C_∂ℓ^{3}η_1(ℓ)`（4D 块边界 `\asympℓ^3` 条键）。要经单键版接 `(W_c)`，需 `Σ_{ℓ≥1}ℓ^{5}η_1(ℓ)<∞`；文献口径的定性 `η_1→0` 不满足。自由场是"单键小、总影响 `O(1)`"的见证（§3.2，标准 Poisson 核估计，`[C]`）。
5. **筛选器判决（§4）**：`(W_c)` **不是隙判据**（无质量自由场满足它，`C2R-R15` §3）；`β<1/9` 时 `(W_c)` 已 `[T]`（`CF407` 的 Dobrushin 指数聚类，等时空间方向；§4.2），不需要任何混合输入；`β>1/9` 时 `(SM-blk-tot-Σ)` 仍 `[U]` 且**严格强于** `(W_c)` ⇒ **筛选器输出为空**，但副线的判决点应改口径（§4.4）。

---

## §1 对象、口径、两个版本的 `(SM-blk)`

### §1.1 靶（逐字承 `C2R-R15` §2）

固定取向 `(1,2)`；`q_{P(x)}=\frac12\operatorname{tr}U_{P(x)}`、`W(C_6(0))=\frac12\operatorname{tr}\prod_{l\in C_6(0)}U_l`；`|q|\le1`、`|W|\le1`。`x` 跑**同一时间片的 3 维空间环面** `T^3_L`（零动量道，见 `C2CLOSE-1` §3.3）。

$$(\mathrm{W_c})\qquad \exists c(\beta)<\infty\ \forall L:\quad \sum_{x\in T^3_L}\big|\operatorname{Cov}\big(q_{P(x)},W(C_6(0))\big)\big|\ \le\ c(\beta).$$

$$(\mathrm{W_s})\qquad \exists c(\beta)<\infty\ \forall L:\quad \Big|\sum_{x\in T^3_L}\operatorname{Cov}\big(q_{P(x)},W(C_6(0))\big)\Big|\ \le\ c(\beta).$$

`(W_c)⇒(W_s)`。**原始 `(W)`（`C2CLOSE-2` §3.2）是假的**：`C2R-R15` §1 已给 `[T]` 否定；本文件只用改写后的 `(W_c)`/`(W_s)`。

### §1.2 强耦合窗 `β<1/48` 内的初等否证（补 `C2R-R15` 的窗口）

在 `β<1/48`（`C2CLOSE-2` §2.2 的 character 收敛域）内，簇展开给

$$\mathbb E[q_{P}]=c_1\beta+O(\beta^2),\qquad \mathbb E[W(C_6)]=c_2\beta^2+O(\beta^3),\qquad c_1,c_2>0,$$

（`c_1=1/4` 的首项来自单 plaquette `I_2/I_1`；`c_2>0` 来自 2-plaquette 最小曲面的正 character 系数。）又同一窗内连通关联指数衰减（`CF407`），故 `\sum_{x\in T^3_L}|\operatorname{Cov}(q_{P(x)},W(C_6(0)))|=O(1)`。于是

$$\sum_{x\in T^3_L}\big|\mathbb E[q_{P(x)}W(C_6(0))]\big|\ \ge\ L^3\,\mathbb E[q]\,\mathbb E[W]-O(1)\ =\ c_1c_2\beta^3L^3(1+O(\beta))-O(1)\ \xrightarrow{L\to\infty}\ \infty .$$

$$\boxed{\ \textbf{[T]}\ \text{原始 }(W)\text{ 在 } \beta<1/48 \text{ 即假（不只"未证"）；}c_1c_2\beta^3>0\text{ 是 }L^3\text{ 发散源。}\ }$$

**注（与 `C2R-R15` 的关系）**：`C2R-R15` §1 的证明用 `L\to\infty` 聚类；本节的版本把窗口钉在 `β<1/48`（副线自己的窗口），二者不冲突。`C2R-R15` §1 写 `\mathbb E[q]=I_2/I_1` 是**单 plaquette 值**；全测度只在 `β<1/48` 的簇展开意义下等于它加 `O(\beta^2)`——本节的写法更窄但逐字可核。

### §1.3 `(SM-blk)` 的两个版本

设 `B_\ell` 是 `T^4_L` 中含 `x` 的 4D 立方块（半边长 `\ell`），`S_\ell=\{y\in B_\ell:\operatorname{dist}(y,\partial B_\ell)\ge\ell\}` 是内壳；`\nu_{B_\ell}(\cdot\,|\xi)` 是给定块外构型 `\xi` 的 Gibbs 条件测度。

$$(\mathrm{SM\text{-}blk\text{-}1})\quad \forall\beta\ \exists\eta_\beta:(0,\infty)\to[0,1],\ \eta_\beta(\ell)\to0:\ \forall L\ \forall B_\ell\ \forall\xi,\xi'\ \text{在一个键上不同}:\ \big\|\nu_{B_\ell}(\cdot|\xi)-\nu_{B_\ell}(\cdot|\xi')\big\|_{\rm TV}(S_\ell)\le\eta_\beta(\ell).$$

$$(\mathrm{SM\text{-}blk\text{-}tot})\quad \text{同前，但 }\xi,\xi'\ \textbf{任意}\ (\text{总边界影响}),\ \text{速率记 }\bar\eta_\beta(\ell).$$

$$(\mathrm{SM\text{-}blk\text{-}tot\text{-}\Sigma})\quad (\mathrm{SM\text{-}blk\text{-}tot})\ +\ \sum_{\ell\ge1}\ell^{2}\,\bar\eta_\beta(\ell)<\infty\qquad(\text{即 }\bar\eta_\beta(\ell)=O(\ell^{-3-\varepsilon})).$$

`(SM-blk-1)` 是 `C2CHI-406` §5.3 逐字写的那一版；`(SM-blk-tot)` 是它的"总影响"加强。**量词**：两版都要求对 `L`、块位置、边界条件**一致**；`\eta` 可依赖 `\beta`。**不要求指数率**。

### §1.4 为什么是 `\ell^2`（空间和）与 `\ell^3`（4D 块边界）

- `(W_c)` 的求和是**同一时间片的 3 维和**（零动量道），故球壳 `\operatorname{dist}\in[4\ell,4(\ell+1))` 的格点数 `\asymp\ell^{2}` ⇒ 体积因子 `\ell^2`。
- `(SM-blk)` 的块是 **4D** 的，边界是 3 维面，`\asymp\ell^{3}` 条键 ⇒ 单键→总影响的累积因子 `\ell^3`。
- 两个因子不同，不能互相替代；§2 用 `\ell^2`，§3 用 `\ell^3`。

---

## §2 主定理：`(SM-blk-tot-Σ) ⇒ (W_c)`

**定理 2.1（`[T]`）.** 固定 `β>0`。若 `(SM-blk-tot-Σ)` 以速率 `\bar\eta_\beta` 成立，则 `(W_c)` 成立，且

$$\boxed{\ c(\beta)\ \le\ C_0\ +\ C_1\sum_{\ell\ge1}\ell^{2}\,\bar\eta_\beta(\ell),\qquad C_0=4\cdot17^{3}=19652,\quad C_1=768.\ }$$

**证明.** 记 `f=\delta q_{P(x)}=q_{P(x)}-\mathbb E[q]`（`\|f\|_\infty\le2`）、`g=W(C_6(0))`（`\|g\|_\infty\le1`）。

*第一步（条件化恒等式）.* 对以 `x` 为中心、半边长为 `\ell+1` 的块 `B`，`g` 只依赖块外构型 `\xi`，故

$$\operatorname{Cov}_\nu(f,g)=\int\nu(d\xi)\Big[\nu_B(f|\xi)-\nu(f)\Big]\,g(\xi).$$

*第二步（总影响界）.* 对任意 `\xi,\xi'`，`|\nu_B(f|\xi)-\nu_B(f|\xi')|\le2\|f\|_\infty\bar\eta_\beta(\ell)`；对 `\xi'` 取 `\nu`-平均得 `|\nu_B(f|\xi)-\nu(f)|\le2\|f\|_\infty\bar\eta_\beta(\ell)`。故

$$\big|\operatorname{Cov}_\nu(f,g)\big|\ \le\ 2\|f\|_\infty\|g\|_\infty\,\bar\eta_\beta(\ell)\ =\ 4\,\bar\eta_\beta(\ell).$$

*第三步（几何）.* 取 `R_0=8`。对 `d(x,0)<R_0` 的 `x`（至多 `17^3` 个）用平凡界 `|\operatorname{Cov}|\le4`，贡献 `\le4\cdot17^3=C_0`。对 `d=d(x,0)\ge R_0` 取 `\ell=\lfloor d/4\rfloor\ge2`：块半边长 `\ell+1`，`P(x)` 在 `S_\ell` 内（距边界 `\ge\ell`），`C_6(0)` 在块外（`d\ge4\ell>\ell+4`）。于是每个 `x` 贡献 `\le4\bar\eta_\beta(\ell)`；满足 `\ell=\lfloor d/4\rfloor` 的 `x` 有 `\le(4(\ell+1))^3-(4\ell)^3\le192\ell^2` 个 ⇒ 总贡献 `\le4\cdot192\sum\ell^2\bar\eta_\beta(\ell)=768\sum\ell^2\bar\eta_\beta(\ell)`。合并即得。∎

**注 2.2.** 定理只用三件：(i) `(SM-blk-tot)` 的**一致**总影响；(ii) 3D 体积因子 `\ell^2`；(iii) `\|f\|_\infty,\|g\|_\infty` 的界。它**不**用 `\chi`、不用求和规则、不用 `(P)`/`\chi_L\le1`，也不碰 `CF430` §3 的条件包——所以不受 `AUDIT-FOURINPUT-398` §9 的降级影响。

---

## §3 单键版不够；最小充分条件

### §3.1 单键 → 总影响：`\ell^3` 累积

**`[T]` 命题 3.1.** 若 `(SM-blk-1)` 以 `\eta_1` 成立，则 `(SM-blk-tot)` 以 `\bar\eta=C_\partial\ell^{3}\eta_1` 成立（`C_\partial` 为 4D 单位立方块边界的键数常数）。

**证明.** 4D 立方块 `B_\ell` 的边界键数 `\le C_\partial\ell^3`；任意 `\xi,\xi'` 可经至多 `N_\partial\le C_\partial\ell^3` 次"改一个键"的链条相连；TV 的三角不等式给 `\|\nu(\cdot|\xi)-\nu(\cdot|\xi')\|_{\rm TV}(S_\ell)\le N_\partial\sup_{\text{单键}}\|\cdot\|_{\rm TV}\le C_\partial\ell^3\eta_1(\ell)`。∎

**推论 3.2（`[T]`）.** 经单键版接 `(W_c)` 的充分条件是 `\sum_{\ell\ge1}\ell^{5}\eta_1(\ell)<\infty`（由 §2 代入 `\bar\eta=C_\partial\ell^3\eta_1`）。文献口径只要求 `\eta_1\to0`，**不**满足此式。**⇒ `C2CHI-406` §5.3 的单键版不足以作为 `(W_c)` 的假设；要接 `(W_c)` 必须写总影响版（`\ell^2` + `\bar\eta`），或把单键版加强到 `\sum\ell^5\eta_1<\infty`。**

### §3.2 自由场见证：单键小、总影响 `O(1)`

4D 无质量自由场（场变量）：块边界上**一个键**对内壳点（深度 `\ell`）的影响由 Poisson 核估计为 `\asymp\ell^{-3}`（`[C]`：标准 Green 函数/Poisson 核读数，未逐字核 TV 下界），故单键版 `\eta_1(\ell)\asymp\ell^{-3}\to0`；而整块边界 `\asymp\ell^3` 个键的总影响 `\asymp\ell^3\cdot\ell^{-3}=O(1)`，**不**趋于 `0` ⇒ `(SM-blk-tot)` **失败**。

$$\boxed{\ \textbf{[C]}\ \text{自由场（场变量）上 }(\mathrm{SM\text{-}blk\text{-}1})\text{ 成立、}(\mathrm{SM\text{-}blk\text{-}tot})\text{ 失败}\ \Longrightarrow\ \text{单键版}\not\Rightarrow\text{总影响版。}\ }$$

**限定（不许误读）**：这是**场变量**的读数；本副线的观测量 `q_P,W(C_6)` 是维 4 复合算符，指数不同。本节的结论只用于说明**"单键 `\eta\to0` 不能替代总影响"这一逻辑点**，**不**用于断言 `(W_c)` 在自由场上失败——后者恰好相反：`(W_c)` 在自由场上**成立**（`C2R-R15` §3，`|x|^{-8}` 可和）。两者不矛盾：`(W_c)` 真而 `(SM-blk-tot)` 假 ⇒ 混合条件严格强于 `(W_c)`。

### §3.3 最小充分条件（写死）

$$\boxed{\ (\mathrm{SM\text{-}blk\text{-}tot\text{-}\Sigma})\ \text{是"测度级、不依赖具体观测量"这一类里本文件能给的最小充分条件；}\ (\mathrm{SM\text{-}blk\text{-}1})\text{ 需加强到 }\sum\ell^5\eta_1<\infty.\ }$$

若允许**pair-specific** 条件，则 `(W_c)` 本身（或点态空间衰减 `|\operatorname{Cov}(x)|\le C(\beta)(1+|x|)^{-3-\varepsilon}`）更弱；但那已是靶本身，不是"筛选器"。

---

## §4 判决：`(W_c)` 的等级与筛选器输出

### §4.1 `(W_c)` 不是隙判据（承 `C2R-R15` §3）

无质量自由场的 `q_P,W(C_6)` 都是维 4 算符（`F^2` 型），等时连通关联 `\sim|x|^{-8}`，`\sum_{x\in Z^3}|x|^{-8}<\infty` ⇒ 自由场满足 `(W_c)`。**故 `(W_c)` 不能认证隙；`(SM-blk-tot-Σ)` 也因此只是"空间混合"的充分条件，不是隙的充分条件。** 本件不声称隙，free/M6 的"必须失败"不适用（与 `C2R-R15` §3 同）。

### §4.2 `β<1/9`：`(W_c)` 是 `[T]`（更正 `C2R-R15` §4 的一句）

**命题 4.1（`[T]`）.** `β<1/9` 时 `(W_c)` 成立，且 `c(\beta)\le C(\beta)\sum_{x\in Z^3}e^{-m(\beta)|x|}<\infty`（`L`-一致）。

**证明.** `AUDIT-CF407-NADJ` 给 Dobrushin 系数 `c(\beta)\le18\sqrt{H_{\max}/2}\le9\beta<1`（`β<1/9`）；Dobrushin 唯一性定理（`CF407` §5 步 2 已作 `[T]` 引用）给：对任意有界局部 `f,g`，
`|\operatorname{Cov}(f,g)|\le C_f C_g e^{-m(\beta)\operatorname{dist}(\operatorname{supp}f,\operatorname{supp}g)}`，`m(\beta)\ge c_0(1-9\beta)>0`，常数只依赖 `β` 与支撑大小、**不依赖 `L`**。取 `f=\delta q_P`（支撑 4 条键）、`g=W(C_6)`（支撑 6 条键），等时空间距离 = 4D 距离 ⇒ 求和即得。∎

**注 4.2（口径）.** `CF407` 的逐字定理只写 `\langle q_xq_y\rangle`；命题 4.1 用的是同一条 Dobrushin 定理对任意局部函数的标准推论（"同一系数控制所有局部函数"），不是 `CF407` 的逐字推论。常数 `C_fC_g` 不需要显式。**这一条更正 `C2R-R15` §4 的「没有等时空间衰减的 `[T]`」**：`CF407` 给的就是**等时**（Gibbs 测度，无时间）空间方向的指数聚类，窗口 `β<1/9` 覆盖副线的 `β<1/48`。

### §4.3 `β>1/9`：`(SM-blk-tot-Σ)` 是 `[U]`，且严格强于 `(W_c)`

- `(SM-blk)`（单键版）在 4D Wilson 的 `β>1/9` **无 `[T]` 版、无路线**（`C2CHI-406` §5.3；`β∈(1/9,3.045)` 是全 `[T]` 覆盖的空洞）。总影响版是它的加强 ⇒ 同为 `[U]`。
- 严格性强：自由场上 `(W_c)` 真而 `(SM-blk-tot)` 假（§3.2）⇒ 不能反推。
- ⇒ **筛选器在 `β>1/9` 输出为空**：它不给 `(W_c)` 的新证明，只把"若有人证出总影响可和的 block-to-shell，则 `(W_c)` 免费"这条接口钉死。

### §4.4 对 C2CLOSE 副线的净影响（结论不变，理由改）

| 项 | 原（`C2CLOSE-2`/`C2R-R15`） | 本文件 |
|---|---|---|
| 原始 `(W)` | 假（`C2R-R15` §1） | 同；§1.2 加 `β<1/48` 初等版 |
| `(W_c)` 在副线窗口 `β<1/48` | `[U]`（`C2R-R15` §4：无等时空间衰减 `[T]`） | **`[T]`**（命题 4.1，`β<1/9` 覆盖） |
| `(W_c)` 在 `β>1/9` | `[U]` | `[U]`（不变） |
| 副线截断能否闭合 | 不能（`C2CLOSE-1` §3.5：相对误差 `O(1)`） | 不能；**理由不再是 `(W_c)` 缺**，而是 `⟨q⟩=O(\beta)` 与丢掉项 `O(\beta)` 同阶 |

⇒ **副线的 `[NG]` 结论（零动量截断认证 C-2）不变**，但"判决点 = `(W_c)` `[U]`"在**自己的窗口内**应改为"`(W_c)` `[T]`，真正挡住的是 `O(1)` 相对截断误差"；窗口外 `(W_c)` 仍是 `[U]`，且由 §4.3 没有更弱的混合输入可代。

---

## §5 四模型读数（一致性，不是隙判据）

| 模型 | `(SM-blk-tot-Σ)` | `(W_c)` | 读数 |
|---|---|---|---|
| 无质量自由场（4D） | **失败**（总影响 `O(1)`，§3.2） | **成立**（`|x|^{-8}` 可和，`C2R-R15` §3） | 假设假、结论真：**不假阳性**；混合严格强于 `(W_c)` |
| 有质量自由场（4D） | 成立（`\bar\eta\asymp e^{-m\ell}`，`\sum\ell^2e^{-m\ell}<\infty`） | 成立 | 正控 |
| M6 | 失败（自由模无衰减） | 平凡成立/解耦（`C2R-R15` §3） | 一致 |
| 2D YM（`m=3g^2/8>0` `[T]`） | 成立（指数聚类 ⇒ 总影响指数小） | 成立 | 通过（非空实例） |
| 单 plaquette | `N/A`（无空间分离） | `N/A` | `N/A` |

**酸测口径**：本件不是隙工具，"free/M6 必须失败"不适用（与 `C2R-R15` §3 同）；上表检验的是**蕴含不空**（2D YM、有质量自由场给出假设成立的实例）与**不假阳性**（无质量自由场下假设假）。

---

## §6 状态、检索核验、依赖

### §6.1 状态表

| 件 | 判 |
|---|---|
| 定理 2.1 `(SM-blk-tot-Σ) ⇒ (W_c)` | **`[T]`**（§2） |
| 单键版不足；需 `\sum\ell^5\eta_1<\infty` | **`[T]`**（§3.1） |
| 自由场：单键 `\eta\to0`、总影响 `O(1)` | **`[C]`**（场变量、Poisson 核读数，§3.2；限定见该节） |
| `β<1/9` 时 `(W_c)` 成立 | **`[T]`**（命题 4.1；标准 Dobrushin 推论，注 4.2） |
| `(W_c)` 在 `β>1/9` | **`[U]`** |
| `(SM-blk-tot-Σ)` 在 4D Wilson 的 `β>1/9` | **`[U]`**（`C2CHI-406` §5.3） |
| C-2 全 `β` | **`[U]`**（不变） |

### §6.2 检索执行核验（`AGENTS.md` §1 四项）

| # | 工具 | 检索式/调用 | 状态 | 命中 |
|---|---|---|---|---|
| 1 | `grep` | `SM-blk\|block-to-shell\|总边界影响\|spatially wired` @ `docs/` | OK | **14**（关键：`C2CHI-406` §5.3、`C2R-R15` §4、`REFS-FOURINPUT` L65/L139、`ASSEMBLY-SIX-RING` L26） |
| 2 | `grep` | `CF413\|C2CLOSE\|CF407\|W\(C_6` @ `docs/INDEX-CANONICAL.md` | OK | **0**（撤回台账无本文件引用项） |
| 3 | `grep` | `\(W\)\|W\(C_6\|q_\{P\(x\)\}` @ `docs/C2CLOSE*.md` | OK | **22**（`C2CLOSE-2` L91/L92 原文、L139/L144/L146/L154；`C2CLOSE-1` L70/L79/L92） |
| 4 | `read` | `C2R-R15` 74 行全读；`C2CLOSE-2` §3/§5；`C2CLOSE-1` §3.1–§3.5；`C2CHI-406` §5.3；`CF407` §5；`AUDIT-CF407-NADJ` §3/§5；`AUDIT-FOURINPUT-398` §9 | OK | — |
| 5 | `glob` | `docs/GAP-PROB-*`（落盘前） | OK | **1**（`GAP-PROB-SPEC.md`；本件为第 2 件） |

`TOOL-FAIL`：0。

### §6.3 依赖声明与边界

- **不改他人文件**：`C2CLOSE-2` 的 `(W)` 原文、`C2R-R15` §4 的一句，均只登记；请 `链装师` 回填。本文件对自己的 `C2CHI-406` §5.3 只在正文末尾加一条指向本文件的补注（不改其判级）。
- **未用**：矩型/求和作隙的来源、FKG/Chebyshev、HS、区域/单点 Poincaré、`e^{24\beta}`、Polchinski、`W_2` 点态/a.e.；不用 `\chi`、不用 `\chi_L\le1`、不用 `CF430` §3 的条件包。
- **只作筛选器**：不给 C-2 输入；C-2 仍 `[U]`，六环不变。
