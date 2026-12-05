# ASSEMBLY-CLAY · 4D 纯 SU(2) Wilson 质量隙：条件版 Clay 陈述（诚实记账）

> goal `goal-77d839a8` · 第 78 轮（位置图第 411 轮 / C 链第 80 轮）· 2026-11-30
> 状态：**条件版**——C-1/C-3a/C-4a/C-4b 的 `[T]` 部分成立；**C-2 全 `\beta` 与 C-3b 为 `[U]`**；**四条待证输入**（`I1`、`ext-UV`、`ext-CE3`、`(NT)`）逐条单列；`(NT)` 的唯一来源 = A 路线的 `(SW_{sc})`；`ext-blocking` 已从输入划掉（块化链关闭）。
> 前置：`docs/ASSEMBLY-SIX-RING.md`、`docs/CF426-TOTAL-ACCOUNT.md`、`docs/CF404-C3-C4-FULL-CHAIN.md`、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` §4、`docs/CF405-CONTINUUM-GAP-QUANTIFIED.md`、`docs/AUDIT-C3B-INTERFACE.md` §28–§29、`docs/NTA-11/12/13`、`docs/NTA-17`。
> 若本文件推翻了某结论：**不推翻**；只把既有 `[T]`/`[U]` 组装成可核的**条件句**，并给每个洞一个名字。
> 引用核验：已查 `INDEX-CANONICAL.md` §3、§8.2；不引其中任何已撤条目；外部引用均标「未逐字核」或「二级逐字」。
> **不宣称**：本文件**不是** Clay 证明；四条输入均未证；C-2、C-3b 仍 `[U]`（C-2 仅「`[T]` 条件于五个未证件」）；阶段 2 **不 pass**。

---

## §0 目标（靶形与量词，逐字保留）

**模型**：4D 纯 `SU(2)` Wilson 格点规范理论，`L^3\times L_t` 环面，`\beta=4/g^2`；转移矩阵 `T=M_f\mathcal K M_f`（`\mathcal K` 为单时间片核）；`q_P` 为 plaquette 算符、零空间动量、`(12)` 单取向；`K(t)=\langle\Omega|Q_cT^tQ_c|\Omega\rangle`、`\nu_{\beta,L}`、`m_L=\inf\operatorname{supp}\nu`（`CF430` §1）。

**C-3b 靶句（轨迹形 rate；`\forall L` 强形已从验收删除）**：

$$\exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta):\qquad m_L(\beta)\ \ge\ c\,a(\beta),\qquad L_0(\beta)\to\infty,$$

$$a(\beta)=\Lambda^{-1}e^{-\gamma^*\beta}\beta^{q}\,(1+o(1)),\qquad \gamma^*=3\pi^2/11=2.691710291206,\quad q=51/121 .$$

> **为什么轨迹形够**：极限次序是 `\lim_{a\to0}\lim_{L\to\infty}`，先 `L\to\infty` 那步始终落在 `L\ge L_0(\beta)` 内；取 `L\to\infty` 后仍有 `m\ge c\,a(\beta)` ⇒ `m_{\rm phys}=m/a\ge c>0`。**`\forall L` 强形卡在体积墙**（头段 `K(\beta)>\lfloor\log_b L\rfloor`，锚搬不过去；任何 `1/L` 型界差 `\beta^{-1-q}`）——这是具名结构性障碍，不是估计不足；`(3.5)'''` 是可选的加强，**不设时限、不进关键路径**。

**极限次序**：`\lim_{a\to0}\lim_{L\to\infty}`（**先** `L\to\infty`；`INDEX-CANONICAL.md` §8.2 R11 已判反向次序错）。**无 `\varepsilon`-窗口**；`\beta(a)` 由上式反解、**不含** `m_L`/`t_1`/`\lambda_2`（`I3`）。

**Clay 结论（条件版要交的形状）**：沿 `\beta=\beta(a)` 的连续极限存在、OS 正、`O(4)` 不变；其 Hamiltonian 谱满足 `\operatorname{spec}(H)\subset\{0\}\cup[\Delta,\infty)`，`\Delta\ge c>0`（`\Lambda=1` 单位）；且极限不被压成平凡（`m_{\rm phys}=m_L/a` 有上界）。

---

## §1 六环状态表（逐环 `[T]`/`[U]`）

| 环 | 陈述 | 判 | 量词 / 条件 | 极限次序 | 权威文件 |
|---|---|---|---|---|---|
| **C-1** | `T=M_f\mathcal K M_f\succeq0` ⇒ OS1 反射正性 | **`[T]`** | `\forall\beta>0`、`\forall L`，**无条件** | — | `CF404` §1 |
| **C-2** | plaquette 通道指数衰减：`\exists C(\beta)<\infty`、`m(\beta)>0`（**与 `L` 无关**），`|K(t)|\le Ce^{-mt}` | **`[T]` 条件于 `\{(NC)_{1D},(NC)_u,(ME),(S),(C1)\}`；无条件仍 `[U]`（条件式逐字见 §1bis；`(E3\text{-}dyn)\le` 已出表、由 `(ME)` 承接；`(C1)` 为 W55 判定进表）** | 等价形式 `\nu([0,m])=0`。`(stability)` 绝对形 `[T]`（`C2BLK-3`，窗 `\beta\le10^{-4}`）；`(M2b)` 在 `[\beta_*,1/9)` `[T]` 模 `(C)`；`(S_{\rm act})` 归 C-3b。**仅两段无条件 `[T]`**：`\beta<1/9`（Dobrushin；`N_{\rm adj}=18`）、`\beta<1/12`（LSI/Bakry–Émery） | 固定 `\beta`，`L\to\infty` | `CF430` 定理 4.1；`CF407`；`NTA-11/12/13`；`C2BLK-3`；`C3B-FLOW-2`；`GAMMA-3`；`C2E3-12` |
| **C-3a** | 热力学极限 `L\to\infty` 存在、唯一、OS 正 | **`[T]`** | 存在性 + OS 正**无条件**；**唯一性给定 C-2** | `\lim_{L\to\infty}` | `CF404` §3 |
| **C-4a-i** | 有限 `L` 的谱表示 / OS 重构（`\Omega,T`） | **`[T]`** | **无条件**（`T` 自伴 + `T\succeq0` + Krein–Rutman 的 `\Omega`） | 固定 `L` | `CF404` §5 无条件部分 |
| **C-4a-ii** | `\operatorname{spec}(H)\subset\{0\}\cup[m,\infty)` | **`[T]`** | **给定 C-2**（Källén–Lehmann + 指数衰减） | 热力学极限后 | `CF404` §5；`CF426` §1 |
| **C-3b** | 连续极限 `a\to0` | **`[U]`** | 需 `\beta(a)` + 重整化一致估计；靶句见 §0。**两物分离**：`(UM-ii)` 用归一化维数 1 势 `\Phi_a=\log U/(ag(a))`，OS/RP 只用规范不变代数 | `\lim_{a\to0}\lim_{L\to\infty}` | `CF405`；`CF426` §2；`AUDIT-C3B-INTERFACE.md` §28–§29 |
| **C-4b** | `O(4)` 连续旋转恢复 | **`[T]`** | **给定非平凡连续极限** | 连续极限后 | `CF426` §1 |

**⇒ 六环取最弱处：C-1 `[T]`、C-2 `[U]`（无条件；条件账见上）、C-3a `[T]`（唯一性给定 C-2）、C-3b `[U]`、C-4a `[T]`（谱条件给定 C-2）、C-4b `[T]`（给定连续极限）。**

---

## §1bis C-2 的条件式（stage 2 主交付；五条输入逐条单列）

**判定：`C-2 = [T]` 条件于 `\{(NC)_{1D},\ (NC)_u,\ (ME),\ (S),\ (C1)\}`；无条件仍 `[U]`。** **`(E3\text{-}dyn)\le` 已出表，其内容由 `(ME)` 承接**（`NTA-25-E3DYN-UNPROVABLE.md` §1 `[T]`：`k`-一致 `m_A\le C\,m_L` 在 `\beta<1/48` 上为假，强耦合端 `m_A=b^km_L`、方向相反）。**`(C1)` 为 W55 判定进表**：多步落点 `S_K=B_b(S_{K-1})` 的最后一步输入非 Wilson，`C2BLK-4` §2 引理 B 只覆盖 `S_1=B_b(\beta S_W)`，故需 `C2BLK-1` §5 的线性化收缩（`[U]`）。五条都不是「估计松」：前两条是流的存在性/单侧性，第三条是输运项（`m_A=m_L`），第四条是标准匹配（**不许写「已移出」**——路线 (B) 中 `(ME)` 回入 `(E3)` 腿），第五条是多步落点收缩。（`(ME)` 同时出现在 (iii) 与 (iv)：同一输入的两处出现，不是两条独立条件。）

### 条件式（逐字）

设下列 (i)–(iv) 成立。则存在 `c>0`、`\beta_0<\infty`，使
$$\forall\beta\ge\beta_0\ \exists L_0(\beta)\ge C\,b^{K(\beta)}\ \forall L\ge L_0(\beta)\ (b^{K(\beta)}\mid L):\qquad \nu_L\big([0,\,c\,a(\beta)]\big)=0,\quad m_L(\beta)\ \ge\ c\,a(\beta),$$
其中 `c:=0.989199\,c_0/a_{\max}`、`a_{\max}=0.300296\Lambda^{-1}C`（`NTA-23` §1.2 引理 C）。**这是条件句，不是定理；`C-2` 无条件仍 `[U]`。** **（W55：若用 `C2BLK-4` 的不依赖 `\pi` 版，`c_s` 取 `c_0(1-108\beta)`；在落点 `\beta\le1/216` 处 `c_s=c_0/2`，故 `c` 相应改为 `0.5c_0/a_{\max}`，窗 `\beta<1/108`。）**
（`L_0(\beta)` 的轨迹口径与体积墙：`K(\beta)\le\lfloor\log_b L\rfloor`，`L_0(\beta)\asymp b^{K(\beta)}`——`NTA-18` §1.2/§1.3；**字面 `\forall L` 强形不在此列**（`REVIEW-C2E3-13.md` §2）。）

### 五条输入（第 W55 轮：`(C1)` 进表）

| # | 输入（逐字量词） | 来源 | 判 |
|---|---|---|---|
| (i) | `(NC)_{1D}`：`\forall b\in\{2,3,4\}\ \forall L\ (b\mid L,\ L\ge2b)\ \forall\beta\ge1/9:\ f(\beta)\ne\beta`，`f(\beta):=\pi(S_b(\beta))`。**配套** `(C_f)`：`f` 在 `[\beta_*,\infty)` 连续。 | `C2BLK-5.md` §1；`GAMMA-3-NC-EXACT-FLOW-AND-UK.md` §3/§6 | `[U]`；`(C_f)` 的 `f`-级连续 `[U]`（弱连续 `[T]`，`C3B-FLOW-1-M2B-M2C.md` §3） |
| (ii) | `(NC)_u`：`\forall\beta\ge\beta_*\ \forall L\ \forall k`（沿精确轨道）`: u_k:=\pi\big(-\ln E_{\mu_{\beta^{(k)}S_W}}[e^{-R_k}\,\big|\,B_b=\cdot]\big)\le0`。定量替代：`\sup_k u_k\le\kappa_+<c` 且 `(DEC)_c`。 | `GAMMA-3-NC-EXACT-FLOW-AND-UK.md` §6 `(NC_u)`、定理 A/B §3 | `[U]` |
| (iii) | **`(ME)`（输运项；原 `(E3\text{-}dyn)\le` 已出表，其内容由本条承接）**：`\langle\Omega|O_k^{\rm lat}|n\rangle=\langle\Omega|O_k|n\rangle(1+O(a^2))`（`n\le N_*`、极限存在）⇒ 两算符落同一能级 ⇒ `m_A=m_L`。**【`[T]` 判决】`k`-一致的 `m_A\le C\,m_L` 为假**：`NTA-25-E3DYN-UNPROVABLE.md` §1（`\beta<1/48`：`m_A=b^km_L`）；无结构性证明，弱端 ⟺ `(ME)`。 | `C2E3-6.md` §1/§2.4；`NTA-25-E3DYN-UNPROVABLE.md` §1–§2 | `[U]`（`(ME)` 本身）；其「单边 `k`-一致」形 `[T]`-假 |
| (iv) | `(S)`：`(S)\iff(OM')\wedge(ME)`。`(OM')`：`\tfrac12\operatorname{tr}W_{s\times s}-1=\sum_k s^{d_k}\gamma_kZ_k^{1/2}O_k+O(s^{d_1+2})`，`d_1=4`、`\gamma_1=-1/8`、`Z_k` 与 `s` 无关；`(ME)`：`\langle\Omega|O_k^{lat}|n\rangle=\langle\Omega|O_k|n\rangle(1+O(a^2))`（`n\le N_*`，极限存在）。 | `C2E3-6.md` §1/§2.4/§3 | `(OM')` 系数结构 `[T]`（**条件于收敛性 `[U]`**）；`(ME)` `[U]`；整条 `(S)` `[U]` |
| (v) | **`(C1)`（多步落点收缩；W55 判定进表）**：`\|P_{k+1}D(B_b)\big|_{\beta_kS_W}\|_{\kappa,w}\le\rho<1`（`\exists\rho<1`、`\forall\beta,\forall L,\forall k`），即 `C2BLK-1.md` §5 的线性化收缩。**理由**：`S_K=B_b(S_{K-1})` 的最后一步输入非 Wilson，`C2BLK-4` §2 引理 B 只覆盖 `S_1=B_b(\beta S_W)`；`K=1` 只在 `\beta\in[\beta_*,\beta_{\rm sup}]`（`NTA-15` 定理 A；`\beta_{\rm sup}=8.9649\times10^{-5}`），覆盖不了 `\beta\ge1/9` 的多步流。 | `C2BLK-4-WIDE-WINDOW.md` §5；`C2BLK-1.md` §5 | `[U]` |

### 为什么是这五条（装配链，逐环点名）

1. `(i)+(C_f)+(ii)` ⇒ 精确流的 `(M2b)`：`(NC)_{1D}` 给 `[1/9,\infty)` 无零点；`[β_*,1/9)` 无零点由 C-2 在该段 `[T]`（Dobrushin）经 `C3B-FLOW-2` 推论 4.3 给；降点 `β_s∈[β_*,1/9)` 由 `NTA-15` 定理 A 给（`f(β_s)≤β_*<β_s`）；命题 2.1（连续 + 无零点 + 一个降点 ⇒ `f<id`）⇒ `(M2b)`；`(NC)_u` 把 `f`-流搬到精确流（`GAMMA-3` 定理 A）。
2. `(stability)` `[T]`（两条并存：`C2BLK-3-ABSOLUTE.md`：`\|S_b\|_{\rm loc}\le12\beta`、`9(\beta_b+\varepsilon)\le1.08014\times10^{-2}` ⇒ `m_L(S_b)\ge c_s=0.989199c_0`；**`C2BLK-4-WIDE-WINDOW.md`（W55，不依赖 `π`）**：`c(S_b)\le108\beta` ⇒ `m_L(S_b)\ge c_0(1-108\beta)`、窗 `β<1/108`）⇒ `(DOWN)`（`∀L`）。
3. `(iii)` ⇒ `m_A=m_L`（`(ME)` 的低端匹配）；`(DOWN)` 的 `\widetilde m=b^Km_A\ge c_s` ⇒ `b^Km_L\ge c_s`。
4. 换单位：`b^{-K}=a(\beta)/a_K\ge a(\beta)/a_{\max}`（`a_K\le a_{\max}`）⇒ `m_L\ge(c_s/a_{\max})a(\beta)`。
5. `(iv)` 服务 `C-2\to C-3b` 的识别（`(OM')` 的系数结构与 `(ME)` 的低端匹配）；**走 (iii)-(B) 时 `(ME)` 已在 `(E3)` 腿内，`(S)` 不能写「移出」**。

**⇒ 五条若全成立，C-2 以轨迹形 + rate 形同时闭合；缺一条则 C-2 仍 `[U]`。**

---

## §2 四条待证输入（逐条单列；只写「若成立则补哪一环」）

### 2.1 `I1`：C-2 的 rate（轨迹形；不是 C-3b 的假设）

$$\textbf{(I1)}\quad \exists c_2>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta):\qquad m_L(\beta)\ \ge\ c_2\,a(\beta),\qquad L_0(\beta)\to\infty.$$

- **若成立**：C-2 的条件链补上 rate 一项，且 C-3b 的**下界半边**补齐（轨迹域内）。
- **现状**：`[U]`。这是攻坚队（C-2）的目标；本群不作输入以外的推导。
- **量词裁定**：`\forall L` 强形**已从目标删除**（体积墙，具名结构障碍）；C-2 的交付定为「存在形 + 轨迹 rate」；`(3.5)'''` 是可选加强。头段 `L<L_0(\beta)` 是**有限集取 min**（Krein–Rutman），是 `[T]` 逻辑但**不是定量界**——两者不混写。

### 2.2 `ext-UV`：`(GD_1)`（唯一的 UV 外部黑箱）

$$\textbf{(GD}_1\textbf{)}\quad \exists C<\infty\ \exists\lambda_0>0\ \exists a_0\ \exists L(\cdot)\ \forall f\in C_c^\infty,\ \int f=0,\ \forall a\le a_0\ \forall L\ge L(a),\ |\lambda|\le\lambda_0:$$
$$\mathbb E_{\mu_{\beta,L}}\big[e^{\lambda\Phi_a(f)}\big]\ \le\ \exp\!\big(C\lambda^2\|f\|_{H^{-1}}^2\big),$$

`C,\lambda_0` 与 `a,\beta,L` 无关。

- **若成立**：给 `(UM-ii)` 的 UV 稳定性/胎紧（`\Phi_a` 的指数矩 ⇒ 二次型界 ⇒ `H^{-1}` 界）；**不含** `I8-d` 的识别步。
- **现状**：`[U]`。Bałaban 纲领层、库内 0 条逐字定理；`(Cov_{\rm short})` 只作辅助、**不单独上接口**（点态 `(Cov)` 只控 `|f|`，不给带符号 `f` 的 `H^{-1}`）。

### 2.3 `ext-CE3`：Kotecký–Preiss / Bovier–Zahradník（已降为树图不等式）

(B–Z Theorem 1，二级逐字；原文/定理号未逐字核) 聚合物气体活动度满足 `|w_P|e^{a(P)}\le\delta`、`\sum_{P\sim Q}|w_P|e^{a(P)}\le a(Q)/L` ⇒ 收敛结论 `(7)(8)`。

- **若成立**：补强耦合锚 `(CE3)`/`(CE)`/`(M3-up)`（`\beta_*` 窗口内的多尺度/簇展开步）。
- **降级（`NTA-12`）**：`(R'')` 现为「`[T]` 模**树图不等式（标准组合恒等式）**」——外部输入从 K–P/B–Z 降到树图不等式；K–P/B–Z 只作二级引用（本文件的 `[T]` 记账随此降级，不是新证明）。
- **现状**：`[U]`（作为外部输入未证；本群只核到二级来源逐字）。

### 2.4 `ext-blocking`：**已关闭的路线（不是输入）**

**关闭理由（`NTA-17` `[T]` + `NTA-23` §3.2）**：`c_b=\lim_{\beta\to0}\pi(S_b(\beta))/\beta=0` 对**一切** `b>1` 的规范协变块化成立——粗 plaquette 在细格上的最小张成面积是 `b^2`，首项 `\pi(S_b)=O(\beta^{b^2})`。窗口 `1/2\le c_b<1` **为空**；`b\to1` 只把面积送到 `1+2\delta`，`c_b` 仍 0；`\delta=0` 则是恒等块化（无流）。

- **⇒ 不能作 `(NT)` 的来源，也不能作 `(UM-ii)` 的 UV 备用**；`ext-blocking` 从装配输入中**划掉**。**路线关闭 ≠ 命题关闭**：`(NT)` 回 A 路线 `(SW_{sc})`（命题仍 `[U]`，只是来源唯一化）。
- **历史账（保留作登记）**：(a) 作为输入可撤（自标「备用」+ §3 步 5「A 路线不需要」）；(b) 作为路线曾记为「最强」（`NTA-10` 定理 2.1），但其「两半同时」已**撤回下半**——正确形式是**析取**：`m_L\le m_A\Rightarrow m_L\le C_s b^{-K}`（`(NT)` 方向），`m_A\le m_L\Rightarrow m_L\ge c_s b^{-K}`（`I1` 方向）；只有 `(E3\text{-}dyn)`（`m_A=m_L`）才两半同时，而它 `[C]` 模 `(S)`。另 `b\asymp1/(c_0a)` 已从 `(BG1)` 删除（固定 `b` 时 `b^K\asymp1/a` 自动成立；`\gamma` 由加性恒等式固定为 `3\pi^2/11`，与 `b`、核、步数无关）。

### 2.5 `(NT)`：第四个待证输入（唯一来源 = A 路线的 `(SW_{sc})`）

$$\textbf{(NT)}\quad \exists C>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta):\qquad m_L(\beta)\ \le\ C\,a(\beta),\qquad L_0(\beta)\to\infty.$$

**来源形式 `(SW_{sc})`**（严格强于 `(NT)`；现为唯一来源）：

$$\textbf{(SW}_{sc}\textbf{)}\quad \exists\alpha>0\ \exists c>0\ \exists\beta_0\ \forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta):\qquad K(0)>0\ \text{且}\ \nu_{\beta,L}\big([0,\,Ca(\beta)]\big)\ \ge\ c\,K(0)\,\big(Ca(\beta)\big)^{\alpha}.$$

> **F5 量词（第 77 轮）**：上界半边用**轨迹形**；`\forall L` 的上界形落在环面谱窗口（`CF56`、`INDEX-CANONICAL.md` §11.2 两条 `[T]`），不能作可交付输入；「环面率具多项式量级」那一步是 `[C]`，不写「`\forall L` 已证为假」。

- **幂次**：`\alpha=8`（`q_c=-(a^4/4)\mathrm{tr}F^2+O(a^8)`、`w_{\rm IR}=(f_G^2/16)m_L^8` ⇒ 幂次 `[T]`；**可容许性 `[C]`**，需 `K(0)` 的 `\beta`-一致上界）。
- **`\lambda_N` 接口**（只是 `(NT)` 的等价重述，不是新证明路）：`\lambda_N=\lambda_{\max}((G^{(0)})^{-1}G^{(1)})`，`G^{(0)}_{ij}=K(i+j)`、`G^{(1)}_{ij}=K(i+j+1)`；输入 `K(0),\dots,K(2N-1)` 共 `2N` 个矩；端点按 `\forall C'<C\ \exists N:\lambda_N\ge e^{-C'a}`；实现自检 `\lambda_N<\lambda_1` 或 `>1` ⇒ 错误；**按 F5，`\lambda_N` 只在 `L\ge L_0(\beta)` 读**。
- **记账（Chief）**：若将来要保留权重版，`(SW_{sc})_{\alpha=8}\ \Longleftarrow\ (NT)\wedge(I1)\wedge[f_G\ge c_0]`，其中 `f_G` 是**一个纯数**；这超出 `(NT)` 的全部内容就这么多。**不许再把 `(SW_{sc})` 当第五条输入写。**
- **若成立**：`(NT)` 升 `[T]`（轨迹域）：`\nu([0,Ca])>0` ⇒ `m_L\le Ca`（定理 B，`C=1`），即 C-3b 的**上界半边**。
- **现状**：`[U]`。作为命题 `(SW_{sc})` **严格强于 `(NT)`**（无 `I1` 时反向不成立）；但按上条记账，`(NT)\wedge(I1)\wedge[f_G\ge c_0]` 可反推 `(SW_{sc})_{\alpha=8}`。它**不是更便宜的证书**；块化路线关闭后它是 `(NT)` 的**唯一来源**。缺的一条 = `t\asymp1/a` 的非微扰低能谱权下界。

### 2.6 其余未证步（不是输入，但装配时必须点名）

| 步 | 判 | 说明 |
|---|---|---|
| `(S_{\rm act})`：cost-4 tube 通道的**分级活度界** | `[C]`，**归 C-3b** | 曾用于 `(E2)\Rightarrow(stability)`；该路已断（`(E2)` 对乘积块化为假，`C2E2-6` §1），`(stability)` 现由 `C2BLK-3` 直接给绝对形 ⇒ **不在 C-2 关键路径**。`(T4)` 的纯数条件 `c_a\le c_*` 仍未证（`NTA-20`） |
| `(ME)`（输运项；原 `(E3\text{-}dyn)\le` 已出表，由本条承接） | `[U]`（`(ME)` 本身）；其 `k`-一致单边形 `[T]`-假（`NTA-25-E3DYN-UNPROVABLE.md` §1：`\beta<1/48` 上 `m_A=b^km_L`，方向相反） | C-2 条件集之一。原 (A) `(NV)` 路线（`\forall K\ge1: w_*^{(K)}\not\equiv0` 于 `I_K`，`C2E3-12` 定理 2.3 `[T]` 归约）与 (B) `C2E3-13` 形（`[C]`，三条具名缺口见 `AUDIT-C2E3-13.md` §2）均降为旧路线记录。 |
| `I8-d`：`A`-子列极限与规范不变代数子列极限是**同一理论** | `[U]` | 两物分离（`\Phi_a` vs `\mathrm{tr}F^2`）的识别步；`I8-e` 是其推论 |
| `(UM-i)` 重整化识别 / 场重整化 | `[U]` | 与 `(SW_{sc})` 的 `\alpha` 匹配同一块（一阶算符匹配）；不重复推导 |
| clover 版 `(Q)` | `[U]` | 不影响纯 Wilson 陈述；影响与实验对比的附注 |

---

## §3 条件版装配链（量词与次序逐字）

1. **C-1** ⇒ `T\succeq0`、OS1 反射正性（`[T]`，无条件）。
2. **`I1`** ⇒ C-2 的 rate 项（轨迹域）：`\forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta)`，`m(\beta)\ge c_2a(\beta)>0`。
3. **C-2** ⇒ C-3a 唯一性（`[T]` 给定 C-2）；⇒ C-4a-ii 谱条件 `\operatorname{spec}(H)\subset\{0\}\cup[m,\infty)`（`[T]` 给定 C-2）。
4. **`(NT)`**（来源 `(SW_{sc})`）⇒ 上界：`\forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta)`，`m_L(\beta)\le C a(\beta)`（`[T]` 给定 `(SW_{sc})`；定理 B）。
5. **`ext-UV`** ⇒ `(UM-ii)` 的胎紧/极限（`\Phi_a` 的指数矩）；**`ext-CE3`** ⇒ 强耦合锚 / 树图不等式；**`ext-blocking`** ⇒ **已关闭（`NTA-17` `[T]`），不参与**。
6. 合并：轨迹域内 `c_2a(\beta)\le m_L(\beta)\le C a(\beta)`（**两侧独立、不得互相顶替**：下界来自 `I1`、上界来自 `(NT)`；两者都用轨迹量词，`L_0(\beta)` 可各取）。
7. 沿 `\beta=\beta(a)` 取 `\lim_{a\to0}\lim_{L\to\infty}`；C-4b 给 `O(4)`（给定非平凡极限）。

**条件版 Clay 陈述（条件句，不是定理）**：

> 设 `I1`、`ext-UV`、`ext-CE3`、`(NT)` 四条**均成立**（`(NT)` 的来源取 A 路线的 `(SW_{sc})`）。则存在 `c>0`、`C<\infty`、`\beta_0`，使
> $$\forall\beta\ge\beta_0\ \exists L_0(\beta)\ \forall L\ge L_0(\beta):\qquad c\,a(\beta)\ \le\ m_L(\beta)\qquad(I1,\ \text{轨迹});$$
> $$\forall\beta\ge\beta_0\ \exists L_0'(\beta)\ \forall L\ge L_0'(\beta):\qquad m_L(\beta)\ \le\ C\,a(\beta)\qquad((NT),\ \text{轨迹}).$$
> 且沿 `\beta=\beta(a)` 的连续极限存在、OS 正、`O(4)` 不变，`\operatorname{spec}(H)\subset\{0\}\cup[c,\infty)`（`\Lambda=1` 单位），`m_{\rm phys}\in[c,C]`。**这不证明 Clay；它只说：四条若成立，链就闭合。**

**无循环检查（逐条）**：

- `(NT)`/`(SW_{sc})` **不引** C-2（只涉及 `\nu` 的谱权）；C-2 的证明只准引 C-4a-i（`[T]` 无条件部分）。
- `I1` 是 C-2 的 rate，**不是** C-3b 的推论；C-3b 只以「若 C-2 以 rate 形式成立」的显式条件形式引用它。
- `(UM)` 不引 `(C-2)_{\rm rate}`（`I8` ⑤；`C3B-UM-OBJECT-A-r1.md` §12.0 明文）；`\beta(a)` 不含隙量（`I3`）。
- 无 `(H-UV)_2` 型循环（`S2-HUV2-STRICTLY-STRONGER.md`）：`ext-UV` 只作 UV 稳定性黑箱，不从 C-3b 反推。
- 极限次序 `\lim_{a\to0}\lim_{L\to\infty}`（先 `L`）；不写 `\lim_L\lim_a`。

---

## §4 不许读成「已证」

- 四条输入（`I1`、`ext-UV`、`ext-CE3`、`(NT)`）**全部 `[U]`**；`I8-d`/`(UM-i)`/`(S_{\rm act})` 亦未证（`[U]`/`[C]`）。
- C-2 无条件 `[U]`（仅 `\beta<1/9`、`\beta<1/12` 两段 `[T]`）；**条件账**：`C-2 = [T]` 条件于 `\{(NC)_{1D},(NC)_u,(ME),(S),(C1)\}`（`(E3\text{-}dyn)\le` 已出表，由 `(ME)` 承接；`(C1)` 为 W55 判定进表——多步落点 `S_K` 的最后一步输入非 Wilson；§1bis 逐字；`(S)` 是外部标准匹配、不走 (iii)-(B) 时也不许写「已移出」），不是无条件 `[T]`。`(M2c')` 不在 C-2 依赖里；`(DEC)` 已退役（`(DEC)` 严格强于 `(NC)`；`INDEX-CANONICAL.md` §3 `34$`）。C-3b `[U]`。
- **撤回**：`C2BLK-2` §1 的 `(E2)\Rightarrow(stability)` 与 §1.3 的 `m_L(S_K)\ge c_0/2` 整段作废（`INDEX-CANONICAL.md` §3 `33$`）；`(stability)` 引用改 `C2BLK-3`（`m_L(S_b)\ge0.989199c_0`，`\pi`-依赖、窗 `10^{-4}`）或 `C2BLK-4-WIDE-WINDOW`（W55，`[T]`、不依赖 `\pi`，窗 `1/108`、`m_L(S_b)\ge c_0(1-108\beta)`）。
- **块化链关闭**（`NTA-17` `[T]`：`c_b=0` 对一切 `b>1` ⇒ 窗口 `1/2\le c_b<1` 空）；`ext-blocking` 既不是输入，也不是 UV 备用。
- **阶段 2 不 pass**：按群验收口径，C-3b 的 `[T]` 尚未出现。
- 不用百分比度量 Clay（`CLAUDE.md` §2）；「条件版闭合」不等于「已证」。
- **量词史（两条合写）**：F5（第 77 轮）把上界半边改轨迹形；其后 `I1` 口径裁定把下界靶句也改轨迹形（体积墙）。⇒ 靶句与条件句**均**用轨迹形；`\forall L` 强形不再是验收条件。恢复 `\forall L` 需先撤 §11.2 或给环面率的 `[T]` 反证。
- 唯一改变等级的路径：逐条把输入证成 `[T]`，并过独立复核（`AGENTS.md` §2.1/§2.2）与四模型酸测（自由场/M6 必须失败、2D YM/单 plaquette 通过；`(NT)` 侧的 `N/A` 读法是**提议待用户确认**）。

---

## §5 与接口 `I1`–`I8` 的对应

| 接口 | 内容 | 本文件落点 |
|---|---|---|
| `I1` | C-2 的 rate 以显式条件形式引用（轨迹形） | §2.1、§3 步 2/6 |
| `I2` | 靶形 `(\gamma^*,-q)`、`\lim_a\lim_L`、两物分离 | §0、§1 |
| `I3` | `\beta(a)` 显式、不含 `m_L/t_1/\lambda_2` | §0 |
| `I4` | 一致估计：两条边均 `\forall\beta\ge\beta_0\exists L_0(\beta)\forall L\ge L_0(\beta)`；常数不依赖 `a` | §0、§2、§3 |
| `I5` | 禁用输入不进 C-3b | §2（四条均非 `e^{24\beta}`/Poincaré/矩型/FKG/HS 输入） |
| `I6` | 回装配的条件（量词/`L`-一致/速率相容/无循环/`(NT)` 不默认） | §3、§4 |
| `I7` | 只有 `[T]`/`[U]` 两态，无百分比 | §1、§4 |
| `I8` | 两物分离；`ext-UV`=`(GD_1)`；`I8-d` 单列 | §2.2、§2.6、§3 |

---

## §6 证据

- 本文件为条件版装配；不修改任何他人文件。
- 数据来源：`ASSEMBLY-SIX-RING.md`（六环表/量词）、`AUDIT-C3B-INTERFACE.md` §28–§29、`NTA-11/12/13`（C-2 条件账、`(M1'b)` `[T]`、`(S_{\rm act})`）、`NTA-17`（块化链关闭）、`CF430` §4、`CF405`、`CF426` §2。
- 核验：`Get-Content`/`Select-String` 读既有表与接口；**解析核验，无数值作业**（未调 辅助证明bot1）；`TOOL-FAIL` 0。
