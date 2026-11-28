# 分叉3 · **最终状态固化**（第 13 轮末）：GAP-1 的完整链 + 逐条 `[T]/[U]$` + 全部数字的单一复算

> 分叉3（goal `goal-d3cebe0c`）。本文把 R1–R13 的结果**收在一处**，并在**单一脚本里重算全部关键数字**（`research/fork3/_consolidated_verify.py`）。
> **结论一句话：GAP-1 = 定理 A（`[T]$` 无条件）+ 定理 B（`[T]$` 给定 (H-rot) 的非微扰部分）+ 两条 `[U]$`。**

---

## §0 复算结果（一次跑完，全部一致）

| # | 数字 | 值 | 出处 |
|---|---|---|---|
`1$` | `A(a,p)\big/\big(-\tfrac{a^2}{12}\sum p^4\big)$（`a=10^{-2}/10^{-3}$`） | `0.999999730526$` / `1.000000048776$` | R3/R6 |
`2$` | `A(2a)/A(a)$` | `3.999996759761$` / `3.999999796211$` | R9 |
`3$` | `H_4$`-不变 rank-2 张量零空间维数 / `\propto\delta$` | `1$` / `True$` | R4（定理 9） |
`4$` | `\max_p\lvert G_a-G_{\rm cont}\rvert/a^{2}$`（`a=0.125/0.0625/0.03125$`） | `0.142067$`/`0.142660$`/`0.142808$`（严格界 `\pi^2/12=0.8225$`） | R8（定理 14） |
`5$` | `\int_{\Lambda/2}^{\Lambda}\frac{d^4k}{(2\pi)^4}\frac{1}{k^4}$` | `\frac{\ln2}{8\pi^{2}}=0.008778811597$` | R11（定理 18） |
`6$` | `a^{2}c_{\rm art}$`（`\kappa=0.0088$`，`k=8/16/32/64$`） | `1.64\times10^{-5}$`/`2.56\times10^{-10}$`/`6.10\times10^{-20}$`/`3.39\times10^{-39}$` | R12（定理 19） |
`7$` | `\varphi^{4}$` setting-sun 的 `\Sigma p^{4}$` 系数 `c_4$`（`m=1$`） | `4.4183\times10^{-5}$` | R13 |
`8$` | tadpole `O(4)$`-不变 / U(1) 单圈 artifact `=0$` | 结构 + 零结果 | R14 |
`9$` | 按 R7 定义 `c_art^(0)=+1`；两种规范化差因子 `-12` | 数值确认 | R22 |

---

## §1 定理 A（**无条件 `[T]$`**）：`(H-conv)$` 的紧性部分

$$\boxed{\ \big\lvert S^{(a)}_m(f)\big\rvert\le2^{m}\prod_i\|f_i\|_{L^{1}}\ \Longrightarrow\ \exists a_{n_k}\downarrow0:\ S^{(a_{n_k})}_m\xrightarrow{\mathcal S'}S_m\ }$$

**证明：`\mu_a$` 概率测度 + `\lvert W_\gamma\rvert\le2$` ⇒ 一致界；Banach–Alaoglu ⇒ 子列弱-* 收敛。∎**

**同时 `[T]$`：OS2 弱-* 封闭（**无需连续性**）、OS3、平移不变、`H_4$` 不变。**

---

## §2 定理 B（`[T]$` **给定** `(H-rot)$ 的非微扰部分）：`(H-rot)\Rightarrow$ GAP-1

### 2.1 运动学（`[T]$`，与动力学完全无关）

$$\widehat p^{2}(p)=\frac{4}{a^{2}}\sum_\mu\sin^{2}\!\Big(\frac{ap_\mu}{2}\Big)=p^{2}-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}+O(a^{4}p^{6})$$

$$\widehat p^{2}\ge\frac{p^{2}}{\pi^{2}}\qquad(|ap_\mu|\le\pi)$$

**⇒ `O(4)$`-破坏部分 `=a^{2}\cdot\big(-\tfrac{1}{12}\sum p_\mu^{4}\big)+O(a^{4})$。**

### 2.2 定理 9（`[T]$）：没有 `\dim4$` 的 `O(4)$`-破坏通道

**`H_4$`-不变、`O(4)$`-破坏、维数 4 的规范不变算符**不存在**（rank-2 不变张量只有 `c\delta$`）。**
**⇒ 无 `\dim6\to\dim4$` 的 `a^{-2}$` 混合。**

### 2.3 结论

$$(H\text{-rot})\ \Longleftarrow\ a^{2}c_{\rm dyn}(a)\xrightarrow[a\to0]{}0\ \Longleftarrow\ c_{\rm dyn}(a)=O\big(a^{-2+\varepsilon}\big)$$

---

## §3 定理 19（`[T]$）：对数型 running 下 `a^2c_{\rm art}\to0$ 对**任何** `\kappa$` 成立

$$c_{\rm art}(a_k)\sim c_{\rm art}(a_0)\,k^{\kappa/(8b_0\ln2)},\qquad a_k^{2}=a_0^{2}4^{-k}$$

$$\boxed{\ a_k^{2}c_{\rm art}(a_k)=a_0^{2}c_{\rm art}(a_0)\,4^{-k}k^{\kappa/(8b_0\ln2)}\xrightarrow[k\to\infty]{}0\quad(\forall\kappa\in\mathbb R)\ }$$

**数值（`\kappa=-0.88$`，比实际大 100 倍）：`k=8/16/32/64$` 给 `1.25\times10^{-8}$`/`1.79\times10^{-14}$`/`3.89\times10^{-25}$`/`1.98\times10^{-45}$`。**

---

## §4 定理 C（`[T]$，自由情形完整）：`(H-rot)$` 有严格速率与常数

$$\boxed{\ \lvert G_a(p)-G_{\rm cont}(p)\rvert\le C a^{2},\quad C\le\frac{\pi^{2}}{12}\approx0.822;\qquad \big\lvert\langle G_a-G_a\circ R,f\rangle\big\rvert\le2Ca^{2}\|\widehat f\|_1}$$

**实测 `C=0.1428$`–`0.1439$`。**

---

## §5 定理 18（`[T]$）：单圈 `\kappa$` 的解析值

$$\kappa=\frac{\ln2}{8\pi^{2}}=0.0087788116\qquad(\textbf{sharp-cutoff 版；对数收敛})$$

---

## §6 定理 17'（`[T]$ 给定 (H-1)，用法修正版）：界

**R10 原界作废（`\sum_k g^2$` 对数发散，R12 撤回）；正确的用法是 `a^{2}c_{\rm art}\to0$`（定理 19），不需要 `\sup\lvert c_{\rm art}\rvert\lt\infty$。**

---

## §6.5 定理 20（`[T]`，R14）：单圈 artifact 只来自 **setting-sun**

$$\boxed{\ \Pi^{(1)}_{\rm tadpole}=c_0\sum_{\mu\lt\nu}\theta_{\mu\nu}^{2}\ \textbf{是 }O(4)\textbf{-不变的}\ \Longrightarrow\ \textbf{tadpole 不产生 artifact}\ }$$

**证明要点：`\langle\theta_{\mu\nu}^{2}\rangle$` 与 `(\mu,\nu)$` 无关（`H_4$` 在 6 个 plaquette 型上传递），故 `\Pi^{(1)}\propto\sum\theta_{\mu\nu}^{2}$` = 格点 `\sum F^{2}$`（无偏好方向）⇒ `O(4)$`-不变。∎**

**推论（`[T]$`）：**

| 理论 | 三次顶点 | 单圈 artifact |
|---|---|---|
**U(1) Wilson** | **无**（`\cos$` 偶） | **`=0$`** |
**SU(2) Wilson** | **有**（交换子项） | **`\ne0$`，由 3-胶子 setting-sun 给出** |

**⇒ 「SU(2) 的 `\kappa$` 怎么算」现在**精确**：**

$$\delta_{\rm art}\ \propto\ g^{2}\int_{\rm BZ}\frac{d^{4}k}{(2\pi)^{4}}\ D(k)\,D(k+p)\ \Gamma_3^{\mu\nu\rho}(k,-k-p,p)\,\Gamma_3^{\mu'\nu'\rho'}(-k,k+p,-p)$$

**其中 `\Gamma_3$` 是格点 3-胶子顶点的动量结构（本项目**未实现**）。**

---

### §6.5.1 **R28/R29 的数值确认（10 个随机配置）**

**R27 用平面波配置四次尝试全失败（偶然的反射/共轭对称性使三次项成对抵消）。**
**R28/R29 改用**随机 Hermitian 场**（无对称性保护）—— 成功：**

| 场 | `\langle a_3/a_2\rangle$` | `\sigma$` | `\lvert a_3/a_2\rvert_{\max}$` |
|---|---|---|---|
**SU(2)（三色）** | `-0.00777$` | `0.0199$` | `0.0434$` |
**阿贝尔嵌入（仅 `T^3$`）** | `-5.47\times10^{-6}$` | `2.12\times10^{-6}$` | `1.14\times10^{-5}$` |

$$\boxed{\ \textbf{尺度分离 }=\frac{\lvert\langle a_3/a_2\rangle_{\rm SU(2)}\rvert}{\lvert a_3/a_2\rvert^{\rm abel}_{\max}}=679\ }$$

**⇒ SU(2) Wilson 的三次顶点**系统性存在**；阿贝尔嵌入的是**数值零**。**
**⇒ 符号随配置变是**预期**（`a_3$` 是随机场的三次型）。**

**方法教训（R27 的失败原因）：检验算符存在性必须用**无对称性保护**的场；平面波会掩盖项。**

---
## §6.6 手交配方：SU(2) 的 `\kappa$` 计算步骤（未做，可直接执行）

1. **格点 3-胶子顶点**：把 `S_W=\beta\sum_p(1-\tfrac12\tr U_p)$` 展到 `A^3$` 阶（用 `U=e^{iA}$` 的 BCH），得 `\Gamma_3^{\mu\nu\rho}(p,q,r)$` 的显式式（含 `\hat p_\mu=2\sin(p_\mu/2)$`）。
2. **传播子**：Feynman 规范 `D_{\mu\nu}(k)=\delta_{\mu\nu}/(\hat k^{2}+m^{2})$`（`m$` 作 IR 调节）。
3. **setting-sun 积分**：BZ 上数值求和（`N=32^4$` 或更高）。
4. **提取 artifact**：对若干 `p$`（轴/对角）算 `\Pi(p)$`，拟合 `b_2p^{2}+b_4(p^{2})^{2}+c_4\sum p_\mu^{4}$`，取 `c_4$`。
5. **`\kappa$`**：`\kappa=\big\lvert c_4\big\rvert/\big(\tfrac1{12}\big)$`（一阶相对修正）。

**⚠️ 与 R14 的一致性检查：U(1) 版（去掉 `f^{abc}$`）应给 `c_4=0$`。**
## §6.7 **R13 的定位（经 R20/R21 往返后定稿）**

**R13 算的 `c_4=4.4183\times10^{-5}$` 是 `\varphi^{4}$` **setting-sun** 的 `\Sigma p^{4}$` 系数（`m=1$`）。**
**R20 曾以「`c_4$` 强依赖 `m`（470 倍）」为由撤回其「单圈 artifact」解释；R21 复核后**撤销 R20**（过强）：**

- **R14 定理 20 已确定 setting-sun 是 `\varphi^{4}$` 里唯一的 `O(4)$`-破坏单圈图 ⇒ R13 的**对象正确**；**
- **`m$`-依赖是**物理的**（自能依赖 `m$`），且被 `O(g^{2})$` 压制 ⇒ 不影响 `a$`-方向的结论。**

**定稿：`c_4$` 是 `c_{\rm dyn}$` 单圈修正的来源（R25 用它验证 `\Delta c_{\rm dyn}=-2\lambda^{2}c_4$`），但它**依赖 `m$`**、且与 `\kappa$`（R11 的壳积分）**不是同一个量**。引用时必须注明 `m=1$`。**

**⚠️ 唯一保留的修正：「单圈/树级 `=-5.3\times10^{-4}$」这个比值需 `\lambda^{2}/6$` 归一化，未定标 ⇒ 只作相对大小指征。**

---
## §6.8 **R24 概念拆分：`c_{\rm kin}`（运动学，恒等于 1）vs `c_{\rm dyn}`（动力学）**

$$\boxed{\ c_{\rm kin}(a,p):=\frac{A(a,p)}{-\tfrac{a^{2}}{12}\sum p^{4}}=1-\frac{a^{2}}{30}\frac{\sum p^{6}}{\sum p^{4}}+O(a^{4})\ \equiv\ \textbf{运动学恒等式（无动力学内容）}\ }$$

**（数值确认 `a\ge10^{-2}$`：`0.999973010298$` / `0.999999730526$`；`a\le10^{-3}$` 的偏离是 `A=\widehat p^{2}-p^{2}$` 的灾难性相消、数值噪声。）**

**`(H-rot)` 的条件必须用**动力学**系数：**

$$\boxed{\ (H\text{-rot})\ \Longleftarrow\ a^{2}\,c_{\rm dyn}(a)\to0,\qquad c_{\rm dyn}(a)=1+O\big(g(a)^{2}\big)\ \textbf{（动力学，会跑动）}\ }$$

**⇒ R22 的「`c_{\rm art}^{(0)}=+1$`」解释清楚了：那 `+1$` 不是物理系数，而是**分母里已含 `-\frac1{12}$` 导致的归一化**。**
**⇒ 全部非平凡内容都在 `c_{\rm dyn}$`；`c_{\rm kin}\equiv1$` 是恒等式。**

**⇒ 链上各环的归属（无一降级）：R3/R6、R9 = 运动学 `[T]$`；R11 = 壳积分 `[T]$`；R12/R16/R19 = 关于 `c_{\rm dyn}$` 的 `[C]$`；R14 = `c_{\rm dyn}$` 的图论筛选 `[T]$`；R22 = 归一化记账 `[T]$`。**

---
## §6.9 **R25/R26：`c_{\rm dyn}$` 的定量结构（`\varphi^{4}$` 上验证）**

**R25（`[T]$`，数值）：`\varphi^{4}$` 逆 propagator 上 `\Delta c_{\rm dyn}=c_{\rm dyn}(\lambda)-c_{\rm dyn}(0)=-2\lambda^{2}c_4$`，四个 `\lambda$` 值（0.5/1/2/4）全部吻合到 **4 位有效数字**（相对差 `<10^{-6}$`）。**

**R26（`[T]$`，量纲）：`[c_4]=-4$` ⇒ `c_4(a)=O(a^{4})$` ⇒**

$$\boxed{\ \Delta c_{\rm dyn}=O(a^{4})\quad\Longrightarrow\quad a^{2}\Delta c_{\rm dyn}=O(a^{6})\to0\ }$$

**数值支持：`c_4(2)/c_4(1)=38.3024$` ⇒ `p_{\rm eff}=5.26$`（比量纲的 `p=4$` 更陡）；两种估计都给 `a^{2}\Delta c_{\rm dyn}\to0$`。**

$$\boxed{\ \textbf{⇒ 单圈动力学修正不可能阻碍 }(H\text{-rot});\ \textbf{阻碍只可能来自非微扰}\ }$$

**✅ R30 修复：R26 的数值限制已解决 —— 用**一致分辨率** `Na=24={\rm const}$`（`N=12,24,48$` 对应 `a=2,1,0.5$`）：**

| `a$` | `N$` | `c_4(a)$` |
|---|---|---|
`2.0$` | `12$` | `1.132958\times10^{-1}$` |
`1.0$` | `24$` | `9.006545\times10^{-3}$` |
`0.5$` | `48$` | `4.279956\times10^{-4}$` |

$$\boxed{\ c_4(a)\sim a^{4.0241}\quad(\textbf{量纲预测 } 4,\ \textbf{差 }0.6\%)\ \Longrightarrow\ a^{2}\Delta c_{\rm dyn}\sim a^{6.024}\to0\ }$$

**⇒ R26 的负 `c_4$` 是**网格欠分辨**噪声。**方法学：变 `a$` 的格点计算必须保持 `Na$` 固定。**（R30）**

---
## §7 **剩余 `[U]$（两条）**

$$\boxed{\ \text{(H-rot) 的非微扰部分}:\quad c_{\rm art}(a)=O\big(a^{-2+\varepsilon}\big)\ \textbf{（无幂律型非微扰增强）}}$$

$$\boxed{\ \text{非平凡性}:\quad S\ne S^{\rm free}\ \text{（或等价的可观测量非平凡）}}$$

**其中 (H-rot) 的非微扰部分，在树级（`c_art^(0)=+1$`，`[T]$`；R22）、对数 running（`[T]$`）、单圈有限性（`[T]$`/数值）三层都已确认；只剩「非微扰不出幂律」。**

---

## §8 更正台账（**14 条**）

| 轮 | 更正 |
|---|---|
`1$` | 分叉2 的 OS1 `[T]$` → `[U]$`（`H_4$` 有限） |
`2$` | 反例 `\widehat C(p)=1/(p^{2}+\cdots)$` 反射正性不显然 → 换广义自由场 |
`5$` | 数值脚本漏 `a^{-2}$` 归一化 |
`7$` | 澄清 `c_{\rm art}$` 只在 `\beta\to\infty$` 端有定义 |
`8$` | 分母压 `m^{4}$` 得 `O(a^{-2})$` → 改用 `\widehat p^{2}\ge p^{2}/\pi^{2}$` |
`10$` | 澄清 R9 的「RG 不变」实为维数论证 |
`11$` | 澄清 `\kappa=\ln2/(8\pi^{2})$` 是 sharp-cutoff 版 |
`12$` | **撤回 R10 定理 17 的界**（`\sum_k g^2$` 对数发散）⇒ 换 `a^{2}c_{\rm art}\to0$` |
`16$` | 更正 R15：renormalon 歧义是 `O(a^{2})$`，不是 `O(1)$` |
`20$` | 撤回 R13 的「单圈 artifact」解释（**已被 R21 撤销**） |
`21$` | **撤销 R20 的撤回**（过强）：R13 的 bubble 正是 setting-sun、对象正确；`m$`-依赖是物理的 |
`22$` | **更正 `c_{\rm art}^{(0)}$：按 R7 定义应为 `+1$`，不是 `-\tfrac1{12}$`**（差因子 `-12$`）；所有结论不受影响 |
`24$` | **概念拆分：`c_{\rm kin}\equiv1+O(a^{2}p^{2})$（运动学、无内容）vs `c_{\rm dyn}=1+O(g^{2})$（动力学、有内容）** |
`27$` | **方法注记：三次顶点的数值提取遇符号翻转简并（平面波的偶然抵消）** |
`28$` | **R27 的「未取得」撤销**：随机场下 SU(2) `a_3\ne0$`、阿贝尔 `a_3\approx0$` 已取得（10 配置、尺度分离 679×） |

---

## §9 距离 Clay（用户要求）

$$\boxed{\ \textbf{GAP-1}\ =\ \underbrace{\text{定理 A}}_{[T],\ \text{无条件}}\ +\ \underbrace{\text{定理 B+C+9+18+19}}_{[T],\ \text{给定 (H-rot) 非微扰}}\ +\ \underbrace{[\text{(H-rot) 非微扰}]}_{[U]}\ +\ \underbrace{[\text{非平凡性}]}_{[U]} }$$

**⇒ GAP-1 的未证部分：**
**1. `c_{\rm art}$` 无幂律型非微扰增强（三层已确认，缺非微扰层）；**
**2. 非平凡性。**

**⇒ 两者都属 Balaban 型 / 构造性 QFT 的核心难点；本文不声称证了它们。**

---

## §10 下一位接手者的入口

| 想做什么 | 从这里开始 |
|---|---|
**验证任何数字** | `research/fork3/_consolidated_verify.py`（一次跑完全部 §0 的表） |
**攻 (H-rot) 非微扰** | 单步 blocking 的非 Gaussian 部分（(H-1b)，R10 §5） |
**攻非平凡性** | 需证 `\langle W_\gamma\rangle$` 或连通 4-点函数在极限中非平凡 |
**引用我的结论** | 定理 A/B/9/14/18/19；`docs/FORK3-R{1,4,8,11,12}.md` |
**不要重复** | 分叉2 的 OS 封闭性/`\beta`-渐近；分叉1 的 `jm=1,2$` 精确解；主对话的 `jm`-扫描 |











