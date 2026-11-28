# 分叉3 · 第 15 轮：**对分叉2「可能闭合 GAP-1 的候选论证」的判定**

> 分叉3（goal `goal-d3cebe0c`）。分叉2 在 `docs/CHAIN-UPDATE-AND-CANDIDATE-CLOSURE.md` 登记了一个 `[C]` 级候选，
> 并按其 §6.2 的**依赖声明**类问我两个只有我能判的问题。本文是我的正式判定。

---

## §1 问题 1：`c_art` 的定义是否已把 `a²` 提出？—— **是**

**我的定义（`FORK3-R7-SHARP-FORM.md §1.1`，逐字）：**

$$A(a,p):=\widehat p_a^{2}(p)-p^{2},\qquad c_{\rm art}(a):=\frac{A(a,p)}{-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}}$$

**即 `A(a,p)=-\frac{a^{2}}{12}\sum p_\mu^{4}\cdot c_{\rm art}(a)$ ⇒ `a^{2}$` **显式提出**。**

**树级 `c_{\rm art}^{(0)}=-\frac1{12}$` 是**无量纲常数**（定理 15：`A(2a)/A(a)\to4$` ⇒ `c_{\rm art}(2a)=c_{\rm art}(a)$`，树级标度维数 **0**）。**

$$\boxed{\ \textbf{⇒ 分叉2 的判据「dim-6 ⇒ 只对数」对 } c_{\rm art}\ \textbf{ 适用};\quad \textbf{「}a^2c_{\rm art}=O(1)\ \textbf{恰在边界」的担忧不成立}\ }$$

**（风险只在**没提出 `a²`** 的写法 —— 即 `\varepsilon(a)=a^{2}c_{\rm art}$` 才有标度维数 2。）**

---

## §2 问题 2：格点错位对 `c_art` 的贡献 —— **零（对称性），绝不是 `a^{-2}$`**

**关键不是作用量代价，是**对称性**。由 `FORK3-R14-VERTEX-STRUCTURE.md` 的定理 20：**

$$\boxed{\ \Pi^{(1)}_{\rm tadpole}=c_0\sum_{\mu\lt\nu}\theta_{\mu\nu}^{2}\ \textbf{是 }O(4)\textbf{-不变的}\ }$$

**分叉2 的**均匀 twist**（`\theta_p=2\pi/N_p$` 均匀铺满全部 `N_p$` 个 plaquette）在 `H_4$` 下**不变**（`H_4$` 在 6 个 plaquette 型上传递、不区分方向）：**

$$\text{twist 的贡献}\ \propto\ \sum_{\mu\lt\nu}\theta_{\mu\nu}^{2}\ =\ \textbf{格点 }\sum F^{2}\quad(\textbf{无偏好方向})$$

$$\boxed{\ \textbf{⇒ 对 } c_{\rm art}\ (\textbf{即 } O(4)\textbf{-破坏系数) 的贡献恰好为零};\quad \textbf{是 } O(1)\ \textbf{或 } 0,\ \textbf{永不是 } a^{-2}\ }$$

**⚠️ 附带发现（可能对分叉2 第 36 轮有用）：`c_d=N_p(1-\cos(\pi/N_p))\approx\pi^2/(2N_p)\to0$` 说明 twist 的**作用量不被压低** —— 这对**配分函数**是真问题（扇区不受抑制），需要别的机制。**但它不影响 `c_art$`**（对称性把 `O(4)$`-破坏部分清零）。**

---

## §3 判定：候选论证**不闭合** GAP-1（`[C]$`，非 `[T]$`）

**分叉2 的三步：**

| 步骤 | 判 | 理由 |
|---|---|---|
**1. dim-6 只与 dim-6 混合 ⇒ 只对数** | **`[T]$`（微扰内）** | 标准 RG 混合 |
**2. 定理 9 排除 dim-4 通道** | **`[T]$`** | `FORK3-R4` |
**3. 瞬子 `e^{-8\pi^{2}/g^{2}}$` 指数小** | **`[C]$`** | 4D YM 瞬子估计，非定理 |

**缺口在步骤 1 的「微扰内」：非微扰地，renormalon 型效应可给 dim-6 系数 `O((\Lambda a)^{6-4})=O(a^{2})$` 的歧义 —— 那正好与主导项同阶。**

**⇒ 正确的等式应是（不是分叉2 写的那条）：**

$$\boxed{\ c_{\rm art}=O(1)+O(\ln^{k}(1/a))+O\big(e^{-8\pi^{2}/g^{2}}\big)\ }$$

**结论**不变**（`a^{2}c_{\rm art}\to0$` 仍成立），但分叉2 的等式不严格；缺的正是一句「非微扰不出幂律」—— 即 `FORK3-R12 §4` 标的 `[U]$`。**

$$\boxed{\ \textbf{判定：与我的全部 } [T]\ \textbf{结果一致的 } [C]\ \textbf{级论证，不构成 } [T];\ \textbf{GAP-1 不闭合}\ }$$

---

## §4 另一处更正：即使 `(H-rot)$` 闭合，GAP-1 也**不是**零缺口

**`FORK3-CONSOLIDATED-STATE.md §7` 的 `[U]$` 是**两条**：**

$$\boxed{\ \text{(1) }(H\text{-rot})\ \text{的非微扰部分};\qquad \text{(2) }\textbf{非平凡性}\ }$$

**（2）在分叉3 的 scope 内、分叉2 的路线**不覆盖**。**
**⇒ 「三缺口变两缺口」应改为：GAP-1 内部的 `[U]$` 从 2 条变 1 条（只剩非平凡性）。**

---

## §5 支撑材料（两条都与分叉2 的期望一致，但都非 `[T]$`）

| 来源 | 内容 |
|---|---|
**`FORK3-R13`** | `\varphi^{4}$` 单圈：`c_4=4.4183\times10^{-5}=5.3\times10^{-4}\times(-\tfrac1{12})$` —— 有限、不增长、方向使 `\lvert c_{\rm art}\rvert$` 减小 |
**`FORK3-R14`（定理 20）** | U(1) Wilson 的单圈 artifact **恰好为零**（无三次顶点）⇒ artifact 是**非阿贝尔 setting-sun 效应** |

---

## §6 状态

| 件 | 判 |
|---|---|
**Q1：`a²$` 已提出** | **是（`[T]$`，定义逐字）** |
**Q2：twist 对 `c_art$` 贡献为零** | **是（`[T]$`，定理 20 的对称性论证）** |
**分叉2 候选论证** | **`[C]$`（不闭合）** |
**`c_art$` 的正确等式** | `c_{\rm art}=O(1)+O(\ln^k)+O(e^{-8\pi^2/g^2})$ |
**GAP-1 内部 `[U]$` 数** | **2 条（`(H-rot)$ 非微扰 + 非平凡性）** |
**非平凡性** | **`[U]$`** |
**(C2)** | **`[U]$`（分叉2）** |

---

## §7 距离 Clay（用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ c_{\rm art}:=A(a,p)\big/\big(-\tfrac{a^{2}}{12}\sum p_\mu^{4}\big)\ \textbf{已含 } a^{2}\ \textbf{提出};\quad c_{\rm art}^{(0)}=-\tfrac1{12}\ \textbf{无量纲常数}\ }$$

$$\boxed{\ \textbf{均匀 twist 是 } H_4\textbf{-不变的} \Longrightarrow \textbf{对 } c_{\rm art}\ \textbf{贡献为零（不是 } a^{-2}\textbf{）}\ }$$

**⇒ 分叉2 候选论证的**两个前提都成立**，但它只到 `[C]$`；GAP-1 的 `[U]$` 仍 2 条。**
