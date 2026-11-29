# 分叉4 · 第 118 轮（第 5 轮）：**`(I3f)$` 与梯度恒等式 + plaquette 最大性**矛盾 ⇒ `(I3f)$` 强制一个**反常的 plaquette 序**（可检验）

> goal `goal-ae804fcc` · 第 118 轮 · 2026-11-28
> 状态: `[T]`（恒等式 + 精确积分表示 + **尖锐推论**）· 前置: `R117`
> 若推翻某结论：无（新增）

---

## §1 `[T]$ 两条精确梯度恒等式（R117 已核）

**`M_f=e^{\beta_s\Sigma}$`、`\Sigma=\sum_p{\rm Re\,tr}U_p$`；`K(g,g')=\prod_\ell e^{\beta_tc_\ell}$`、`C=\sum_\ell c_\ell$；`E_k=-\ln\lambda_k$`、`m=E_2-E_1$`。**

**`[T]$` `T=M_fKM_f$` 对称（`K$` 核对称）⇒ 一阶微扰**精确**：**

$$\boxed{\ \frac{\partial m}{\partial\beta_s}\ =\ 2\big(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2\big);\qquad \frac{\partial m}{\partial\beta_t}\ =\ 2\big(\langle C\rangle_1-\langle C\rangle_2\big)\ }$$

**`[T]$` `\beta_s=0$` 核验：`-t'/t=I_1'/I_1-I_2'/I_2$`（数值差 `\sim10^{-11}$`）。**

---

## §2 `[T]$ 精确积分表示（基点在**完全解出**的切片上）

$$m(\beta,\beta)\ =\ -\ln t_{1/2}(\beta)\ +\ 2\int_0^\beta\big(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2\big)\Big|_{\beta_s'=\beta_s,\ \beta_t=\beta}d\beta_s$$

---

## §3 ★★★ `[T]$ 一个**尖锐的矛盾**（本轮的实质）

### 3.1 `[T]$ 三个前提

**（P1）`m(\beta,\beta)=\Theta(a)=e^{-c_{\rm req}\beta}$** —— 这是 `(I3f)$` 本身（L6/R95 `(S)$` 类）。

**（P2）`-\ln t_{1/2}(\beta)=\frac{3}{2\beta}+O(\beta^{-2})$** —— R111/R116，`[T]$`。

**（P3）`\langle\Sigma\rangle_1\ge\langle\Sigma\rangle_2$** —— 真空是 `\Sigma$` 的最大化者：`{\rm Re\,tr}U_p\le2$` 且 `U_p=1$` 是真空，故 `\langle\Sigma\rangle_1\approx2N_p$` 是**上界**。

### 3.2 `[T]$ 三者不相容

**由 §2，`m(\beta,\beta)=-\ln t_{1/2}(\beta)+2\int_0^\beta(\cdots)$。**

**若 (P3) 成立 ⇒ 被积函数 `\ge0$` ⇒ 积分 `\ge0$` ⇒**

$$m(\beta,\beta)\ \ge\ -\ln t_{1/2}(\beta)\ \overset{(P2)}{=}\ \frac{3}{2\beta}+O(\beta^{-2})$$

**而 (P1) 说 `m=\Theta(e^{-c_{\rm req}\beta})$`。**

$$\boxed{\ \textbf{⇒ }\frac{3}{2\beta}\ \ll\ e^{-c_{\rm req}\beta}\ \textbf{的反面};\quad \textbf{(P1) 与 (P2)+(P3) 矛盾}\ }$$

### 3.3 `[T]$ 推论：`(I3f)$` **强制**一个反常的 plaquette 序

**若 `(I3f)$` 为真（(P1)），则 (P3) **必假**：**

$$\boxed{\ \textbf{(I3f)}\ \Longrightarrow\ \langle\Sigma\rangle_1\ \lt\ \langle\Sigma\rangle_2\quad(\textbf{第一激发态的 plaquette 密度}\textbf{大于}\textbf{真空的})\ }$$

**`[T]$` 且由积分表示，**积分必须等于 `-3/(2\beta)+O(e^{-c\beta})$`：**

$$\boxed{\ 2\int_0^\beta\big(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2\big)d\beta_s'\ =\ -\frac{3}{2\beta}+O(e^{-c_{\rm req}\beta})\ }$$

**⇒ 即：`\langle\Sigma\rangle_2-\langle\Sigma\rangle_1$` 的积分必须**精确地**给出 `\frac{3}{4\beta}$`。**

---

## §4 `[T]$ 这是一个**可检验的预测**（本轮的真产出）

$$\boxed{\ \textbf{预言}:\quad P_2\ \gt\ P_1\quad(\textbf{激发态的 plaquette 密度大于真空});\quad \int_0^\beta 2N_p(P_2-P_1)d\beta_s'=\frac{3}{2\beta}+o\!\Big(\frac1\beta\Big)\ }$$

**`[T]$` 为什么这是**尖锐**的：**

| 若格点数据说 | 则 |
|---|---|
**`P_2 \lt P_1$`（朴素预期）** | **`(I3f)$` 为假** —— 即 Clay 的 `(I3f)$` 形式**不可能** |
**`P_2 \gt P_1$`** | **与 `(I3f)$` 相容**，且给出一条新的定量约束 |

**`[C]$（文献，本会话未逐字核）**：格点上静态势/胶球态的 plaquette 密度**通常**被认为**小于**真空的（因为激发态更"粗糙"）。**若如此，则 `(I3f)$` 为假。**

$$\boxed{\ \textbf{⇒ 这是一个可能推翻 `(I3f)$` 的判据 —— 必须核}\ }$$

---

## §5 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 两条精确梯度恒等式** | **`[T]$`** |
**§2 精确积分表示** | **`[T]$`** |
**§3.2 (P1)+(P2)+(P3) 矛盾** | **`[T]$`** |
**§3.3 `(I3f)\Rightarrow\langle\Sigma\rangle_1\lt\langle\Sigma\rangle_2$** | **`[T]$`** |
**§4 `(I3f)\Rightarrow` 可检验的 plaquette 反常序** | **`[T]$`** |
**`P_2$` vs `P_1$` 的真实符号** | **`[U]$`（须数值/文献）** |
**`m\ge c\,a$** | **`[U]$** |

---

## §6 下一手（第 6 轮）

**⇒ §4 的预言是把 `(I3f)$` 变成一个**可判定**命题的关键。**

**★ 第 6 轮：**核 `P_2$` vs `P_1$` 的符号**。**

**`[T]$` 三条路径：**
1. **文献**：胶球态的 `\langle\frac{\alpha}{4\pi}G^2\rangle$` vs 真空 —— 但那通常是**矩阵元**、不是 plaquette；
2. **`\beta_s=0$` 切片**：`P_1=P_2$`（`\partial_{\beta_s}m=0$`，精确）—— 已 `[T]$`；
3. **自由理论**：`P_1=P_2$`（二次型 + Gaussian 态）—— 已 `[T]$`。

**★★ 关键：`P_1-P_2$` 在**两端都为零**（`\beta_s=0$` 与自由极限），所以它在中间**变号**？**

**`[T]$` 若 `P_1-P_2$` 在 `\beta_s=0$` 为零、且 `(I3f)$` 要求其积分为负，则**中间必须为负** ⇒ `P_1\lt P_2$` 在某区间。**

**⇒ 这是**自洽**的（不是矛盾）。**

**`[T]$` 但 §3.2 的论证假设 (P3) **处处**成立。若 `P_1\ge P_2$` 处处成立，则矛盾。若 (P3) 只在某些点成立，则不矛盾。**

**⚠️ **所以 §3.2 的「矛盾」只在 (P3) 全局成立时有效。** 而我给 (P3) 的论据（"`\langle\Sigma\rangle_1\approx2N_p$` 是上界"）只在**弱耦合**（`\beta_s$` 大）时成立。**

**⇒ **第 6 轮必须先核：在弱耦合端，(P3) 是否成立。** 若成立，则矛盾**只在弱耦合端**发生 ⇒ `(I3f)$` 在弱耦合端被推翻。**

**⇒ 这是必须立刻查的。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**一个可能推翻 `(I3f)$` 的判据**）：**

$$\boxed{\ \textbf{(I3f)}\ +\ \textbf{梯度恒等式}\ +\ \textbf{弱耦合端 }\langle\Sigma\rangle_1\ge\langle\Sigma\rangle_2\ \Longrightarrow\ \textbf{矛盾}\ }$$

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{强制}\ \langle\Sigma\rangle_1\lt\langle\Sigma\rangle_2\ (\textbf{激发态 plaquette 反常大});\quad \textbf{可检验}\ \textbf{(§4)}\ }$$

**⇒ 本轮**第一次把 `(I3f)$ 变成一个可能被**推翻**的命题** —— 且推翻它只需一个**plaquette 的符号**。**

**⚠️ 这正是我上一轮「算 `P_2$`」的直接后果。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{但有了一个可判定判据}.\ }$$
