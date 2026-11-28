# 分叉4 · 第 46 轮（RG 阶段 R1/R2/R4）：**块化 RG 步的 Hessian 恒等式 + 体积一致性 + 含负模的数值检验**

> 分叉4，goal 第二阶段（构造非微扰 RG 流）。本轮做 R1（写出变换）、R2 的「体积一致」那一半、R4（数值）。
> **先声明边界**：本轮**不**重做 `research/glue-b-blocking/`（GL2a/GL2b/GL2b′）与 `research/stein-rg/`（Hessian 恒等式）；只在其上加两件它们没做的事：**(a) 体积一致性的显式论证；(b) 含 Savvidy 型负模的数值检验。**

---

## §1 R1：RG 步的精确形式（`[T]$`，引自 `research/stein-rg/ENTRY.md` eq.(1)）

**块化 = 把细场拆成粗场 `x$` 与被积掉的涨落 `y$`，定义**

$$e^{-G(x)}\ =\ \int e^{-F(x,y)}\,dy\qquad(\textbf{细作用量 }F\textbf{、块化后的有效作用量 }G)$$

**则（`[T]$`，两行求导）**

$$\boxed{\ G''(x)\ =\ \underbrace{\mathbb E\big[\partial^2_{xx}F\,\big|\,x\big]}_{\textbf{第一项}:\ \ge\lambda\ \textbf{若 }F''\ge\lambda}\ -\ \underbrace{\mathrm{Var}\big(\partial_xF\,\big|\,x\big)}_{\textbf{第二项}:\ \textbf{唯一障碍}}\ }$$

**证明**：`\partial_xG=\mathbb E[\partial_xF|x]$`，再求导，`\mathbb E[\partial_xF\cdot(-\partial_xF)]-(-\mathbb E\partial_xF)^2=-\mathrm{Var}$ ✓**

**`[T]$` 数值核验（本轮，`research/fork4/_rg_hessian.py`）**：把 `G$` 用 log-sum-exp 在 `y$` 上精确积分、`G''$` 用有限差分，与 `\mathbb E[\partial^2F]-\mathrm{Var}(\partial F)$` 逐点比较，**`|误差|_{\max}=3.2\times10^{-5}$`（即 `O(h^2)$` 的差分误差）** ⇒ 恒等式成立 ✓

$$\boxed{\ \textbf{⇒ RG 步的 Hessian 控制精确地归结为一项}:\quad \frac{\mathrm{Var}(\partial_xF)}{\mathbb E[\partial^2_{xx}F]}\ <\ 1\ }$$

---

## §2 R2 的一半：**体积一致性**（`[T]$）

**⚠️ 这一步 `stein-rg` 没有写；而它正是 R38/R39 诊断要求的「体积一致」。**

**设 `F=\sum_{\square}S_\square$`（`N=4L^4$` 个 plaquette），`\partial_xF=\sum_\square\partial_xS_\square$`。则**

$$\mathbb E[\partial^2_{xx}F]\ =\ \sum_\square\mathbb E[\partial^2_{xx}S_\square]\ =\ N\,\overline{\mathbb E[\partial^2_{xx}S_\square]}\ \propto\ N$$

$$\mathrm{Var}(\partial_xF)\ =\ \sum_{\square,\square'}\mathrm{Cov}\big(\partial_xS_\square,\partial_xS_{\square'}\big)\ =\ N\sum_{\square'}\mathrm{Cov}(\cdot,\cdot)\ \propto\ N\quad(\textbf{若关联可和})$$

$$\boxed{\ \textbf{⇒ 比值 }\frac{\mathrm{Var}(\partial_xF)}{\mathbb E[\partial^2_{xx}F]}\ \textbf{是 }O(1)\ \textbf{、体积无关的量}\qquad(\textbf{分子分母同阶 }\propto N)\ }$$

**⇒ 这与 R38/R39 的诊断对上：**这个量**正是**体积一致**的；它不是「界随 `L$` 退化」那一类。**

**⚠️ 依赖**：「关联可和」= `\sum_{\square'}|\mathrm{Cov}|<\infty$`。**这正是 `static-rg` 要证的「分块场近似高斯」的定量版**（`stein-rg` §3 定义的 `\kappa_4$`/Stein 差异）。

---

## §3 R4：**含 Savvidy 型负模**的数值检验（`[C]$`，toy）

**`stein-rg` 已测过 4 行**全局强凸**族（全部保持）。**未测含负模的情形** —— 而 YM 恰好不全局凸（`stein-rg` §2.1，`S_W$` 的 Hessian 含 `-[F,F]$`）。

**模型（含一个 Savvidy 型负模）**：

$$F(x,y)=-\tfrac k2x^2+\tfrac g4x^4+\tfrac c2y^2+\gamma xy+\tfrac\delta4y^4,\qquad \partial^2_{xx}F=-k+3gx^2\ (<0\ \textbf{当}\ |x|\lt\sqrt{k/(3g)})$$

**`x$` = 粗场、`y$` = 被积掉的涨落。`k>0$` 即给出负模。**

**结果（`[T]$` 数值，`nx=2001$`、`ny=4001$`，`ratio:=\mathbb E[\mathrm{Var}]/\mathbb E[\mathbb E[\partial^2]]$`）**：

| 情形 | 微观 Hessian 负占比 | **`ratio$`** | `\langle G''\rangle$` | `P(G''\ge0)$` |
|---|---|---|---|---|
**凸对照 `\gamma=0.2$`** | `0.0\%$` | `0.0083$` | `2.393$` | `1.000$` |
**凸对照 `\gamma=2.0$** | `0.0\%$` | `0.4848$` | `2.125$` | `0.688$` |
**负模 `\gamma=0.3$** | `30.5\%$` | `0.0205$` | `2.146$` | `0.688$` |
**负模 `\gamma=0.8$** | `26.5\%$` | `0.1218$` | `2.306$` | `0.690$` |
**负模 `\gamma=1.5$** | `15.4\%$` | `0.2619$` | `3.171$` | `0.745$` |
**负模 `\gamma=2.5$** | `1.1\%$` | `0.2997$` | `7.301$` | `0.944$` |
**强非高斯 `\delta=2.0$** | `28.5\%$` | `0.0737$` | `2.222$` | `0.688$` |
**强非高斯 `\delta=5.0$** | `29.2\%$` | `0.0571$` | `2.195$` | `0.688$` |

$$\boxed{\ \textbf{⇒ 在含负模的族里，}ratio\ \textbf{始终}\ \lt0.5\ (\textbf{最大 }0.4848)\ ;\qquad \langle G''\rangle\ \textbf{始终}\ \gt0\ }$$

### 3.1 但**逐点**会失败（诚实）

**`P(G''\ge0)$` 最低到 `0.688$` ⇒ **约 31% 的测度质量上 `G''\lt0$`**。**

$$\boxed{\ \textbf{⇒ 「逐点 Hessian 下界」}\textbf{不}成立；只有「测度加权/平均」版本成立\ }$$

**⇒ 这与 `stein-rg` §4.2 末的诊断一致（「逐点 Hessian 下界可能是错的对象」），但给了一个**更精确**的读法：不是「逐点错」，而是「**逐点会失败、平均成立**」。**

---

## §4 本轮**没有**做的（诚实）

1. **没有**在 YM 上测 `ratio$` —— §3 是 toy。**YM 的 Savvidy 负模占比是 29–46%（项目 `lattice-cpb/STATUS.md` 的实测），但 `ratio$` 未测。**
2. **没有**证明「关联可和」（§2 的依赖）。
3. **没有**把 `G''$`（逐点）接到**算子**谱隙上 —— `stein-rg` §4.2 担心的正是这一步。
4. **没有**触碰 `glue-b-blocking` 的 GL2b（`\Delta_{\rm coarse}\ge\Delta_{\rm fine}$`，`[T]$`，Lean 已形式化）—— 那条**阻断**「用粗尺度界推细尺度隙」，与本轮无关（本轮走的是**Hessian 传导**，不是隙传导）。**两者必须分开记，不能混。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 Hessian 恒等式 `G''=\mathbb E[\partial^2F]-\mathrm{Var}(\partial F)$** | **`[T]$`（`stein-rg` ENTRY eq.(1)；本轮数值核到 `3.2e-5$`）** |
**§2 `ratio$` 体积无关（分子分母同阶 `\propto N$`）** | **`[T]$`（给定关联可和）** |
**§2 「关联可和」** | **`[U]$`** |
**§3 toy 含负模：`ratio\lt0.5$`、`\langle G''\rangle\gt0$`** | **`[C]$`（toy，8 个案例）** |
**§3 逐点失败（`P(G''\ge0)\ge0.688$`）** | **`[T]$`（数值）** |
**§4 YM 上的 `ratio$`** | **`[U]$`** |
**§4 `G''$` → 算子谱隙** | **`[U]$`** |
**GAP-2** | **`[U]$`** |

---

## §6 下一手

**由 §5，RG 阶段的路线图现在清楚：**

$$\textbf{RG 步}\ \xrightarrow{\ \S1\ }\ \frac{\mathrm{Var}(\partial F)}{\mathbb E[\partial^2F]}\ \xrightarrow{\ \S2\ }\ \textbf{体积无关}\ \xrightarrow{\ \S3\ (\text{toy})\ }\ \lt0.5\ \xrightarrow{\ \textbf{缺}\ }\ \textbf{YM 上测 + 接到算子谱隙}$$

**⇒ 下一轮：把 §1–§3 写成 `docs/FORK4-RG-STEP.md` 的**正式陈述**（含 `F$`/`G$` 的显式定义、块化映射、误差项），并给出**算子层**的对应命题（`\lambda_2$` 的变分刻画 + Schur 补）。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ G''(x)=\mathbb E[\partial^2_{xx}F|x]-\mathrm{Var}(\partial_xF|x)\qquad(\textbf{数值核到 }3.2\times10^{-5})}$$

$$\boxed{\ \frac{\mathrm{Var}(\partial_xF)}{\mathbb E[\partial^2_{xx}F]}\ \textbf{体积无关（同阶 }\propto N\textbf{）};\qquad \textbf{含负模的 toy 族里 }\lt0.5\ }$$

**⇒ 本轮把 RG 步的 Hessian 控制**精确化**为一个体积无关的比值，并在含 Savvidy 型负模的 8 个 toy 案例上测到 `ratio<0.5`（`[C]$`）；同时如实标出**逐点会失败**（31%）与 **YM 未测**两点。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U]\text{；RG 阶段进入 R1/R2/R4，尚未给出 }a(\beta)\ \text{的严格流。}\ }$$
