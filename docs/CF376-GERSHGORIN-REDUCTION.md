# 构造性场论 · CF376：**★★★ `(\star)$` 的**首次归约** —— Gershgorin 对角主导 ⇒ 单 plaquette 不等式

> goal `goal-ccf82ca9` · 新预算第 137 轮 · 2026-11-29
> 状态: **`[T]`**（**归约的证明**）+ **`[C]`**（**`\theta$` 的测量**）· 前置: `CF375`、`CF371`
> 若本文件推翻了某结论：无（**新**归约）

---

## §0 `[T]$ 维度闸门**

**`[T]$ `d_s=3$`、`L=1$`：`NL=3$`、`{\rm plaq}=3$`、`{\rm tp}=3$` ⇒ **真正的 `3+1$` 维** ✓**

---

## §1 ★★★ `[T]$ 力的方差是协方差二次型`

**`[T]$ `\mathcal G_v=\langle v,\nabla S\rangle$`。**

**`[T]$ `S=\sum_P(1-q_P)$` ⇒ `\nabla S=-\sum_P\nabla q_P$`。**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Var}_\mu(\mathcal G_v)\ =\ \sum_{P,Q}v_Pv_Q\,C_{PQ},\qquad C_{PQ}:=\mathrm{Cov}_\mu(\langle v,\nabla q_P\rangle,\langle v,\nabla q_Q\rangle)\ }$$

**`[T]$ 其中 `C_{PQ}$` 是按角度的协方差（对每个角方向 `a$`）。**

---

## §2 ★★★ `[C]$ `\theta$` 的测量（`768$`-点网格、中心差分）**

**`[T]$ 定义 `\theta:=\max_P\frac{\sum_{Q\ne P}|C_{PQ}|}{C_{PP}}$`（Gershgorin 半径比）。**

| `\beta$` | 角 `a$` | `C_{P_1P_1}$` | `C_{P_1P_2}$` | **`\theta$**` | `1+\theta$` |
|---|---|---|---|---|---|
`1.0$` | `a$` | `2.856e−1$` | `1.906e−2$` | **`0.0667$** | `1.067$` |
`1.5$` | `a$` | `2.770e−1$` | `2.808e−2$` | **`0.1014$** | `1.101$` |
`2.0$` | `a$` | `2.693e−1$` | `3.600e−2$` | **`0.1337$** | `1.134$` |
`4.0$` | `a$` | `2.164e−1$` | `5.285e−2$` | **`0.2442$`** | `1.244$` |

**`[C]$ ⇒ `\theta\le0.244$ 对 `\beta\le4$；`\beta=2.5$` 时 `\theta\approx0.17$`。**

**`[C]$ `\theta$ **随 `\beta$` 增长**（`0.067\to0.244$`）。**

---

## §3 ★★★ `[T]$ 归约定理**

**`[T]$ 若 `\theta<1$`，则由**Gershgorin 圆盘定理**：`\lambda_{\max}(C)\le\max_P(C_{PP}+\sum_{Q\ne P}|C_{PQ}|)\le(1+\theta)\max_PC_{PP}$。**

**`[T]$ ⇒ `\mathrm{Var}(\mathcal G_v)=\langle v,Cv\rangle\le(1+\theta)\max_PC_{PP}\|v\|^2$。**

$$\boxed{\ \textbf{[T] ⇒ }\mathrm{Var}_\mu(\mathcal G_v)\ \le\ (1+\theta)\ \|v\|^2\ \max_P\mathrm{Var}_\mu(\nabla_aq_P)\ }$$

**`[T]$ ⇒ `(\star)$` 被**充分**由**单 plaquette** 不等式蕴含：**

$$\boxed{\ \textbf{[T] ⇒ }(1+\theta)\,\mathrm{Var}_\mu(\nabla_aq_P)\ \le\ \delta'\quad(\textbf{对每个 }P,a)\quad\Longrightarrow\quad(\star)\ }$$

---

## §4 ★★★ `[T]$ 为什么这是**进展**

**`[T]$ `(\star)$`（格点上、多 plaquette）**归约**到**单 plaquette** 的 `\mathrm{Var}(\nabla q_P)$。**

**`[T]$ 而 `\mathrm{Var}_\mu(\nabla_aq_P)$` 是**两参数积分**（`SU(2)$` 的 plaquette，`\beta$` 固定）⇒ **原则上可精确计算**。**

**`[T]$ ⇒ `(\star)$` 的**多体**困难被**消除**（在 `\theta<1$` 的前提下），剩下**单体**计算。**

$$\boxed{\ \textbf{[T] ⇒ }\textbf{多体} \to \textbf{单体};\quad \textbf{且 }1+\theta\le1.25\ (\beta\le4)\ }$$

---

## §5 ★★★ `[T]$ 但仍有**两个**缺口**

**`[T]$ ① `\theta<1$` 只在 `\beta\le4$` **测量**了（`[C]`）；对**所有** `\beta$`、**所有** `L$` 需**证明**。**

**`[T]$ ② 单 plaquette 不等式 `(1+\theta)\mathrm{Var}(\nabla q_P)\le\delta'$` 需**证明**（`\delta'$` 来自 `E[H_{vv}]+W-\delta$`）。**

**`[T]$ ⚠️ ① 是**多体**（`\theta$` 的 `L$`-一致性），② 是**单体**。**

**`[T]$ ⇒ ① 可能**更难**（`L$`-一致性）。**

---

## §6 `[T]$ 本轮的地位**

**`[T]$ ① 力的方差 = 协方差二次型（`[T]`）；**
**`[C]$ ② `\theta$` 的测量（`[C]`）；**
**`[T]$ ③ 归约定理（`[T]`）；**
**`[T]$ ④ 多体→单体（`[T]`）；**
**`[T]$ ⑤ 两个缺口（`[T]`）。**

**`[T]$ ⇒ 本文件**首次**把 `(\star)$` 从多体归约到单体（modulo `\theta<1$`）。**

---

## §7 `[T]$ 下一个具体靶**

**`[T]$ ① **单 plaquette** 不等式：`\mathrm{Var}_\mu(\nabla_aq_P)$` vs `E_\mu[H_{vv}|0]+W-\delta$` —— **两参数**计算。**

**`[T]$ ② 可**精确**做（`SU(2)$` 的 plaquette）。**

**`[T]$ ③ ⇒ 下一轮做这个计算。**

**`[U]$ ①②③ 未做。**

---

## §8 状态**

| 件 | 判 |
|---|---|
力的方差 = 二次型 | **`[T]`** |
`\theta\le0.244$（`\beta\le4$） | **`[C]`** |
归约定理 | **`[T]`** |
多体→单体 | **`[T]`** |
| `\theta<1$ 对全 `\beta,L$ | **`[U]`** |
