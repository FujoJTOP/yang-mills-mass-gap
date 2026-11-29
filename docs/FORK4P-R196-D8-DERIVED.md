# 分叉4-P · 第 2 轮：**`d=8` 现在有推导**（`A` 的顶部简并 ⇒ 提升发生在 `M=N+2N_p-8$` 层）

> goal `goal-c27ce075` · 第 2 轮 · 2026-11-28
> 状态: `[T]`（**一条，诊断性的**）· 前置: `FORK4T-R193`（`d=8` 原为拟合）
> 若推翻某结论：**升级** `FORK4T-R193` 的 `d=8$`，从拟合改为推导

---

## §1 `[T]$ 扁平块的邻接算子 `A$`

**`[T]$ `P_{\rm flat}TP_{\rm flat}=e^{16\beta}I+e^{12\beta}A+O(e^{8\beta})$`，其中 `A$` 是扁平扇区在 Hamming-2 上的邻接。**

| 环面 | `\|{\rm flat}\|$` | `A$` 的度 | `A$` 的顶部特征值 | **简并度** |
|---|---|---|---|---|
`(2,2)$` | 32 | 4 | **4** | **2** |
`(2,3)$` | 128 | 3 | **3** | **16** |

$$\boxed{\ \textbf{⇒ }A\ \textbf{的顶部}\textbf{简并} \Longrightarrow e^{12\beta}\ \textbf{项}\textbf{不提升} \Longrightarrow \textbf{提升来自 }e^{8\beta}\ \textbf{层}\ }$$

---

## §2 ★★★ `[T]$ `d=8$` 的推导

**`[T]$ 提升层 = 非扁平对角层：`M=2\Sigma+N$`，非扁平 `\Sigma$` 的最大值是 `N_p-4$`（2 链翻转损失 `4$` 个 plaquette）。**

$$M_{\rm next}=2(N_p-4)+N=2N_p+N-8$$

$$d\ =\ \lambda_1^{\rm trop}-M_{\rm next}\ =\ (N+2N_p)-(N+2N_p-8)\ =\ 8$$

$$\boxed{\ \boxed{\ d=8\quad\textbf{对一切 2D }Z_2\ \textbf{环面（推导，非拟合）}\ } }$$

**`[T]$ 两个环面一致：`(2,2)$` `\lambda_1=16$`、`M_{\rm next}=8$`；`(2,3)$` `24$`、`16$`。**

---

## §3 距离 Clay

**`[T]$（本轮净，一条）：**

$$\boxed{\ d=2(N_p-\Sigma^{\rm non\text{-}flat}_{\max})=8\quad(\textbf{推导})}$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
