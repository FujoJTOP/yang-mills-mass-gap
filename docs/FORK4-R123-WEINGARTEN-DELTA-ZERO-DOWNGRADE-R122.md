# 分叉4 · 第 123 轮（第 10 轮）：**Weingarten ⇒ 固定表示态的 `\delta_p=0$`** ⇒ R121/R122 是**启发式**；**R122 的张力未被建立**

> goal `goal-ae804fcc` · 第 123 轮 · 2026-11-28
> 状态: `[T]`（Weingarten + 一条**自我更正**）· 前置: `R122`
> 若推翻某结论：**降级** `FORK4-R122` §4 的张力 —— 它的前提 `\delta\sigma=O(1)$` **不成立**，故张力**未被建立**（不再作为 `[C]$` 引用）

---

## §1 `[T]$ Weingarten：固定表示态的单链期望为零

**`[T]$`（标准）：`\int_{SU(2)}dU\,D^{j}_{ab}(U)=\delta_{j,0}\delta_{ab}$。**

**`[T]$` 数值核验（`4\times10^{5}$` Haar 样本、四元数参数化）：**

| 量 | 数值 | 判 |
|---|---|---|
**`\|U^\dagger U-I\|_{\max}$** | `6.66\times10^{-16}$` | 参数化正确 ✓ |
**`\max_{ab}\|\langle U_{ab}\rangle\|$** | `1.65\times10^{-3}$` | **`=0$`（MC 噪声 `1/\sqrt{4\times10^5}=1.6\times10^{-3}$`）✓** |
**`\|\langle{\rm tr}U\rangle\|$** | `2.85\times10^{-3}$` | **`=0$` ✓** |

---

## §2 `[T]$ 推论：`\delta_p=0$` 在表示基里

**`[T]$` 在**固定表示**的乘积态 `(j_1,\dots,j_N)$` 上，plaquette 期望按 Wick 缩并：**

$$\big\langle{\rm tr}(U_1U_2U_3U_4)\big\rangle\ =\ \sum_{\rm contractions}\langle U_1\rangle\langle U_2\rangle\langle U_3\rangle\langle U_4\rangle\ =\ 0$$

**⇒ `\langle{\rm Re\,tr}U_p\rangle=0$` 在**每一个**固定表示乘积态上。**

$$\boxed{\ \textbf{⇒ }\delta_p\ :=\ \langle{\rm Re\,tr}U_p\rangle_{\rm flip}-\langle{\rm Re\,tr}U_p\rangle_{\rm triv}\ =\ 0-0\ =\ 0\quad(\textbf{表示基})\ }$$

---

## §3 ⚠️ `[T]$ 自我更正：R121/R122 是**启发式**

**`[T]$` `K$` 的本征态**正是**固定表示乘积态（`\lambda_2$` = 单链翻转）。**

**`[T]$` 但 `T=M_fKM_f$` 的本征态**不是**它们（因 `[\Sigma,K]\ne0$`）⇒ 物理态是**叠加**。**

$$\boxed{\ \textbf{⇒ 在表示基里 }\langle\Sigma\rangle_1=\langle\Sigma\rangle_2=0\ \textbf{（都是零）};\quad \textbf{符号在表示基里}\textbf{无法判定}\ }$$

**`[T]$` 因此 R121 的「单链翻转 ⇒ `\Sigma$` 贡献更大」与 R122 的「`\delta\sigma=O(1)$`」**都是启发式的**，**无严格依据**。**

**`[T]$` 且 R122 §4 的**出口 (a)** 正好被实现：`\delta\sigma$` **不被强制为 `O(1)$`。****

$$\boxed{\ \textbf{⇒ 降级 }FORK4-R122\ \S4:\ \textbf{该张力}\textbf{未被建立}\ (\textbf{不再作 }[C]\ \textbf{引用})\ }$$

---

## §4 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 Weingarten（数值核验 + 标准引用）** | **`[T]$`** |
**§2 固定表示态上 `\langle{\rm Re\,tr}U_p\rangle=0$** | **`[T]$`** |
**§2 `\delta_p=0$`（表示基）** | **`[T]$`** |
**§3 R121/R122 是启发式** | **`[T]$`** |
**§3 降级 R122 §4 的张力** | **`[T]$`** |
**真实符号（需非表示基的方法）** | **`[U]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §5 下一手（第 11 轮，具体）

**⇒ 关键教训：**任何在"固定表示基"里做的论证都恒等于零**（Weingarten）⇒ 必须在**叠加态**里做。**

**`[T]$` 叠加态的可用结构：`T$` 的 Perron 向量 `\Omega$`（**严格正**、R67）与 `\psi_2$`（有一个符号变化面，Nodal 定理）。**

**★★ 第 11 轮的靶：**用 Nodal 结构定符号。**

**`[T]$` `\psi_1\gt0$` 处处（Perron）；`\psi_2$` 变号 ⇒ 分界面 `\mathcal N$`（nodal surface）。**

**`[T]$` 而 `\Sigma$` 是**关于 `\Omega$` 的单调函数**（`M_f=e^{\beta_s\Sigma}$` ⇒ `\Omega$` 大处 `\Sigma$` 大）。**

$$\boxed{\ \textbf{⇒ 猜测}:\quad \langle\Sigma\rangle_1-\langle\Sigma\rangle_2\ \propto\ \big|\mathcal N\big|\ (\textbf{nodal 面积})\ \gt\ 0\ }$$

**⇒ 即：**符号由 nodal 面的大小决定**，而 nodal 面是 `\psi_2$` 的零点集。**

**⚠️ 这只是**猜测**（`[C]$`）。第 11 轮先核它在**一个可解模型**（`2\times2$` 或 `3\times3$` 的转移矩阵）上是否成立。**

**⇒ 若成立 ⇒ 符号问题化为**nodal 面的几何**（一个**新**对象，此前未用过）。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净，**一条自我更正**）：**

$$\boxed{\ \textbf{Weingarten}:\ \langle U\rangle=0\ \textbf{在固定表示态} \Longrightarrow \delta_p=0\ (\textbf{表示基}) \Longrightarrow \textbf{R121/R122 是启发式}\ }$$

$$\boxed{\ \textbf{⇒ 降级 }R122\ \S4\ \textbf{的张力};\quad \textbf{符号在表示基里无法判定}\ }$$

**⇒ 本轮**撤回了一条张力**（R122 §4），并**定位了错误的根源**：在固定表示基里做论证恒等于零。**

**⇒ 下一手转向**Perron/Nodal 结构**（叠加态），这是一个**全新的对象**。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{Nodal 面与符号}.\ }$$
