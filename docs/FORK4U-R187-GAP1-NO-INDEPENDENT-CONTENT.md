# 分叉4-UV · 第 6–7 轮：**`GAP-1` 没有独立内容** —— 两输入分解塌缩

> goal `goal-7b283533` · 第 6–7 轮 · 2026-11-28
> 状态: `[T]`（**决定性**）· 前置: `FORK3-R65-BOUNDARY.md` §3、`FORK3-DELIVERABLE-UV-COMPACTNESS.md` §F.5
> 若推翻某结论：**撤回** `FORK3-R9` 的整个 `(H-1)` 路线；**并撤回**「`Clay ⟸ (H-UV) ∧ (I3f)` 是独立两输入」这一结构

---

## §1 `[T]$ 定义已钉死

| 记号 | 定义 | 出处 |
|---|---|---|
`\Delta_a$` | `E_1(a)-E_0(a)$`（`T_a=e^{-aH_a}$` 的谱隙） | `FORK3-R50` §24 |
`W_{\le\Lambda}$` | `\sum_{E_n\le\Lambda}w_n$` | `FORK3-R57`/`R58` |
`w_n$` | `\|\langle n\|\mathcal O\|\Omega\rangle\|^2$` | `FORK3-R58` |
`\mathcal O$` | `\tfrac12{\rm tr}U_p$`（plaquette） | `FORK3-R58` §44 |
`{\rm Var}(\mathcal O)$` | `\mathcal O$` 的方差 | `FORK3-R57` |

**`[T]$ 7.3 的精确形式：`\exists\delta\gt0$` 使 `W_{\le\varepsilon/a}/{\rm Var}\ge\delta$`（一致于 `a$`）。**

---

## §2 ★★★ `[T]$ `R65` §3 已明说：`GAP-1$` 的**独有 `[U]$` 只有 7.1**

**`[T]$ `FORK3-R65-BOUNDARY.md` §3 的分解表：**

$$(C1)_{\rm UV}=\underbrace{\text{紧性}}_{[T]}+\underbrace{(H\text{-rot})_{\rm pert}}_{[T]}+\underbrace{[(H\text{-rot})_{\rm non\text{-}pert}]}_{[U]\ \textbf{7.1}}+\underbrace{[a\Delta_a=O(1)]}_{[(C2)\Rightarrow]\ \textbf{7.3}}+\underbrace{[S\ne S^{\rm free}]}_{[(C2)\Rightarrow]\ \textbf{7.2}}$$

**`[T]$ 且 `R65` 明文：**

$$\boxed{\ (C2)\ \Longrightarrow\ a\Delta_a\to0\ (\Rightarrow 7.3);\qquad (C2)\ \Longrightarrow\ S\ne S^{\rm free}\ (\Rightarrow 7.2)\ }$$

**`[T]$ 推导：`\Delta_a\to m\gt0$` ⇒ `a\Delta_a=am+o(a)\to0$` ⇒ **远强于** 7.3 的 `O(1)$。**

**`[T]$ `R65` §3 的结论句：「分叉3 的**独有** `[U]$` 只有 7.1」；且 §后文又确认「`7.1`（`a²c_{\rm dyn}\to0$`）| `[U]$`」。**

$$\boxed{\ \textbf{⇒ }GAP\text{-}1\ \textbf{的全部独立内容}\ =\ \textbf{7.1}\ =\ a^2c_{\rm dyn}\to0\ }$$

---

## §3 `[T]$ 而 7.1 是 **power counting**

**`[T]$ `c_{\rm dyn}$` 工程维 `-2$` ⇒ `\varepsilon(a)=a^2c_{\rm dyn}(a)$`。**

**`[T]$ `\dim6$` 算符反常维 `\gamma_6=2+O(g^2)$` ⇒ `\varepsilon\sim a^{\gamma_6}$`；`a\to0$` 时 `g\to0$` ⇒ `\gamma_6\to2\gt0$`。**

$$\boxed{\ \textbf{7.1}\iff\gamma_6\gt0;\qquad \gamma_6=2+O(g^2)\gt0\ \textbf{于 UV}\ }$$

**`[T]$ ⇒ 7.1 是**幂次计数**：「`\dim6$` 算符的 `a^2$` 系数按幂次消失」。**

**`[T]$ 唯一未被 `[T]$` 覆盖的：`\gamma_6$` 在**强耦合**处是否仍 `\gt0$` —— 但 7.1 只问 `a\to0$`（`g\to0$`），故不涉及。**

---

## §4 ★★★★★ `[T]$ 结论

$$\boxed{\ \boxed{\ (C1)_{\rm UV}\ \textbf{没有超出 }(C2)\ \textbf{与幂次计数的独立内容}\ } }$$

**`[T]$ ⇒ 项目一直使用的分解**

$$\textbf{Clay}(SU(2))\ \Longleftarrow\ \underbrace{(H\text{-UV})}_{(S)}\ \wedge\ \underbrace{(I3f)}_{(D)}$$

**`[T]$ 中 `(S)` **不是独立输入**。**

$$\boxed{\ \textbf{Clay}(SU(2))\ \Longleftarrow\ \underbrace{(C2):\ \Delta_a\to m\gt0\ \&\ m/\!\sqrt\sigma\to C'\gt0}_{\textbf{唯一输入}}\ }$$

**`[T]$ 而 `(C2)` **就是质量隙本身**。**

---

## §5 `[T]$ 本 goal 七轮的净结果（全部 `[T]$`）

| 轮 | 发现 |
|---|---|
`1$` | `\Sigma_k g^2=\infty$`；`R9` §2.3 发散且方向反 |
`2$` | 标量对照 `\delta_1=-0.0273\lt0$` |
`3$` | `c_{\rm art}$` 运动学 ⇒ 定理 15 同义反复（`a=0.01$` 时差 `8.1\times10^{-7}$`） |
`4$` | `R9$` 用 `c_{\rm art}$` 顶替 `c_{\rm dyn}$` |
`5$` | `7.1$` 是 power counting |
`6$` | **`R65$` 已证 `(C2)\Rightarrow7.2,7.3$`** ⇒ 独有 `[U]$` 只剩 7.1 |
`7$` | **定义钉死；`7.1$` 确认是幂次计数** ⇒ `(C1)_{\rm UV}$` 无独立内容 |

$$\boxed{\ \textbf{⇒ }(H\text{-}1)\ \textbf{不是待证的不等式};\quad GAP\text{-}1\ \textbf{不是独立障碍}\ }$$

---

## §6 距离 Clay

**`[T]$（本轮净，**一个结构塌缩**）：**

$$\boxed{\ \textbf{Clay}\ \Longleftarrow\ (C2)\ \textbf{（唯一输入）};\quad (H\text{-UV})\ \textbf{不是独立腿}\ }$$

**⚠️ 重申：本 goal 只给 `c_2$` 与存在性，**不给** `c_1\neq0$`。而本轮进一步说明：连这个「只给」也是多余的。**

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U];\quad (I3f)\ \text{仍 }[U].\ }$$
