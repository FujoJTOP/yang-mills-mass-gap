# 分叉4-UV · 第 1 轮：**`R9` §2.3 是错的（方向也反）** —— `(H-1)` 应换成**符号条件**

> goal `goal-7b283533` · 第 1 轮 · 2026-11-28
> 状态: `[T]`（**四条**）· 前置: `FORK3-R9-FINITE-STEP-BALABAN.md`
> 若推翻某结论：**撤回** `FORK3-R9` §2.3 的收敛性论证；**定理 16 的结论作废**

---

## §1 `[T]$ `R9` §2.3 的 `\sum_k g(2^k a)^2` 发散

**`[T]$ `R9` 写 `\int_0^\infty dk/\ln(2^ka/\Lambda)\lt\infty$`。**

**`[T]$ 被积函数 `\sim1/(k\ln2)$` ⇒ `\int dk/k$` **对数发散**。**

**`[T]$ 更糟：`g(2^ka)^2$` 的尺度是 `\mu_k\sim1/(2^ka)$`；`k$` 增大 ⇒ `\mu_k\downarrow$`、趋近 `\Lambda$` ⇒ `\ln(\mu_k/\Lambda)\to0^+$` ⇒ **`g^2$` 增大**。**

$$\boxed{\ \textbf{⇒ }\sum_k g(2^ka)^2\ \textbf{不是收敛};\quad \textbf{而且项本身在增长}\ }$$

---

## §2 `[T]$ 真正的界：`(H-2)` 只在 `a\le a_0$` 成立

**`[T]$ `R9` 自己写 `(H-2)`: `g(a)^2\le1/(2\kappa)$` **对 `a\le a_0$**。**

**`[T]$ 故递推只走 `n\le\log_2(a_0/a)$` 步，每因子 `\le3/2$`：**

$$\boxed{\ |c_{\rm art}(a_n)|\le|c_{\rm art}(a)|\Big(\tfrac32\Big)^n,\quad n\le\log_2(a_0/a)\ \Longrightarrow\ (a_0/a)^{0.585}\ }$$

**`[T]$ ⇒ 界**随 `a\to0$` 发散**；`R9` 定理 16 的 `\sup_a|c_{\rm art}|\le1/6$` **不成立**。**

**`[T]$ ⇒ 定理 16 **没有**给出 GAP-1。**

---

## §3 ★★ `[T]$ 修复：换成**符号条件**

**`[T]$ GAP-1 只需**有界**。若 `\delta_1\le0$`，则 `|c_{\rm art}(2a)|\le|c_{\rm art}(a)|$` ⇒ **单调不增** ⇒**

$$\boxed{\ \sup_a|c_{\rm art}(a)|=|c_{\rm art}^{(0)}|=\tfrac1{12}\lt\infty\ }$$

**`[T]$ 物理依据：`\Sigma p^4$` 是 `\dim6$` 算符、**无关** ⇒ 系数在向 IR 流中**递减**。**

$$\boxed{\ (H\text{-}1')\ :\quad \delta_1(a)\le0\qquad(\textbf{符号条件，取代量级条件})\ }$$

| 形式 | 需要 | 可证性 |
|---|---|---|
**原 `(H-1)`** | `\|\delta_1\|\le\kappa g^2\|c\|$` 且 `\Sigma g^2\lt\infty$` | **后者为假** |
**新 `(H-1')`** | **`\delta_1\le0$`** | **只需符号** |
**且 `(H-2)` 不再需要** | — | — |

---

## §4 距离 Clay

**`[T]$（本轮净，**四条**）：**

$$\boxed{\ \sum_k g^2=\infty;\quad \textbf{定理 16 未给 GAP-1};\quad (H\text{-}1')\ \textbf{取代}\ (H\text{-}1)\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U];\quad \textbf{本 goal 只给 }c_2\ }$$

**下一手：算 `\delta_1$` 的**符号**。**
