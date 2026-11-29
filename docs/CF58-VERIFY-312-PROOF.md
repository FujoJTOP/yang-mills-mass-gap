# 构造性场论 · CF58：**第 312 轮定理的证明链核验** —— `CF16$` 的困惑解除 + 一处笔误

> goal `goal-ccf82ca9` · 第 103 轮 · 2026-11-28
> 状态: `[T]`（**独立核验**）· 前置: `CF16`、`CF17`、`CF46`
> 若本文件推翻了某结论：**解除 `CF16$ 的「符号不一致」疑问**（不改他人文件，见 §4）

---

## §1 `[T]$ 证明链（`THEOREM-machine-closed.md` 第 1–113 行）**

**`[T]$ (2.1) 恒等式：`\sum_{A\in\mathcal O}Q^{(A)}=6L^4-\mathcal S$`（`\mathcal S=\sum_P(1-q_P)\ge0$`）。✓**

**`[T]$ (2.2)：`\frac{d\langle Q^{(A)}\rangle}{d\beta}=-\mathrm{Cov}(Q^{(A)},\mathcal S)=L^4\sum_BM_{AB}$`。**

**`[T]$ (2.3)–(2.4)：`\langle Q^{(A)}\rangle_{\beta=0}=0$`（Haar）、`\to L^4$`；⇒ `\int_0^\infty\sum_BM_{AB}d\beta=1$`。**

**`[T]$ (3.1)：Ginibre ⇒ `M_{AB}\ge0$`。**

**`[T]$ 结论：`\int M_{A_0A_0}\le\int\sum_BM_{A_0B}=1$` ⇒ `\chi_L=M_{A_0A_0}\le1$`。✓**

**`[T]$ **证明链正确。**（外部输入：Ginibre，已标明。）**

---

## §2 `[T]$ `CF16$ 的符号困惑：解除

**`[T]$ 第 66 行明写 `\frac{d\langle Q^{(A)}\rangle}{d\beta}\ge0$` —— `\langle Q^{(A)}\rangle$` **随 `\beta$` **增大**。**

**`[T]$ 且第 72、74 行：`\langle Q^{(A)}\rangle$` 从 `0$` 升到 `L^4$` ✓ 与 `\ge0$` 一致。**

**`[T]$ ⇒ `CF16$ §2 说「`\beta$` 增大时 `\langle q\rangle$` 增大 ⇒ 符号不一致」—— **前半对、后半错**：符号是**一致的**（`\chi_L=M_{AA}\ge0$` 与 `d\langle Q\rangle/d\beta=L^4\sum_BM_{AB}\ge0$` 不冲突，因为后者是**和的** `M$`，不是 `M_{AA}$`）。**

**`[T]$ ⇒ `CF16$ 的「符号不一致」**撤回**。**

---

## §3 `[T]$ 发现一处笔误（第 160 行）

**`[T]$ 第 160 行：「`\chi_L(\beta)=-\frac{1}{L^4}\frac{d\langle Q^{(A)}\rangle}{d\beta}$`」。**

**`[T]$ 但第 66 行说该导数是 `+L^4\sum_BM_{AB}\ge0$`。**

**`[T]$ ⇒ 第 160 行的负号会给出 `\chi_L=-\sum_BM_{AB}\le0$`，与 `\chi_L=\mathrm{Var}(Q_L)/L^4\ge0$` 矛盾。**

$$\boxed{\ \textbf{⇒ 第 160 行应为}\ \frac{1}{L^4}\frac{d\langle Q^{(A)}\rangle}{d\beta}=\sum_BM_{AB}=\chi_L+\sum_{B\ne A}M_{AB}\ \ge\ \chi_L\ }$$

**`[T]$ ⇒ 第 160 行是**汇总段的笔误**，不影响 (2.1)–(4.1) 的证明。**

---

## §4 `[T]$ 处置

**`[T]$ 按 `CLAUDE.md` §6.1.2「禁止编辑他人的交付文件」，**不直接改** `THEOREM-machine-closed.md$`。**

**`[T]$ 记录在此，供主对话更正。**

**`[T]$ 影响范围：仅第 160 行的表述；**`\chi_L\le1$` 的证明（第 54–113 行）不受影响**。**

---

## §5 `[T]$ 对 `CF46$ 的确认

**`[T]$ 第 37 行明写 **(Q)：`\hat C_L(k)\le\hat C_L(0)$` 对全部 `k$`** ✓**

**`[T]$ ⇒ `CF46$ §1 的引用**正确**。**

**`[T]$ 且 `CF46$ §2 的 `\hat C(k)\approx\frac{c_0}{m^2+\hat k^2}$` 与第 42 行的 `\|\Gamma_L\|=\hat C(0)$` 一致。**

**`[T]$ ⇒ `CF46$ 的量化（差 `L^2$` 因子）成立。**

---

## §6 状态

| 件 | 判 |
|---|---|
**第 312 轮证明链（第 1–113 行）** | **`[T]` 正确** |
**`CF16$ 的符号困惑** | **`[T]` 解除（撤回该疑问）** |
**第 160 行的负号** | **`[T]` 笔误（不影响证明）** |
**`CF46$ 对 (Q) 的引用** | **`[T]` 正确** |
