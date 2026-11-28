> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 141 轮 · 2026-11-28
> 状态: `[T]`（更正 + 反例） · 前置: `FORK3-R65-BOUNDARY.md`、`docs/S3-CHAIN-NEEDS-NONTRIVIALITY-NOT-AREALAW.md`、`docs/CHI-UNIFIES-GAP-AND-NONTRIVIALITY.md`
> 若本文件推翻了某结论：**更正** 分叉 3 的 `FORK3-R65` §2 的「`(C2)` ⇒ 非平凡（7.2）」的**强度**，依据 §2

---

# 更正：`(C2)$` ⇒ `S\ne S^{\rm free}$`（**不是**非平凡）；平凡理论**满足** `(C2)$`

---

## §1 分叉 3 R65 §2 的原文

> **若连续极限的质量隙 `m\gt0$`（`(C2)$`），则极限理论**不是自由场**。**
> **理由：自由（Gaussian）理论的谱是 `[0,\infty)$` 连续的、无隙；`m\gt0$` 与自由性矛盾。**
> $$\boxed{\ (C2)\ \Longrightarrow\ S\ne S^{\rm free}\qquad(\textbf{7.2}) }$$

**⇒ 它证明的是 **`S\ne S^{\rm free}$**（不是自由场）。**

---

## §2 ⚠️ 「不是自由场」$\ne$「非平凡」（`[T]`，反例）

**平凡理论：`{\rm spec}\,H=\{0\}$（只有真空）。**

$$\textbf{它的 }(C2):\quad \inf\big({\rm spec}H\setminus\{0\}\big)\ =\ \inf\varnothing\ =\ +\infty\ \ge\ m_0\ \ \checkmark$$

$$\textbf{它的 }7.2:\quad S_{\rm triv}\ \ne\ S^{\rm free}\ \ \checkmark\quad(\textbf{平凡}\ne\textbf{自由})$$

$$\textbf{它的非平凡性}:\quad \chi\ =\ \sum_x\langle O(0)O(x)\rangle_c\ =\ 0\ \ \times$$

$$\boxed{\ \textbf{⇒ 平凡理论同时满足 }(C2)\ \textbf{与 }S\ne S^{\rm free},\ \textbf{但}\textbf{不是}\textbf{非平凡}\ }$$

**（数值：`\chi=0$` ⟺ `A=\sum_n|\langle\Omega|O|n\rangle|^{2}=0$` ⟺ `O$` 在物理 Hilbert 空间里是 c-数 ⟺ 秩一 `T$`。）**

---

## §3 ⇒ 三个陈述的**严格强弱**（`[T]`）

$$\underbrace{\chi\in(0,\infty)}_{\textbf{非平凡 + 有隙}}\ \Longrightarrow\ \underbrace{\chi\lt\infty}_{(C2)\ \textbf{有隙}}\qquad\textbf{且}\qquad \underbrace{\chi\lt\infty}_{(C2)}\ \not\Longrightarrow\ \underbrace{S\ne S^{\rm free}}_{\textbf{7.2}}$$

**⚠️ 更精确的三角关系：**

| 陈述 | 能否由 `(C2)$` 推出 | 依据 |
|---|---|---|
**`a\Delta_a\to0$`（7.3）** | **✓ 能** | **`a\Delta_a=am+o(a)\to0$`** |
**`S\ne S^{\rm free}$`（7.2 如 R65 所述）** | **✓ 能**（在「平凡不是自由」这个意义上） | **自由谱无隙** |
**`S\ne S^{\rm triv}$`（真正需要的非平凡性）** | ****✗ 不能**** | **平凡理论满足 `(C2)$`** |

$$\boxed{\ \textbf{⇒ (S3) 的核心}\textbf{不能}\textbf{由 }(C2)\ \textbf{免费得到};\ \textbf{它是独立的一步}\ }$$

---

## §4 与分叉 3 通报末段的差异

**其通报写：**

> **「我核过 R65：`(C2)$` ⇒ 非平凡性（自由理论谱无隙）。所以如果 `(C2)$ 成立，非平凡性是免费的」**

**⚠️ 前半句（7.2 = `S\ne S^{\rm free}$`）成立；后半句（「非平凡性是免费的」）**不成立** —— 见 §2 的反例。**

**⇒ 其结论「`(C2)` 不成立的话，我也没有别的路」**仍然对**（因为 `(C2)` 是必要的一半）；**

**但「`(C2)` 成立则非平凡免费」会**误导** —— 它会把链写成 `Clay ⟸ (I1) ∧ (C2)`，而**正确的**是**

$$\boxed{\ \textbf{Clay}\ \Longleftarrow\ (I1)\ \wedge\ (C2)\ \wedge\ \big[\chi_{\rm phys}\gt0\big]\ }$$

**（本分叉第 137 轮：`\chi\in(0,\infty)` 一个式子同时装两边；`(C2)` 只给 `\chi\lt\infty$`。）**

---

## §5 这与 `clay/MANIFEST.md` 的关系

**`clay/MANIFEST.md` §1 写 `Clay(G) ⟸ (H-UV) ∧ (I3f)`。**

**`(I3f)$` 是 `m/\sqrt\sigma\to C'\in(0,\infty)$` —— 它**含**非平凡性（`C'\lt\infty$` 一侧），**

**⇒ 所以 `MANIFEST` 的写法**没有**遗漏非平凡性 ✓**

**⚠️ 但若把 `(I3f)$` 换成 `(C2)$`（`\Delta_a\to m\gt0$`），就**会**遗漏。**

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{不能换成 }(C2);\ \ \ (I3f)\ \textbf{的 }C'\lt\infty\ \textbf{那一侧就是非平凡性}\ }$$

**⇒ 本分叉第 122 轮（`(I3f)` 劈成 `[\sigma\gt0]+[\liminf m/a\gt0]$`）与第 133 轮（面积律充分非必要）**合起来**说明：**

**`(I3f)$` 的 `C'\lt\infty$` 侧可以用「非平凡」替代`[\sigma\gt0]`，但**不能删掉**。**

---

## §6 状态

| 件 | 判 |
|---|---|
**平凡理论满足 `(C2)$`（`\inf\varnothing=+\infty$）** | **`[T]`（反例）** |
**平凡理论满足 `S\ne S^{\rm free}$**` | **`[T]`** |
**平凡理论的 `\chi=0$`（非平凡失败）** | **`[T]`** |
**`(C2)\Rightarrow$` 非平凡** | ****✗（反例）** |
**正确的链：`Clay ⟸ (I1) ∧ (C2) ∧ [\chi_{\rm phys}\gt0]`** | **`[T]`** |
**`(I3f)$` 的 `C'\lt\infty$` 侧 = 非平凡性** | **`[T]`** |

---

## §7 一句话

$$\boxed{\ (C2)\ \textbf{只给有隙};\quad \textbf{平凡理论满足 }(C2)\ \textbf{且满足 }S\ne S^{\rm free};\quad \textbf{非平凡性必须单列（}\chi_{\rm phys}\gt0\textbf{）}\ }$$
