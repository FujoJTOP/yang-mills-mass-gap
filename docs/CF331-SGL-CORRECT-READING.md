# 构造性场论 · CF331：**`(SGL)$ 必须用**RG-不变**凝聚 —— 裸凝聚下 `R$` 跨 `24` 个数量级

> goal `goal-ccf82ca9` · 新预算第 90 轮 · 2026-11-29
> 状态: **`[C]`**（**裸凝聚的检验**）+ **`[T]`**（**正确读法**）· 前置: `CF330`、`new-tools-registry.md:121`
> 若本文件推翻了某结论：无（**修正** `(SGL)` 的读法）

---

## §0 `[T]$ 检索执行核验（AGENTS.md §1）**

| 项 | 值 |
|---|---|
**工具状态** | `grep` **OK** |
**检索式** | `SGL`（`docs/*.md`） |
**命中数** | **`13`** |
**关键命中** | `YANG-MILLS-CONDITIONAL-REDUCTION.md:584`（`(SGL)` 原文）、`:602`（"all six reduce to `(SGL)` or an equivalent H1"）、`new-tools-registry.md:121`（胶子凝聚 `[T]` 但"只给 SGL（=隙）"） |

---

## §1 ★★ `[T]$ `(SGL)$ 的原文与状态**

**`[T]$ `#13`（`MS-*`）：`(SGL)\ m^4\ge\kappa\langle\frac14\mathrm{tr}F^2\rangle$`。**

**`[T]$ `:602`：`MS` 族的六条全部归约到 `(SGL)$ 或等价的 **H1**（隙）陈述。**

$$\boxed{\ \textbf{[T] ⇒ }(SGL)\ \textbf{本身是隙的重述}\ \Longrightarrow\ \textbf{证明它 = 证明隙}\ }$$

**`[T]$ `new-tools-registry.md:121`：`\langle\frac14\mathrm{tr}F^2\rangle>0$` 是 `[T]$（非阿贝尔正不变量），但"只给 SGL（=隙）或矩上界"。**

---

## §2 ★★★ `[C]$ 裸凝聚下的检验：`R$` 跨 `24` 个数量级**

**`[T]$ 格点对照：`\langle\frac14\mathrm{tr}F^2\rangle\leftrightarrow\langle\text{deficit}\rangle=\langle\frac13\sum_P(1-\frac12\mathrm{Re\,tr}U_P)\rangle$`（`e^{-\beta S}$` 权重）。**

| `\beta$` | `\langle\text{deficit}\rangle$` | `m$` | `m^4$` | **`R=m^4/\langle\text{def}\rangle$**` |
|---|---|---|---|---|
`1$` | `0.590789$` | `0.310272$` | `9.268\times10^{-3}$` | **`1.569\times10^{-2}$** |
`2$` | `0.320813$` | `0.025707$` | `4.367\times10^{-7}$` | **`1.361\times10^{-6}$** |
`4$` | `0.195845$` | `1.664\times10^{-4}$` | `7.666\times10^{-16}$` | **`3.914\times10^{-15}$** |
`6$` | `0.176823$` | `1.902\times10^{-6}$` | `1.307\times10^{-23}$` | **`7.394\times10^{-23}$** |
`8$` | `0.168001$` | `1.499\times10^{-8}$` | `5.047\times10^{-32}$` | **`3.004\times10^{-31}$** |

$$\boxed{\ \textbf{[C] ⇒ }R:\ 1.57\times10^{-2}\to3.00\times10^{-31}\quad(\textbf{跨 }30\ \textbf{个数量级})\ }$$

**`[NG]$ ⇒ `(SGL)$ 在**裸**凝聚下**失败**（`m^4$` 指数下降，`\langle F^2\rangle=O(0.1)$`）。**

---

## §3 ★★★ `[T]$ 正确的读法：RG-不变凝聚**

**`[T]$ 裸的 `\langle\frac14\mathrm{tr}F^2\rangle_{\rm bare}$` 在格点上**不**按 `\Lambda^4$` 标度（它有 `1/g^2$` 因子）。**

**`[T]$ RG-不变凝聚 `\langle\frac{\beta(g)}{2g}F^2\rangle$` 才按 `\Lambda^4$` 标度。**

$$\boxed{\ \textbf{[T] ⇒ }(SGL)\ \textbf{必须读作}\quad m^4\ \ge\ \kappa\,\Big\langle\frac{\beta(g)}{2g}\tfrac14\mathrm{tr}F^2\Big\rangle\ }$$

**`[T]$ ⇒ 两者都 `\propto\Lambda^4$` ⇒ `R$` **才**可以 `\beta$`-无关。**

**`[T]$ ⚠️ 我上一段用的是**裸**凝聚 ⇒ 检验**无效**（不是 `(SGL)$ 的反例）。**

---

## §4 ★★ `[T]$ 物理质量读法的检验**

**`[C]$ 若用 `m_{\rm phys}=m\,e^{2.6917\beta}$`：`m_{\rm phys}^4/\langle\text{def}\rangle$` = `743, 3064, 1.97\times10^{4}, 8.48\times10^{5}, 7.66\times10^{6}$`（`\beta=1,2,4,6,8$）。**

**`[C]$ ⇒ 递增 `10^{4}\times$ ⇒ **也**不是 `\beta$`-无关。**

**`[T]$ ⇒ 正确的组合是 `m_{\rm phys}^4/\langle\text{RG-inv}\rangle$` ⇒ 未算（需要 `\beta(g)/2g$` 的格点值）。**

---

## §5 `[T]$ 本轮的地位**

**`[C]$ ① 裸凝聚检验（`[C]`，`30` 个数量级）；**
**`[T]$ ② `(SGL)` 是隙的重述（`[T]`，`:602`）；**
**`[T]$ ③ 正确读法 = RG-不变凝聚（`[T]`）；**
**`[T]$ ④ 裸检验无效（`[T]`）。**

**`[T]$ ⇒ 本文件**修正**了 `(SGL)$ 的读法，并**否定**了自己上一段的检验（诚实自纠）。**

---

## §6 `[T]$ 下一个具体靶**

**`[T]$ ① `\langle\frac{\beta(g)}{2g}\frac14\mathrm{tr}F^2\rangle$` 的格点值：`\beta(g)/2g$` 的符号与大小。**

**`[T]$ ② 若 `\beta(g)/2g<0$`（渐近自由），则该凝聚**负** ⇒ `(SGL)$ 的右侧为负 ⇒ `(SGL)$ **平凡**（`m^4\ge$`负）。**

**`[T]$ ③ ⇒ `(SGL)$ 的**非平凡**读法需 `\kappa<0$` ⇒ `m^4\ge\kappa\langle\ldots\rangle$` with `\kappa<0$` 和 `\langle\ldots\rangle<0$` ⇒ 右侧正。**

**`[U]$ ①②③ 未做。**

---

## §7 状态**

| 件 | 判 |
|---|---|
裸凝聚检验 | **`[C]`（`30` 个数量级）** |
`(SGL)$ = 隙的重述 | **`[T]`** |
正确读法 = RG-不变 | **`[T]`** |
裸检验 | **`[T]` 无效（自纠）** |
RG-不变检验 | **`[U]`** |
| 后台作业 `pwsh-06960aa545cb4755` | **运行中** |
