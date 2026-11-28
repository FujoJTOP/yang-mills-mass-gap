> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 152 轮 · 2026-11-28
> 状态: `[T]`（更正 + 正确算符） · 前置: `docs/CHI-UNIFIES-GAP-AND-NONTRIVIALITY.md`、`docs/SUBPROGRAM-PROGRAM-FINAL-STATE.md`、`docs/S3-CHAIN-NEEDS-NONTRIVIALITY-NOT-AREALAW.md`
> 若本文件推翻了某结论：**更正** 第 137/151 轮把 `O$` 当作抽象算符、并（151 轮）以 plaquette 为例的做法

---

# ⚠️ Plaquette **不能**证明非平凡：它的连通关联以 `a^{16}$` 消失

---

## §1 展开（`[T]`）

$$U_p\ =\ \exp\big(i\,a^{2}F+\cdots\big)\qquad\Longrightarrow\qquad {\rm tr}\,U_p\ =\ N-\frac{a^{4}}{2}{\rm tr}\,F^{2}+O(a^{6})$$

**数值核验（`SU(2)`、常数场；`mem_guard`、`peak=0MB`、`verdict=OK`）：**

| `a^{2}|F|$` | `{\rm tr}\,U_p$` | `2-\frac{(a^{2}|F|)^{2}}{4}$` | **差** |
|---|---|---|---|
`0.30$` | `1.9775421559$` | `1.9775000000$` | `4.216\times10^{-5}$` |
`0.10$` | `1.9975005208$` | `1.9975000000$` | `5.208\times10^{-7}$` |
`0.03$` | `1.9997750042$` | `1.9997750000$` | `4.219\times10^{-9}$` |

$$\boxed{\ \textbf{⇒ }{\rm tr}\,U_p=N-\frac{a^{4}}{2}{\rm tr}\,F^{2}+O(a^{6})\ \textbf{确认}\ \checkmark\ }$$

---

## §2 连通关联的幂次（`[T]`）

**`{\rm tr}\,F^{2}$` 的量纲是 `[mass]^{4}$`；格点单位下 `{\rm tr}F^{2}\big|_{\rm lat}=a^{4}{\rm tr}F^{2}\big|_{\rm phys}$。**

$$O-\langle O\rangle\ =\ -\frac{a^{4}}{2}\Big({\rm tr}F^{2}\big|_{\rm lat}-\langle\cdot\rangle\Big)\ =\ -\frac{a^{8}}{2}\Big({\rm tr}F^{2}\big|_{\rm phys}-\langle\cdot\rangle\Big)$$

$$\Longrightarrow\qquad {\rm Var}(O)_a\ =\ \frac{a^{16}}{4}\,{\rm Var}\big({\rm tr}F^{2}\big)_{\rm phys}$$

$$\Longrightarrow\qquad \chi_{\rm lat}\ =\ \sum_x C(x)\ =\ \frac{a^{16}}{4}\cdot a^{-4}\chi_{F^{2},\rm phys}\ =\ \frac{a^{12}}{4}\chi_{F^{2},\rm phys}$$

$$\boxed{\ \chi_{\rm phys}^{(\textbf{plaq})}\ =\ a^{4}\chi_{\rm lat}\ =\ \frac{a^{16}}{4}\,\chi_{F^{2},\rm phys}\ \longrightarrow\ 0\ }$$

---

## §3 ⇒ plaquette **不能**证明非平凡（`[T]`）

**即使连续极限**非平凡**（即 `\chi_{F^{2},\rm phys}\in(0,\infty)$`），**

$$\chi_{\rm phys}^{(\rm plaq)}\ \sim\ a^{16}\ \longrightarrow\ 0$$

$$\boxed{\ \textbf{⇒ 「}\chi_{\rm phys}\gt0\textbf{」用 plaquette 检不出来 —— 它在 }a\to0\ \textbf{时有 }A_a=\sum_n|\langle\Omega|O|n\rangle|^{2}\to0\ }$$

---

## §4 正确算符（`[T]`）

$$\boxed{\ O_{\rm phys}\ :=\ \frac{N-{\rm tr}\,U_p}{a^{4}/2}\ \xrightarrow[a\to0]{}\ {\rm tr}\,F^{2}\ }$$

**它的连通关联：**

$$\chi_{\rm phys}^{(F^{2})}\ =\ \int d^{4}x\,\big\langle{\rm tr}F^{2}(0)\,{\rm tr}F^{2}(x)\big\rangle_c\ =\ O(1)\quad(\textbf{若理论非平凡})$$

**⇒ **链上的 `S7$`（非平凡性）必须用 `tr F^{2}$`（或 smeared / blocked 算符），不能用裸 plaquette。**

---

## §5 ⚠️ 更正我第 137/151 轮的表述

| 轮 | 原表述 | 更正 |
|---|---|---|
**137** | **`\chi=\sum_x\langle O(0)O(x)\rangle_c$`、`\chi\in(0,\infty)\iff$` 隙 + 非平凡** | **公式本身对**（对**任意**算符 `O$`）；**但要指定 `O$` 必须是**连续极限下存活**的算符** |
**151** | **以 plaquette 为例（`O={\rm Re}\,{\rm tr}\,U_p$`）** | **⚠️ 这个例子**错**了：plaquette 的 `\chi_{\rm phys}\sim a^{16}\to0$`** |
**151** | **「`\chi_{\rm lat}\ge{\rm Var}(O)_a\sim a^{8}$` ⇒ `a^{4}\chi_{\rm lat}\sim a^{12}$」** | **⚠️ 幂次还差一档：正确是 `a^{16}$`（因 `{\rm tr}F^{2}$` 自身有 `a^{4}$` 的格点幂）** |

$$\boxed{\ \textbf{⇒ 结论（}\chi_{\rm phys}\gt0\textbf{）不变，但「用哪个算符」是必须钉死的一步}\ }$$

**⇒ 这正是 §9.2.0（「方案/约定是否钉死」）本该抓的情形：**「`O$`」不是一个良定义的靶，必须指定。**

---

## §6 这对链的影响（`[T]`）

**`clay/MANIFEST.md` §1 的链式 `Clay ⟸ (H-UV) ∧ (I3f)$` 里，非平凡性由 `(I3f)$` 的 `C'\lt\infty$` 侧承载。**

**`(I3f)$` 用的是 `m/\sqrt\sigma$` —— **不涉及选算符** ⇒ **链不受本更正影响** ✓**

**⚠️ 但若把 `(I3f)$` 换成「`\chi_{\rm phys}\gt0$`」（本分叉第 137 轮建议的最弱形式），则**必须**声明算符。**

$$\boxed{\ \textbf{⇒ 建议的表述}:\quad \chi_{\rm phys}(F^{2})\ \in\ (0,\infty)\ }$$

---

## §7 状态

| 件 | 判 |
|---|---|
**`{\rm tr}U_p=N-\frac{a^{4}}{2}{\rm tr}F^{2}+O(a^{6})$** | **`[T]`（数值）** |
**plaquette 的 `\chi_{\rm phys}\sim a^{16}\to0$** | **`[T]`** |
**plaquette 不能证明非平凡** | **`[T]`** |
**正确算符 `O_{\rm phys}=(N-{\rm tr}U_p)/(a^{4}/2)\to{\rm tr}F^{2}$** | **`[T]`** |
**`\chi_{\rm phys}(F^{2})\in(0,\infty)$ 是正确的最弱靶** | **`[T]`** |
**我第 137/151 轮的算符选择** | **更正（公式对、例子错）** |
**链本身（用 `(I3f)$`）不受影响** | **`[T]`** |

---

## §8 一句话

$$\boxed{\ \textbf{plaquette 的连通关联以 }a^{16}\textbf{ 消失} \Longrightarrow \textbf{它不能证非平凡};\quad \textbf{正确算符是 }{\rm tr}F^{2}\ }$$
