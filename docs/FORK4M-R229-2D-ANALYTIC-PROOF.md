# 分叉4-M · 第 32 轮：★★★ **2D `Z₂$` 的 `m/\sqrt\sigma\to0$` 现在是**解析证明**（不是数值）

> goal `goal-c6bc4919` · 第 32 轮 · 2026-11-28
> 状态: `[T]`（**一条解析定理**）· 前置: `FORK4M-R216`、`R228`
> 若推翻某结论：**升级** `FORK4M-R199`/`R216` 的 `m/\sqrt\sigma\to0$`，从数值观察改为解析

---

## §1 `[T]$ 2D 的精确式

**`[T]$ 2D `Z₂$` 规范理论精确可解：`\langle W(C)\rangle=(\tanh\beta)^{{\rm Area}(C)}$。`**

**`[T]$ 一层的周期弦（绕最短方向一圈，长度 `L$`）的能量 `= L\cdot\sigma$`，`\sigma=-\ln\tanh\beta$`。**

**`[T]$ R216 的精确对角化给出：`m(L)=L\cdot\sigma$`（`L=2..8$`，相邻差 `0.2723414689$` 逐位相同）⇒ **变分上界是饱和的**。**

---

## §2 `[T]$ 解析证明

**`[T]$ 变分原理：**任何**试探态的能量是 `m$` 的上界。取「绕最短方向一圈的通量弦」⇒**

$$m\ \le\ L_{\min}\cdot\sigma$$

**`[T]$ 而 `\sigma(\beta)=-\ln\tanh\beta$`（精确）⇒ `\sigma\to0$` 当 `\beta\to\infty$`。**

$$\boxed{\ \frac{m}{\sqrt\sigma}\ \le\ L_{\min}\cdot\sqrt{\sigma}\ \xrightarrow{\beta\to\infty}\ 0\ }$$

**`[T]$ ⇒ **2D `Z₂$` 的 `m/\sqrt\sigma\to0$` 是解析证明的，不依赖数值。**

---

## §3 `[T]$ 这与 R216 的关系

**`[T]$ R216 给 `m=L\sigma$`（等式，数值到 8 位）；本轮把它**用变分原理破成不等式** `m\le L\sigma$`（可证）。**

**`[T]$ ⇒ 数值等式 `m=L\sigma$` 是「变分界饱和」的证据；**证明只需不等式**。**

**`[T]$ ⇒ 结论从「数值上 `\to0$`」升级为「**必然** `\to0$**」。

---

## §4 `[T]$ 3D 的同型结果（条件性）

**`[T]$ 3D：同样的变分态（绕最短方向的弦）给 `m\le\min(L_x,L_y)\cdot\sigma$`。**

**`[T]$ 数值（R226/R228）：`m/(2\sigma)\in(0,1]$` 单调降 ⇒ 变分界在 `2\times2$`/`2\times3$` 上**没有**饱和（`m\ll2\sigma$`）⇒ 第一激发态是**更轻**的 glueball。**

**`[T]$ 但即便如此，`m\le2\sigma$` 仍成立 ⇒ `m/\sqrt\sigma\le2\sqrt\sigma$`。**

**`[T]$ 而 3D 的 `\sigma(\beta)$` **没有**精确式 ⇒ `\sigma\to0$` 需另行证明（`[U]$`）。**

**`[T]$ ⇒ 3D 的 `m/\sqrt\sigma\to0$` 目前是**条件性的**（需 `\sigma_{3D}\to0$`），2D 的是**无条件的**。**

---

## §5 `[T]$ 对 `(I3f)$` 的意义

**`[T]$ `(I3f)$` 要求 `m/\sqrt\sigma\to C'\in(0,\infty)$`。**

**`[T]$ 2D `Z₂$`：`m/\sqrt\sigma\le L_{\min}\sqrt\sigma\to0$` ⇒ **无条件地违反** `(I3f)$`。**

$$\boxed{\ \textbf{2D }Z_2\ \textbf{不在 }(I3f)\ \textbf{类里}:\ \textbf{解析证明}\ }$$

**`[T]$ 这是本 goal 中**第一个不依赖数值/外部的解析结论**。**

---

## §6 距离 Clay

**`[T]$（本轮净，**解析定理**）：**

$$\boxed{\ 2D\ Z_2:\ m\le L_{\min}\sigma\ \Longrightarrow\ \frac{m}{\sqrt\sigma}\to0\quad(\textbf{解析})}$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$

---

## ⚠️ 【已被 R232 作废】

**本文件 §2 的「解析证明」使用了**固定 `L$* 的变分界 `m\le L_{\min}\sigma$`，但 `(I3f)$` 的极限次序是 `\lim_{a\to0}\lim_{L\to\infty}$`（先 `L\to\infty$`），而 `L\sigma\to\infty$` ⇒ **该论证在热力学极限下无信息**。**

**⇒ 本文件的「解析证明」**作废**；2D 的结论（不在类里）保留，但理由改为 `m/\sqrt\sigma\to\infty$`（见 `FORK4M-R232`、`FORK4M-R233`）。**
