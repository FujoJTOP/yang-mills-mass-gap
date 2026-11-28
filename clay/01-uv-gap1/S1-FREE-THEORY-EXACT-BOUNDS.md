> goal `goal-83274130-7261-4148-a4ab-ba57fb131c0a` · 第 125 轮 · 2026-11-28
> 状态: `[T]`（自由理论，显式上下界） · 前置: `docs/FORK3-DELIVERABLE-UV-COMPACTNESS.md` §B.1、`docs/S2-HUV2-STRICTLY-STRONGER.md`
> 若本文件推翻了某结论：无（新增）

---

# (S1) 自由理论的 `(H-UV)₁` 是**纯运动学**的 —— 显式界 `0.7231 ≤ c_art ≤ 1`（`[T]`）

---

## §1 主定理（`[T]`）

$$\boxed{\ \textbf{自由理论}:\qquad \frac{3\big(\frac{\pi^{2}}{4}-1\big)}{\big(\frac{\pi}{2}\big)^{4}}\ =\ 0.723087055483205\ldots\ \le\ c_{\rm art}(a,p)\ \le\ 1\qquad\forall a\gt0,\ \forall p\in{\rm BZ}\ }$$

$$\boxed{\ \Longrightarrow\qquad \sup_{a\gt0}\big|c_{\rm art}(a)\big|\ =\ 1\qquad(\textbf{自由理论，}a\textbf{-无关的精确值})\ }$$

**两个界都是**最优**的：上界 `1` 在 `ap\to0` 达到；下界在 `ap_\mu=\pi`（BZ 角）达到。**

---

## §2 关键结构事实：`c_art` 只依赖 `q=ap`

### 2.1 量纲

$$c_{\rm art}(a,p)=\frac{A}{-\frac{a^{2}}{12}\sum_\mu p_\mu^{4}},\qquad A=\widehat p^{\,2}(p)-p^{2}$$

**代入 `q:=ap`（无量纲）：**

$$\widehat p^{\,2}=\frac{4}{a^{2}}\sum_\mu\sin^{2}\frac{q_\mu}{2},\qquad p^{2}=\frac{1}{a^{2}}\sum_\mu q_\mu^{2},\qquad \sum_\mu p_\mu^{4}=\frac{1}{a^{4}}\sum_\mu q_\mu^{4}$$

**⇒ `a^{2}` 全部抵消：**

$$\boxed{\ c_{\rm art}(a,p)\ =\ -12\,\frac{4\sum_\mu\sin^{2}\frac{q_\mu}{2}-\sum_\mu q_\mu^{2}}{\sum_\mu q_\mu^{4}}\ =\ F(aq)\ }$$

**⇒ **`a`-无关**（`p=0` 处两边为零，取极限给 `+1`）。**

$$\boxed{\ \sup_{a}\big|c_{\rm art}(a)\big|\ =\ \sup_{q}\big|F(q)\big|\qquad(\textbf{纯运动学，无动力学})\ }$$

### 2.2 化成「加权平均」

**令 `s_\mu:=q_\mu/2\in[-\frac\pi2,\frac\pi2]`、`D(t):=t^{2}-\sin^{2}t\ \ge0$`：**

$$\boxed{\ F\ =\ 3\,\frac{\sum_\mu D(s_\mu)}{\sum_\mu s_\mu^{4}} \ =\ \frac{\sum_\mu s_\mu^{4}\,r(s_\mu)}{\sum_\mu s_\mu^{4}},\qquad r(t):=\frac{3D(t)}{t^{4}}\ }$$

$$\boxed{\ \textbf{⇒ }F\ \textbf{是 }r\ \textbf{以 }s_\mu^{4}\ \textbf{为权的加权平均} \Longrightarrow\quad \min_{t}r\ \le\ F\ \le\ \max_{t}r\ }$$

**⇒ 定理化为**两条一元不等式**。**

---

## §3 两条一元不等式（`[T]`）

### 3.1 上界：`3D(t) ≤ t^{4}` on `t∈[0,\frac\pi2]`

**令 `g(t):=\sin^{2}t-t^{2}+\frac{t^{4}}{3}$`（即 `\frac{t^{4}-3D(t)}{3}$`）。**

$$g(0)=0,\qquad g''''(t)=8-8\cos2t\ \ge\ 0$$

$$\Longrightarrow\quad g'''\ \ge\ g'''(0)=0\quad\Longrightarrow\quad g''\ \ge\ 0\quad\Longrightarrow\quad g'\ \ge\ 0\quad\Longrightarrow\quad \boxed{\ g\ \ge\ 0\ }$$

**（逐阶用「导函数非负 ⇒ 原函数自零点起非负」。）**

**⇒ `3D(t)\le t^{4}` ⇒ `r(t)\le 1` ⇒ `F\le1` ✓**

**⚠️ 这个证明对**一切** `t\gt0` 成立（不需要 `t\le\frac\pi2`）。**

### 3.2 下界：`r` 在 `(0,\frac\pi2]` 上**严格减**

$$r'(t)\le 0\iff h(t):=4\big(t^{2}-\sin^{2}t\big)-t\big(2t-\sin2t\big)\ \ge\ 0$$

$$h(0)=0,\qquad h''(t)=8\sin t\,\big(\sin t-t\cos t\big)=8\sin t\cos t\,\big(\tan t-t\big)\ \ge\ 0$$

**（`\tan t\ge t$` 在 `(0,\frac\pi2)$` 上是标准的。）**

$$\Longrightarrow\quad h'\ \ge\ h'(0)=0\quad\Longrightarrow\quad \boxed{\ h\ \ge\ 0\ }\quad\Longrightarrow\quad r'\ \le\ 0$$

$$\boxed{\ \Longrightarrow\qquad r(t)\ \ge\ r\Big(\frac\pi2\Big)\ =\ \frac{3\big(\frac{\pi^{2}}{4}-1\big)}{\big(\frac{\pi}{2}\big)^{4}}\qquad\forall t\in\Big(0,\frac\pi2\Big]\ }$$

**⇒ `F\ge r(\frac\pi2)` ✓**

### 3.3 端点值

$$r(0^{+})=\lim_{t\to0}\frac{3(t^{2}-\sin^{2}t)}{t^{4}}=3\cdot\frac13=1\qquad\Big(\textbf{用 }\sin^{2}t=t^{2}-\frac{t^{4}}{3}+\frac{2t^{6}}{45}-\cdots\Big)$$

$$r\Big(\frac\pi2\Big)=\frac{3\big(\frac{\pi^{2}}{4}-1\big)}{\big(\frac{\pi}{2}\big)^{4}}=0.723087055483205\ldots$$

---

## §4 数值核验（`[T]`，`mem_guard`、`EST PEAK 0.02–0.3 GB`、`peak=62MB`、`verdict=OK`）

| 检查 | 结果 |
|---|---|
**`g(t)\ge0`（`400001$` 点）** | **`\min g=-4.2\times10^{-24}`（机器零）✓** |
**`h(t)\ge0`** | **`\min h=-6.4\times10^{-23}`（机器零）✓** |
**`h''(t)\ge0`** | **`\min h''=0$` ✓** |
**`c_art$` 在 BZ 上的范围（`25^{4}$` 点、`a=0.5,1,2,5$`）** | **全部 `[0.7230870555,\ 1.0000000000]$` ✓（`a`-无关）** |
**角点解析值** | **`0.723087055483$` ✓** |

**⚠️ 一个数值陷阱**：`t$` 很小时 `t^{2}-\sin^{2}t$` 是 `O(t^{4})$` 而两项各 `O(t^{2})$` ⇒ **双精度在 `t\lesssim10^{-5}$` 处给 `0/0$`**（`r(10^{-9})$` 打印成 `0.0$`）⇒ **端点值必须用解析极限**（`r(0^{+})=1$`）。

---

## §5 状态

| 件 | 判 |
|---|---|
**`c_art` 只依赖 `ap$`（`a`-无关）** | **`[T]$`** |
**`F=$` `r$` 的 `s^{4}$`-加权平均** | **`[T]$`** |
**上界 `3D\le t^{4}$**` | **`[T]$`（`g''''\ge0$）** |
**下界 `r$` 递减** | **`[T]$（`h''\ge0$）** |
**`0.7231\le c_{\rm art}\le1$`（自由理论）** | **`[T]$`** |
**`\sup_a|c_{\rm art}|=1$`（自由理论）** | **`[T]$`** |
**⚠️ 相互作用理论的同一界** | **`[U]$`（本轮**未**触及）** |

---

## §6 这对 (S1) 意味着什么

$$\boxed{\ \textbf{自由部分已完全解决：}c_{\rm art}\in[0.7231,1]\ \textbf{且 }a\textbf{-无关};\ \textbf{剩下的只有**圈修正**}\ }$$

**⇒ `(H-UV)₁$` 可写成**

$$c_{\rm art}^{\rm full}(a)=F(aq)\Big(1+\sum_{n\ge1}c_n\,g^{2n}\Big)$$

**⇒ `\sup_a|c_{\rm art}^{\rm full}|<\infty$` 只剩「圈修正的系数 `c_n$` 是否有界」——这正是分叉 3 的「渐近级数最优截断」问题。**

**⇒ 本分叉的贡献：**把 `(H-UV)₁$` 的**运动学部分彻底消掉**（给出精确的、`a`-无关的 `[0.7231,1]$`），使剩余问题纯粹是动力学的。**

---

## §7 一句话

$$\boxed{\ \textbf{自由理论的 }(H-UV)_1\ \textbf{是纯运动学的，精确界 }[0.7230870555,\,1],\ \textbf{与 }a\ \textbf{无关}\ }$$
