# 分叉4-Q · R216（第 1 轮）：**`\widetilde T$` 的显式形式** —— `M_f$` 被基态吸收；`P$` 的联合测度对称

> goal `goal-1c1e1c7c`（分叉4-Q）· 第 1 轮 · 2026-11-28
> 状态: `[T]`（**交付项 1 + 两个结构性发现**）· 前置: `FORK4P-R215`
> 若本文件推翻了某结论：无

---

## §1 `[T]$ 设定

**`[T]$ `T=M_fKM_f$`，`M_f=e^{\beta_s\Sigma}$`（对角）、`K(g,g')=\prod_\ell e^{\beta_tc_\ell}$`（对称乘积核）。**

**`[T]$ 记 `\psi:=\varphi_1/M_f$`（「约化基态」）。则 `T\varphi_1=\lambda_1\varphi_1$` 等价于**

$$\int K(g,g')\,M_f(g')^{2}\,\psi(g')\,dg'\ =\ \lambda_1\,\psi(g)\qquad\Longleftrightarrow\qquad (KM_f^2)\psi=\lambda_1\psi$$

**`[T]$ ⇒ `{\rm spec}(T)={\rm spec}(KM_f^2)$`、`\psi$` 是 `KM_f^2$` 的**正基态**。**

$$\boxed{\ \textbf{⇒ 乘子 }M_f\ \textbf{在基态变换中被完全吸收进 }\psi }$$

---

## §2 `[T]$ `\widetilde T$` 与 Markov 核 `P$` 的显式形式

**`[T]$ `\widetilde T(g,g')=T(g,g')\varphi_1(g')/\varphi_1(g)$`；`P:=\widetilde T/\lambda_1$`。**

**`[T]$ 代 `T=M_fKM_f$`、`\varphi_1=M_f\psi$`：**

$$P(g,g')\ =\ \frac{K(g,g')\,M_f(g')^{2}\,\psi(g')}{\lambda_1\,\psi(g)}$$

**`[T]$ `P\mathbf 1=\mathbf 1$`（行和）且 `P$` 在 `L^2(\pi)$`（`\pi\propto\varphi_1^2=M_f^2\psi^2$`）上自伴。**

---

## §3 ★★★ `[T]$ 联合测度对称（关键结构）

**`[T]$**

$$P(g,g')\,d\pi(g)\,dg'\ =\ \frac{K(g,g')M_f(g)^2M_f(g')^2\,\psi(g)\psi(g')}{\lambda_1 Z}\,dg\,dg'$$

**`[T]$ 右端在 `g\leftrightarrow g'$` 下**对称**（`K$` 对称、`M_f$` 对角、`\psi$` 标量）⇒**

$$\boxed{\ E_P(f,f)=\frac{1}{2\lambda_1Z}\iint(f(g)-f(g'))^2\,K(g,g')\,M_f(g)^2M_f(g')^2\,\psi(g)\psi(g')\,dg\,dg'\ }$$

**`[T]$ 这是**显式的** Dirichlet 形式，无隐含量。**

---

## §4 ★★★ `[T]$ 一个必须记录的结构差异

**`[T]$ `E_{\rm goal}$` 的测度是 `\pi_{\rm goal}\propto e^{2\beta_s\Sigma}=M_f^2$`（R204/R207 用的）。**

**`[T]$ 而 `E_T$` 的测度是 `\pi\propto\varphi_1^2=M_f^2\psi^2$`。**

$$\boxed{\ \pi\ =\ \pi_{\rm goal}\cdot\frac{\psi^2}{\langle\psi^2\rangle_{\pi_{\rm goal}}}\qquad(\textbf{不是同一个测度})\ }$$

**`[T]$ `\beta_s=0$`：`\psi=$` 常数 ⇒ `\pi=\pi_{\rm goal}$` ✓（一致）。**

**`[T]$ `\beta_s\gt0$`：`\psi$` 非平凡 ⇒ 两个测度**不同**。**

**`[T]$ ⇒ 目标的不等式 `E_T\le c\,E_{\rm goal}$` **不能**由「同一测度下两个形式的比较」得到；必须先处理 `\pi$` 与 `\pi_{\rm goal}$` 的 Radon–Nikodym 导数 `\psi^2/\langle\psi^2\rangle$`。**

---

## §5 `[T]$ `\beta_s=0$` 的完整情形（对照）

**`[T]$ `\beta_s=0$`：`M_f=1$`、`\psi=$` 常数 ⇒ `P=K/\lambda_1$`（纯乘积核）⇒**

$$E_P(f,f)=\frac{1}{2\lambda_1}\iint(f-f')^2K(g,g')dgdg'=\frac{1}{2\lambda_1}\sum_\ell\iint(f-f')^2\prod_{\ell'}k_{\ell'}\,dg\,dg'$$

**`[T]$ 对乘积核，`\iint(f-f')^2\prod k = 2\sum_\ell\int|f-P_\ell f|^2\prod k$`（逐坐标展开）⇒ `E_P\le\frac1{\lambda_1}\sum_\ell E_\ell$` ⇒ `c=1/\lambda_1$`。**

**`[T]$ ⇒ `\beta_s=0$` 时 `c(L)=1/\lambda_1$`，**与 `L$` 无关** ✓（`K$` 的 `\lambda_1=\lambda_0(k)^N$`，但 `E_P$` 也按 `N$` 缩放 ⇒ 比值 `L$`-无关）。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1 `\psi=\varphi_1/M_f$`、`(KM_f^2)\psi=\lambda_1\psi$`、`{\rm spec}(T)={\rm spec}(KM_f^2)$`** | **`[T]`** |
**§2 `P$` 的显式形式** | **`[T]`** |
**§3 `E_P$` 的显式积分形式（联测度对称）** | **`[T]`** |
**§4 `\pi=M_f^2\psi^2\ne M_f^2=\pi_{\rm goal}$`** | **`[T]`** |
**§5 `\beta_s=0$` 时 `c=1/\lambda_1$`、`L$`-无关** | **`[T]`** |
**§4 一般情形 `E_T\le cE_{\rm goal}$** | **`[U]`** |

---

## §7 下一手

**`[T]$ §4 表明必须引入 Radon–Nikodym 权重 `w=\psi^2/\langle\psi^2\rangle$`。**

**`[T]$ 两条路：(i) 证 `w$` 有正下界与有限上界（`\psi$` 的 Harnack 型不等式）；(ii) 或把 `E_{\rm goal}$` 换成 `\pi$` 下的单链形式（重跑 R207 的鞅定理，测度换成 `\pi$`）—— 后者更干净。**
