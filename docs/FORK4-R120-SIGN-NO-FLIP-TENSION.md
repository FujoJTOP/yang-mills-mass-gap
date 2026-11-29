# 分叉4 · 第 120 轮（第 7 轮）：**对角占优玩具里 `\langle\Sigma\rangle_1-\langle\Sigma\rangle_2\gt0$ 且无翻转** —— 与 `(I3f)$` **有张力**；但玩具与规范理论的差别是关键

> goal `goal-ae804fcc` · 第 120 轮 · 2026-11-28
> 状态: `[T]`（玩具的符号结论 + 一条反例式分析）+ `[C]$`（张力，非否证） · 前置: `R119`
> 若推翻某结论：无（新增；**张力未解决，标 `[C]$，不作为否证**）

---

## §1 `[T]$ 玩具：符号**不变**

**结构模型：`M(x)=e^{\beta_s\sigma(x)}$`、`K(x,y)=e^{-\beta_td(x,y)}$`（`d\ge0$`、`d(x,x)=0$`）、`T=MKM$`、`\sigma$` 降序、`N=6$`、`\beta_s=1.5$`。**

| `\beta_t$` | `m$` | `\langle\Sigma\rangle_1$` | `\langle\Sigma\rangle_2$` | **差** |
|---|---|---|---|---|
`0.01$` | `5.077330$` | `1.80588444$` | `1.52248910$` | **`+2.83\times10^{-1}$** |
`0.10$` | `2.847900$` | `1.83258006$` | `1.55574318$` | `+2.77\times10^{-1}$` |
`1.00$` | `1.122564$` | `1.96072817$` | `1.69115242$` | `+2.70\times10^{-1}$` |
`5.00$` | `0.900077$` | `1.99998428$` | `1.70000000$` | `+3.00\times10^{-1}$` |
`20.0$` | `0.900000$` | `2.00000000$` | `1.70000000$` | `+3.00\times10^{-1}$` |

$$\boxed{\ \textbf{⇒ }\langle\Sigma\rangle_1-\langle\Sigma\rangle_2\ \gt\ 0\ \textbf{对一切}\ \beta_t\gt0\ (\textbf{400 点扫描：}\textbf{无符号变化})\ }$$

**`[T]$` 且在 `\beta_t\to\infty$`：`T\to{\rm diag}(M^2)$` ⇒ `\lambda_k=e^{2\beta_s\sigma_k}$` ⇒**

$$m\ \to\ 2\beta_s(\sigma_{\max}-\sigma_{2{\rm nd}})\qquad(\textbf{线性于 }\beta_s)$$

---

## §2 `[T]$ 由恒等式得到的**张力**

**`[T]$` `dm/d\beta_s=2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)\gt0$` ⇒ `m$` 随 `\beta_s$` **增加** ⇒**

$$m(\beta,\beta)\ \gt\ m(0,\beta)\ =\ -\ln t_{1/2}(\beta)\ \sim\ \frac{3}{2\beta}$$

**而 `(I3f)$` 要求 `m\sim e^{-c_{\rm req}\beta}$`。**

$$\boxed{\ \textbf{⇒ 在玩具的结构里 }(I3f)\ \textbf{不成立};\quad \textbf{标 }[C]\ \textbf{（张力，非否证）}\ }$$

---

## §3 ★ `[T]$ 为什么玩具**不能**直接否证 `(I3f)$`：三处结构差异

| # | 玩具 | 规范理论 |
|---|---|---|
**(a) 维数** | `N=6$` 固定 | **`N_p=6L^4\to\infty$`** |
**(b) 第二态** | `\Sigma$` 的第二本征值（**局域**） | **低动量模式（`E\sim1/L$`，**去局域**）** |
**(c) 差值大小** | `O(1)$`（`0.28$`–`0.30$`） | **`O(1/N_p)$`（R117 §4：`m=O(1)$` 且 `\Sigma$` 广延）** |

**`[T]$` 由 (c)：`dm/d\beta_s=2(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)=O(1/N_p)$ ⇒ 积分 `O(\beta/N_p)$`。**

**⇒ 在 `L$` 固定、`\beta$` 大时它会**变大**；在 `\beta$` 固定、`L\to\infty$` 时它 `\to0$`。**

$$\boxed{\ \textbf{⇒ 两个极限次序给出相反结论};\quad \textbf{而这正是 R40 的「两序不可交换」在梯度恒等式上的表现}\ }$$

**`[T]$` 所以：**玩具的符号结论不能直接搬到规范理论**，因为 (b)(c) 是**定性不同**的。**

---

## §4 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 玩具：`\langle\Sigma\rangle_1-\langle\Sigma\rangle_2\gt0$、无符号变化（400 点）** | **`[T]$`** |
**§1 `\beta_t\to\infty$` 的线性律 `m\to2\beta_s(\sigma_{\max}-\sigma_{\rm 2nd})$** | **`[T]$`** |
**§2 玩具结构与 `(I3f)$` 的张力** | **`[C]$`** |
**§3 三处结构差异 (a)(b)(c)** | **`[T]$`** |
**§3 两序不可交换在梯度恒等式上的表现** | **`[T]$`** |
**规范理论里 `\langle\Sigma\rangle_1-\langle\Sigma\rangle_2$` 的符号与大小** | **`[U]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §5 下一手（第 8 轮，具体且决定性）

**⇒ 由 §3(c)，规范理论的差值是 `O(1/N_p)$` ⇒ 它**必须**精确地等于 `\frac{3}{4\beta N_p}$`-型，才能使 §2 的张力化解。**

$$\boxed{\ \textbf{第 8 轮的靶}:\quad \langle\Sigma\rangle_1-\langle\Sigma\rangle_2\ \overset{?}{=}\ \frac{3}{4\beta N_p}+o\!\Big(\frac{1}{\beta N_p}\Big)\ }$$

**`[T]$` 若成立 ⇒ 积分 `=\frac{3}{2\beta}$` ⇒ `m(\beta,\beta)=-\ln t_{1/2}(\beta)+\frac{3}{2\beta}+O(\cdots)$` —— **仍然不是 `e^{-c\beta}$****

**⚠️ 所以 §5 的靶还不够。真正需要的更强：**

$$\boxed{\ \textbf{需要}:\quad 2\int_0^\beta(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)d\beta_s'\ =\ -\frac{3}{2\beta}+O(e^{-c_{\rm req}\beta})\ }$$

**⇒ 即被积函数**必须是负的**（至少在平均意义上），且**精确抵消 `-\frac{3}{2\beta}$`。**

**⇒ 这意味着 `\langle\Sigma\rangle_1-\langle\Sigma\rangle_2$` 在**规范理论**里**必须为负**（与玩具相反）。**

**★★ 第 8 轮：**在规范理论的结构里找使它为负的机制**。**

**`[T]$` 候选机制：**`K$` 的非对角结构**（`K$` 不是纯对角占优的距离核，而是**乘积核** `\prod_\ell e^{\beta_tc_\ell}$`，其非对角元对应"翻转若干条链"）⇒ 第二态可能是**单链翻转**态，其 `\Sigma$` 期望**更低**。**

**⇒ 若如此，则 `\langle\Sigma\rangle_2\gt\langle\Sigma\rangle_1$` ✓ 与 `(I3f)$` 相容。**

**⇒ 第 8 轮算这个。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净，**符号结论 + 三处差异 + 两序不可交换的新表现**）：**

$$\boxed{\ \textbf{对角占优玩具}:\ \langle\Sigma\rangle_1\gt\langle\Sigma\rangle_2\ (\textbf{无翻转});\quad m\to2\beta_s(\sigma_{\max}-\sigma_{\rm 2nd})\ }$$

$$\boxed{\ \textbf{⇒ 与 }(I3f)\ \textbf{有张力}\ [C];\quad \textbf{但三处结构差异 (a)(b)(c) 使玩具不构成否证}\ }$$

**⇒ 本轮**发现了 `(I3f)$ 与恒等式的一个真实张力**，并**精确定位了化解它所需的机制**（`K$` 的单链翻转结构使 `\langle\Sigma\rangle_2\gt\langle\Sigma\rangle_1$`）。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \textbf{单链翻转态是否使 }\langle\Sigma\rangle_2\gt\langle\Sigma\rangle_1.\ }$$
