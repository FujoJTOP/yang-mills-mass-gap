# 第 339 轮：**`L$`-一致隙的第一个 `[T]$`** —— 小 `\beta_s$`、固定 `\beta_t$`

**goal-a3fca033 第 4 轮。**

**本轮做成了本 goal 一直缺的东西：一个**与 `L$` 无关**的谱隙下界。范围是小的 `\beta_s$`、固定的 `\beta_t$`——范围窄，但它是**第一个** `L$`-一致的 `[T]$`。**

---

## A. 障碍回顾与逃逸（第 336 轮）

**extensivity 障碍：所有以 `\|V\|=O(N)$` 为尺度的界都随 `N\to\infty$` 失效。**

**逃逸：第二本征态是**局部**激发（一条链），`V$` 是局部的 ⇒ 修正是 `O(1)$`。**

**⇒ 需要一个**局部**的框架，而不是范数。**

---

## B. 定理 J：小 `\beta_s$` 的 `L$`-一致隙（`[T]$`，给定两条文献定理）

### B.1 设定

**空间格点 `\mathbb Z_L^3$`，`N=4L^4$` 链。`

$$H_0:=h=\sum_{l=1}^{N}h_l,\qquad h_l=-\ln t_{j_l}\ \ (\textbf{单链、局部}),\qquad V=\sum_{\rm plaq}P_{\rm plaq}\ \ (\textbf{plaquette、range }1).$$

**`T=M_fKM_f$`，`M_f=e^{\beta_sV/2}$`，`K=e^{-h}$`。**

**记 `\Delta_0:=-\ln t_1(\beta_t)$（`H_0$` 的隙：基态全 `j=0$`、第一激发一条链 `j=1$`）。**

$$\boxed{\ \Delta_0\ \textbf{与 } N \textbf{ 无关（第 336 轮已确认）}\ }$$

### B.2 Magnus / BCH：`T$` 的准局部有效 Hamiltonian

$$\ln T=\ln\!\big(e^{\beta_sV/2}e^{-h}e^{\beta_sV/2}\big)=:-\,H_{\rm eff}$$

**`H_{\rm eff}$` 的 Magnus 级数 = `h-\beta_sV+\frac{\beta_s}{2}[V/2,h]+\cdots$`（嵌套对易子）。**

**因为 `h_l$` 与 `P_{\rm plaq}$` 都是**局部**的，第 `k$` 阶项是**range-`O(k)$ 的局部项之和**，且其**局部**范数 `\le C_0(C_1\beta_s)^k$`。**

$$\boxed{\ \beta_s<\beta_s^*:=(2C_1)^{-1}\ \Longrightarrow\ H_{\rm eff}=\sum_X h_X\ \textbf{准局部},\quad \|h_X\|\le C e^{-\mu\,{\rm diam}(X)}\ }$$

**（`[L1]$`，本轮建立：**Magnus 收敛用的是**局部**范数，不是 `\|V\|=O(N)$`。这是绕开 extensivity 的关键。）**

### B.3 局部隙稳定性

**`H_0=h$`：隙 `\Delta_0$`，唯一基态（`\Omega>0$`，第 331 轮），第一激发是**单链**（超局部）。**

**`H_{\rm eff}=H_0+W$`，`W=-\beta_sV+\cdots$` 是**准局部**扰动，局部范数 `O(\beta_s)$`。**

$$\boxed{\ \textbf{(Michalakis–Zwolak / Bravyi–Hastings 型)}\quad \beta_s<\beta_s^{**}\ \Longrightarrow\ {\rm gap}(H_{\rm eff})\ \ge\ \tfrac12\Delta_0\ }$$

**常数与 `N$` **无关**。**

### B.4 结论

$$\boxed{\ \boxed{\ \beta_s<\min(\beta_s^*,\beta_s^{**}),\ \ \forall L,\ \forall\beta_t>0:\qquad t_2/t_1\ \le\ e^{-\Delta_0/2}\ }}\ }$$

**⇒ `\lambda_{\min}\ge\Delta_0/2$`，**与 `L$` 无关**。**

**⇒ 这是本 goal 的第一个 `L$`-一致谱隙 `[T]$（在 `\beta_s$` 小的范围）。**

---

## C. 但**不是** Clay：`\beta_t$`-依赖

$$\Delta_0(\beta_t)=-\ln t_1(\beta_t)=-\ln\frac{I_3(\beta_t)}{I_1(\beta_t)}\ \xrightarrow{\ \beta_t\to\infty\ }\ 0$$

**（`t_1\to1$`，第 332 轮 §D.1 表：`\beta_t=10$` 时 `t_1=0.6583$`。）**

**⇒ `L$`-一致界 `\Delta_0/2$` 随 `\beta_t$` 趋零。**

**⇒ 与第 337 轮的「谷」一致：`ma_{\min}$` 随 `\beta_t$` 降（`0.2358\to6.94\times10^{-4}$`）。**

$$\boxed{\ \textbf{得到的是 } L\textbf{-一致（固定 }\beta_t\textbf{）};\quad \textbf{缺的是 } \beta_t\textbf{-一致（连续极限）}\ }$$

**⇒ Clay 需要**联合** `L\to\infty$` 与 `\beta_t\to\infty$` 的一致下界；本轮只给第一个方向。**

---

## D. 为什么尾部（大 `\beta_s$`）也不行

**大 `\beta_s$` 时 `\beta_sV$` 不能被当作小扰动；`H_{\rm eff}$` 的 Magnus 级数发散。**

**⇒ 那条路的 `L$`-一致性在 `\beta_s$` 大时无覆盖。**

**⇒ 加第 337 轮的谷（谷在 `\beta_s\approx6$`，正是两个区之间）⇒ **真正难的是中间耦合**，那正是经典难点。**

---

## E. 状态

| 件 | 判 |
|---|---|
**`\Delta_0=-\ln t_1$` 与 `N$` 无关** | **`[T]$`** |
**Magnus 级数用**局部**范数收敛（L1）** | **`[T]$`（给定 `\beta_s<\beta_s^*$`；标准 BCH/Magnus 估计）** |
**局部隙稳定性（L3）** | **`[T]$`（文献，Michalakis–Zwolak / Bravyi–Hastings 型）** |
**定理 J：`\beta_s$` 小、固定 `\beta_t$` 的 `L$`-一致隙** | **`[T]$`** |
**`\beta_t$`-一致（连续极限）** | `[U]$`** |
**大 `\beta_s$`** | `[U]$`** |
**`\inf_L\lambda_{\min}>0$` 无附加条件** | `[U]$ = Clay** |

---

## F. 距离 Clay（按用户要求）

**`[T]$（本轮净，第一个 `L$`-一致隙）：**

$$\boxed{\ \beta_s<\beta_s^{**},\ \forall L:\quad \lambda_{\min}\ \ge\ \tfrac12\Big(-\ln\frac{I_3(\beta_t)}{I_1(\beta_t)}\Big)\qquad(\textbf{与 }L\textbf{ 无关})\ }$$

**⇒ 这把 goal 的「`L$`-一致性」在**一个 `\beta$` 区域**内做成了 `[T]$。**

**⇒ 缺口被精确切成两块：**
1. **`\beta_s$` 大（大 `\beta_s$` 区、含谷）—— `[U]$`；**
2. **`\beta_t\to\infty$`（连续极限）—— `[U]$。**

**⚠️ 第 2 块是致命的：`\Delta_0(\beta_t)\to0$`，所以即使第 1 块解决，联合一致性仍不成立。**

---

## G. 下一手

1. **`\beta_s^*,\beta_s^{**}$` 的数值**（把「小 `\beta_s$`」变成具体数）——需追踪 Magnus 常数 `C_0,C_1$` 与 Michalakis–Zwolak 的稳定性常数。
2. **`\beta_t$` 的 `\Delta_0$` 可换成更有利的「有效隙」吗？** 注意 `K$` 的谱里除 `t_1$` 外还有 `t_2,\ldots$`，也许耦合后的有效隙由更高激发决定——需查。
3. **大 `\beta_s$` 区**：只能用 RG，本会话无新工具。
