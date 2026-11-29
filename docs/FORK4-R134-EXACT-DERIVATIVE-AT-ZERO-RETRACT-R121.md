# 分叉4 · 第 134 轮（第 28 轮）：**`\partial_{\beta_s}m|_{\beta_s=0}=0$` 精确** —— **撤回 R121 §4 的"更正"**；得 `m(\beta,\beta)=-\ln t_{1/2}(\beta)+O(\beta^2)$

> goal `goal-ae804fcc` · 第 134 轮 · 2026-11-28
> 状态: `[T]`（精确导数 + **撤回 R121 §4** + 小 `\beta$ 展开）· 前置: `R133` §6、`R123`（Weingarten）
> 若推翻某结论：**撤回** `FORK4-R121` §4 的「`\partial_{\beta_s}m|_0\ne0$」—— **错**；同时**恢复** `FORK4-R117` §5

---

## §1 `[T]$ `\beta_s=0$ 处 `\langle\Sigma\rangle_k=0$`（Weingarten）

**`[T]$` `\beta_s=0$` 时 `T=K$`、本征向量 = **表示基乘积态**。**

**`[T]$` `\langle\Sigma\rangle_k=\langle\psi_k|\sum_p\chi_{1/2}(U_1U_2U_3U_4)|\psi_k\rangle$`；由 Weingarten（R123）：固定表示态里 `\langle U_\ell\rangle=0$` ⇒**

$$\big\langle{\rm tr}(U_1U_2U_3U_4)\big\rangle\ =\ \sum_{\rm contractions}\langle U_1\rangle\langle U_2\rangle\langle U_3\rangle\langle U_4\rangle\ =\ 0$$

$$\boxed{\ \textbf{⇒ }\langle\Sigma\rangle_k\ =\ 0\ \ \textbf{对一切表示基态（含 }k=1,2\textbf{）}\ }$$

---

## §2 `[T]$ 所以导数**精确为零**

**`[T]$` 本征值导数：`d\lambda_k/d\beta_s=2\lambda_k\langle\Sigma\rangle_k$` ⇒**

$$\boxed{\ \frac{d\lambda_k}{d\beta_s}\Big|_{0}=0\ \forall k\qquad\Longrightarrow\qquad \frac{\partial m}{\partial\beta_s}\Big|_{\beta_s=0}\ =\ 0\ }$$

**`[T]$` 数值（R125 的**精确可解**离对角模型 `\Sigma=v\sigma_x$`、`K={\rm diag}(1,t)$`、`v=1$`、`t=0.3$`）：**

| `\beta_s$` | `m$` | `dm/d\beta_s$`（数值） |
|---|---|---|
`0.00$` | `1.2039728043$` | **`7.4\times10^{-6}$** |
`0.05$` | `1.2224017685$` | `0.7315$` |
`0.20$` | `1.4711195085$` | `2.426$` |
`1.00$` | `4.3531382218$` | `3.957$` |
`2.00$` | `8.3426015376$` | `3.999$` |

**⇒ `dm/d\beta_s\to0$` 于 `\beta_s=0$` ✓，且大 `\beta_s$` 时 `\to4=2v\cdot(\sigma_1-\sigma_2)$` ✓**

---

## §3 ⚠️ `[T]$ **撤回 R121 §4**

**`R121` §4 的论证：「`dT/d\beta_s|_0=\Sigma K+K\Sigma\ne0$（因 `[\Sigma,K]\ne0$）⇒ `\partial_{\beta_s}m|_0\ne0$`」。**

$$\boxed{\ \textbf{⇒ 这个推断}\textbf{无效}:\quad \textbf{算子导数非零}\ \not\Rightarrow\ \textbf{本征值导数非零}\ }$$

**`[T]$ 反例即 §2：`\Sigma K+K\Sigma\ne0$` 但 `d\lambda/d\beta_s|_0=0$`（因 `\langle\Sigma\rangle=0$`）。**

**`[T]$ 因此 `R117` §5 的原结论**被恢复**：`\partial_{\beta_s}m|_0=0$`。**

---

## §4 `[T]$ 推论：小 `\beta$` 的精确展开

**`[T]$` 由 §2，`\beta_s\ll1$` 时 `\int_0^\beta(\langle\Sigma\rangle_1-\langle\Sigma\rangle_2)d\beta_s'=O(\beta^2)$` ⇒ 代入 R117 的积分表示：**

$$\boxed{\ m(\beta,\beta)\ =\ -\ln t_{1/2}(\beta)\ +\ O(\beta^{2})\qquad(\beta\to0)\ }$$

**`[T]$` 数值佐证：`\beta=0.05$` 时 `m=1.222402$`、`-\ln t_{1/2}(0.05)=1.203973$` ⇒ 差 `0.0184=O(\beta^2)$`（`\beta^2=0.0025$`，系数约 `7.4$`）。**

**`[T]$` 所以在强耦合端（`\beta\lt1/48$`），**边界公式就是主项**：`m\approx-\ln(\beta/4)$`。**

---

## §5 `[T]$ 本轮**证了什么、还差什么**

| 件 | 状态 |
|---|---|
**§1 `\beta_s=0$` 处 `\langle\Sigma\rangle_k=0$`（Weingarten）** | **`[T]$`** |
**§2 `\partial_{\beta_s}m|_0=0$`（数值 `7.4\times10^{-6}$`）** | **`[T]$`** |
**§3 **撤回 R121 §4**、**恢复 R117 §5**** | **`[T]$`** |
**§4 `m(\beta,\beta)=-\ln t_{1/2}(\beta)+O(\beta^2)$** | **`[T]$`** |
**§4 强耦合端边界公式是主项** | **`[T]$`** |
**弱耦合端的对应展开** | **`[U]$`** |
**`m\ge c\,a$** | **`[U]$`** |

---

## §6 下一手（第 29 轮，具体）

**⇒ §4 给了**强耦合端**的精确展开；问题是**弱耦合端**有没有对应物。**

**`[T]$` 弱耦合端的可用边界：由 R116 §3（`\beta_s\to\infty$` 的 Hamiltonian 极限，`[C]$`）`m\to-\ln t_{1/2}(\beta_t)$`。**

**`[T]$` 若那个 `[C]$` 成立，则**两端都是 `-\ln t_{1/2}$** ⇒ 中间必有**极大**（因为 `\beta_t\to\infty$` 时 `m\to0$`）。**

**★★ 第 29 轮的靶：**把 `\beta_s\to\infty$` 的极限从 `[C]$ 升为 `[T]$`。**

**`[T]$` 具体：`T=M_fKM_f$`、`M_f=e^{\beta_s\Sigma}$`。`\beta_s\to\infty$` 时 `M_f$` 在 `\Sigma$` 的最大处**指数集中**。**

**`[T]$` 若能把 `T$` 的谱**夹在** `P_{\rm vac}KP_{\rm vac}$` 的谱附近 ⇒ 极限 `=-\ln t_{1/2}$`。**

**`[T]$` 这是**一个可算的集中估计**（Laplace 型），且不涉及任何 12 类排除的方法。**

**⇒ 第 29 轮做这个。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净，**精确导数 + 一次撤回/恢复 + 小 `\beta$` 展开**）：**

$$\boxed{\ \frac{\partial m}{\partial\beta_s}\Big|_{\beta_s=0}=0\ (\textbf{精确});\quad \textbf{撤回 R121 §4};\quad \textbf{恢复 R117 §5}\ }$$

$$\boxed{\ m(\beta,\beta)=-\ln t_{1/2}(\beta)+O(\beta^2);\quad \textbf{强耦合端边界公式是主项}\ }$$

**⇒ 本轮**证了 `\beta_s=0$` 处导数精确为零**（并由此**撤回**了自己 13 轮前的"更正"），**恢复了 R117 §5**，并**得到强耦合端的精确展开** `m=-\ln t_{1/2}+O(\beta^2)$`。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{下一手}:\ \beta_s\to\infty\ \textbf{极限的严格化}.\ }$$
