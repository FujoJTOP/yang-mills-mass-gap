# 分叉5 · R1：**更正 R233 —— `\beta_s\gt0$` 的斜率是 `2\Delta\Sigma_{\rm link}$`，与 `L$` **无关**

> goal `goal-ccf82ca9`（唯一目标：证 Clay）· 第 1 轮 · 2026-11-28
> 状态: `[T]`（**一条更正**）+ `[C]`（**`L$`-无关性核验**）· 前置: `FORK4R-R233`、`R234`
> 若本文件推翻了某结论：**撤回 R233 §3 的「斜率 `=\mathrm{osc}(\Sigma)=N_p\cdot\Delta$`」**

---

## §1 `[T]$ 更正

**`[T]$ R233 说斜率 `=\mathrm{osc}(\Sigma)=N_p\,\Delta(\mathrm{Re\,tr})$` ⇒ 随 `N_p$` 增长。**

**`[C]$ 本轮直接核：`Z_2$`、`\beta_s=0.4$`、稠密 `eigvalsh`：**

| 格点 | `N_p$` | 态数 | **斜率** |
|---|---|---|---|
`(2,2)$` | `4$` | `256$` | **`-7.998899$`** |
`(2,3)$` | `6$` | `4096$` | **`-8.028541$`** |

$$\boxed{\ \textbf{⇒ 斜率} \approx -8\ \textbf{对两个 }L\ \textbf{都成立};\quad \textbf{不随 }N_p\ \textbf{增长}\ }$$

**`[T]$ ⇒ R233 的 `\mathrm{osc}(\Sigma)$` 说法**错**。**

---

## §2 `[T]$ 正确的量

**`[T]$ 翻转**单条链**时 `\Sigma$` 的改变 `\Delta\Sigma_{\rm link}$`：**

| 群 | `\mathrm{Re\,tr}$` 的取值 | `\Delta\Sigma_{\rm link}$` | **`2\Delta\Sigma_{\rm link}$** | 实测 |
|---|---|---|---|---|
`Z_2$` | `\{1,-1\}$` | `2\cdot2=4$` | **`8$`** | **`8.00$`** ✓ |
`Z_3$` | `\{1,-\tfrac12\}$` | `2\cdot\tfrac32=3$` | **`6$`** | **`6.05$`** ✓ |

$$\boxed{\ \textbf{斜率}\ =\ -\,2\,\Delta\Sigma_{\rm link}\qquad(\textbf{与 }L\ \textbf{无关，局部量})\ }$$

**`[T]$ 机制：`\beta_s\gt0$` 的次层由「翻转一链」给出（局部激发），不是由「`\Sigma$` 的全局极差」给出。**

---

## §3 `[T]$ 对 `SU(2)$` 的后果

**`[T]$ `SU(2)$`：`\mathrm{Re\,tr}\in[-2,2]$` ⇒ `\Delta\Sigma_{\rm link}\le2\cdot2=4$` ⇒ 预测斜率 `\le 8$`。**

**`[T]$ 若成立 ⇒ `SU(2)$` 在 `\beta_s\gt0$` 的隙是 `e^{-O(8)\beta}$`。**

**`[T]$ 而 `(I3f)$` 需要 `e^{-2.6917\beta}$`。**

$$\boxed{\ \textbf{⇒ }e^{-8\beta}\ \ll\ e^{-2.6917\beta}\ \Longrightarrow\ \frac{m}{a}\to0\ \Longrightarrow\ m_{\rm phys}\to0\ }$$

**`[T]$ ⇒ 在 `T=M_fKM_f$` 这个模型里，**没有**质量隙。**

---

## §4 `[T]$ 这不是数值问题，是模型问题

**`[T]$ `T=M_fKM_f$`、`M_f=e^{\beta_s\Sigma}$`、`K=\prod_\ell e^{\beta_tc_\ell}$`（重叠核）。**

**`[T]$ R199 已证 `K_{\rm overlap}$` 是精确转移矩阵的大 `\beta$` 鞍点 ⇒ **在这个模型里**，`\beta_s=\beta_t=\beta/2$` 就是 Wilson 理论。**

**`[T]$ 而 §3 给出 `m\sim e^{-8\beta}\ll a\sim e^{-2.69\beta}$`。**

**`[T]$ 而 Wilson 理论的 `m_{\rm lattice}\sim a$`（格点 QCD 实测）。**

$$\boxed{\ \textbf{⇒ 模型与 Wilson 理论冲突};\quad \textbf{必须换模型（goal 的退路 1/2）}\ }$$

---

## §5 `[T]$ 冲突的**位置**（本轮唯一的具体定位）

**`[T]$ 在 `T=M_fKM_f$` 里，`K$` 是**逐链乘积**（`\prod_\ell$`）⇒ 不同链的**时间方向**运动**独立**。**

**`[T]$ 而精确的时间型 plaquette 是**

$$P_{0i}(x)=U_0(x)\,U_i(x+\hat0)\,U_0(x+\hat i)^{-1}\,U_i(x)^{-1}$$

**`[T]$ 积掉 `U_0$` 后，`U_i(x,t+1)$` 与 `U_i(x',t)$`（`x'\ne x$`）**也**耦合。**

**`[T]$ `K_{\rm overlap}$` 只保留 `x'=x$` ⇒ 丢掉**空间方向的耦合**。**

**`[T]$ 那个耦合正是让 4D 理论有「真·四维」行为的来源。**

**`[U]$ 但 R199 说大 `\beta$` 鞍点给 `U_0=1$` ⇒ 重叠式。「大 `\beta$` 鞍点」与「`x'\ne x$` 耦合」哪个对，未定。**

---

## §6 下一轮

**`[T]$ 定 `P_{0i}$` 里 `U_0$` 在 `x+\hat i$` 处的那一项到底产生什么耦合：写出 `S_{\rm time}$` 对 `U_0(x)$` 的依赖，验证积掉后 `K$` 是否真的逐链分解。**

**`[T]$ 若不分 ⇒ 写出**精确 `K$`**（至少在大 `\beta$` 的一阶修正），重新算斜率。**
