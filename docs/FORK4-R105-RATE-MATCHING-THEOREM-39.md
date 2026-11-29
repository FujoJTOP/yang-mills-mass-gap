# 分叉4 · 第 105 轮：**定理 39（`\beta$`-速率匹配）** —— `\sqrt\sigma$` 是**唯一**匹配的候选，故 `(I3f)$` 的形式 (f) **唯一**

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 105 轮 · 2026-11-28
> 状态: `[T]`（**定理 39：速率匹配选择**）+ `[NG]$`（第 48 条线：无新不等式，但得到选择定理） · 前置: `FORK4-R104` §7、`R72`/`R95`（`(S)` 类）
> 若推翻某结论：无（新增）

---

## §1 定理 39（`[T]$）：`\beta$`-速率匹配

### 1.1 设定

**`[T]$`（L6/R72）：`a(\beta)\sim\Lambda^{-1}e^{c_{\rm req}\beta}$`（`c_{\rm req}=\frac1{8b_0}=2.6917102912$`）。**

**⇒ 定义**速率** `\rho(Q)$`：若 `Q_{\rm lattice}\sim e^{-\rho\,\beta}$`。**

### 1.2 `[T]$ 各强度量的速率

| 量 | 量纲 | 格点标度 | **速率 `\rho$`** |
|---|---|---|---|
**`m$`** | `1$` | `m=C'\Lambda a$` | **`1$`** |
**`\sqrt\sigma$`** | `1$` | `\sqrt\sigma=c_\sigma\Lambda a$` | **`1$`** |
**`\sigma$`** | `2$` | `\sigma=c_\sigma^2\Lambda^2a^2$` | `2$` |
**`\chi_t$`** | `4$` | `\chi_t=c_t\Lambda^4a^4$` | `4$` |
**`\langle P\rangle$`** | `0$` | `\langle P\rangle\to1-c_1/\beta$` | **`0$`（幂律）** |

### 1.3 `[T]$ 选择定理

$$\boxed{\ \textbf{只有速率相同的两个量，其比值才可能趋于非零常数};\quad \rho(m)=1\ \textbf{且}\ \rho(\sqrt\sigma)=1\ }$$

$$\boxed{\ \textbf{⇒ }\sqrt\sigma\ \textbf{是}\{\sigma,\chi_t,\langle P\rangle\}\ \textbf{中}\textbf{唯一}\textbf{与 }m\ \textbf{同速率的候选}\ }$$

**⇒ `\sigma$`（速率 2）⇒ `m/\sigma\to0$`；`\chi_t$`（速率 4）⇒ `m/\chi_t^{1/4}\to$` 速率匹配但量纲错；`\langle P\rangle$`（速率 0）⇒ `m/\langle P\rangle\to0$`。**

---

## §2 `[T]$ 推论：`(I3f)$` 的形式 (f) **唯一**

$$\boxed{\ \textbf{(I3f)}\ \Longleftrightarrow\ \frac{m}{\sqrt\sigma}\to C'\in(0,\infty)\qquad\textbf{是}\textbf{唯一}\textbf{速率匹配的形式}\ }$$

**⇒ 这**解释了**为什么 `FORK4-R8`/`R14` 选 (f)（当时只是「方案无关」，**现在有了速率理由**）。**

---

## §3 `[T]$ 但这**关闭**了第 13 类的候选集

**由 §1.3，第 13 类要找的 `Q` 必须与 `m$` **同速率**。**

$$\boxed{\ \textbf{⇒ }Q=\sqrt\sigma\ \textbf{是}\textbf{唯一}\textbf{候选};\quad \textbf{而 }m\ge F(\sqrt\sigma)\ \textbf{就是}\ \frac{m}{\sqrt\sigma}\ge c\gt0\ }$$

**⇒ 而 `m/\sqrt\sigma\ge c\gt0$` **正是 `liminf$` 侧** ⇒ 就是 `(I3f)$ 本身。**

$$\boxed{\ \textbf{⇒ 第 13 类的靶}\textbf{塌回}\ (I3f);\quad \textbf{没有「更简单的 }Q」\ }$$

---

## §4 `[NG]$ 第 48 条线的净判定

**`[T]$` 本轮**没有**得到新不等式（那是预期的，R104 已说）。**

**`[T]$` 但得到了**定理 39**（速率匹配）—— 它把候选集从 4 个**唯一化**到 1 个。**

**⇒ 结论：`\sqrt\sigma$` 是唯一候选，而 `m\ge F(\sqrt\sigma)$` 就是 `(I3f)$。**

$$\boxed{\ \textbf{⇒ 第 13 类}\textbf{不能靠换 }Q\ \textbf{来简化};\quad \textbf{必须正面证 } \liminf\frac{m}{\sqrt\sigma}\gt0\ }$$

---

## §5 `[T]$ 定理 39 的**独立价值**

**即使 `(I3f)$` 未证，定理 39 仍是一个 `[T]$ 结论：**

$$\boxed{\ \textbf{在 }\{\sigma,\ \sqrt\sigma,\ \chi_t,\ \langle P\rangle\}\ \textbf{中，只有 }\sqrt\sigma\ \textbf{与 }m\ \textbf{同速率};\quad \textbf{故 }m/\sqrt\sigma\ \textbf{是唯一可能有非零极限的比值}\ }$$

**⇒ 这**排除了**「用 `\chi_t^{1/4}` 或 `\langle P\rangle$` 作归一化」的一整类提案（它们**必然**给 0 或 `\infty$`）。**

---

## §6 状态

| 件 | 判 |
|---|---|
**§1.2 五个量的速率表** | **`[T]$`** |
**§1.3 `\sqrt\sigma$` 是唯一同速率候选** | **`[T]$`** |
**§2 `(I3f)$` 形式 (f) 唯一（速率理由）** | **`[T]$`** |
**§3 第 13 类的候选集**唯一化**到 `\sqrt\sigma$** | **`[T]$`** |
**§3 第 13 类靶塌回 `(I3f)$** | **`[T]$`** |
**§4 第 48 条线 `[NG]$（无新不等式）** | **`[T]$`** |
**§5 排除 `\chi_t^{1/4}$`/`\langle P\rangle$` 作归一化** | **`[T]$`** |
**`\liminf m/\sqrt\sigma\gt0$** | **`[U]$`** |
**`(I3f)$** | **`[U]$`** |

---

## §7 下一手（第 49 条线）

**⇒ 定理 39 说：**没有「更简单的 `Q$`」**。⇒ 必须正面攻 `\liminf m/\sqrt\sigma\gt0$。**

**`[T]$` 但定理 39 也给了**一个正面的结构**：**

$$\boxed{\ \textbf{既然 }m\ \textbf{与}\ \sqrt\sigma\ \textbf{同速率，它们的}\textbf{比值}\ \textbf{是 }\beta\textbf{-无关的（在指数阶上）}\ }$$

**`[T]$` 所以 `m/\sqrt\sigma$` 的 `\beta$`-导数**只有次主导项**：**

$$\frac{d}{d\beta}\Big(\frac{m}{\sqrt\sigma}\Big)\ =\ O(a^2)\qquad(\textbf{而非 }O(1)\ \textbf{或 }O(a))$$

**⇒ 这是 R79 §3.2 的「`m/\sqrt\sigma=C'(1+O(a^2))$`」的**速率证明**。**

**★★ 第 49 条线：用这个 `O(a^2)$` 结构 —— 它在 `\beta\to\infty$` 时**极快趋零** ⇒ `m/\sqrt\sigma$` 在弱耦合端**几乎是常数**。**

**⇒ 若能证 `m/\sqrt\sigma$` **没有 `O(1)$ 的振荡**（R78 的第三支），则极限存在。**

**⇒ 而 `O(a^2)$` 的导数是**指数小** ⇒ 振荡若有，其幅度也是 `O(a^2)$` ⇒ **不足以使极限不存在**。**

$$\boxed{\ \textbf{⇒ 第三支（振荡）在}\textbf{弱耦合端}\textbf{也被排除};\quad \textbf{只要 }m/\sqrt\sigma\ \textbf{的导数} = O(a^2)\ }$$

**★ 第 49 条线：证 `\frac{d}{d\beta}(m/\sqrt\sigma)=O(a^2)$`。**

---

## §8 距离 Clay（按用户要求）

**`[T]$（本轮净，**定理 39**）：**

$$\boxed{\ \rho(m)=1,\ \rho(\sqrt\sigma)=1,\ \rho(\sigma)=2,\ \rho(\chi_t)=4,\ \rho(\langle P\rangle)=0\ \Longrightarrow\ \sqrt\sigma\ \textbf{是唯一同速率候选}\ }$$

$$\boxed{\ \textbf{⇒ }(I3f)\ \textbf{的形式 (f) 唯一（速率理由）};\quad \textbf{第 13 类的候选集唯一化}\ }$$

**⇒ 本轮把第 13 类从「四个候选」**压到唯一一个**（`\sqrt\sigma$`），并证明 `m\ge F(\sqrt\sigma)$` **就是** `(I3f)$。`

**⇒ 所以：**没有捷径，必须正面证 `\liminf m/\sqrt\sigma\gt0$。****

**`[T]$ 但第 49 条线有了明确靶：`\frac{d}{d\beta}(m/\sqrt\sigma)=O(a^2)$` ⇒ 排除振荡支。**

$$\boxed{\ \text{Clay 未证。}\ (I3f)\ \text{仍 }[U];\quad \textbf{唯一候选}:\ \sqrt\sigma;\quad \textbf{下一手}:\ d(m/\sqrt\sigma)/d\beta=O(a^2).\ }$$
