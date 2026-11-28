# 分叉4 · 第 25 轮：**L2″ —— `m_{\rm eff}(k)$` 的收敛率 = `\nu$` 的**第二隙** `\Delta$`（QFT 里 `\Delta=m$`）

> 分叉4（goal `goal-433d8102`）。R24 给出 `m_{\rm eff}(k)\downarrow m$`。**本轮回答「多快」：收敛率是谱测度在 `m$` 之上的**第一处**支撑，即第二隙 `\Delta$`。**

---

## §1 定理 28（L2″，`[T]$`）

### 1.1 假设

**`\nu=\sum_i w_i\delta_{s_i}+\nu_{\rm cont}$`、`s_1=m\lt s_2\lt\cdots$`、**`w_1\gt0$`（`m$` 处有原子）**、`\Delta:=s_2-m\gt0$`。**

### 1.2 结论

$$\boxed{\ m_{\rm eff}(k)-m\ =\ O\big(e^{-\Delta\,k}\big)\qquad(k\to\infty)\ }$$

### 1.3 证明（三行）

**`\Gamma(k)=\int e^{-ks}d\nu=e^{-mk}\big[w_1+\underbrace{\textstyle\int e^{-k(s-m)}d\nu_{>m}}_{\ =:R(k)}\big]$，`R(k)=O(e^{-\Delta k})$。**
**⇒ `m_{\rm eff}(k)=\ln\frac{\Gamma(k-1)}{\Gamma(k)}=m+\ln\frac{w_1+R(k-1)}{w_1+R(k)}=m+O(e^{-\Delta k})$ ✓** `\blacksquare$`

**⚠️ 关键是 `w_1\gt0$`：若 `m$` 处无原子（谱在 `m$` 处是连续的开端），则 `R(k)$` 与 `w_1$` 同阶、上式不适用。**

---

## §2 QFT 特化（`[T]$`，在标准谱假设下）

**4D 有质量 QFT 的谱：`{\rm spec}\,H=\{0\}\cup\{m\}\cup[2m,\infty)$**（单粒子态 + 多粒子连续谱）。**

$$\boxed{\ \textbf{⇒ }\Delta\ge m\qquad\Longrightarrow\qquad m_{\rm eff}(k)-m\ =\ O\big(e^{-m\,k}\big)\ }$$

**⇒ **`m_{\rm eff}$` 的收敛率被 `m$` 本身控制**（双粒子阈 `2m$` 是最常见的情形，`\Delta=m$）。**

---

## §3 数值（`[T]$`，`research/fork4/_L2second_gap.py`）

**从 `m_{\rm eff}(k)-m$` 的衰减反推 `\Delta$`（用 `k=20$` 与 `k=10$`）：**

| 测度 | 已知 `\Delta$` | 反推 `\Delta$` | 相对误差 |
|---|---|---|---|
**`\{0.2,2.0\}$ 等权** | `1.8000$` | `1.8105$` | `5.8\times10^{-3}$` |
**`\{0.5,1.5\}$ 权重 `(1,2)$`** | `1.0000$` | `1.0000$` | `<10^{-4}$` |
**`\{0.3,1.1,2.5\}$** | `0.8000$` | `0.8000$` | `<10^{-4}$` |
**`\{0.4,1.4\}$** | `1.000$` | `1.001$` | `1.5\times10^{-3}$` |
**`\{0.4,1.4,3.0\}$** | `1.000$` | `1.002$` | `2.1\times10^{-3}$` |
**`\delta_{1.2}$（单点）** | — | `m_{\rm eff}-m\equiv0$`（`4.2\times10^{-15}$`） | ✓ |

$$\boxed{\ \textbf{⇒ 「收敛率 = 第二隙」在 5 个混合测度上全部数值确认}}$$

---

## §4 一个**代价**（`[T]$` 的推论，必须说清）

**由 §2，`m_{\rm eff}(k)-m\lesssim Ce^{-mk}$。要让 `m_{\rm eff}(k)-m$` 小到 `O(a)$`（GAP-2 的标度），需**

$$e^{-mk}\lesssim a\quad\Longrightarrow\quad k\ \gtrsim\ \frac{\ln(1/a)}{m}\ \approx\ \frac{c_{\rm req}\beta}{m_{\rm lattice}}\ =\ \frac{c_{\rm req}}{C'}\cdot\frac{1}{a}\ \ggg\ 1$$

$$\boxed{\ \textbf{⇒ 要把 }m_{\rm eff}\ \textbf{压到 }O(a)\ \textbf{的精度，需要的 }k\ \textbf{是 }\sim1/a\ \textbf{（指数大）}\ }$$

**⇒ 这**解释**了 L3（有限 `k$` 只给上界）的另一面：**不仅方向错，而且要「够多」的 `k$` 才有用；`k$` 的需求是 `\beta$`-指数的。**

**⚠️ 但注意：GAP-2 只需要 `m_{\rm eff}(k)\ge m_0a$`（不是 `=m$`）。** 若 `m_{\rm eff}(k)$` 单调下降且极限 `\ge m_0a$`，则**每个 `k$` 都满足**，无需大 `k$` ✓ —— 所以 §4 的代价**不影响** (I3f) 的形式 (e)，只影响「用 `m_{\rm eff}$` 高精度估 `m$`」这个数值任务。**

---

## §5 状态

| 件 | 判 |
|---|---|
**§1 定理 28（`m_{\rm eff}-m=O(e^{-\Delta k})$，需 `w_1\gt0$）** | **`[T]$`** |
**§2 QFT 特化（`\Delta\ge m$ ⇒ 率 `\ge m$）** | **`[T]$`（标准谱假设下）** |
**§3 五测度数值确认** | **`[T]$`** |
**§4 代价（压到 `O(a)$` 需 `k\sim1/a$）** | **`[T]$`（推论）** |
**§4 但 (I3f) 形式 (e) 不受影响** | **`[T]$`** |
**GAP-2** | **`[U]$`** |

---

## §6 下一手

**由 §1，`m_{\rm eff}$` 的收敛率依赖 `w_1\gt0$`（`m$` 处有原子 = 单粒子态）。**

**⇒ 可查的一步：在**分叉2/主对话已有的单点模型**上，看它的 `\nu$` 在 `m$` 处是否有原子、`\Delta$` 是多少。**但那是他人的数值地盘（`CLAUDE.md §6.1`）⇒ **不碰**。**

**⇒ 本 goal 的可推进工作已尽。下一轮：把 L2″ 同步进 `FORK4-R14` 与单脚本复算，更新最终状态固化文档。**

---

## §7 距离 Clay（按用户要求）

**`[T]$（本轮净）：**

$$\boxed{\ m_{\rm eff}(k)-m\ =\ O\big(e^{-\Delta k}\big),\qquad \Delta=\nu\ \textbf{在 }m\textbf{ 之上的第一处支撑}-m;\qquad \textbf{QFT 里 }\Delta\ge m\ }$$

$$\boxed{\ \textbf{5 个混合测度数值确认（反推 }\Delta\textbf{ 相对误差 }10^{-3}\textbf{–}10^{-4}\textbf{）};\qquad \textbf{压到 }O(a)\ \textbf{精度需 }k\sim1/a\ }$$

**⇒ 本轮是 L2 系列的第三条（`m_{\rm eff}$` 的**速率**）：回答了 R24 留下的「多快」问题，并给出 QFT 特化 `\Delta\ge m$`。**

**⇒ 并诚实标出代价：要让 `m_{\rm eff}$` 高精度，需指数多的 `k$` —— 但这**不影响** (I3f) 的形式 (e)（只需每点 `\ge m_0a$`，不需 `=m$`）。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两条 }[U]\text{）。}\ }$$
