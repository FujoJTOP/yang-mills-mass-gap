# 分叉4 · 第 51 轮：**L7 的结论**恢复**（Bogomolny 下界）** —— 撤回的是证明，不是结论

> goal `goal-433d8102-e5f4-45b0-a781-a07278d516b7` · 第 51 轮 · 2026-11-28
> 状态: `[T]`（恢复） · 前置: `FORK4-R50-RETRACT-L7-SEMICLASSICAL.md`、`docs/INDEX-CANONICAL.md` §3 第 6 条
> **若本文件推翻某结论**：**撤销** `FORK4-R50` 对 **L7 结论**的撤回；**保留**对其**证明**（`k\notin\mathbb Z$`）的撤回

---

## §1 上一轮我**撤过头了**

**`FORK4-R50` 把 L7 整条判 `[NG]$`。本轮发现：撤回台账 §3 第 6 条撤的是**字面命题** `c_{\rm req}\notin\mathcal C$`（作为**数**），**不是**「半经典机制做不到」这个**结论**。**

**`[T]$` 两者**都**成立，且是**不同**的陈述：**

$$\textbf{(i)}\quad c_{\rm req}\in\mathcal C\quad(\textbf{作为数}:\ n=3,\ k=11h^\vee=22)\qquad[\textbf{台账 }#6]$$

$$\textbf{(ii)}\quad \textbf{没有半经典}\textbf{构型}\textbf{达到 }c_d=c_{\rm req}\qquad[\textbf{本轮，Bogomolny}]$$

---

## §2 `[T]$ Bogomolny 下界（正确的论证）

**`SU(N)$` Yang–Mills 的拓扑下界：`S\ge\frac{8\pi^2}{g^2}|Q|$。取 `\beta=4/g^2$`：**

$$\frac{S}{\beta}\ \ge\ 2\pi^2\ =\ 19.7392088022$$

**而（`research/fork4/_L7_bogomolny_recovery.py`）**

$$\boxed{\ c_{\rm req}=\frac{1}{8b_0}=2.6917102912\ =\ 0.13636\times 2\pi^2\ }$$

$$\boxed{\ \textbf{⇒ }c_{\rm req}\ \textbf{比 Bogomolny 下界小 }7.333\textbf{ 倍}\ \Longrightarrow\ \textbf{任何半经典构型的 }S/\beta\ \textbf{都够不着它}\ }$$

**⇒ **L7 的结论「要求的机制不是半经典的」成立**，理由从「`k\notin\mathbb Z$`」换成「**Bogomolny 下界**」。**

### 2.1 `[T]$ 与台账 `n=3,k=22$` 见证的关系

**`n=3,k=22$` 给 `2n\pi^2/k=2.6917<c_{\rm req}$` —— 但那对应的**作用量** `2.6917/g^2$` **低于** `8\pi^2/g^2$`。**

$$\boxed{\ \textbf{⇒ 「}c_{\rm req}\ \textbf{在数集里」与「没有构型达到它」并不矛盾：前者是算术，后者是变分下界}\ }$$

---

## §3 `[T]$ L7 的最终形式

$$\boxed{\ \textbf{L7（恢复，第 51 轮）}:\quad c_{\rm req}=\frac{1}{8b_0}\lt 2\pi^2=\min_{Q\neq0}\frac{S}{\beta}\quad\Longrightarrow\quad \textbf{纯半经典（拓扑/瞬子）机制给不出 }c_d=c_{\rm req}\ }$$

**⚠️ 三点限定（诚实）：**
1. **只排除**拓扑/瞬子型**（`Q\ne0$`）。**`Q=0$` 的构型（如 sphaleron）**不被**这条排除**（其 `S$` 不受 `8\pi^2/g^2$` 界约束）。
2. **`c_{\rm req}\in\mathcal C$` 仍是真的**（`n=3$`）—— 数集的「可达」与构型的「可实现」是两回事。
3. **台账说的「真实障碍是 `\rho\lt1$`」也对** —— 那是 GAP-2 的**障碍**（与 L14 一致），与「机制类型」是**两个不同问题**。

---

## §4 状态

| 件 | 判 |
|---|---|
**§1 `c_{\rm req}\in\mathcal C$`（`n=3,k=22$`）** | **`[T]$`（台账 #6）** |
**§2 Bogomolny `S/\beta\ge2\pi^2=19.7392$** | **`[T]$`（标准；`SU(2)$` 瞬子 `8\pi^2/g^2$`）** |
**§2 `c_{\rm req}=0.13636\times2\pi^2$** | **`[T]$`（数值）** |
**§3 **L7 结论恢复**（拓扑机制给不出 `c_{\rm req}$`）** | **`[T]$`** |
**§3 只排除 `Q\ne0$`；`Q=0$` 不被排除** | **诚实限定** |
**§3 L7 的**原证明**（`k\notin\mathbb Z$`）** | **`[NG]$`（仍撤回）** |
**`(I3f)$** | **`[U]$`** |

---

## §5 下一手

**由 §3，机制排除的现状：**

| 类 | 排除依据 | 状态 |
|---|---|---|
**拓扑 / 瞬子（`Q\ne0$）** | **Bogomolny `S/\beta\ge2\pi^2$** | **`[T]$`（恢复）** |
**`Q=0$` 的半经典（sphaleron 等）** | **`FORK4-R7` 的机制表** | **`[U]$`（L7 不覆盖）** |
**`M_fKM_f` 模型类内** | 分叉2 第 40 轮模型类终结 | **`[T]$`（但需复核其 `k=22/3$` 那一步，见下）** |

**⚠️ 给分叉2 的提示（已发）**：其 `THEOREM-MODEL-CLASS-CLOSURE.md` 第 60–89 行的 `k=11N/3=22/3\notin\mathbb Z$` **与我的 L7 同一错误**（`n$` 固定成 1）。**但其第 269–277 行的 `k$`-free 版本（`c_{\rm req}\in(0,2\pi^2)$`）也不足以排除 `\{2n\pi^2/k\}$**（因为 `k$` 可大）。**⇒ 它需要换成 §2 的 Bogomolny 论证。**

**⇒ 下一轮：把 §2 的 Bogomolny 论证写成给分叉2 的**更正**（`§6.2` 类），并核其 §4 的其余部分是否依赖那一步。**

---

## §6 距离 Clay（按用户要求）

**`[T]$（本轮净，**恢复**）：**

$$\boxed{\ \min_{Q\ne0}\frac{S}{\beta}=2\pi^2=19.7392088022\ \gt\ c_{\rm req}=2.6917102912\quad\Longrightarrow\quad \textbf{拓扑机制给不出 }c_d=c_{\rm req}\ }$$

$$\boxed{\ \textbf{L7 结论恢复};\quad \textbf{其原证明（}k\notin\mathbb Z\textbf{）仍撤回};\quad \textbf{两条陈述并存不矛盾}\ }$$

**⇒ 本轮修正了我上一轮的**过度撤回**：撤回的是**证明**，不是**结论**。L7 以 Bogomolny 形式**恢复为 `[T]$`**（限定：仅 `Q\ne0$`）。**

$$\boxed{\ \text{Clay 未证。}\ \textbf{Clay}(SU(2))\Longleftarrow(H\text{-UV})\wedge(I3f)\ \text{（两输入皆 }[U]\text{）。}\ }$$
