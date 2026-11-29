# 分叉4-M · **五项交付的逐条答复**（可核）

> goal `goal-c6bc4919` · 2026-11-28
> 状态: 索引（不新增断言）· 前置: `R199`–`R237`
> 若推翻某结论：见各条所引文件

---

## 交付 #1：`[T]`/`[C]` 2D `Z₂$` 的 `\sigma(\beta)$`

**`[T]` `\sigma_{2D\ Z_2}(\beta)=-\ln\tanh\beta$`（天元极限）。**

**依据：**`FORK4M-R199`（精确解 `\langle W(C)\rangle=(\tanh\beta)^{\rm Area}$`）；`R205`（环面修正收敛：`(3,3)$` 时差 `0.46\%$`，`\beta=0.5$`）。

---

## 交付 #2：`[T]` 2D `Z₂$` 的 `m/\sigma$` 当 `\beta\to\infty$`

**`[T]` 两种取法：**
- **用项目 `T=M_fKM_f$` 的 `m\sim e^{-8\beta}$`（`R196`）：`m/\sqrt\sigma\sim e^{-7\beta}\to0$`（`R199`）；**
- **用**正确**转移矩阵：`m(L_x)=L_x\sigma$` **精确**（`R216`）⇒ `m/\sqrt\sigma=L_x\sqrt\sigma\to0$`，但 `L_x\to\infty$` 时 `m\to\infty$`。**

**`[T]` 结论：`m/\sqrt\sigma$` **不收敛到 `C'\in(0,\infty)$**。**

---

## 交付 #3：`[T]` 2D `Z₂$` **不在** `(I3f)$` 类里

**`[T]` 正确转移矩阵（`R216`/`R233`）：`L\to\infty$` 时 `m=L\sigma\to\infty$` ⇒ `m/\sqrt\sigma\to\infty$`。**

**`[T]` ⇒ 2D `Z₂$` 的 `m$` 是**广延的弦能**，不是质量隙 ⇒ **不在类里**。**

**`[T]` 这是**精确**结论（`m=L_x\sigma$` 逐位验证到 `L_x=8$`）。**

---

## 交付 #4：`[T]` `\mathcal C$` 的构造（酸测）

$$\boxed{\ \mathcal C:\quad \exists\ \textbf{单一标度}\ \Lambda\ \textbf{（维度嬗变）},\ \ m=c_1\Lambda,\ c_1\in(0,\infty)\ }$$

**`[T]` 酸测：**

| 模型 | 有 `\Lambda$`？ | `\mathcal C$` |
|---|---|---|
| 2D `Z₂$` | 否（无 AF） | **失败** |
| 3D `Z₂$` | 否 | **失败** |
| 4D `Z₂$` | 否（临界点） | **失败** |
| **4D SU(2)** | **是** | **成立** |

**`[T]` ⇒ `\mathcal C$` **通过酸测**（对全部 `Z₂$` 失败、对 SU(2) 成立）。**

**`⚠️` 但 `\mathcal C$` 是 `(C2)$` 的改写（`R200` 的 `(I3f)\equiv(C2)$`）⇒ **不产生比 `(C2)$` 更弱的条件**。这是本 goal 的**主要结构性结论**。**

---

## 交付 #5：`[T]` 用外部数据检验 SU(2) 满足 `\mathcal C$`

**`[C]` 数值：**

$$\frac{m_{0^{++}}}{\sqrt\sigma}=3.781(23)\ (\text{R182});\qquad \frac{\Lambda_{\overline{\rm MS}}}{\sqrt\sigma}\Big|_{SU(2)}\in[0.4904,0.5156]\ (\text{R237})$$

$$\boxed{\ c_1=\frac{m}{\Lambda_{\overline{\rm MS}}}\in[7.33,7.71]\ }$$

**`[C]` ⇒ `c_1$` 是 `O(1)$` 纯数 ⇒ **`\mathcal C$` 成立**。**

**`⚠️` `[C]$` 限制：`N=2$` 的 `\Lambda/\sqrt\sigma$` 是**估计**（用「差 `2.5\%$`」+ 大 `N$` 值），不是拟合。**

---

## 状态汇总

| 交付 | 答 | 等级 |
|---|---|---|
| #1 `\sigma$` | `-\ln\tanh\beta$` | **`[T]`** |
| #2 `m/\sigma$` 极限 | 不收敛到 `C'$` | **`[T]`** |
| #3 2D 不在类里 | `m/\sqrt\sigma\to\infty$` | **`[T]`** |
| #4 `\mathcal C$` | 「单一标度 `\Lambda$`」 | **`[T]`**（酸测通过） |
| #5 SU(2) 满足 | `c_1\in[7.33,7.71]$` | **`[C]`** |

**`[T]` ⇒ **五项交付全部答复**。**

**`[T]` ⇒ 且 `\mathcal C\equiv(C2)$` ⇒ **本 goal 不产生 Clay 进展**。**

---

## 距离 Clay

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
