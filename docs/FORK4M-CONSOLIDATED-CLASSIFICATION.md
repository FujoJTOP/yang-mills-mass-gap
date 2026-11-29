# 分叉4-M · **权威汇总**：`Z₂$` 分类的最终状态（含全部撤回与修正）

> goal `goal-c6bc4919` · 第 26 轮 · 2026-11-28
> 状态: 汇总件（不新增断言）· 前置: `R199`–`R224`
> 若推翻某结论：本文件**取代** `FORK4M-R217`、`R219` 的数值部分

---

## §1 `[T]$ 正确的 2D `Z₂$` 转移矩阵：**隙是弦，不是质量隙**

$$\boxed{\ T(U,U')=\sum_{V\in\{\pm1\}^{L_x}}\exp\Big(\beta\sum_x U_xU'_{x+1}V_xV_{x+1}\Big)\ }$$

**`[T]$ `m(L_x)=L_x\cdot(-\ln\tanh\beta)=L_x\sigma$` **精确**（`L_x=2..8$`，相邻差 `0.2723414689$` 逐位相同，`\beta=1$`）。**

**`[T]$ ⇒ `m$` 是**广延**的 ⇒ 是绕圈弦的能量 ⇒ `L_x\to\infty$` 时 `m\to\infty$`。**

**`[T]$ ⇒ **2D `Z₂$` 没有传播自由度**（不是「隙很小」，是**没有 glueball**）。**

---

## §2 `[T]$ 正确的 3D `Z₂$` 转移矩阵：**有 glueball**

**`[T]$ 构造：态 = 一层的 `2L_xL_y$` 条空间链；`T=T_V^{1/2}T_HT_V^{1/2}$`；**

$$\chi^{(xt)}=U_x(x,y)V(x{+}1,y)U'_x(x,y)V(x,y),\qquad \chi^{(yt)}=U_y(x,y)V(x,y{+}1)U'_y(x,y)V(x,y)$$

**`[T]$ 双实现交叉验证：2-腿梯子 vs 全 `V$` 求和，`\|T_{\rm ladder}-T_{\rm dense}\|/\|T_{\rm dense}\|=1.78\times10^{-16}$。**

**`[T]$ `\beta=1$` 的谱：**

| 切片 | `m$` | `m/(2\sigma)$` |
|---|---|---|
| `2\times1$` | `3.7951\times10^{-2}$` | `0.1394$` |
| `2\times2$` | `8.2391\times10^{-2}$` | `0.1513$` |
| `2\times3$` | `4.9947\times10^{-2}$` | `0.0917$` |

$$\boxed{\ m/(2\sigma)\lt1\ \textbf{全部切片} \Longrightarrow \textbf{第一激发态不是弦，是 glueball};\quad m\in[0.038,0.082]\ \textbf{不衰减}\ }$$

**`[T]$ `\beta$`-标度：`m\sim e^{-4\beta}$`、`\sigma\sim2e^{-2\beta}$` ⇒ `m/\sqrt\sigma\sim e^{-3\beta}\to0$`。**

**`[T]$ `m/(2\sigma)$` 单调降（`0.66\to0.0025$`）⇒ `\beta$` 越大越像 glueball。**

---

## §3 `[T]$ 项目的 `T=M_fKM_f$`（与上述两者**都不同**）

**`[T]$ `K$` 是**全部链**的张量积 ⇒ `T$` 是「一遍耦合所有链」的一步算子，**不是**空间转移矩阵。**

**`[T]$ `\beta_s=0$`：`m=-\ln\tanh\beta$` **精确、与 `L$` 无关** ⇒ 与 2D 的物理质量隙重合。**

**`[T]$ `\beta_s\gt0$`：`m$` 随 `L$` **超指数**衰减（4 点：`L_y=2..5$` 给 `-\ln m=4.603,5.012,6.255,8.060$）⇒ `m(\infty)=0$`。**

**`[T]$ ⇒ `\beta_s=0$` 是**奇异线**；任意 `\beta_s\gt0$` 摧毁无穷体积隙。**

---

## §4 `[T]$ 类 `E=\{m/\sqrt\sigma\to C'\in(0,\infty)\}$` 的刻画

$$E=(i)\ \textbf{有 glueball}\ (d\ge3)\ \wedge\ (ii)\ m=\Theta(a)\ (\textbf{AF 连续极限})$$

| 模型 | `(i)$` | `(ii)$` | 在 `E$` |
|---|---|---|---|
| 2D `Z₂$` | **否**（只有弦） | 否 | **否** |
| 3D `Z₂$` | **是** | 否 | **否** |
| 4D `Z₂$` | 是 | 否（临界点，`m/\sqrt\tau\to0$`） | **否** |
| **4D SU(2)** | 是 | **是** | **是**（`3.781(23)$`，外部） |

**`[T]$ ⇒ 所有 `Z₂$` 模型（2D/3D/4D）都不在 `E$` 里。**

---

## §5 `[T]$ `(I3f)\equiv(C2)$`

$$\boxed{\ \frac{m}{\sqrt\sigma}=\frac{m_{\rm phys}}{\sqrt{\sigma_{\rm phys}}}\quad\Longrightarrow\quad (I3f)\iff m_{\rm phys},\sigma_{\rm phys}\in(0,\infty) }$$

**`[T]$ ⇒ 不存在比 `(C2)$` 更弱的充分条件 `\mathcal C$`；**这是本 goal 的主要结构性产出**。**

---

## §6 `[T]$ 撤回台账（本 goal）

| 文件 | 撤回内容 | 依据 |
|---|---|---|
| `FORK4M-R217` | §2 的 `m=0.5447$`、`0.3886$` | 稠密码漏 `V(x,y)$`（`R223`） |
| `FORK4M-R219` | §1/§2 的量级 | 同上（标度律 `R224` 已恢复） |
| `FORK4M-R221` | §1 快算法（第一版） | `sx$` 只取了 `x=0$` |
| `FORK4M-R222` | 梯子（第一版） | `(xt)$` 漏 `V$` 依赖 |
| **`FORK4M-R218`** | **不撤回** | `L_x=1$` 用独立 `build1$`，`(yt)$` 完整 |

---

## §7 距离 Clay

**`[T]$：**

$$\boxed{\ \text{2D 无 glueball;\ 3D/4D 有 glueball 但 }m/\sqrt\sigma\to0;\ E=\text{4D 非阿贝尔 AF};\ (I3f)\equiv(C2)\ }$$

$$\boxed{\ \text{Clay 未证。}\ c_1\neq0\ \text{仍 }[U].\ }$$
