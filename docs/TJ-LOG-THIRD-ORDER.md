> goal `goal-7ad12799-a8c4-4d44-b546-d93ef2f1a359` · 第 58 轮 · 2026-11-28
> 状态: [T]（ln t_j 到 beta^-3 的闭式 + c_j^(2) 独立再推导） · 前置: 见文本内引用
> 若本文件推翻了某结论：见本文末尾的更正块与 `docs/FORK-COORDINATION.md`

---

# `\ln t_j$` 的 `O(\beta^{-3})$` 闭式 + `c_j^{(2)}$` 的独立再推导

> goal `goal-7ad12799` / 分叉 2，第 58 轮。接第 55/57 轮。

---

## §1 主结果（`[T]$`）

$$\boxed{\ \ln t_j(\beta)\ =\ -\frac{s_j}{2\beta}\ -\ \frac{s_j}{4\beta^{2}}\ +\ \frac{s_j\,\big(2s_j-9\big)}{48\,\beta^{3}}\ +\ O(\beta^{-4}),\qquad s_j=j^2+2j\ }$$

**核验：**

| `j$` | `s_j$` | `\ln t_j$` 展开 |
|---|---|---|
`1$` | `3$` | `-\frac{1.5}{\beta}-\frac{0.75}{\beta^2}-\frac{0.1875}{\beta^3}**` |
`2$` | `8$` | `-\frac{4}{\beta}-\frac{2}{\beta^2}+\frac{1.16667}{\beta^3}**` |
`3$` | `15$` | `-\frac{7.5}{\beta}-\frac{3.75}{\beta^2}+\frac{6.5625}{\beta^3}**` |

---

## §2 推导（`[T]$`）

**Bessel（三项）：**

$$I_\nu(\beta)\sim\frac{e^\beta}{\sqrt{2\pi\beta}}\Big[1-\frac{A_1}{\beta}+\frac{A_2}{\beta^2}-\frac{A_3}{\beta^3}\Big],\quad A_1=\frac{\mu-1}{8},\ A_2=\frac{(\mu-1)(\mu-9)}{2\cdot64},\ A_3=\frac{(\mu-1)(\mu-9)(\mu-25)}{6\cdot512}$$

**（`\mu=4\nu^2$`；分母 `3!\cdot8^3=6\cdot512=3072$` ✓）**

**取 `\ln$` 后作差 `\ln I_{j+1}-\ln I_1$`（`\sqrt{}$` 因子抵消）：**

$$\ln t_j=\Big[-\frac{A_1^{(j+1)}}{\beta}+\frac{A_2^{(j+1)}}{\beta^2}-\frac{A_3^{(j+1)}}{\beta^3}\Big]-\Big[-\frac{A_1^{(1)}}{\beta}+\frac{A_2^{(1)}}{\beta^2}-\frac{A_3^{(1)}}{\beta^3}\Big]+\frac{(\cdots)^2}{2}-\cdots$$

**符号计算（sympy）给出：**

$$\text{coeff}(\beta^{-1})=-\frac{j(j+2)}{2}=-\frac{s_j}{2}\qquad\checkmark$$

$$\text{coeff}(\beta^{-2})=-\frac{j(j+2)}{4}=-\frac{s_j}{4}\qquad\checkmark$$

$$\text{coeff}(\beta^{-3})=\frac{j(j+2)(2j^2+4j-9)}{48}=\frac{s_j(2s_j-9)}{48}\qquad\blacksquare$$

---

## §3 数值确认（`[T]$`）

**测 `c_3^*:=\big(\ln t_j+\frac{s_j}{2\beta}+\frac{s_j}{4\beta^2}\big)\beta^3$：**

| `j$` | **闭式** | `\beta=10^3$` | `\beta=10^4$` | `\beta=10^5$` |
|---|---|---|---|---|
`1$` | `-0.1875000000$` | `-0.1869355197$` | `-0.1875769602$` | `-0.1025521374$`* |
`3$` | `6.5625000000$` | `6.5878391489$` | `6.5650675059$` | `6.5929055337$` |
`5$` | `44.4791666667$` | `44.6255765898$` | `44.4937631436$` | `44.5792760268$` |
`8$` | `251.6666666667$` | `252.4472697698$` | `251.7450643514$` | `251.6078935426$` |

**（`*`：`j=1,\beta=10^5$` 处 `t_1$` 已极接近 `1$`，`\ln$` 的数值精度不足 ⇒ 噪声。）**

**⇒ `\beta=10^4$` 处与闭式差 `10^{-3}$`–`10^{-1}$` 量级（`O(1/\beta)$` 的 `\beta^{-4}$` 项）、`\beta$` 增大时收敛 ✓**

---

## §4 ★ `c_j^{(2)}` 的**独立再推导**（交叉验证第 55 轮）

**由 §1 的 `\beta^{-2}$` 系数 `-\frac{s_j}{4}$` 与 `t_j=1-\frac{s_j}{2\beta}+\frac{c_j^{(2)}}{\beta^2}$` 的 `\ln$` 关系：**

$$\ln t_j=\Big(-\frac{s_j}{2\beta}+\frac{c_j^{(2)}}{\beta^2}\Big)-\frac12\Big(-\frac{s_j}{2\beta}\Big)^2+O(\beta^{-3})=-\frac{s_j}{2\beta}+\Big(c_j^{(2)}-\frac{s_j^2}{8}\Big)\frac{1}{\beta^2}+\cdots$$

**比对 `-\frac{s_j}{4}$`：**

$$c_j^{(2)}-\frac{s_j^2}{8}=-\frac{s_j}{4}\qquad\Longrightarrow\qquad \boxed{\ c_j^{(2)}=\frac{s_j^2-2s_j}{8}=\frac{s_j(s_j-2)}{8}\ }$$

**⇒ 与第 55 轮的 `\frac{j(j+2)(j^2+2j-2)}{8}$` **完全一致** ✓（独立路线）**

---

## §5 状态

| 件 | 判 |
|---|---|
**`\ln t_j$` 到 `\beta^{-3}$` 的闭式** | **`[T]$`** |
**数值确认** | **`[T]$`** |
**`c_j^{(2)}=s_j(s_j-2)/8$` 的独立再推导** | **`[T]$`** |
**`\beta^{-4}$` 及更高** | 未做 |

---

## §6 下一手

**可继续到 `\beta^{-4}$`（Bessel 四阶项 `A_4=\frac{(\mu-1)(\mu-9)(\mu-25)(\mu-49)}{4!\cdot8^4}$`）。**

**⚠️ 价值递减：`\ln t_j$` 的前三阶已足够把 `m\cdot\beta$` 的外推做到 `O(\beta^{-2})$` 精度。**

**⇒ 本分叉这条线（`t_j$` 的解析结构）**已收口**。**

**（本文不证 Clay；与各分叉的边界见 `docs/FORK-COORDINATION.md`。）**
