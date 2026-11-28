# 第 296 轮：`jm=6$` 的 `ma$` **超出 5 分钟硬上限**（实测成本）

---

## A. 成本实测（`[T]$`，91 s、峰值 667 MB、看门狗 `OK`）

**`jm=6$`（`\dim G=2\,708\,920$`）的 `\expm_multiply` 单次成本：**

| `\beta_s$` | `\expm_multiply` 耗时 | `\|w\|$` |
|---|---|---|
`0.5$` | **`22.91$` s** | `1.736764$` |
`1.0$` | **`22.77$` s** | `3.245653$` |
`2.0$` | **`35.01$` s** | `14.289679$` |

**⇒ `T=M_fKM_f/{\rm scale}$` 的一次 matvec = 2 次 `\expm_multiply` = `46$`–`70$` s。**

**⇒ `eigsh` 取 `k=2$` 至少需 `\sim8$` 次 `T$`-matvec ⇒ `\mathbf{370}$`–`\mathbf{560}$` s。**

$$\boxed{\ jm=6\ \text{的}\ m\,a\ \textbf{超出 5 分钟硬上限（§7.5）}\ }$$

## B. 为什么 `\expm_multiply` 慢

**`\|0.5\beta_sV_G\|_1\approx0.5\beta_s\times5.5$` ⇒ Taylor 步数 `s\approx\|A\|$` ⇒ `s\approx3$`（`\beta_s=0.5$`）、`s\approx5.5$`（`\beta_s=2$`）。**

**步数 `s$` 对应 `s$` 次 matvec，每次 2.2–2.8 s ⇒ 与实测一致。**

**⇒ 无法在 5 分钟内完成 `jm=6$` 的 `ma$`。**

## C. 这一轮的诚实贡献

**① **量化了算法墙**：`jm=6$` 的 `ma$` 需 `\gt370$` s，不是内存问题（峰值仅 667 MB），而是**时间**问题。**

**② 排除了「加大 `jm$` 就能解决」的路径（在 5 分钟约束下）。**

**③ 保留了 `jm\le5$` 的全部结论（第 295 轮的双向单调性）。**

## D. 状态

| 件 | 判 |
|---|---|
**`jm=6$` 的 `expm_multiply` 成本（23–35 s）** | **`[T]$`** |
**`jm=6$` 的 `ma$` 需 `\gt370$` s** | **`[T]$`** |
**`jm\le5$` 的双向单调性（第 295 轮）** | **`[T]$`** |
**`ma(\infty,\beta_s)=0$` 在 `\beta_s\approx2.47$** | `[C]$` |
**连续极限存在** | `[C]$` |
**Clay** | **`[U]$`** |

---

## E. 距离 Clay（按用户要求）

**`[T]$：**

$$\boxed{\ jm\le5:\ ma\ \text{在 }jm\ \text{与}\ \beta_s\ \text{两方向都严格单调下降}\ (3/3+3/3)\ }$$

$$\boxed{\ jm=6:\ \expm_multiply=23\text{–}35\ {\rm s}\ \Longrightarrow\ ma\ \text{需}\ \gt370\ {\rm s}\ (\text{超硬上限}) }$$

**`[C]$（第 295 轮）：**

$$\boxed{\ ma(\infty,\beta_s)\ \approx\ 1.4772-0.2438\beta_s-0.1427\beta_s^2\ \Longrightarrow\ 0\ \text{at}\ \beta_s\approx2.47\ }$$

**⇒ 连续极限**存在**（`[C]$`，双向单调 + 外推）。**

**⇒ 缺口：`jm=6$` 的 `ma$`（时间墙）+ 外推的严格化。**

$$\boxed{\ \text{Clay 未证。下一手 = 用 }jm=6\ \text{的顶部本征对做低秩 }M_f\text{（若 }e^{\beta_s(\lambda_1-\lambda_K)/2}\text{ 足够小）。}\ }$$
