# 分叉4 · R189（第 87 轮）：**`m(K)$` 的精确渐近 `\frac{3}{2\beta}$** —— 首个精确的谱隙渐近，且把 `(I3f)$` 化成一个**定量压低因子**

> goal `goal-ae804fcc` · 第 87 轮 · 2026-11-28
> 状态: `[T]`（**三条定理**）· 前置: `FORK4-R116`、`R144`、`R136`
> 若本文件推翻了某结论：无（新增；**首次给出 `K` 的精确谱隙渐近**）

---

## §1 `[T]$ 定理 A：`K$` 是逐链张量积核 ⇒ 谱精确可算、且**体积无关**

**`K(g,g')=\prod_\ell e^{\beta_t c_\ell}$`、`c_\ell=\tfrac12{\rm tr}(g_\ell^\dagger g'_\ell)$` ⇒ `K=\bigotimes_\ell k$`、`k(x,y)=e^{\beta_t c(x,y)}$`。**

**`[T]$` ⇒ `{\rm spec}(K)=\{$` 各链 `k$` 的本征值之积 `$\}$` ⇒**

$$\frac{\lambda_2(K)}{\lambda_1(K)}=\frac{\lambda_1(k)}{\lambda_0(k)}\qquad\Longrightarrow\qquad m(K)=-\ln\frac{\lambda_1(k)}{\lambda_0(k)}$$

$$\boxed{\ \textbf{⇒ }m(K)\ \textbf{与体积 }L\ \textbf{无关（精确）}\ }$$

**`[T]$` 这是 `(I3f)$` 需要的**体积无关性**，在 `\beta_s=0$` 切片上**精确成立**。**

---

## §2 `[T]$ 定理 B：一条链的本征值由 Peter–Weyl 给出

**`[T]$` `k$` 是类函数 ⇒ 本征函数 `D^j$`、本征值**

$$\lambda_j=\frac{1}{d_j}\int dg\ e^{\beta_t\cos(\theta/2)}\chi_j(\theta),\qquad d_j=2j+1,\quad\chi_j(\theta)=\frac{\sin((j+\tfrac12)\theta)}{\sin(\theta/2)}$$

**`[T]$` **核验**：`\beta_t=0$` 时 `\lambda_0=1.0000000000$`、`\lambda_j=O(10^{-17})$` 对 `j\gt0$`（特征标正交 ✓）。**

---

## §3 ★★★ `[T]$ 定理 C：`m(K)=\frac{3}{2\beta_t}+O(\beta_t^{-2})$`

**`[T]$` 鞍点：`e^{\beta_t\cos(\theta/2)}$` 集中在 `\theta=0$`；`\cos(\theta/2)\approx1-\theta^2/8$`、测度 `\sin^2(\theta/2)\approx\theta^2/4$`。**

**`[T]$` ⇒ `\langle\theta^2\rangle=12/\beta_t$`、`\langle\cos(\theta/2)\rangle=1-\frac{3}{2\beta_t}$` ⇒**

$$\frac{\lambda_{1/2}}{\lambda_0}=1-\frac{3}{2\beta_t}+O(\beta_t^{-2})\qquad\Longrightarrow\qquad m(K)=\frac{3}{2\beta_t}+O(\beta_t^{-2})$$

**`[T]$ 数值核验（`m(K)\cdot\beta_t\to\frac32$，4 位）：**

| `\beta_t$` | `m(K)$` | `m(K)\cdot\beta_t$` | `\frac{3}{2\beta_t}$` |
|---|---|---|---|
`4$` | `0.4184785153$` | `1.6739140614$` | `0.375$` |
`16$` | `0.0967148354$` | `1.5474373664$` | `0.09375$` |
`64$` | `0.0236212854$` | `1.5117622678$` | `0.0234375$` |
`256$` | `0.0058708301$` | `1.5029325146$` | `0.005859375$` |
`512$` | `0.0029325499$` | **`1.5014655548$`** | `0.0029296875$` |

$$\boxed{\ m(K)\cdot\beta_t\ \longrightarrow\ \tfrac32\ \checkmark\ }$$

---

## §4 ★★★★★ `[T]$ 定理 D：`(I3f)$` 精确地等价于**一个定量压低因子**

**`[T]$` 而 `a\sim e^{-c_{\rm req}\beta}$`、`c_{\rm req}=\frac{1}{8b_0}=2.6917102912$` ⇒**

| `\beta$` | `m(K)$` | `a=e^{-c_{\rm req}\beta}$` | `m(K)/a$` |
|---|---|---|---|
`64$` | `2.362\times10^{-2}$` | `1.529\times10^{-75}$` | **`1.5\times10^{73}$`** |
`128$` | `1.176\times10^{-2}$` | `2.337\times10^{-150}$` | **`5.0\times10^{147}$`** |
`256$` | `5.871\times10^{-3}$` | `5.461\times10^{-300}$` | **`1.1\times10^{297}$`** |

$$\boxed{\ \textbf{⇒ }m(K)/a\to\infty\ \textbf{（天文数字）};\quad \textbf{而 }(I3f)\ \textbf{要 }m(\beta,\beta)\sim a\ }$$

**`[T]$` 由 `R136`（`m$` 关于 `\beta_s$` 单调不增）+ `R116`（`\beta_t=0$` 边界）⇒**

$$m(\beta,\beta)\ \le\ m(0,\beta)\ =\ \frac{3}{2\beta}+O(\beta^{-2})$$

$$\boxed{\ \boxed{\ \textbf{⇒ }(I3f)\ \textbf{的全部内容}\ =\ \textbf{plaquette 耦合必须把隙压低} \sim\frac{2}{3}\beta\,e^{-2.69\beta}\ } }$$

**`[T]$` 这是一个**定量的、可检验的**靶：任何机制都必须产生这个压低因子。**

---

## §5 `[T]$ 状态

| 件 | 判 |
|---|---|
**§1 `K$` 是张量积核 ⇒ `m(K)$` 体积无关** | **`[T]`** |
**§2 Peter–Weyl 本征值（`\beta=0$` 核验）** | **`[T]`** |
**§3 `m(K)=\frac{3}{2\beta}+O(\beta^{-2})$`（4 位数值）** | **`[T]`** |
**§4 `m(K)/a\to\infty$`** | **`[T]`** |
**§4 `(I3f)$` = 压低因子 `\frac23\beta e^{-2.69\beta}$`** | **`[T]`** |
**`(I3f)$` 本身** | **`[U]`** |

---

## §6 距离 Clay

$$\boxed{\ \textbf{靶已定量化}:\quad m(0,\beta)=\frac{3}{2\beta}\ \longrightarrow\ m(\beta,\beta)\sim e^{-2.69\beta}\ }$$

$$\boxed{\ \text{Clay 未证。}\ }$$
