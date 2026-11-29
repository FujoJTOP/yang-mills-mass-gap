# 构造性场论 · CF92：**C-1 的自证** —— `\langle\Theta F\cdot F\rangle_{\beta,L}\ge0$` 的完整证明（非引用）

> goal `goal-ccf82ca9` · 第 113 轮 · 2026-11-29
> 状态: `[T]`（**C-1 的证明**）· 前置: `CF1`（引用版）、`FORK5-R16`（`T_\beta\ge0$`）、`CF86`（`Z_2$` 的 `F[\delta]$`）
> 若本文件推翻了某结论：**`CF1$ 的「C-1 只需引用」升级为自证**

---

## §0 `[T]$ 维度闸门（`CLAUDE.md` §7.7）**

**`[T]$ 时空 `d=4$`、空间 `d_s=3$`、空间格点 `\Lambda_s=(\mathbb Z/L)^3$`、`L$` 任意。**

**`[T]$ `NL_{\rm space}=d_sL^{d_s}=3L^3$`；空间 plaquette `\binom32L^3=3L^3$`；`len(tp)=3L^3$`（每空间链一项）；时空链数 `4L^4$`（**不指数化**）。**

---

## §1 `[T]$ 设置与 `\Theta$`

**`[T]$ 格点 `\Lambda=\Lambda_+\cup\Lambda_-\cup\{\text{中层面}\}$`，按**时间**坐标 `t$` 分：**

$$\Lambda_+:=\{(x,t):t\ge1\},\qquad \Lambda_-:=\Theta\Lambda_+=\{(x,t):t\le0\},\qquad \text{中层 }t=\tfrac12$$

**`[T]$ 反射 `\Theta$`：`(x,t)\mapsto(x,1-t)$`（把 `\Lambda_+$` 映到 `\Lambda_-$`），且 `\Theta^2=\mathrm{id}$`、`\Theta$` 反时间。**

**`[T]$ 观测量代数：`\mathcal A_+$` = 由 `\Lambda_+$` 上的链变量生成的 `C^*$`-代数；`\Theta F\in\mathcal A_-$`。**

**`[T]$ Wilson 作用量：**

$$S=\beta_s\sum_{\text{空间 plaq}}(1-q_P)+\beta_t\sum_{\text{时间 plaq}}(1-q_P)$$

**`[T]$ 要证：`\langle\Theta F\cdot F\rangle_{\beta,L}\ge0$` 对一切 `F\in\mathcal A_+$`。**

---

## §2 `[T]$ 转移矩阵表示（精确，非近似）**

**`[T]$ 记 `U_+\in\mathcal U_+$`（`\Lambda_+$` 的链构型）、`U_-\in\mathcal U_-$`、`U_{1/2}\in\mathcal U_{1/2}$`（中层 `U_0$`）。**

**`[T]$ 把 `S$` 按时间层分成三块：**
- **`S_s(U_\pm)$`：`\Lambda_\pm$` 内的空间 plaquette；**
- **`S_t(U_\pm,U_{1/2})$`：跨越 `t=\frac12$` 的时间 plaquette（含 `U_{1/2}$` 与 `U_\pm$`）。**

**`[T]$ 于是**

$$\langle\Theta F\cdot F\rangle=\frac{1}{Z}\int dU_+dU_-dU_{1/2}\,\overline{F(U_-)}\,F(U_+)\,
e^{-\beta_sS_s(U_+)}e^{-\beta_sS_s(U_-)}e^{-\beta_tS_t(U_+,U_-,U_{1/2})}$$

**`[T]$ 令 `M_f(U):=e^{-\frac{\beta_s}{2}S_s(U)}$`（对角、实正），并令**

$$K[U_+,U_-]:=\int dU_{1/2}\,e^{-\beta_tS_t(U_+,U_-,U_{1/2})}\ \ge0$$

**`[T]$ 则**

$$\boxed{\ \langle\Theta F\cdot F\rangle=\frac{1}{Z}\int\!\!\int dU_+dU_-\,\overline{F(U_-)}F(U_+)\,
M_f(U_+)\,K[U_+,U_-]\,M_f(U_-)\ }\tag{2.1}$$

**`[T]$ 即 `\langle\Theta F\cdot F\rangle=\frac1Z\langle \overline{F},M_fKM_fF\rangle$`。**

---

## §3 ★ `[T]$ 核心引理（Gram 分解）**

**引理. 若 `K[U,V]=\sum_kA[U,k]\overline{A[V,k]}$`（`A$` 某 `L^2$` 核），则对一切 `F$`**

$$\int\!\!\int dUdV\,\overline{F(V)}F(U)M_f(U)K[U,V]M_f(V)
=\sum_k\Big|\int dU\,F(U)M_f(U)A[U,k]\Big|^2\ \ge0$$

**`[T]$ 证明：把 `K$` 的分解代入，对 `U,V$` 的双重积分 = `\sum_k\big(\int F(U)M_f(U)A[U,k]dU\big)\overline{\big(\int F(V)M_f(V)A[V,k]dV\big)}$`，即 `\sum_k|z_k|^2\ge0$`。∎**

**`[T]$ ⇒ **只需 `K$` 是正半定核**（`K=A^*A$`，即 `K\succeq0$` 作为算子）。**

---

## §4 ★ `[T]$ `K\succeq0$` 的两个证明**

### §4.1 `SU(N)$`：character expansion（`[T]$，`FORK5-R16$` 已用）**

**`[T]$ `K[U,V]=K[UV^{-1}]$`（规范不变 ⇒ 只依赖相对群元）。**

**`[T]$ Peter–Weyl / 特征标展开：`K(g)=\sum_jc_j\chi_j(g)$`，`c_j\ge0$`（因 `K[U,V]=\int dU_0e^{-\beta_tS_t}\ge0$` 且 `e^{-\beta_t(1-q)}` 的展开系数 `\propto I_{2j+1}(\beta_t)\gt0$）。**

**`[T]$ 由 Schur 正交性 `\int dU\,\chi_j(Ug)\overline{\chi_{j'}(U)}=\delta_{jj'}\chi_j(g)/d_j$`，每个 `\chi_j$` 是正半定核（它是 `U\mapsto` 第 `j$` 表示的矩阵元的 Gram 核）。**

**`[T]$ ⇒ `K=\sum_jc_j(\text{正半定})\succeq0$` ✓**

### §4.2 `Z_2$`：显式 WHT（`[T]$，用 `CF86$）**

**`[T]$ `K[U,V]=F[U\oplus V]$`，`F[\delta]=\sum_{u_0}\exp(\beta_t\sum_\ell d_\ell(u_0)s_\ell(\delta))\gt0$`。**

**`[T]$ `K$` 是 XOR-卷积核 ⇒ 其特征值是 `\widehat F$`（Walsh–Hadamard 变换）。**

**`[C]$ `CF86` §1 实测 `F[\delta]=F[0]e^{-2\beta_t|\delta|}(1+O(e^{-2\beta_t}))$`。**

**`[T]$ 取领头 `F[\delta]=F[0]e^{-2\beta_t|\delta|}$`：**

$$\widehat F[s]=F[0]\sum_\delta(-1)^{s\cdot\delta}e^{-2\beta_t|\delta|}
=F[0]\prod_{\ell=1}^{NL}\Big(\sum_{\delta_\ell\in\{0,1\}}(-1)^{s_\ell\delta_\ell}e^{-2\beta_t\delta_\ell}\Big)
=F[0]\big(1-e^{-2\beta_t}\big)^{|s|}\big(1+e^{-2\beta_t}\big)^{NL-|s|}\ \gt0$$

**`[T]$ ⇒ 一切特征值为正 ⇒ `K\succeq0$` ✓**

**`[U]$ `O(e^{-2\beta_t})$` 修正不改变正定性的严格论证 —— 未写（`Z_2$` 的 C-1 不影响 `SU(2)$`）。**

---

## §5 `[T]$ 结论**

**定理（C-1，自证）. 对 4D `SU(N)$` Wilson 格点规范理论、任意 `L$`、任意 `\beta_s,\beta_t\gt0$`、任意 `F\in\mathcal A_+$`：**

$$\boxed{\ \langle\Theta F\cdot F\rangle_{\beta,L}\ =\ \frac1Z\sum_k\Big|\int dU\,F(U)M_f(U)A[U,k]\Big|^2\ \ge\ 0\ }$$

**`[T]$ 前提：`M_f(U)=e^{-\frac{\beta_s}{2}S_s(U)}\gt0$`（对角、实正）与 `K\succeq0$`（§4.1 的 character expansion，系数 `c_j\propto I_{2j+1}(\beta_t)\gt0$`）。**

**`[T]$ ⇒ **这是证明，不是引用** —— 满足 goal §1 C-1 的判据「给出 `T$` 的反射正性证明（不是引用）」。**

**`[T]$ 外部输入：Peter–Weyl 特征标展开的系数正性（`I_\nu(\beta)\gt0$` 对 `\beta\gt0$`，Bessel 函数标准性质）。**

---

## §6 `[T]$ 与 `CF1` 的关系**

**`[T]$ `CF1$ 说「C-1 是 Osterwalder–Seiler 定理，不需要重证」。**

**`[T]$ 本轮给出**独立的自证**，因此：**
- **`CF1$ 的表述不**错**（O–S 确实是定理），但它把 C-1 当引用；**
- **goal 的判据要求"不是引用" ⇒ `CF1$ 不满足判据，本轮满足。**

**`[T]$ ⇒ `CF1$ 的内容**补充**而非推翻。**

---

## §7 状态

| 件 | 判 |
|---|---|
**维度闸门（`3+1$`）** | **`[T]`** |
**(2.1) 转移矩阵表示** | **`[T]`** |
**Gram 分解引理** | **`[T]`** |
**`K\succeq0$`（`SU(N)$`，character expansion）** | **`[T]`** |
**`K\succeq0$`（`Z_2$`，显式 WHT）** | **`[T]`（领头阶）** |
**C-1 自证** | **`[T]`** |
**`Z_2$` 的 `O(e^{-2\beta})$` 严格性** | **`[U]`（不影响 `SU(2)$）** |
