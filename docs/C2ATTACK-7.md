# C2ATTACK-7 · 常数模（toron）的一环修正：显式四阶/六阶系数、一环行列式、与「指数还是幂」的判定

> goal `goal-77d839a8`（C 链 · C-2 · 无条件形）· 第 2 轮 · 2026-11-30
> 状态: **`[T]`**（§1 精确势、四阶提升与六阶系数；§2 谱与 `V_1` 的显式公式、β-无关性；§3 `C_\mu(L)` 的定义与逐值；§4 结构判定）· **`[C]`**（`C_4(L)/L^2` 的渐近常数 `-0.42138(1)`；自然标度极限 `-0.2107x^2`；把曲率读成频率的算术 `1.298/(\sqrt\beta\,L)`；所有数量级结论）· **`[U]`**（C-2 本体）
> 前置: `docs/C2ATTACK-6-THREE-BLOCKS.md` §A–§B、§D.1（`S_W^{(2)}`、精确势、`\omega_{\rm toron}^{(0)}=4/(\beta L^3)`）；`docs/C2ATTACK-4.md` (2.1)(2.3)（`K(\theta)=\tfrac14 d_\theta^T d_\theta`、`S_{\rm eff}=(N_\perp/2)\ln\beta+V(\theta)+O(1/\beta)`）；`docs/C2ATTACK-6.md` §1–§2；`docs/C2R-14-KQ-GAUSSIAN-TEST.md` §3；`docs/INDEX-CANONICAL.md` §3bis、§11.3；`docs/CF100-FINAL-ROUTE-LEDGER.md`
> 登记更正（不撤回任何判级）：`docs/C2ATTACK-4.md` §2.3 的「`V(\theta)` 是 `O(1)`（在 `M` 的正则段）」应读作**「在自然标度 `\theta=x/L` 下是 `O(1)`」**。本文件算出 `V_1(\theta)=V_1(0)+\tfrac12C(L)\sum_\mu\theta_\mu^2+O(\theta^4)`，`C_4(L)=-0.42138(1)L^2+O(1)`；固定 `\theta` 时 `V_1` 按 `L^2\theta^2` 增长（自然标度下 `V_1(x/L)\to-0.2107x^2`）。其 **β-无关标度**结论不变，只补精确的 `L`-依赖。
> **不宣称**：C-2、Clay；不撤其它判级。本文件是「一环能否给指数」的判定，不是新入口。

---

## §0 三句

1. **四阶作用量逐字**：常数模的精确势为 `V=\beta_sL^3\sum_{i<j}2\sin^2(\alpha_i/2)\sin^2(\alpha_j/2)\sin^2\varphi_{ij}`；在 `\theta=0` 处 Hessian **恒零**，四阶提升为
   `V=\frac{\beta_sL^3}{8}\sum_{i<j}\sum_{a<b}(a_i^aa_j^b-a_i^ba_j^a)^2+O(a^6)`，
   每对、每结构常数平方的显式系数 = `\beta_sL^3/8`；六阶系数 = `-\beta_sL^3/96`（逐字，§1.3）。
2. **一环系数是 β-无关纯数**：`Hess=\beta K(\theta)`、`K(\theta)=\tfrac18d_\theta^Td_\theta` 不含 β（`C2ATTACK-4` 的 `\tfrac14` 是 `A` 的归一化不同；整体因子在 `\det` 比值中约掉），故
   `V_1(\theta)=\tfrac12\ln\det'(K(\theta)/K(0))` **精确 β-无关**。显式展开
   `V_1(\theta)=V_1(0)+\tfrac12C(L)\sum_\mu\theta_\mu^2+O(\theta^4)`，
   `C_\mu(L)=3\sum_{k\ne0}\big[2\cos k_\mu/Q_k-4\sin^2k_\mu/Q_k^2\big]`，`Q_k=4\sum_\nu\sin^2(k_\nu/2)`；
   逐值核到 `L=96`，`C_\mu(L)=C(L)`（四方向全同），`C(L)=\mathbf{-0.42138(1)\,L^2}+O(1)`（`L\ge4` 为负）。
   ⇒ 系数确实是 β-无关纯数；但**它不是「常数乘子」**：它给出的是**负曲率**的 θ-势（`\theta=0` 是极大）。
3. **判定**：一环修正**不能**给稳定 toron 隙，只能给**幂**。若曲率主导，`\omega_1=\sqrt{|C|/(LM)}=1.298/(\sqrt{\beta}L)`（固定 `L` 时是 `\beta^{-1/2}` 幂），相对 `4/(\beta L^3)` 为 `0.3245\,\beta^{1/2}L^2`；符号为负（快子）。沿靶轨迹 `L\asymp1/a` 该比值写成 `0.3245\,\beta^{-83/242}e^{2\gamma_*\beta}`——`e^{2\gamma_*\beta}` 确实出现，但它是 `C(L)\propto L^2` 的**纯 L-标度**，不是新动力学。稳定抬升必须**非微扰**；而已知瞬子/扭曲作用量 `\ge\pi^2\beta\gg\gamma_*\beta`，故也不是稀薄瞬子——它就是 `a(\beta)` 本身（§4）。

---

## §1 常数模的四阶有效作用量（题面第 1 条）

### 1.1 设定与精确势（`[T]`）

4D 纯 `SU(2)` Wilson 理论，`T^4_L`（间距 `a=1`），`\beta=4/g^2`，
`S_W=\sum_P(1-\tfrac12\operatorname{tr}U_P)`；各向同性时 `\beta_s=\beta_t=\beta`，本节只写空间部分（时间方向 plaquette 给动能）。
常数模取 `U_\mu(x)\equiv U_\mu=e^{i\frac{\alpha_\mu}{2}n_\mu\cdot\sigma}`（`n_\mu\in S^2`），空间三链记 `(U_1,U_2,U_3)`，`\varphi_{ij}=\arccos(n_i\cdot n_j)`。单个 plaquette 精确：

$$\boxed{\ 1-\tfrac12\operatorname{tr}(U_iU_jU_i^\dagger U_j^\dagger)=2\sin^2\frac{\alpha_i}{2}\sin^2\frac{\alpha_j}{2}\sin^2\varphi_{ij}\ }$$

（3000 组随机 `(\alpha_i,\alpha_j,n_i,n_j)`：最大偏差 `6.7\times10^{-16}`，脚本 `c2attack7.py` §(1)）。
故空间常数模的精确势

$$\boxed{\ V(\theta)=\beta_sL^3\sum_{i<j}2\sin^2\frac{\alpha_i}{2}\sin^2\frac{\alpha_j}{2}\sin^2\varphi_{ij}\ \ge0\ }$$

`V=0\iff` 三链落在同一极大环面内（与 `C2ATTACK-6-THREE-BLOCKS` §B.1 逐字一致）。

### 1.2 四阶提升的显式系数（`[T]`）

写 `A_i=a_i^cT^c`、`T^c=\sigma^c/2`、`|[A_i,A_j]|^2=\sum_c([A_i,A_j]^c)^2=|a_i\times a_j|^2`。则

$$\boxed{\ V(\theta)=\frac{\beta_sL^3}{8}\sum_{i<j}|[A_i,A_j]|^2+O(a^6)
=\frac{\beta_sL^3}{8}\sum_{i<j}\sum_{a<b}\big(a_i^aa_j^b-a_i^ba_j^a\big)^2+O(a^6)\ }$$

即每对 `(i,j)`、每个 `(a,b)` 的显式系数为 `\beta_sL^3/8`；在 `(\alpha_i,\varphi_{ij})` 坐标下即 `\frac{\beta_sL^3}{8}\alpha_i^2\alpha_j^2\sin^2\varphi_{ij}`。
**Hessian 在 `\theta=0` 处恒零**：`\partial^2V/\partial\theta\partial\theta'|_0=0`（全部 `3d` 个常数方向；`C2ATTACK-6-THREE-BLOCKS` §B.2）。首个非零项是四阶；若把它写成四阶张量，

$$\boxed{\ \frac{\partial^4V}{\partial a_i^a\partial a_i^b\partial a_j^c\partial a_j^d}\Big|_0
=\frac{\beta_sL^3}{8}\Big[4\delta^{ab}\delta^{cd}-2\big(\delta^{ac}\delta^{bd}+\delta^{ad}\delta^{bc}\big)\Big]\ }$$

（约定 `V=\tfrac14T^{abcd}a_i^aa_i^ba_j^ca_j^d+\dots`；逐字复核见 §6 的随机收缩检验）。

### 1.3 六阶项（`[T]`）

用 `2\sin^2(\alpha/2)=\alpha^2/2-\alpha^4/24+\alpha^6/720-\dots`、`\sin^2(\beta/2)=\beta^2/4-\beta^4/48+\beta^6/1440-\dots`：

$$\boxed{\ V(\theta)=\beta_sL^3\sum_{i<j}\Big[\frac{\alpha_i^2\alpha_j^2}{8}-\frac{\alpha_i^2\alpha_j^4+\alpha_i^4\alpha_j^2}{96}\Big]\sin^2\varphi_{ij}+O(a^8)\ }$$

数值：取 `\alpha_i=\alpha_j=t`、`\varphi=\pi/2`，`[V_{\rm exact}-V_{\rm quartic}]/[-\frac{\beta_sL^3}{96}(\alpha^2\beta^4+\alpha^4\beta^2)\sin^2\varphi]` 在 `t=10^{-2},5\cdot10^{-3},10^{-3},5\cdot10^{-4}` 分别为 `0.9999925,\,0.9999981,\,0.99999993,\,0.99999998`（`c2attack7.py`，趋向 `1`）。

---

## §2 一环修正（题面第 2 条）

### 2.1 横向 Hessian 的谱（`[T]`，`L=2` 逐值核验到 `4\times10^{-15}`）

在常数 Cartan 背景 `U_\mu=e^{i\theta_\mu T_3}` 处展开，二次作用量
`S_W^{(2)}=\frac{\beta}{8}(d_\theta a,d_\theta a)=\frac12\langle a,\beta K(\theta)a\rangle`，
其中

$$\boxed{\ K(\theta)=\tfrac18d_\theta^Td_\theta,\qquad (d_\theta a)_{\mu\nu}=D_\mu a_\nu-D_\nu a_\mu\ }$$

`D_\mu a(x)=U_\mu a(x+\hat\mu)U_\mu^\dagger-a(x)`。在动量空间 `k_\mu=2\pi n_\mu/L`、色荷 `\pm` 本征基下，`K(\theta)` 的谱为：每个 `k`，

- 中性色：`0`（纵向规范）×1、`Q(k,0)/8`（横向）×3；
- 电荷 `\pm`：`0`×1、`Q(k,\pm\theta)/8`×3，

$$\boxed{\ Q(k,\theta)=4\sum_{\mu}\sin^2\frac{k_\mu+\theta_\mu}{2}=8-2\sum_\mu\cos(k_\mu+\theta_\mu)\ }$$

`L=2` 直接构造 `192\times192` 的 `K(0)`：`\dim\ker=3L^4+3(d-1)=57`、135 个非零本征值与预测多重集最大偏差 `4.0\times10^{-15}`；`\theta=(0.37,0,0,0)` 时 `\ker=51`（45 个非零动量的恰当形式 + 4 个中性常数 + 2 个带电纵向），`k\ne0` 压缩谱与预测最大偏差 `3.8\times10^{-15}`（`c2attack7.py` §(2)、`c2attack7c.py`）。

### 2.2 `V_1` 的显式公式（`[T]`）

按 `C2ATTACK-4` (2.3) 的约定：`\det'` 取在**横向模**上、且**去掉 `k=0` 常数扇区**（常数模是集体坐标，规范纵向在 `\mathrm{Im}\,d_\theta` 中；见 §2.5 的约定说明）。中性色因与 `\theta` 无关而在比值中约掉，于是

$$\boxed{\ V_1(\theta)=\tfrac12\ln\det'\frac{K(\theta)}{K(0)}
=3\sum_{n\in\mathbb Z^4,\ n\ne0}\ln\frac{Q(k_n,\theta)}{Q(k_n,0)}\ +\ \mathrm{const},\qquad k_n=\frac{2\pi n}{L}\ }$$

**直接行列式核验**（`L=2`，`\theta` 沿单方向与沿两方向各一例）：
`\theta=(0.37,0,0,0)`：`V_1^{\rm direct}=0.099721763922`，公式同值（差 `1.1\times10^{-14}`）；
`\theta=(0.21,0.13,0,0)`：`0.048231550152`，差 `2.7\times10^{-15}`（`c2attack7c.py`）。
（`V_1` 在该点为正，与 `C_4(2)=+1.625>0` 一致；`L\ge4` 时曲率为负，见 §2.3。）

### 2.3 β-无关性定理（`[T]`，精确）

**定理.** 对 Wilson 作用量 `S_W=\beta\widetilde S_W`（`\widetilde S_W` 不含 β）与任意常数背景，`\mathrm{Hess}=\beta K(\theta)`，`K(\theta)` 与 β 无关；因此

$$\boxed{\ V_1(\theta)=\tfrac12\ln\det'\frac{K(\theta)}{K(0)}\ \text{与}\ \beta\ \text{无关（精确）}\ }$$

**证明.** `S_W=\beta\widetilde S_W`，`\widetilde S_W` 是链变量的函数、不含 β；二阶展开 `\widetilde S_W=\tfrac12\langle a,K(\theta)a\rangle+\dots` 给出 `K` 不含 β；`\det'(\beta K(\theta)/\beta K(0))=\det'(K(\theta)/K(0))`。∎

**推论.** `S_{\rm eff}(\theta)=\frac{N_\perp}{2}\ln\beta+V_1(\theta)+O(1/\beta)`（`C2ATTACK-4` (2.3)）：θ-依赖全部在 **β-无关**的 `V_1` 里；β 只进 θ-无关的 `(N_\perp/2)\ln\beta` 与 `O(1/\beta)` 顶角。⇒ **任何有限阶微扰项都不含 `e^{\pm c\beta}`（固定 `L`）**。

### 2.4 二阶展开：显式系数 `C_\mu(L)`（`[T]` 公式、`[C]` 渐近）

由 `\partial_\mu Q=2\sin(k_\mu+\theta_\mu)`、`\partial_\mu^2Q=2\cos(k_\mu+\theta_\mu)`、`\partial_\mu\partial_\nu Q=0`（`\mu\ne\nu`），在 `\theta=0`：

$$\boxed{\ C_\mu(L):=\partial_\mu^2V_1(0)=3\sum_{n\ne0}\Big[\frac{2\cos k_\mu}{Q_k}-\frac{4\sin^2k_\mu}{Q_k^2}\Big],\qquad Q_k=4\sum_\nu\sin^2\frac{k_\nu}{2}=8-2\sum_\nu\cos k_\nu\ }$$

$$\boxed{\ V_1(\theta)=V_1(0)+\tfrac12\sum_\mu C_\mu(L)\,\theta_\mu^2+O(\theta^4)\ }$$

逐值（`c2attack7.py`、`c2attack7b.py`；四方向 `C_\mu` 在机器精度内相同，非对角 `\partial_\mu\partial_\nu V_1(0)` 核到 `2\times10^{-13}`）：

| `L` | `C_4(L)` | `C_4(L)/L^2` | | `L` | `C_4(L)` | `C_4(L)/L^2` |
|---|---|---|---|---|---|---|
| 2 | `+1.62500000` | `+0.40625` | | 16 | `-105.34695552` | `-0.411512` |
| 3 | `+0.66666667` | `+0.074074` | | 20 | `-166.05360799` | `-0.415134` |
| 4 | `-2.56887755` | `-0.160555` | | 24 | `-240.23160502` | `-0.417069` |
| 5 | `-6.92116023` | `-0.276846` | | 32 | `-429.02545849` | `-0.418970` |
| 6 | `-11.96947008` | `-0.332485` | | 48 | `-968.40571816` | `-0.420315` |
| 8 | `-24.16315630` | `-0.377549` | | 64 | `-1723.52747774` | `-0.420783` |
| 10 | `-39.47970956` | `-0.394797` | | 96 | `-3880.21` | `-0.421117` |
| 12 | `-58.08937426` | `-0.403398` | | | | |

**渐近（`[C]`）**：对 `L\ge32` 拟合 `C_4(L)/L^2=a+b/L+c/L^2(+d/L^3)`，二阶与三阶拟合一致给

$$\boxed{\ C_4(L)=\mathbf{-0.42138(1)}\,L^2+O(1)\qquad(L\to\infty)\ }$$

（二阶拟合 `a=-0.421374`、三阶 `a=-0.421385`；`+O(1)` 项约 `+2.4`。）
**3D（Hamiltonian）版本**（空间三方向、每 `k` 两条横极化，`V_1^{3D}=2\sum_{k\ne0}\ln[Q_3(k,\theta)/Q_3(k,0)]`，`Q_3=\sum_{i=1}^3 4\sin^2((k_i+\theta_i)/2)`）：同样的 L² 标度、同样的符号，

$$\boxed{\ C_3(L)\approx-0.3010(1)\,L^2+O(1)\ }$$

（`L=96`：`C_3/L^2=-0.300931`；`c2attack7d.py`、`c2attack7e3.py`）。

**读法（逐字）**：
- `C_\mu(L)` **是 β-无关纯数**（只依赖 `L`），答案「是」。
- 但它的**符号在 `L\ge4` 为负**：`V_1` 在 `\theta=0` 处是**极大**（快子方向），不是把 `\theta=0` 抬起来的正势。
- 它在固定 `\theta` 下按 `L^2\theta^2` 增长；在**自然标度** `\theta=x/L` 下有限：

$$\boxed{\ V_1(x/L)\longrightarrow -0.2107\,x^2+O(x^4)+O(1/L)\qquad(L\to\infty,\ x\ \text{固定},\ x\ \text{小})\ }$$

数值（`c2attack7f.py`）：`x=0.5` 时 `V_1=-0.0518/-0.0525/-0.0527`（`L=16/24/32`）对比 `-0.2107x^2=-0.0527`；`x=1` 时 `-0.2114/-0.2140/-0.2149` 对比 `-0.2107`。
- 软模点：`Q(k,\theta)=0`（即 `k+\theta\equiv0\pmod{2\pi}`，最近的在 `|\theta|=2\pi/L`）处 `V_1\to-\infty`（对数奇点）；一圈公式在这些点失效。故 `V_1` **不是**模空间上的整体势，只在 `|\theta|<2\pi/L` 的正则段可用。

### 2.5 约定说明与对 `C2ATTACK-4` §2.3 的登记更正

`\det'` 的约定：**去掉全部 `k=0` 常数模（集体坐标）与规范纵向模**；带电常数模（`k=0`、`\pm` 电荷各 3 个横向模）也随之被去掉——它们在一圈有效作用量里属于同一组集体坐标（`C2ATTACK-4` §2.3 的「9 条常数模」）。若把它们保留进行列式，`V_1` 会多出 `3\ln Q(0,\theta)\sim6\ln|\theta|` 的负发散，结论（负曲率、无稳定隙）只会更强，不会变号。

**登记更正（不撤回判级）**：`C2ATTACK-4` §2.3 的「`V(\theta)` 在 `M` 的正则段是 `O(1)`、`L\to\infty` 有极限 `V_\infty(\theta)`」——精确计算表明固定 `\theta` 时 `V_1=\frac12C(L)\theta^2+\dots`、`C(L)=-0.42138L^2+\dots`，随 `L` 增长；`O(1)` 只在自然标度 `\theta=x/L` 下成立（`V_1\to-0.2107x^2`）。其「θ-依赖 β-无关」的核心结论不变；此处只登记 `L`-依赖的精确形式。

---

## §3 合并后的 toron 隙（题面第 3 条）

### 3.1 输入：自由 toron 隙（`[T]`，引 `C2ATTACK-6-THREE-BLOCKS` §D.1）

3D 转移矩阵的常数模 `M=L^3/g^2=\beta L^3/4`、`\lambda_1=2`（`SU(2)^3/\mathrm{conj}` 上类函数的最低非零本征值），

$$\boxed{\ \omega_{\rm toron}^{(0)}=\frac{\lambda_1}{2M}=\frac{g^2}{L^3}=\frac{4}{\beta L^3}\ }$$

这是本条的基准；下面加一环。

### 3.2 一环有效 Hamiltonian（显式）

$$\boxed{\ H_{\rm eff}=-\frac{1}{2M}\Delta_{SU(2)^3/\mathrm{conj}}+V_{\rm tree}+\frac{V_1}{L}+O(g^4)\ }$$

`M=\beta L^3/4`，`V_{\rm tree}=\frac{\beta_sL^3}{8}\sum_{i<j}|[A_i,A_j]|^2+O(a^6)`（§1.2，空间势 = QM 势），`V_1` 由 §2.2 给出（4D 有效作用量，β-无关）；对静态 `\theta`，`S_{\rm eff}=L\,V^{\rm QM}`，故 QM 势为 `V_1/L`（`L\to\infty` 的领头项；有限 `L` 的 `k_4\ne0` 模是 `O(e^{-cL})` 修正）。toron 隙 `\omega_{\rm toron}^{(1)}=E_1-E_0`。

### 3.3 逐字回答：一环把 `4/(\beta L^3)` 抬了多少倍？是指数还是幂？

**（a）作用量层面（严格）.** `V_1` 精确 β-无关（§2.3）；`V_{\rm tree}` 的 β 只以显式因子 `\beta L^3` 出现，动能只以 `1/(2M)=2/(\beta L^3)` 出现。**在固定 `L` 下，`H_{\rm eff}` 里没有任何 `e^{\pm c\beta}`**。所以一环修正对任何能隙的贡献只能是 **β 的幂**（`\beta^0`、`\beta^{-1/2}`、`\beta^{-1}` 之一），**不可能是指数**。

**（b）若把 `V_1` 的曲率读成频率（`[C]`，算术）.** 沿平坦（Cartan）方向，`V_{\rm tree}=0`，主导势是 `\frac12C(L)\theta^2`。于是

$$\boxed{\ \omega_1=\sqrt{\frac{|C(L)|}{LM}}
=\sqrt{\frac{0.42138L^2}{L\cdot\beta L^3/4}}
=\sqrt{\frac{1.6855}{\beta L^2}}
=\frac{1.298}{\sqrt{\beta}\,L}\ }$$

（用 `C/(LM)`：`V^{QM}=V_1/L` 是 4D 有效作用量 `S_{\rm eff}` 除以时间长度 `L`；`M=\beta L^3/4`。）
与自由值之比：

$$\boxed{\ \frac{\omega_1}{\omega^{(0)}}=\frac{1.298}{\sqrt\beta L}\cdot\frac{\beta L^3}{4}
=0.3245\,\beta^{1/2}L^2\ }$$

**固定 `L` 时这是 `\beta^{1/2}` 的幂，不是指数。** 沿靶轨迹 `L=L_0(\beta)\asymp1/a(\beta)`（`a=\Lambda^{-1}e^{-\gamma_*\beta}\beta^q`，`\gamma_*=3\pi^2/11`、`q=51/121`）：

$$\boxed{\ \frac{\omega_1}{\omega^{(0)}}\Big|_{L\asymp1/a}=0.3245\,\beta^{-83/242}\,e^{2\gamma_*\beta},
\qquad \omega_1\big|_{L\asymp1/a}=\frac{1.298}{\sqrt\beta}\,a(\beta)\ }$$

即：`e^{2\gamma_*\beta}` **确实出现在这个比值里**——但它来自 `C(L)\propto L^2` 与 `1/L^3` 的纯 L-标度（`\beta^{1/2}L^2`），不是新的 β-指数；并且 `\omega_1/a=1.298/\sqrt\beta` 是一个**幂次差**。

**（c）符号（决定性）.** `C(L)<0`（`L\ge4`）。因此 `\omega_1^2=C/(LM)<0`：`\theta=0` 是 `V_1` 的**极大**，所谓「一环抬升」是**快子（tachyonic）**，不是隙。且 `V_1` 在 `|\theta|=2\pi/L` 处有对数奇点，一圈公式不能定义稳定的全局 toron 隙。

**（d）逐字结论.** 
- 一环修正**不是指数**；固定 `L` 时它是幂（系数层面 `\beta^0`；曲率读成频率时 `\beta^{1/2}`）。
- 「一环常数乘子」这个读法**不成立**：`V_1` 在模上并非常数，`C(L)\ne0`；真实的一环效应是**负曲率的 θ-势**（快子）。
- 因此：**一环不能把 toron 隙稳定地抬到 `a(\beta)`；它给出的量级 `\omega_1\simeq1.298\,a/\sqrt\beta` 是快子率，不是隙。**
- 量级上：在自然标度 `\theta\sim x/L` 下 `V^{\rm QM}=V_1/L\simeq-0.2107x^2/L`，在 `L\asymp1/a` 时为 `O(a)`；而自由动能隙 `\omega^{(0)}=4a^3/\beta`。两者之比 `\sim\beta/a^2\sim e^{2\gamma_*\beta}`——**一环在靶窗口根本不是小修正，而是主导项（且符号为负）**。这进一步说明：稳定化的那一步不在微扰里。

### 3.4 数量级核对（`\beta=2.3`、`L_0=453.1`；`\Lambda=1`）

`\omega^{(0)}=1.870\times10^{-8}`、`a=2.909\times10^{-3}`（`C2ATTACK-6-THREE-BLOCKS` §D.1 表；`L_0=453.1`）；本文件：`C=-0.42138L^2=-8.65\times10^4`、`M=\beta L^3/4=5.35\times10^7`、`LM=2.424\times10^{10}`、`\omega_1=\sqrt{|C|/(LM)}=1.889\times10^{-3}`（快子率）、`\omega_1/\omega^{(0)}=1.01\times10^5`、`\omega_1/a=0.649`。**量级与靶同一数量级（约 `0.65\,a`），但符号为负；这正是「一环只给幂、且方向错」的定量形态。**（`\omega_1/a=0.649` 而不是 `1.298/\sqrt\beta`，是因为 `L_0\ne1/a` 精确相等：`aL_0=1.318`。）

---

## §4 判定：指数必须非微扰——写成一句话（题面第 4 条）

### 4.1 写死的判定

$$\boxed{\ \textbf{一环（及任何有限阶微扰）不能给稳定的 toron 抬升：固定 }L\textbf{ 时它只给 }\beta\textbf{ 的幂；\ 且 }C(L)<0\textbf{ 使 }\theta=0\textbf{ 成为极大（快子）。}\ }$$

$$\boxed{\ \textbf{把 toron 隙抬到 }a(\beta)\textbf{ 的那一步必须是非微扰的；但「稀薄瞬子/隧道」也定量不够（\S4.3）。}\ }$$

### 4.2 需要的非微扰量级（写死的形式）

靶：`m_L\gtrsim a(\beta)=\Lambda^{-1}e^{-\gamma_*\beta}\beta^q`。写成指数形式，

$$\boxed{\ \delta\omega^{\rm NP}\ \simeq\ C_{\rm NP}\cdot a(\beta)
=C_{\rm NP}\,\Lambda^{-1}e^{-\gamma_*\beta}\beta^{q}
=C_{\rm NP}\,\Lambda^{-1}e^{-S_{\rm NP}},\qquad
S_{\rm NP}=\gamma_*\beta-q\ln\beta+O(1)=\frac{3\pi^2}{11}\beta-\frac{51}{121}\ln\beta+O(1)\ }$$

（`C_{\rm NP}=O(1)` 是纯数；`S_{\rm NP}/\beta\to\gamma_*=2.6917102912`。）

### 4.3 已知非微扰机制的定量核对（`[T]`，引 `INDEX-CANONICAL` §3bis、`CF100`）

- 单位瞬子：`S=8\pi^2/g^2=2\pi^2\beta=19.739209\beta=(22/3)\gamma_*\beta`。
- `T^4` 上 `Z_2` twist 的极小拓扑作用量：`S=\pi^2\beta=9.869604\beta=(11/3)\gamma_*\beta`（可达集 `\mathcal C_{\rm phys}=\{0\}\cup[2\pi^2,\infty)`，`c_{\rm req}=1/(8b_0)=\gamma_*\notin\mathcal C_{\rm phys}`）。

两者都 `\ge(11/3)\gamma_*\beta`，故

$$\boxed{\ \frac{e^{-S_{\rm inst}}}{a(\beta)}
\le e^{-(\pi^2-\gamma_*)\beta}\beta^{-q}
=e^{-7.1779\beta}\beta^{-51/121}\ \ll\ 1\ }$$

（单位瞬子更小：`e^{-17.0475\beta}\beta^{-q}`。）⇒ **瞬子/隧穿的方向是对的（都是非微扰），但指数太大、量级远不够**；`S_{\rm NP}=\gamma_*\beta` 落在 `(0,\pi^2)` 的「无人区」，没有任何已知半经典机制落上去。

### 4.4 连续模上没有「隧道」可言（`[T]`，结构性）

toron 模空间是**连续**的 `T^3/W`（`C2ATTACK-6-THREE-BLOCKS` §B.3；`W=\mathbb Z_2`），不是离散真空集；平坦方向是 3 个 Cartan 角（连续）。因此：
- 不存在「两个离散 toron 真空之间的隧穿」——没有有限作用量的瞬子把 `\theta` 从一个极小送到另一个；
- 任何非微扰贡献只能是 `\theta` 的光滑、指数小函数 `\sum_n c_ne^{-nS}\cos(n\theta)`（`S\ge\pi^2\beta`），它**不能给出大于 1 的因子**，更不能把 `a^3/\beta` 抬成 `a`。
- 逻辑上更强的一句：**乘性因子 `e^{-S}` 永远 `\le1`**，所以「把 `a^3/\beta` 抬成 `a` 的 `e^{2\gamma_*\beta}` 倍」**不可能是任何乘性指数修正**（无论瞬子还是隧道）；它只能是**加性重建**：低能谱里根本没有那个微扰 toron，能隙由 `a(\beta)` 量级的非微扰尺度直接给出。

### 4.5 结论（与 `C2ATTACK-6` §D.2、`INDEX` §11.3 一致）

非微扰的「抬升」不是某个 `e^{-S}` 修正项，而是**质量隙本身**：`\delta\omega^{\rm NP}\simeq a(\beta)`，即维度嬗变给出的物理尺度在格点单位下的值。把它写成「瞬子/隧道」会在数量级上失败（§4.3）；把它写成「一环」会在符号上失败（§3.3c）。⇒ **没有独立杠杆；`e^{2\gamma_*\beta}` 的指数本身是 `L\asymp1/a` 的换算（见 §3.3b），真正非微扰的内容是「稳定、正号、量级 `a(\beta)`」这一条。**

---

## §5 判级表

| 件 | 判 | 位置 |
|---|---|---|
| 精确势 `2\sin^2\frac{\alpha}{2}\sin^2\frac{\beta}{2}\sin^2\varphi`（随机 3000 组，`6.7\times10^{-16}`） | **`[T]`** | §1.1 |
| 四阶提升系数 `\beta_sL^3/8`（每对每结构常数平方）；`\theta=0` Hessian 恒零 | **`[T]`** | §1.2 |
| 六阶系数 `-\beta_sL^3/96`（数值比值 `\to1`） | **`[T]`** | §1.3 |
| `K(\theta)` 谱 `\{0,Q(k,0)/8\times3\}\oplus\{0,Q(k,\pm\theta)/8\times3\}`；`L=2` 逐值 `4\times10^{-15}` | **`[T]`** | §2.1 |
| `V_1=3\sum_{k\ne0}\ln[Q(k,\theta)/Q(k,0)]`；`L=2` 直接行列式核到 `10^{-14}` | **`[T]`** | §2.2 |
| `V_1` 精确 β-无关（`\mathrm{Hess}=\beta K(\theta)`） | **`[T]`** | §2.3 |
| `C_\mu(L)` 公式与逐值；四方向全同、非对角为零 | **`[T]`**（公式/数值） | §2.4 |
| `C_4(L)=-0.42138(1)L^2+O(1)`；`C_3(L)\approx-0.3010L^2` | **`[C]`**（拟合） | §2.4 |
| 自然标度 `V_1(x/L)\to-0.2107x^2`；固定 `\theta` 的 `L^2\theta^2` 增长 | **`[C]`** | §2.4 |
| 一环只给幂、不给稳定隙（`C<0` ⇒ 快子） | **`[T]`**（结构）+ **`[C]`**（频率读数） | §3.3 |
| `\omega_1=1.298/(\sqrt\beta L)`；`\omega_1/\omega^{(0)}=0.3245\beta^{1/2}L^2`；靶轨迹上 `=0.3245\beta^{-83/242}e^{2\gamma_*\beta}` | **`[C]`**（算术） | §3.3 |
| 非微扰量级 `\delta\omega^{\rm NP}\simeq a(\beta)`，`S_{\rm NP}=\gamma_*\beta+O(\ln\beta)` | **`[C]`**（判定）；引 `INDEX` §11.3 | §4.2 |
| 瞬子/扭曲指数 `\ge\pi^2\beta=(11/3)\gamma_*\beta`；`e^{-S_{\rm inst}}/a\le e^{-7.1779\beta}\beta^{-q}` | **`[T]`**（引 `§3bis`/`CF100`）+ 算术 | §4.3 |
| 连续模上无离散隧穿；NP 贡献是 `\theta` 的光滑指数小函数 | **`[T]`**（结构） | §4.4 |
| **C-2** | **`[U]`** | — |

---

## §6 工具与复现（`AGENTS.md` §1、§7、§8.3）

| # | 工具 | 目标/检索式 | 状态 | 命中/结果 |
|---|---|---|---|---|
| 1 | `glob` | `docs/C2ATTACK*` | OK | 5 文件（1/3/4/6/6-THREE-BLOCKS） |
| 2 | `grep` | `toron\|常数模\|瞬子族\|2\pi^2=19.739` @ `docs/*.md` | OK | 250+（关键：`C2ATTACK-6-THREE-BLOCKS` §B/§D、`CF100`、`INDEX` §3bis） |
| 3 | `read` | `docs/C2ATTACK-6-THREE-BLOCKS.md`（全）、`docs/C2ATTACK-4.md` §2、`docs/C2ATTACK-6.md` §1、`docs/INDEX-CANONICAL.md` §3bis/§11.3 | OK | 逐字核 `V(\theta)`、`\omega_{\rm toron}^{(0)}`、`K=\frac14d^Td`、`c_{\rm req}` |
| 4 | `pwsh` | `research/c2attack/c2attack7.py`、`7b.py`、`7c.py`、`7d.py`、`7f.py` | OK（`mem_guard`，峰值 `<0.3 GB`，总 `<5 s`） | §1–§3 全部数值 |
| 5 | `pwsh` | `research/c2attack/c2attack7e3.py`（大 `L` 渐近） | OK（峰值 `78 MB`，`3.3 s`） | `C_4/L^2\to-0.42138`、`C_3/L^2\to-0.3010` |
| 6 | `pwsh` | `c2attack7e.py`（首版大 `L`）；`c2attack7e2.py`（第二版） | `7e.py`：4D 部分 OK，**3D 部分因 mask 广播 bug 崩溃**（脚本错误，非数学/资源）；`7e2.py`：**`MEMORY-KILL`**（`3169 MB > 3072 MB`，`L=128` 的 4D 广播） | 已改分块 + 修 bug（`7e3`）；未把脚本/资源失败记作数学结果 |
| 7 | `python`（经 `mem_guard`） | 全部脚本内 `EST PEAK` 打印、`TIME GUARD`、`timeoutMs\le240000` | OK | `TOOL-FAIL: 0` |

**复现命令**（工作目录 `D:\Dev\math`）：

```powershell
pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack7.py  -MaxMB 2048 -TimeoutSec 280
pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack7b.py -MaxMB 2048 -TimeoutSec 280
pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack7c.py -MaxMB 2048 -TimeoutSec 280
pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack7d.py -MaxMB 2048 -TimeoutSec 280
pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack7e3.py -MaxMB 1536 -TimeoutSec 280
pwsh -NoProfile -File tools/mem_guard.ps1 -Script research/c2attack/c2attack7f.py -MaxMB 1536 -TimeoutSec 280
```

**脚本清单**：`c2attack7.py`（精确势/四阶/六阶、`K(0)`/`K(\theta)` 谱、`C_4(L)`）；`c2attack7b.py`（大 `L` 的 `C_4/L^2` 与 `V_1(\theta)` 扫描）；`c2attack7c.py`（`L=2` 直接行列式对公式）；`c2attack7d.py`（3D 版本）；`c2attack7e3.py`（分块大 `L` 渐近）；`c2attack7f.py`（自然标度、各向同性、非对角）。

**未改他人文件**；本文件只登记 §2.5 的一条更正说明，不编辑 `C2ATTACK-4`。
