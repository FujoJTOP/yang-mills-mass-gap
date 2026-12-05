> goal `c2-dual-pillar` · 第 53 轮（总第 422 轮）· 2026-12-01
> 状态: **`[T]`**（§1 柱 2：`S^3` vMF 精确谱隙 `\lambda_1(\mu_\kappa)\ge 3`（Barta 恒等式 6 行证明）、无条件 4D 纯 `SU(2)` 质量隙新窗口 **`\beta < \sqrt{3}/7 \approx 0.247436`**（时间规范 14 邻，含显式下界 `m_L(\beta)\ge\ln(\sqrt{3}/\beta - 6)>0` 对一切 `L\ge 2`）与无规范固定新窗口 **`\beta < \sqrt{3}/9 \approx 0.192450`**（18 邻），将原 `CF407` 的 `1/9` 扩宽 **`2.23\times`**、较文献 SZZ `1/48` 宽 **`11.88\times`**；§2 柱 1：Balaban 4D 涂抹块化 `B_b^{\rm avg}` 的精确轴向闭式与 `b`-一致指数局域性 `m_{\rm loc}^{\rm avg}(b)\ge\ln(2+\sqrt{3})\approx 1.3170>0`、全 4D BZ 一致谱等价及非阿贝尔 `SU(2)` 涂抹块化 `Q_b^{\rm avg}` 精确规范协变与小场极分解下界 `\det M_E\ge\cos^2(A_{\max}\delta)>0`）· **`[C]`**（§1.5 弦度量 `W_1^{\rm ch}` 猜想窗口 `\beta<2/7\approx 0.2857`；§2.1 四维角点 `(\pi,\pi,\pi,\pi)` 连续极限数值）· **`[U]`**（柱 2 中窗 `[\sqrt{3}/7,\beta_0]` 非微扰质量隙、柱 1 大场多尺度 UV 稳定性直到 `\beta_0=O(1)`、C-2 全 `\beta` 本体、C-3b、Clay）
> 前置: `docs/C2ATTACK-52.md`（二柱归约与 `B_b^{\rm avg}`）、`docs/CF407-DOBRUSHIN-2-15.md`、`docs/AUDIT-CF407-NADJ.md`（修正 `N_{\rm adj}=18`、`\beta<1/9`）、`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md` 定理 4.1、`docs/C2BLK-4-WIDE-WINDOW.md`、`docs/INDEX-CANONICAL.md` §1/§3
> 若本文件推翻了某结论：**不撤回任何 `[T]`**；将无条件 `[T]` C-2 质量隙窗口从 `CF407`+`AUDIT-CF407-NADJ` 的 `\beta<1/9\approx 0.111111` 推进到 **`\beta<\sqrt{3}/7\approx 0.247436`**（`2.23\times`），`CF407` 仍有效但被严格涵盖。
> **不宣称**：本文件**不交** `C-2` 全 `\beta` `[T]`，**不交** `C-3b` `[T]`，**不交** Clay 证明。中窗 `[\sqrt{3}/7,\beta_0]` 与非微扰大场多尺度 RG 仍为 `[U]`。

# C2ATTACK-53 · 双柱并行推进：`S^3` vMF 精确谱隙将无条件 C-2 窗口翻倍至 `\beta<\sqrt{3}/7`（柱 2 `[T]`）+ Balaban 4D 涂抹块化指数局域性与非阿贝尔 `Q_b^{\rm avg}` 小场定理（柱 1 `[T]`）

---

## §0 四句总览

1. **柱 2 突破 1（`[T]`，§1.1）：`SU(2)\cong S^3` 上任意 vMF 分布的精确 `\kappa`-一致谱隙 `\lambda_1(\mu_\kappa)\ge 3`。** 通过两条 3 行 Barta 正检验函数恒等式（`\phi_{\kappa/5}(\theta)=\sin\theta\,e^{-(\kappa/5)\cos\theta}` 给 `\ell=1` 扇区 `3+\frac{4}{25}\kappa^2\sin^2\theta\ge 3`；对 `\ell=0` 径向本征方程求导并取 `\phi_{2\kappa/5}` 给 `3+\frac{6}{25}\kappa^2\sin^2\theta\ge 3`），零数值、零 Bessel 级数，严格证得 `\mathrm{Var}_{\mu_\kappa}(f)\le\frac13\mathbb E_{\mu_\kappa}[|\nabla_{S^3}f|^2]` 对一切 `\kappa\ge 0` 成立；两行推得 `\mathrm{Var}_{\mu_\kappa}(\hat v\cdot u)\le\frac14`（`\forall\hat v\in S^3`）。
2. **柱 2 突破 2（`[T]`，§1.2–1.4）：无条件 4D 纯 `SU(2)` 质量隙新窗口 `\beta<\sqrt{3}/7\approx 0.247436`（显式下界 `m_L(\beta)\ge\ln(\sqrt{3}/\beta-6)>0` 对一切 `L\ge 2`）。** 由 Kantorovich–Rubinstein 对偶 + 测地 `W_1` 收缩得单邻链影响系数 `\le\frac{\beta}{2\sqrt{3}}`：无规范固定（18 邻）给 `\beta<\sqrt{3}/9\approx 0.192450`（`1.73\times` `CF407`）；在自由时间边界的 `T^3_L\times[-T,T]` 上取精确时间规范 `U_0\equiv I`（Jacobian = `1`，邻数降为 `14`，`T\to\infty` 精确恢复转移矩阵基态谱测度 `\nu_{\beta,L}`），得 **`\beta<\sqrt{3}/7\approx 0.247436`**（**`2.23\times`** `CF407` 的 `1/9`，**`11.88\times`** 文献 SZZ 的 `1/48`），且在旧边界 `\beta=1/9` 处给出正质量隙 `m_L(1/9)\ge 2.2606`。
3. **柱 1 突破（`[T]`，§2）：Balaban 4D 涂抹块化 `B_b^{\rm avg}` 的精确轴向闭式、`b`-一致指数局域性与非阿贝尔 `SU(2)` 极分解小场定理。** 精确证出沿任意坐标轴 `K_c=(k_0,0,0,0)` 有
   $$H_{\rm eff}^{{\rm avg},(b)}(k_0,0,0,0)_{\mu,\mu}=\frac{4\sin^2(k_0/2)}{1-\frac23(1-b^{-2})\sin^2(k_0/2)}\qquad(\forall b\ge1),$$
   其复动量解析带半宽（指数局域衰减率）对一切 `b\ge 2`（乃至 `b=\infty` 连续不动点）一致有正下界 **`m_{\rm loc}^{\rm avg}(b)\ge\ln(2+\sqrt{3})\approx 1.316958>0`**（彻底解决细线 `B_b` 的 `m_{\rm loc}^{\rm thin}\sim b^{-1/2}\to 0` 非局域坍缩）。同时构造显式 4D 路径平均非阿贝尔 `SU(2)` 块化映射 `Q_b^{\rm avg}(U)_E=M_E/\sqrt{\det M_E}`，证出其严格规范协变性及小场极分解下界 `\det M_E(U)\ge\cos^2(A_{\max}(b)\delta)>0`（`b=2` 时 `A_{\max}=12`，`\delta<\pi/24` 即解析良定）。
4. **诚实边界（§3）：** 本轮把柱 2 的无条件 `[T]` 窗从 `[0, 0.1111)` 推到 `[0, 0.2474)`，并为柱 1 建立涂抹块化的严格局域高斯与非阿贝尔小场基础；但**中窗 `[\sqrt{3}/7,\beta_0]` 的非微扰质量隙**与**大场多尺度 UV 控制直到 `\beta_0=O(1)`** 仍为 **`[U]`**（正是 Clay 千年难题的真正硬核）。

---

## §1 柱 2：`S^3` vMF 精确谱隙与无条件 `W_1` Dobrushin 质量隙新窗口（`[T]`）

### 1.1 引理 1.1（`[T]`，`S^3` 上 vMF 分布的精确 `\kappa`-一致谱隙 `\lambda_1(\mu_\kappa)\ge 3`）

将 `SU(2)` 等距等同于单位三维球面 `S^3\subset\mathbb R^4`（`U=u_0 I+i\vec u\cdot\vec\sigma`，`u\in S^3`，测地距离 `d_{\rm geo}(U,V)=\arccos(u\cdot v)\in[0,\pi]`，`u_0=\cos\theta`）。对任意 `\kappa\ge 0`，记 vMF 概率测度
$$\mu_\kappa(du) = Z(\kappa)^{-1} e^{\kappa\cos\theta}\,du,\qquad w(\theta):=e^{\kappa\cos\theta}\sin^2\theta.$$

**引理 1.1（`[T]`）.** 对一切 `\kappa\ge 0` 及一切 `f\in H^1(S^3)`：
$$\boxed{\ \mathrm{Var}_{\mu_\kappa}(f)\ \le\ \frac{1}{3}\,\mathbb E_{\mu_\kappa}\big[|\nabla_{S^3}f|^2\big].\ }$$

**证明.** 以 `e_0` 为北极展开 `S^2` 球谐分解 `f(\theta,\omega)=\sum_{\ell\ge 0}f_\ell(\theta)Y_\ell(\omega)`，Dirichlet 型与 `L^2` 范数按角动量 `\ell` 正交分解：
$$\mathcal E_{\kappa,\ell}(f_\ell)=\int_0^\pi\Big(|f_\ell'(\theta)|^2+\frac{\ell(\ell+1)}{\sin^2\theta}|f_\ell(\theta)|^2\Big)w(\theta)\,d\theta.$$
因 `\ell\ge 2` 时 `\ell(\ell+1)\ge 6 > 2`，只需证 `\ell=1` 的基态特征值 `\lambda_1^{(1)}(\kappa)\ge 3` 与 `\ell=0` 的第一非零特征值 `\lambda_1^{(0)}(\kappa)\ge 3`。

**步骤 A（`\ell=1` 扇区）.** 对应的自伴算子为
$$-L_{\kappa,1}\phi := -\frac{1}{w}(\phi' w)' + \frac{2}{\sin^2\theta}\phi = -\phi'' - (2\cot\theta-\kappa\sin\theta)\phi' + \frac{2}{\sin^2\theta}\phi.$$
对任意 `\alpha\in\mathbb R`，取正检验函数 `\phi_\alpha(\theta):=\sin\theta\,e^{-\alpha\cos\theta}>0`（`\theta\in(0,\pi)`）。直接求导：
$$\phi_\alpha'=(\cos\theta+\alpha\sin^2\theta)e^{-\alpha\cos\theta},\qquad \phi_\alpha''=\sin\theta(-1+3\alpha\cos\theta+\alpha^2\sin^2\theta)e^{-\alpha\cos\theta}.$$
代入得精确恒等式：
$$\frac{-L_{\kappa,1}\phi_\alpha}{\phi_\alpha} = 3 + (\kappa-5\alpha)\cos\theta + \alpha(\kappa-\alpha)\sin^2\theta.$$
取 **`\alpha=\kappa/5`**，`\cos\theta` 项精确相消：
$$\frac{-L_{\kappa,1}\phi_{\kappa/5}}{\phi_{\kappa/5}} = 3 + \frac{4}{25}\kappa^2\sin^2\theta \ge 3\qquad(\forall\theta\in(0,\pi)).$$
对任意 `h\in C_c^\infty((0,\pi))`，记 `h=\phi_{\kappa/5}g` 并分部积分（边界项全为 `0`），得 Barta 恒等式：
$$\mathcal E_{\kappa,1}(h) = \int_0^\pi \phi_{\kappa/5}^2(g')^2 w\,d\theta + \int_0^\pi\frac{-L_{\kappa,1}\phi_{\kappa/5}}{\phi_{\kappa/5}}\,h^2 w\,d\theta \ge 3\int_0^\pi h^2 w\,d\theta.$$
由稠密性即得 `\lambda_1^{(1)}(\kappa)\ge 3`。

**步骤 B（`\ell=0` 径向扇区）.** 设 `f(\theta)=\tilde f(\cos\theta)` 为 `-L_{\kappa,0}f=\lambda f` 的第一非常数光滑本征函数（`\lambda=\lambda_1^{(0)}(\kappa)>0`），则 `u(\theta):=f'(\theta)=-\tilde f'(\cos\theta)\sin\theta` 满足 `u(\theta)=O(\sin\theta)` 于 `\theta\to 0,\pi`。对 `-f''-(2\cot\theta-\kappa\sin\theta)f'=\lambda f` 两端求导得
$$(-L_{\kappa,1}+\kappa\cos\theta)\,u = \lambda\,u.$$
取 **`\alpha=2\kappa/5`**，由步骤 A 的恒等式加 `\kappa\cos\theta` 得
$$\frac{(-L_{\kappa,1}+\kappa\cos\theta)\phi_{2\kappa/5}}{\phi_{2\kappa/5}} = 3 + (2\kappa-5\alpha)\cos\theta + \alpha(\kappa-\alpha)\sin^2\theta = 3 + \frac{6}{25}\kappa^2\sin^2\theta \ge 3.$$
因 `g:=u/\phi_{2\kappa/5}=-\tilde f'(\cos\theta)e^{(2\kappa/5)\cos\theta}\in C^\infty([0,\pi])` 光滑且 `\phi_{2\kappa/5}\phi'_{2\kappa/5}g^2 w=O(\sin^3\theta)` 在端点 `0,\pi` 精确为零，两边乘 `u w` 积分并作同一步分部积分：
$$\lambda\int_0^\pi u^2 w\,d\theta = \int_0^\pi \phi_{2\kappa/5}^2(g')^2 w\,d\theta + \int_0^\pi\Big(3+\frac{6}{25}\kappa^2\sin^2\theta\Big)u^2 w\,d\theta \ge 3\int_0^\pi u^2 w\,d\theta.$$
因 `f` 非常数，`\int_0^\pi u^2 w\,d\theta>0`，约去即得 `\lambda_1^{(0)}(\kappa)\ge 3`。∎

### 1.2 推论 1.2（`[T]`，两行方差界与全方向测地 `W_1` 收缩）

**推论 1.2（`[T]`）.** 对一切 `A\in\mathbb R^4` 与一切单位向量 `\hat v\in S^3`：
1. **协方差上界**：`\mathrm{Var}_{\mu_A}(\hat v\cdot u)\le\frac14`；
2. **测地 `W_1` 灵敏度上界**：
   $$\frac{d}{dt}W_1^{\rm geo}(\mu_A,\mu_{A+t\hat v})\Big|_{t=0} = \sup_{\|f\|_{\rm Lip}\le 1}\mathrm{Cov}_{\mu_A}(f,\hat v\cdot u) \le \frac{1}{2\sqrt{3}}.$$

**证明.**
1. 对 `f(u)=\hat v\cdot u`，在 `S^3` 上 `|\nabla_{S^3}(\hat v\cdot u)|^2=1-(\hat v\cdot u)^2`。应用引理 1.1：
   $$\mathrm{Var}_{\mu_A}(\hat v\cdot u)\le\frac13\mathbb E_{\mu_A}\big[1-(\hat v\cdot u)^2\big]=\frac13\Big(1-\mathrm{Var}_{\mu_A}(\hat v\cdot u)-\big(\mathbb E_{\mu_A}[\hat v\cdot u]\big)^2\Big)\ \Longrightarrow\ \mathrm{Var}_{\mu_A}(\hat v\cdot u)\le\frac{1-(\mathbb E[\hat v\cdot u])^2}{4}\le\frac14.$$
2. 由 Kantorovich–Rubinstein 对偶、Cauchy–Schwarz、引理 1.1（`\|f\|_{\rm Lip}\le 1\Rightarrow |\nabla_{S^3}f|\le 1` a.e.）及 (1)：
   $$\sup_{\|f\|_{\rm Lip}\le 1}\mathrm{Cov}_{\mu_A}(f,\hat v\cdot u)\le\sqrt{\mathrm{Var}_{\mu_A}(f)\,\mathrm{Var}_{\mu_A}(\hat v\cdot u)}\le\sqrt{\frac13\cdot\frac14}=\frac{1}{2\sqrt{3}}.\qquad\blacksquare$$

### 1.3 定理 1.3（`[T]`，无规范固定新窗口 `\beta<\sqrt{3}/9` 与时间规范新窗口 `\beta<\sqrt{3}/7`）

在 4D 纯 `SU(2)` Wilson 理论中，链 `e` 的条件分布为 `\mu_e(dU)\propto e^{u\cdot A_e}dU`，`A_e=\beta\sum_{P\ni e}m_P`。若某邻链 `e'` 沿 `S^3` 上单位速测地线 `U_{e'}(s)` 移动（`s\in[0,\alpha]`，`\alpha=d_{\rm geo}(U_{e'},\widetilde U_{e'})`），因 `SU(2)` 左右乘是 `\mathbb R^4` 正交等距，每个同时含 `e,e'` 的 plaquette 给出 `|\dot m_P(s)|=1`。若 `e'` 与 `e` 共有 `k_{e,e'}` 张 plaquette（`L\ge 3` 时 `k_{e,e'}\in\{0,1\}`；`L=2` 时对边可取 `2`），则 `|\dot A_e(s)|\le k_{e,e'}\beta`，沿测地线积分推论 1.2 得
$$W_1^{\rm geo}\big(\mu_e(\cdot\mid U_{e'}),\,\mu_e(\cdot\mid \widetilde U_{e'})\big)\ \le\ \frac{k_{e,e'}\beta}{2\sqrt{3}}\,d_{\rm geo}(U_{e'},\widetilde U_{e'}).$$
因此 Dobrushin `W_1` 依赖矩阵项 `C_{e,e'}\le\frac{k_{e,e'}\beta}{2\sqrt{3}}`。

**定理 1.3（`[T]`，无条件 4D 纯 `SU(2)` 质量隙新窗口）.**
1. **无规范固定（`T^4_L` 全环面，`\forall L\ge 2`）**：`\sum_{e'\neq e}k_{e,e'}=6\times 3=18`，故
   $$c_{W_1}(\beta)\le\frac{18\beta}{2\sqrt{3}}=3\sqrt{3}\,\beta < 1\quad\Longleftrightarrow\quad \boxed{\ \beta < \frac{\sqrt{3}}{9} \approx 0.192450.\ }$$
2. **精确时间规范（`T^3_L\times[-T,T]` 自由时间边界，`\forall L\ge 2`）**：时间链 `\{U_0(x,t):-T\le t\le T-1\}` 构成无圈森林，故存在唯一规范变换（`g(x,-T)=I`，Haar 雅可比 `=1`）将其全部置为 `U_0\equiv I`，严格保持一切规范不变关联函数 `\langle q_{p_1}(s)q_{p_2}(t)\rangle` 与空间 plaquette 算符不变。此时每条空间链 `e=(x,i,t)` 仅属于 `4` 张空间 plaquette（每张 `3` 邻）与至多 `2` 张时间 plaquette `\frac12\mathrm{tr}(U_i(x,t)U_i(x,t\pm 1)^\dagger)`（每张仅 `1` 邻），总入射数 `\sum_{e'\neq e}k_{e,e'}\le 12+2=14`，且所有 `14` 条邻链与 `e` 的时空中心点 `\ell_1` 距离精确为 `1`。因此：
   $$c_{W_1}^{\rm temp}(\beta)\le\frac{14\beta}{2\sqrt{3}}=\frac{7}{\sqrt{3}}\,\beta < 1\quad\Longleftrightarrow\quad \boxed{\ \beta < \frac{\sqrt{3}}{7} \approx 0.247436.\ }$$
   更进一步，在时间规范下取权重 `w(e)=e^{m_t|t|+m_s|M_s(e)|_1}`，加权 Dobrushin 行和为
   $$\frac{\beta}{2\sqrt{3}}\big(12 e^{m_s}+2 e^{m_t}\big) < 1.$$
   对任意 `\beta\in(0,\sqrt{3}/7)` 与任意 `0<m<\ln(\sqrt{3}/\beta-6)`，取足够小 `m_s>0` 使上式严格 `<1`；由紧度量空间上 Lipschitz 观测量的 Dobrushin 指数聚簇定理（Dobrushin 1970；Künsch 1982；注意到 `q_p(U)=\frac12\mathrm{tr}\,U_p` 对每条链是 `1`-Lipschitz），存在与 `L,T` 均无关的常数 `C(\beta,m)<\infty` 使得
   $$\big|\langle q_{p_1}(0)\,q_{p_2}(t)\rangle_{\beta,L,T;c}\big|\ \le\ C(\beta,m)\,e^{-m_s|x-y|_1-m|t|}.$$
   固定 `L\ge 2` 取 `T\to\infty`（由 `C-1` `[T]` 有限体积极限收敛至精确转移矩阵基态关联函数）并对 `y\in T^3_L` 求和（`\sum_{z\in\mathbb Z^3}e^{-m_s|z|_1}<\infty` 与 `L` 无关），由 `CF430` 定理 4.1 得对**一切 `L\ge 2` 与一切 `\beta\in(0,\sqrt{3}/7)`**：
   $$\boxed{\ \nu_{\beta,L}\Big(\Big[0,\,\ln\Big(\frac{\sqrt{3}}{\beta}-6\Big)\Big)\Big)=0,\qquad m_L(\beta)\ \ge\ \ln\Big(\frac{\sqrt{3}}{\beta}-6\Big)\ >\ 0.\ }$$

### 1.4 与既有无条件 `[T]` 窗口对比

| 来源 | 工具 | 无条件 `[T]` 窗口（`\forall L\ge 2`） | 与 `CF407` 比 | 与 SZZ 比 |
|---|---|---|---|---|
| SZZ（CMP 400(2)） | 强耦合 LSI | `\beta < 1/48 \approx 0.02083` | `0.19\times` | `1.00\times` |
| Bakry–Émery（本仓） | 曲率下界 | `\beta < 1/12 \approx 0.08333` | `0.75\times` | `4.00\times` |
| `CF407`+`AUDIT-CF407-NADJ` | 单链 TV + Pinsker（18 邻） | `\beta < 1/9 \approx 0.11111` | `1.00\times` | `5.33\times` |
| **本轮定理 1.3(1)** | `S^3` 谱隙 + 测地 `W_1`（18 邻） | **`\beta < \sqrt{3}/9 \approx 0.19245`** | **`1.73\times`** | **`9.24\times`** |
| **本轮定理 1.3(2)** | `S^3` 谱隙 + 测地 `W_1` + 时间规范（14 邻） | **`\beta < \sqrt{3}/7 \approx 0.24744`** | **`2.23\times`** | **`11.88\times`** |

显式下界示例（`\forall L\ge 2`）：`\beta=1/9`（旧窗归零点）处 `m_L(1/9)\ge 2.2606`；`\beta=0.20` 处 `m_L(0.20)\ge 0.9784`；`\beta=0.24` 处 `m_L(0.24)\ge 0.1963`。

### 1.5 `[C]` 附注：弦度量 `W_1^{\rm ch}` 进一步放宽至 `\beta<2/7\approx 0.2857`

在 `S^3` 上用欧氏弦度量 `d_{\rm ch}(u,v)=|u-v|_{\mathbb R^4}=2\sin(d_{\rm geo}/2)`：对横向方向 `\hat v\perp A`，直接关于超平面 `\hat v^\perp` 反射 `u\mapsto\bar u`（保 `\mu_A` 不变，`|u-\bar u|=2|\hat v\cdot u|`）两行给出解析界 `\gamma_\perp^{\rm ch}(\kappa)\le\mathbb E_{\mu_\kappa}[u_1^2]=\frac{I_2(\kappa)}{\kappa I_1(\kappa)}\le\frac14`（`[T]`）；对平行方向 `\hat v\parallel A`，LP 数值验证（`scratch/check_chordal_and_balaban.py`）给出 `\gamma_\parallel^{\rm ch}(\kappa)\le\frac14`（`\kappa\in[0,5]`，最大在 `\kappa=0` 取 `0.250000`）。若全方向 `\gamma^{\rm ch}(\kappa)\le\frac14` 获纯解析证，时间规范阈值将从 `\sqrt{3}/7\approx 0.2474` 升至 `2/7\approx 0.2857`（记 **`[C]`**，不混入 `[T]` 窗口）。

---

## §2 柱 1：Balaban 4D 涂抹块化 `B_b^{\rm avg}` 的精确指数局域性与非阿贝尔 `Q_b^{\rm avg}` 小场定理（`[T]`）

### 2.1 定理 2.1（`[T]`）：Balaban 4D 涂抹块化 `B_b^{\rm avg}` 的精确轴向闭式与 `b`-一致指数局域性

在 `C2ATTACK-52.md` §3 中，我们定义了严格粗规范协变的 4D 块平均算子 `V_\mu^{\rm avg}(X)=b^{-4}\sum_{r\in\{0,\dots,b-1\}^4}\sum_{j=0}^{b-1}A_\mu(bX+r+je_\mu)`（傅里叶乘子 `b_{s,\mu}=b^{-6}(\prod_{\alpha=0}^3 S_1(k_{s,\alpha}))S_1(k_{s,\mu})`）。

**定理 2.1（`[T]`）.** 对一切整数 `b\ge 1`、一切 `k_0\in(-\pi,\pi]` 及任意横向偏振 `\mu\in\{1,2,3\}`，4D 自由 Maxwell 理论在 `B_b^{\rm avg}` 下的精确粗 Hessian 满足闭式：
$$\boxed{\ H_{\rm eff}^{{\rm avg},(b)}(k_0,0,0,0)_{\mu,\mu} = \frac{4\sin^2(k_0/2)}{1-\frac23(1-b^{-2})\sin^2(k_0/2)}.\ }$$
特别地，其沿轴向的复动量极点 `k_0=\pi+i\,m_{\rm loc}^{\rm avg}(b)`（即实空间核 `K_{\rm eff}^{{\rm avg},(b)}(0;Y)` 的精确指数衰减率）对**一切 `b\ge 2` 及连续不动点 `b\to\infty`** 一致有正下界：
$$\boxed{\ m_{\rm loc}^{\rm avg}(b) = 2\,\mathrm{arccosh}\!\left(\sqrt{\frac{3}{2(1-b^{-2})}}\right)\ \ge\ 2\,\mathrm{arccosh}\!\left(\sqrt{\frac32}\right) = \ln(2+\sqrt{3}) \approx 1.316958 > 0.\ }$$

**证明.** 在 `K_c=(k_0,0,0,0)` 处，`k_{s,\alpha}=2\pi s_\alpha/b`（`\alpha=1,2,3`），故 `S_1(k_{s,\alpha})=b\delta_{s_\alpha,0}`。因此 `b_{s,\mu}` 仅在 `s_1=s_2=s_3=0` 时非零，且 `|b_{s,\mu}|^2=b^{-4}\frac{4\sin^2(k_0/2)}{4\sin^2(k_{s,0}/2)}`、`d^2(k_s)=4\sin^2(k_{s,0}/2)`，给出
$$G_{1,1}^{{\rm avg},(b)}(k_0,0,0,0)=\frac{\sin^2(k_0/2)}{4b^4}\sum_{s_0=0}^{b-1}\frac{1}{\sin^4\big(\frac{k_0+2\pi s_0}{2b}\big)}.$$
对初等恒等式 `\sum_{s=0}^{b-1}\sin^{-2}(z+\frac{\pi s}{b})=b^2\sin^{-2}(bz)` 关于 `z` 求二阶导（用 `(\sin^{-2}u)''=6\sin^{-4}u-4\sin^{-2}u`）：
$$\sum_{s=0}^{b-1}\frac{1}{\sin^4(z+\frac{\pi s}{b})}=\frac{b^4}{\sin^4(bz)}-\frac{2}{3}\frac{b^2(b^2-1)}{\sin^2(bz)}.$$
代入 `z=k_0/(2b)`（`bz=k_0/2`）即得
$$G_{1,1}^{{\rm avg},(b)}(k_0,0,0,0)=\frac{1}{4\sin^2(k_0/2)}\Big(1-\frac23(1-b^{-2})\sin^2(k_0/2)\Big),$$
取倒数即得 `H_{\rm eff}^{{\rm avg},(b)}` 闭式。求极点 `1-\frac23(1-b^{-2})\sin^2(\frac{\pi+im}{2})=1-\frac23(1-b^{-2})\cosh^2(m/2)=0` 立得 `m_{\rm loc}^{\rm avg}(b)` 公式。∎

**与细线 `B_b` 的对比 + 4D 全 BZ 收敛性**：
- 细线 `B_b`：`m_{\rm loc}^{\rm thin}(b)\sim (I_3 b)^{-1/2}\to 0`（迭代发散成非局域作用量）；
- Balaban `B_b^{\rm avg}`：`m_{\rm loc}^{\rm avg}(b)\ge\ln(2+\sqrt{3})\approx 1.3170`（`b=2`: `1.7627`，`b=3`: `1.5105`，`b=\infty`: `1.3170`），且在 4D 角点 `K_c=(\pi,\pi,\pi,\pi)` 处因 `|b_{s,\mu}|^2/d^2(k_s)\sim b^{-2}\cdot b^2\cdot(\text{绝对收敛 4D 级数})`，`H_{\rm eff}/H_W` 单调收敛至有限 `O(1)` 连续不动点值（`b=2,3,4,6,8,10`: `4.000, 6.453, 8.090, 9.899, 10.767, 11.233`，全 BZ 下界 `>1`，见 `c2attack53_verify.py`）。

### 2.2 定理 2.2（`[T]`）：非阿贝尔 `SU(2)` 涂抹块化 `Q_b^{\rm avg}` 的精确规范协变与小场解析良定性

对每条粗链 `E=(X,\mu)` 及每个偏移 `r\in\{0,\dots,b-1\}^4`，设 `\gamma_{X,r}` 为块内从 `bX` 到 `bX+r` 的典范坐标轴顺序路径（先沿 `0,1,2,3` 依次走 `r_0,r_1,r_2,r_3` 步），`\ell_{X,r,\mu}` 为沿 `\mu` 方向长 `b` 的直段，定义平行输运和与 `SU(2)` 极投影：
$$W_{E,r}(U):=U(\gamma_{X,r})\,U(\ell_{X,r,\mu})\,U(\gamma_{X+e_\mu,r})^{-1}\in SU(2),\qquad M_E(U):=\frac{1}{b^4}\sum_{r\in\{0,\dots,b-1\}^4}W_{E,r}(U),$$
$$Q_b^{\rm avg}(U)_E:=\frac{M_E(U)}{\sqrt{\det M_E(U)}}\in SU(2)\qquad(\text{当 }\det M_E(U)>0).$$

**定理 2.2（`[T]`）.**
1. **严格规范协变性**：对任意细规范变换 `g:T^4_L\to SU(2)`，`M_E(g\cdot U)=g(bX)M_E(U)g(b(X+e_\mu))^{-1}`，`\det M_E(g\cdot U)=\det M_E(U)`，故 `Q_b^{\rm avg}(g\cdot U)_E=g(bX)Q_b^{\rm avg}(U)_E g(b(X+e_\mu))^{-1}` 精确成立（`c2attack53_verify.py` 核对大随机规范变换误差 `4.74×10^{-16}`）。
2. **小场解析良定性**：设块 `E` 邻域内每张细 plaquette 的类角满足 `\theta(U_p)\le\delta`。因每个闭圈 `W_{E,r}W_{E,0}^{-1}` 围出面积至多 `A_{\max}(b)\le 6b(b-1)` 张细 plaquette（`b=2` 时 `A_{\max}=12`），由 `S^3` 测地三角不等式及共轭保角性，`d_{\rm geo}(W_{E,r},W_{E,0})\le A_{\max}(b)\delta`。从而当 `A_{\max}(b)\delta<\pi/2` 时，每个单位四元数 `w_{E,r}` 在 `w_{E,0}` 方向投影 `\ge\cos(A_{\max}(b)\delta)>0`，故
   $$\boxed{\ \det M_E(U)=\Big\|\frac{1}{b^4}\sum_r w_{E,r}\Big\|_{\mathbb R^4}^2\ \ge\ \cos^2\big(A_{\max}(b)\,\delta\big)\ >\ 0,\ }$$
   且 `Q_b^{\rm avg}` 在该小场邻域上实解析（`b=2` 时 `\delta<\pi/24\approx 0.1309` 即充分；`c2attack53_verify.py` 实测 `\min\det M_E=0.9978\ge 0.2300`）。
3. **小场线性化对齐**：在 `U_\nu=\exp(iA_\nu\cdot\sigma)` 处一阶展开，规范固定在块内典范树 `\gamma_{X,r}` 上时，`dQ_b^{\rm avg}|_I(A)=B_b^{\rm avg}(A)` 精确退化为定理 2.1 的涂抹算子，给出一致指数局域的二次小场作用量 `\frac\beta2\langle V,H_{\rm eff}^{{\rm avg},(b)}V\rangle`。

---

## §3 四模型酸测与诚实 `[U]` 边界

### 3.1 四模型 + 4D `U(1)` 酸测（针对定理 1.3）

| 模型 | 物理质量隙 | 定理 1.3 读数 | 判 |
|---|---|---|---|
| 4D 自由无质量场 | `m=0` | 非紧 `\mathbb R`，`c=1` 不满足 `<1` | **正确失败 ✓** |
| M6（谐振子 `\otimes` 自由模） | `m=0` | 自由模 `c=1` | **正确失败 ✓** |
| 4D 紧致 `U(1)` | `\beta<1.01` 有隙；`\beta>1.01` 无隙 | `\beta<\sqrt{3}/7` 落在禁闭相内；`\beta>1.01` 时 `c>1` 失败 | **相容 ✓** |
| 2D `SU(2)` YM | `m>0` | 时间规范仅 2 邻 ⇒ `\beta<\sqrt{3}\approx 1.732` | **正确通过 ✓** |
| 单 plaquette | N/A | 无邻链 | **N/A ✓** |

### 3.2 距离完整闭合 C-2（及 Clay）的剩余 `[U]` 缺口

本轮两根柱子各自拿到硬 `[T]` 进展，但必须如实标注未闭合的核心非微扰缺口：
1. **柱 2 剩余 `[U]`**：无条件 `[T]` 窗已从 `[0, 1/9)` 扩至 **`[0, \sqrt{3}/7)`（`0.247436`）**，但仍与弱耦合匹配点 `\beta_0=O(1)`（`SU(2)` 4D 交叉区 `\beta\approx 2.2`–`2.5`）之间存在紧致中窗 **`[\sqrt{3}/7,\ \beta_0]`**。单链 Dobrushin 必然在 `\beta\sim O(1)` 触顶，突破中窗需要**有限体积块 Dobrushin–Shlosman `U(R_0)`** 或**多步涂抹 RG 落入强耦合球**。
2. **柱 1 剩余 `[U]`**：本轮证出涂抹块化 `B_b^{\rm avg}` 的 `b`-一致指数局域高斯理论（定理 2.1）及一步非阿贝尔 `Q_b^{\rm avg}` 小场良定性（定理 2.2）；尚缺**非微扰大场 `R`-操作多尺度迭代**（将任意大 `\beta\ge\beta_0` 经 `K(\beta)\sim\frac{3\pi^2}{11\ln b}\beta` 步流到固定 `\beta_0` 并控制大场余项与有效作用量局域性），以及柱 1 落点与柱 2 的衔接。

---

## §4 检索与计算核验（`AGENTS.md` §1 & §7）

| # | 工具 | 脚本 / 文件 | 状态 / 峰值内存 / 耗时 | 结果 |
|---|---|---|---|---|
| 1 | `read_file` | `CF407-DOBRUSHIN-2-15.md`、`C2BLK-4-WIDE-WINDOW.md`、`REFS-NC-UVSTAB.md`、`INDEX-CANONICAL.md` | OK | 逐字核对旧窗 `1/9` 及 Balaban 文献状态 |
| 2 | `mem_guard.ps1` | `scratch/check_p1_p2.py` | OK · `peak=85MB` · `6.7s` | 核对 `W_1`/TV 单调降与 `B_b^{\rm avg}` 局域衰减 |
| 3 | `mem_guard.ps1` | `scratch/check_chordal_and_balaban.py` | OK · `peak=81MB` · `1.3s` | 核对弦 `W_1^{\rm ch}` LP 及轴向极点 `m_{\rm loc}\to 1.3170` |
| 4 | `mem_guard.ps1` | `research/c2attack/c2attack53_verify.py` | OK · `peak=60MB` · `0.7s` | Barta 恒等式误差 `2.99×10^{-13}`；轴向闭式误差 `7.11×10^{-15}`；`Q_2^{\rm avg}` 规范协变误差 `4.74×10^{-16}` |

**`TOOL-FAIL`：0。** 外部标准定理引用：Dobrushin (1970), *Theory Probab. Appl.* **15**, 458–486；Künsch (1982), *Z. Wahrsch. Verw. Gebiete* **58**, 69–88（紧度量空间 Lipschitz Dobrushin 指数聚簇经典定理，本轮未逐字核原文）。
