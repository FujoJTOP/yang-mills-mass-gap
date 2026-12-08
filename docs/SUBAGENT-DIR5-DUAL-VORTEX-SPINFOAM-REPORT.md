> goal `2B-B-nonperturbative-crossover` · 第 577 轮（Dir5 子代理专项） · 2026-12-08
> 状态: `[T]`（精确障碍定理与定量界全部解析+数值核验，`VIOLATIONS=0`、`TOOL-FAIL=0`）+ `[NG]`（3 类核心交叉窗候选路线全部严格否证）· 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/p2_r576_dir3_quenched_z2_and_aniso_flow_probe.py`, `docs/R558-M4-7N-ADJOINT-APBC-ISOMORPHISM-AND-4D-CASIMIR.md`
> 撤回声明: 无撤回（纯新增定向研究；未编辑 `lean/` 或 `docs/position-current.html`）

# Direction 5 深度报告：4D 纯 $SU(2)$ 厚涡旋局域化、$6j/15j$ 自旋泡沫符号障碍与 3+1D 规范轨道体积 Jacobian 的严格数学与三试金石审计

> **核心结论（零美化，先看底线）**：本轮对过去 575 轮从未检验过的 **Direction 5 三大非微扰/非阿贝尔方向**进行了完整的解析推导与精确 `mem_guard` 数值核验。结果发现 **5 条新的精确 `[T]` 定理/恒等式**，同时给出 **4 条铁板钉钉的 `[NG]` 障碍裁定**：在 **不引入真正的多尺度 4D 块化重整化（同时保 4D Bianchi 恒等式与非阿贝尔对数渐近自由）** 的前提下，单尺度厚涡旋局域化、4D Migdal–Kadanoff 键移、entrywise 正优控制自旋泡沫（$|\{6j\}|^3, |15j|$）以及单切片 3D 规范轨道 Jacobian（3+1D Karabali–Nair）**均无法跨越深交叉窗 $\beta \in (1.0, 5.3)$ 并同时通过三项试金石测试**。

---

## §0 三项试金石总览表（所有候选机制一表裁决）

三项强制试金石（任何跨越 $\beta \in (1.0, 5.3)$ 的证明机制必须在以下三者上**全部失效**）：
- **Litmus 1**：4D 自由 Maxwell 场（$m = 0$，必须 FAIL）
- **Litmus 2**：4D 紧致 $U(1)$ 库仑相 $\beta \ge 1.011$（$m = 0$，Fröhlich–Spencer 1982，必须 FAIL）
- **Litmus 3**：4D 无质量 Ad-APBC Casimir 自由场（$S_{\rm cl} = 0$ 但 $m = 0$，见 `R558-M4-7N-ADJOINT-APBC-ISOMORPHISM-AND-4D-CASIMIR.md`，必须 FAIL）

| 机制 / 路线 | 状态 | Litmus 1 (Maxwell) | Litmus 2 ($U(1)$, $\beta\ge 1.011$) | Litmus 3 (Ad-APBC) | 能否跨越 $\beta\in(1.0, 5.3)$？核心原因 |
|---|---|---|---|---|---|
| **1A. Dirichlet 局域厚中心涡旋 $[0,\ell]^2\times T_L^2$** | `[T]` + `[NG]` | **FAIL**（同动作） | **FAIL**（与 $U(1)$ 经典作用量**精确相等**） | PASS | **否 `[NG]`**：$SU(2)\cong S^3$ 双不变测地三角不等式强迫 $S_{\min}^{SU(2)}(D_\ell) \equiv S_{\min}^{U(1)}(D_\ell) = \ell^2(1-\cos(\pi/\ell^2))$（§1.1） |
| **1B. 4D 局域瞬子 / $Q=\tfrac{1}{2}$ toron** | `[T]` + `[NG]` | PASS ($\pi_3=0$) | PASS ($\pi_3=0$) | PASS | **否 `[NG]`**：$S_{\rm inst}\ge 2\pi^2\beta_W \approx 19.74\beta_W$、$S_{\rm toron}\ge \pi^2\beta_W \approx 9.87\beta_W \gg c_{\rm req}=2.692$，在 $\beta\in(1.0,5.3)$ 呈 $10^{-9}\text{--}10^{-45}$ 压制 |
| **1C. 4D Migdal–Kadanoff 键移 / Tomboulis (2007)** | `[NG]` | PASS（$\beta'=\beta$ 不动线） | **CATASTROPHIC FAIL**（在 $\beta\in[1.05,2.00]$ 误把 $U(1)$ 库仑相推向 $\beta_{\rm eff}\to 0$！） | PASS | **否 `[NG]`**：键移破坏 4D Bianchi 恒等式，违反 Litmus 2；且 Tomboulis (2007) 比值 $Z_{\rm tw}/Z_0$ 存在 $\alpha_{\rm tw}^* \neq \alpha^*$ 比值界障碍（§1.2） |
| **1D. 精确 $\mathcal{C}_1$ 电通量转移矩阵 + $s$-积分各向异性流** | `[T]`（诊断工具） | PASS | PASS（$U(1)$ $F_{\rm tw}$ 随 $L$ 增长至 $\frac{\pi^2}{2}\beta$；$SU(2)$ 在 $L=3$ 塌缩） | PASS（Ad-APBC 为 $O(1)$ Casimir） | **仅诊断 `[C]`**：给出精确表象，但缺少把有限体 $F_{\rm tw}(\ell^4) < \varepsilon_*$ 严格黏合到 $F_{\rm tw}((2\ell)^4)$ 的无边界耦合子乘不等式（§1.3） |
| **2A. 4D 自旋泡沫 $15j$ / $K_4$ $\{6j\}^3$ 绝对值正优界** | `[T]` + `[NG]` | PASS | PASS（$U(1)$ 恒正，无符号问题） | PASS | **否 `[NG]`**：$15j$ 在 $j_{\max}=3$ 达 $50.7\%/49.3\%$ 符号振荡（$|\sum|/\sum|\cdot|=0.0947$）；$K_4$ 上取 $|\{6j\}|^3$ 直接破坏格面对易子（$[M_0,M_1]$ 从 $8.9\times 10^{-16}$ 暴涨至 $0.192$）且谱隙塌化（§2.1–2.2） |
| **2B. 精确 4D 6-staple 单连键 Schur 积分** | `[T]` + `[NG]` | PASS | **部分 FAIL**（Wilson $U(1)$ 亦有 $-\frac{1}{2R}$ 软化） | PASS | **否 `[NG]`**：单连键 $SU(2)$ 仅给局域常数软化 $\Delta\beta_{\rm link} \to -0.25$（vs $U(1)$ $-0.083$），不含多连键非阿贝尔渐近自由（§2.3） |
| **3A. 定性「3D 空间切片有隙 $\Rightarrow$ 4D 有隙」** | `[T]` + `[NG]` | PASS | **IRONCLAD FAIL**（3D $U(1)$ 全 $\beta>0$ 有隙，4D $U(1)$ 无隙！） | PASS | **否 `[NG]`**：Göpfert–Mack (1982) + Fröhlich–Spencer (1982) 直接否证一切不依赖定量比值的 3D$\to$4D 推论（§3.1） |
| **3B. 精确 3D 规范轨道体积 Jacobian $\mathcal{J}_{\rm 3D}^{\rm lat}(U)=\sqrt{\det'(-\Delta_U^{\rm adj})}$（3+1D Karabali–Nair）** | `[T]` + `[NG]` | **PASS**（$\equiv\text{const}$） | **PASS**（$\equiv\text{const}$） | **PASS**（背景冻结） | **幅度不足 `[NG]`（维度边际性障碍）**：虽严格过三试金石且严格反屏蔽，但 3D 下为**边际 $1/|k|$**（不像 2+1D 的相关 $1/k^2$），精确闭式系数 $c_{\rm exact}=+\frac{1}{32}$，仅给 $\beta$-无关的微小平移 $\Delta\beta_{\rm orb}^{\rm IR} = +\frac{1}{8} = 0.125$（UV 格点实测 $\le 0.003$），远不能跨越 $\beta\in(1.0, 5.3)$（§3.2） |

---

## §1 前沿一：精确厚中心涡旋作用量、局域化障碍与 4D Migdal–Kadanoff 三试金石审计

### §1.1 定理 1.1（Dirichlet 圆盘测地三角不等式障碍，`[T]`）

**命题**：设 $D_\ell = [0, \ell]^2$ 为带 **Dirichlet 平凡边界**（$U_e|_{\partial D_\ell} = I$）的 2D 格点圆盘，内部包含单个 $\mathbb{Z}_2$ 中心扭转格面（$-I \in Z(SU(2))$）。则对一切 $\ell \ge 2$，Wilson 作用量（以及热核/Villain 作用量）的全局极小值在非阿贝尔 $SU(2)$ 与阿贝尔 $U(1)$ 中**严格相等**：
$$\min_{U \in SU(2),\; U|_{\partial D_\ell}=I} S_W^{\rm tw}(D_\ell) \;=\; \min_{U \in U(1),\; U|_{\partial D_\ell}=I} S_W^{\rm tw}(D_\ell) \;=\; \ell^2 \left(1 - \cos\frac{\pi}{\ell^2}\right) \;\sim\; \frac{\pi^2}{2\ell^2}.$$

**严格证明（4 行）**：
1. 在单连通圆盘 $D_\ell$ 上，将所有 $\ell^2$ 张格面 $U_p$ 经由支撑树共轭输运至同一基点，得到 $\prod_{p \in D_\ell} \widetilde{U}_p = -I \cdot W(\partial D_\ell) = -I \in SU(2)$（其中 $\widetilde{U}_p = \gamma_p U_p \gamma_p^{-1}$ 与 $U_p$ 具有相同类角 $\theta_p = \arccos(\frac{1}{2}\mathrm{Tr}\, U_p) \in [0, \pi]$）。
2. 在 $SU(2) \cong S^3$ 的双不变测地度量 $d(I, g) = \theta(g)$ 下，双不变性与三角不等式给出：
   $$\pi = d(I, -I) = d\!\left(I, \prod_{p \in D_\ell} \widetilde{U}_p\right) \le \sum_{p \in D_\ell} d(I, \widetilde{U}_p) = \sum_{p \in D_\ell} \theta_p.$$
3. 对 $\ell^2 \ge 4$，在约束 $\sum_{p=1}^{\ell^2} \theta_p \ge \pi$ ($\theta_p \in [0, \pi]$) 下，$f(\theta) = 1 - \cos\theta$ 的极小值（按 `C2ATTACK-15` 成对平滑不等式）唯一地在均匀阿贝尔构型 $\theta_p \equiv \pi/\ell^2$ 处取到，值等于 $\ell^2(1 - \cos(\pi/\ell^2))$。
4. 另一方面，嵌入极大环面 $U(1) \subset SU(2)$ 即可饱和下界，故非阿贝尔色旋转在单连通局域管 $[0,\ell]^2 \times T_L^2$ 中提供**精确为零**的经典作用量减免。$\square$

**数值复核**（`p2_r577_dir5_part1_vortex_localization_and_mk_litmus.py`，Exp 1A，从随机非阿贝尔初值 BFGS 优化至 `gtol=1e-10`）：

| $\ell$ | $S_{U(1)}^{\rm exact}$ | $S_{SU(2), \text{Dirichlet}}$ | 偏差 | 实测 $\sum_p \theta_p$ | 对比：周期环面 $S_{SU(2)}(T_\ell^2)$ |
|---:|---:|---:|---:|---:|---:|
| 2 | `1.17157288` | `1.17157288` | `+0.00e+00` | `3.14159265` ($=\pi$) | `-3.33e-16`（twist-eater $U_*$） |
| 3 | `0.54276641` | `0.54276641` | `+2.00e-15` | `3.14159265` ($=\pi$) | `+1.22e-15`（twist-eater $U_*$） |
| 4 | `0.30743551` | `0.30743551` | `+1.55e-15` | `3.14159265` ($=\pi$) | `+3.44e-15`（twist-eater $U_*$） |

**物理与证明后果（`[NG]`）**：
- 若尝试把 $T_L^4$ 的 $(0,1)$-平面划分为 $(L/\ell)^2$ 个带平凡外边界的局域涡旋容器 $[0,\ell]^2 \times T_L^2$ 来做 Peierls / Kovacs–Tomboulis 展开，则单个厚涡旋的经典作用量在 $SU(2)$ 与 $U(1)$ 中**完全相同**（$\sim \frac{\pi^2}{2}\beta L^2/\ell^2$），**无法通过 Litmus 2**。
- 相反，零作用量 twist-eater $U_*$ 仅依赖周期环面的非平凡基本群 $\pi_1(T^2)$ 交换子 $[i\sigma_1, i\sigma_2] = -I$；但这恰恰被 **Litmus 3（无质量 Ad-APBC 自由场）** 共享（`R558-M4-7N` 已证明 $S_{\rm tw}(U_* V) \equiv S_{\rm Ad\text{-}APBC}(V)$）。
- 4D 局域非阿贝尔缺陷（BPST 瞬子 $\pi_3(SU(2))=\mathbb{Z}$，$S_{\rm cl} \ge 2\pi^2\beta_W \approx 19.74\beta_W$；或正交扭转 $Q=\frac{1}{2}$ toron，$S_{\rm cl} \ge \pi^2\beta_W \approx 9.87\beta_W$）虽严格通过三试金石，但其作用量远高于渐近自由标度 $c_{\rm req} = 6\pi^2/22 \approx 2.692$（见 `THEOREM-MODEL-CLASS-CLOSURE.md` §3bis），在 $\beta \in (1.0, 5.3)$ 中被 $e^{-19.74\beta_W} \lesssim 2.7 \times 10^{-9}$ 压制至不可见，不能提供交叉窗内的主导禁闭机制。

---

### §1.2 4D Migdal–Kadanoff 键移与 Tomboulis (2007) 路线的严格 Litmus 2 否证（`[T]` + `[NG]`）

在 4D 中以尺度因子 $b = 2$、键移指数 $\zeta = b^{d-2} = 4$ 执行精确字符空间 Migdal–Kadanoff 递推（先对 $2\times 2$ 细格面做精确 2D 卷积 $c_r \mapsto c_r^4$，再将权函数 $W(\theta) \mapsto W(\theta)^4$ 投影回字符系数）。精确数值结果（`p2_r577_dir5_part1_vortex_localization_and_mk_litmus.py`，Exp 1B）：

| 模型 | 初始 $\beta_0$ | $k=2$ | $k=4$ | $k=6$ | $k=8$ | $k=11$ | 真实物理相 vs MK 预言 |
|---|---:|---:|---:|---:|---:|---:|---|
| 4D Free Maxwell | 任意 $\beta_0$ | $\beta_0$ | $\beta_0$ | $\beta_0$ | $\beta_0$ | $\beta_0$ | 无质量（MK 精确不动线 ✓） |
| **4D Compact $U(1)$** | **`1.05`** | `0.3541` | `0.0319` | `0.0007` | `0.0007` | `0.0007` | **真实：库仑无质量相 ($\beta>1.011$)；MK 误判禁闭 ✗** |
| **4D Compact $U(1)$** | **`1.20`** | `0.5720` | `0.0706` | `0.0007` | `0.0007` | `0.0007` | **真实：库仑无质量相；MK 误判禁闭 ✗** |
| **4D Compact $U(1)$** | **`1.50`** | `1.1436` | `0.4844` | `0.0521` | `0.0007` | `0.0007` | **真实：库仑无质量相；MK 误判禁闭 ✗** |
| **4D Compact $U(1)$** | **`2.00`** | `1.9164` | `1.8194` | `1.6871` | `1.4867` | `0.8367` | **真实：库仑无质量相；MK 持续向下漂移至 $0$ ✗** |
| 4D $SU(2)$ Vol I HK | `2.00` | `0.2879` | `0.0022` | `0.0022` | `0.0022` | `0.0022` | 禁闭 |
| 4D $SU(2)$ Vol I HK | `5.00` | `2.7910` | `0.6487` | `0.0499` | `0.0022` | `0.0022` | 禁闭 |

**裁定（`[NG]`）**：
1. **Litmus 2 灾难性失败**：在 4D 紧致 $U(1)$ Villain/热核模型中，键移把 4D 耦合立方体拆成先 2D 消元再幂次堆叠，彻底破坏了 4D Bianchi 恒等式对磁单极子的抑制；周期缠绕项 $O(e^{-\pi^2\beta/(2b^2)})$ 的正交叉项在每一步都压低 $\beta_{\rm eff}$，导致任意有限 $\beta_0 > 1.011$ 最终都被错误地推入强耦合 $\beta_{\rm eff} \to 0$。
2. **Tomboulis (2007, arXiv:0707.2179) 介值插值障碍**：即便仅用于 $SU(2)$，把 MK 上界与下界插值到精确配分函数 $Z_0 = Z_{\rm MK}(\alpha^*)$ 与 $Z_{\rm tw} = Z_{\rm MK}^{\rm tw}(\alpha_{\rm tw}^*)$ 分别得到**不同**的插值参数 $\alpha^* \neq \alpha_{\rm tw}^*$；控制比值 $Z_{\rm tw}/Z_0$ 需要指数精度 $|\alpha_{\rm tw}^* - \alpha^*| = O(e^{-m L^2})$，与原问题等价。

---

### §1.3 精确 $\mathcal{C}_1$ 电通量转移矩阵恒等式与 $s$-积分 $F_{\rm tw}(T_L^4)$ 实测对比（`[T]` + `[E]`）

在 3D 空间环面 $T_{L_1, L_2, L_3}^3$ 上（取 $x_0$ 为欧氏时间），定义 1-形式 $\mathbb{Z}_2$ 中心对称幺正对合算子 $(\mathcal{C}_1 \psi)(U) = \psi(U^{\rm flip})$，将切片 $x_1 = 0$ 上全部沿方向 $1$ 的空间连键翻号 $U_1(0, x_2, x_3) \mapsto -U_1(0, x_2, x_3)$。因所有 $(1,2),(1,3)$ 空间格面含偶数条翻号边、所有 $(2,3)$ 格面含 $0$ 条翻号边，而 $(0,1)$ 时间格面在 $x_1 = 0$ 处恰含 $1$ 条翻号边，故精确成立 `[T]`：
$$[\mathcal{C}_1, T_0] = 0, \qquad \mathcal{C}_1^2 = I, \qquad \frac{Z_{\rm tw}^{(01)}(L_0, L_1, L_2, L_3)}{Z_0(L_0, L_1, L_2, L_3)} = \frac{\mathrm{Tr}(\mathcal{C}_1 T_0^{L_0})}{\mathrm{Tr}(T_0^{L_0})} = \frac{\mathrm{Tr}_{\mathcal{H}_+}(T_0^{L_0}) - \mathrm{Tr}_{\mathcal{H}_-}(T_0^{L_0})}{\mathrm{Tr}_{\mathcal{H}_+}(T_0^{L_0}) + \mathrm{Tr}_{\mathcal{H}_-}(T_0^{L_0})}.$$
这清晰区分了三类模型的电通量激发谱：
- 4D $SU(2)$（禁闭）：$\mathbb{Z}_2$ 电通量能量 $\Delta E_{\rm el} \sim \sigma L_1 \implies F_{\rm tw}(T_L^4) \approx 2 e^{-\sigma L^2} \to 0$；
- 4D $U(1)$（库仑相）：$\mathbb{Z}$ 电通量 $\Delta E_{\rm el}(e) = \frac{1}{2\beta_{\rm ren}}\frac{L_1}{L_2 L_3} e^2$，经 Poisson 求和给出 $F_{\rm tw}(T_L^4) \to \frac{\pi^2}{2}\beta_{\rm ren} > 0$；
- 4D 无质量 Ad-APBC（Litmus 3）：Casimir 标度 $\Delta E \sim c/L \implies F_{\rm tw}(T_L^4) = O(1) \not\to 0$。

通过无重叠误差的各向异性 $s$-积分（从 $s = 0$ 解耦 2D 精确解析值 $F_{\rm tw}(s=0) = L^2 F_{\rm tw}^{\rm 2D}(L\times L, \beta)$ 积分至 $s = 1$ 全各向同性 4D 格点，`p2_r577_dir5_part1` Exp 1C）：

| 模型 | $\beta_W$ | $L$ | $F_{\rm tw}(s=0)$（精确 2D） | $\int_0^1 \frac{dF_{\rm tw}}{ds}\,ds$ | 4D $F_{\rm tw}(T_L^4)$ | 经典 $U(1)$ $\frac{\pi^2}{2}\beta_W$ |
|---|---:|---:|---:|---:|---:|---:|
| 4D $U(1)$ | `1.50` | 2 | `2.0578` | `+2.564 ± 0.507` | **`4.622`** | `7.40` |
| 4D $U(1)$ | `1.50` | 3 | `0.3423` | `+4.853 ± 1.437` | **`5.195`**（随 $L$ 增长） | `7.40` |
| 4D $U(1)$ | `2.30` | 2 | `5.3722` | `+2.458 ± 0.549` | **`7.831`** | `11.35` |
| 4D $U(1)$ | `2.30` | 3 | `2.4504` | `+8.251 ± 1.357` | **`10.702`**（逼近经典值） | `11.35` |
| 4D $SU(2)$ | `1.50` | 2 | `0.4492` | `-0.488 ± 0.324` | **`-0.039`** ($\approx 0$) | `7.40` |
| 4D $SU(2)$ | `1.50` | 3 | `0.0049` | `-0.680 ± 0.744` | **`-0.675`** ($\approx 0$) | `7.40` |
| 4D $SU(2)$ | `2.30` | 2 | `1.7027` | `+1.964 ± 0.508` | **`3.666`** | `11.35` |
| 4D $SU(2)$ | `2.30` | 3 | `0.0961` | `+0.384 ± 1.193` | **`0.480`**（剧烈塌缩！） | `11.35` |

在交叉峰值 $\beta_W = 2.30$ 处，打开 4D 横向耦合 $s: 0 \to 1$ 使 $U(1)$ 的 $F_{\rm tw}$ 大幅抬升（$+8.25$），而使 $SU(2)$ 在 $L=3$ 仅微增 $+0.38$ 并迅速塌缩至 $0$。但将其转化为对所有 $L \to \infty$ 的严格证明仍缺**精确子乘/有限体触发不等式**（目前尚无定理能从 $F_{\rm tw}(\ell_0^4) < \varepsilon_*$ 严格推出 $F_{\rm tw}(T_L^4) \to 0$）。

---

## §2 前沿二：4D $SU(2)$ 精确对偶 / 自旋泡沫 $6j$–$15j$ 符号结构与 Schur 消元

### §2.1 4D 单纯形 $15j$-符号的符号振荡与交叉窗相消（`[T]`）

在 4D 紧致 $U(1)$ 中，对连键精确积分得到纯正权的 2-形式整数闭链模型（顶点振幅 $\mathcal{A}_v \equiv +1$，无符号问题），从而 Fröhlich–Spencer (1982) 可用正测度自旋波展开证明 $\beta \ge 1.011$ 的无质量光子相。

在 4D $SU(2)$ 中，字符展开对连键积分产生含非正 $15j$-符号（超立方格点为 24 格面/8 半边顶点振幅）的 Ooguri 自旋泡沫对偶。利用精确 Racah 公式（经 $6j$ 正交性验证至 `max_err = 2.22e-16`，`p2_r577_dir5_part2_spinfoam_15j_sign_and_decimation.py` Exp 2A）抽样评估第一类 4-单纯形 $15j$-符号的符号分布：

| 自旋截断 $j_{\max}$（对应 $\beta \sim j^2$） | 非零有效构型数 | 正号占比 | 负号占比 | 符号相消比 $|\sum 15j| / \sum |15j|$ |
|---:|---:|---:|---:|---:|
| `1.0` | `535` | `62.2%` | `37.8%` | `0.8959` |
| `2.0` | `375` | `52.8%` | `47.2%` | `0.9283` |
| **`3.0`**（交叉窗核心！） | `302` | **`50.7%`** | **`49.3%`** | **`0.0947`** |

在交叉窗对应的典型自旋尺度 $j \sim \sqrt{\beta} \in [1, 3]$，4D $15j$ 顶点振幅已迅速进入近乎 50/50 的剧烈符号振荡区，符号相消比骤降至 `0.0947`。

### §2.2 精确自旋网络转移矩阵：$\Theta$-图（$\{6j\}^2 \ge 0$）vs 四面体 $K_4$（真符号 $\{6j\}^3$）与正优界障碍（`[T]` + `[NG]`）

为检验自旋泡沫符号相消对**谱隙**的真实作用，我们在两个精确可对角化的最小非阿贝尔空间胞腔上构造了规范不变自旋网络基下的精确转移矩阵 $T = M_{\rm mag}^{1/2} K_{\rm el} M_{\rm mag}^{1/2}$：

1. **2-顶点 $\Theta$-图**（3 连键、3 格面，$N=381$ 态，$j_{\max}=5.0$，`p2_r577_dir5_part2` Exp 2B）：
   因每个闭合圈对称经过仅有的 2 个顶点，格面算子矩阵元正比于 $\{6j\}^2 \ge 0$，**无符号问题**（验证 `sym_err = 7.8e-16`、内部对易子 `[M12, M23]_intr = 9.99e-16`，精确矩 $\langle 0|V^k|0\rangle$ 至 $k=6$ 匹配直接 Haar 积分）。
2. **4-顶点四面体 $K_4$**（6 连键、4 个三角形格面，$N=570$ 态，$j_{\max}=2.0$，`p2_r577_dir5_part2b_k4_and_part3b_ir_coeff.py` Part 2B-Exact）：
   每个三角形格面经过 **3 个顶点（奇数！）**，故精确矩阵元含**三次积 $\{6j\}^3$**，具有真正的非阿贝尔 Racah 符号结构：
   - 精确检验：`sym_err = 3.3e-16`，内部格面对易子 **`[M0, M1]_intr = 8.88e-16`**，矩 $\langle 0|V^k|0\rangle$（$k=2: 4.0000$, $k=3: 0.0000$, $k=4: 50.0000$）精确匹配 40 万次 Haar 蒙特卡洛（`4.0135±0.0092`, `0.076±0.050`, `50.26±0.24`）。
   - 非零矩阵元共 `7,896` 个，其中 **`2,352` 个（`29.8%`）严格为负**！
   - **正优界（把 $\{6j\}^3$ 替换为 $|\{6j\}|^3$）的灾难性后果**：
     - **直接破坏格面乘法算子的对易代数**：`[M0, M1]_intr` 从 `8.88e-16` 暴涨 14 个数量级至 **`0.192`**！
     - **最大本征值虚高**：$\lambda_{\max}(V)$ 从 `6.2948` 膨胀至 `6.6639`。
     - **转移矩阵基态指数膨胀、谱隙系统性塌化**：

| $\beta$ | 精确 $m_{SU(2)}$（带符号 $\{6j\}^3$） | 正优界 $m_{\rm ABS}$（$|\{6j\}|^3$） | 基态比 $\lambda_0^{\rm ABS}/\lambda_0^{SU(2)}$ | 谱隙比 $m_{\rm ABS}/m_{SU(2)}$ |
|---:|---:|---:|---:|---:|
| `0.5` | `8.979682` | `8.979661` | `1.0000` | `1.0000` |
| `1.0` | `4.388828` | `4.387647` | `1.0000` | `0.9997` |
| `1.5` | `2.975491` | `2.966129` | `1.0008` | `0.9969` |
| `2.0` | `2.697964` | `2.663045` | `1.0079` | `0.9871` |
| `3.0` | `3.104528` | `2.952882` | `1.0901` | `0.9512` |
| `4.0` | `3.641441` | `3.403307` | **`1.2936`**（仅 4 张格面！） | **`0.9346`** |

**裁定（`[NG]` 自旋泡沫正优界障碍）**：在仅含 4 张格面的最小胞腔 $K_4$ 上，$\lambda_0^{\rm ABS}/\lambda_0^{SU(2)}$ 在 $\beta=4.0$ 已膨胀至 $1.294$（在体积 $V$ 上呈指数发散 $\sim 1.294^{V/4}$）。这说明任何在字符/自旋泡沫表象中采取**逐项绝对值三角不等式**（试图把 $SU(2)$ 自旋泡沫压制回正权 Peierls / 聚合物模型）的路线在 $\beta \gtrsim 1.5$ **必然失效**；任何有效的自旋网络方法必须工作在保持 $[M_f, M_{f'}]=0$ 的**算子范数 / 反射正性**层级。

### §2.3 精确 4D 6-Staple 单连键 Schur 消元（`[T]` + `[NG]`）

对 4D 格点上被 6 张格面共享的单条连键 $U_e$ 做精确 Haar 积分（`p2_r577_dir5_part2` Exp 2C）：
$$Z_{\rm link}^{SU(2)}(S_1, \dots, S_6) = \frac{2 I_1(\beta R)}{\beta R}, \quad R = \Big\|\sum_{k=1}^6 S_k\Big\|_{\mathbb{H}}; \qquad Z_{\rm link}^{U(1)} = I_0(\beta R_{U(1)}).$$
- 在真空附近 $R = 6$，有效斜率 $\frac{\partial}{\partial R}\ln Z_{\rm link}$ 相对裸耦合 $\beta$ 的平移为：
  - $SU(2)$：$\Delta\beta_{\rm link}^{SU(2)} \to -\frac{3}{2R} = -0.25$（$\beta=1.0$ 实测 `-0.2373`，$\beta=5.0$ 实测 `-0.2478`）；
  - $U(1)$：$\Delta\beta_{\rm link}^{U(1)} \to -\frac{1}{2R} = -0.0833$（$\beta=1.0$ 实测 `-0.0876`，$\beta=5.0$ 实测 `-0.0841`）。
- 对非对易非对称 staples（$S_1 = e^{ia\sigma_1}, S_2 = e^{ia\sigma_2}, S_{3..6}=I$），四元数范数严格小于阿贝尔情形（$a=1.0$ 时 $R_{\rm NA} = 5.2181 < R_{\rm Ab} = 5.3521$，差值 $-\frac{1}{6}\sin^2 a$）。
- **障碍**：单连键软化仅为 $O(1)$ 紧致群 Haar 测度效应（Wilson $U(1)$ 亦有 $-\frac{1}{12}$ 软化，且对任意 $\beta \gg 0.25$ 无关痛痒），真正产生 $\ln b$ 渐近自由的三胶子/四胶子圈图必须来自至少多连键/块级同步消元。

---

## §3 前沿三：3+1D 规范轨道体积 Jacobian（Karabali–Nair 推广）与 3D-to-4D 转移矩阵障碍

### §3.1 定理 3.1（Göpfert–Mack / Polyakov 定性 3D-to-4D 障碍，`[T]` + `[NG]`）

**定理**：对于 4D 转移矩阵 $T = M_{\rm mag}^{1/2} K_{\rm el} M_{\rm mag}^{1/2}$，其中空间切片磁权 $M_{\rm mag}(U) = e^{-S_{\rm 3D}(U; \beta)}$ 定义的归一化概率测度 $\mu_{\rm 3D}(\beta)$ 恰为 **3D 纯格点规范理论**，**不存在任何定性定理**能从「3D 空间切片测度 $\mu_{\rm 3D}(\beta)$ 具有严格正质量隙 $m_{\rm 3D}(\beta) > 0$ 且满足 Wilson 圈面积律」推出「4D 转移矩阵 $T$ 具有严格正质量隙 $m_{\rm 4D}(\beta) > 0$」。

**反例证明（Litmus 2 直接一击毙命）**：
取 4D 紧致 $U(1)$ 格点规范理论（$\beta_s = \beta_t = \beta \ge 1.011$）：
1. **3D 空间切片有隙（严格 `[T]`）**：由 Göpfert–Mack (1982, *Commun. Math. Phys.* 82, 545；基于 Polyakov 1977 单极子等离子体机制的严格证明)，3D 紧致 $U(1)$ 在**一切 $\beta > 0$** 均具有严格正质量隙 $m_{\rm 3D}^{U(1)}(\beta) > 0$ 与严格正弦张力 $\sigma_{\rm 3D}^{U(1)}(\beta) > 0$（呈 $c_1\sqrt{\beta} e^{-c_2\beta}$ 标度）。
2. **4D 转移矩阵无隙（严格 `[T]`）**：由 Fröhlich–Spencer (1982, *Commun. Math. Phys.* 83, 411)，4D 紧致 $U(1)$ 在 $\beta \ge \beta_c \approx 1.011$ 处于无质量库仑光子相，$m_{\rm 4D}^{U(1)}(\beta) = 0$。$\square$

**推论**：任何企图利用 3D $SU(2)$ 质量隙（$m_{\rm 3D}^{SU(2)} \sim c_3/\beta$）来证明 4D $SU(2)$ 质量隙的机制，**必须定量比较** $m_{\rm 3D}(\beta_s)$ 与电动力学耦合 $1/\beta_t$ 的比值（在 4D 无量纲耦合下，树级维数约化 $\beta_{\rm 3D, eff} = \beta/m$ 使 $m_{\rm 3D}(\beta_{\rm eff}) \sim c_3 m/\beta$ 中 $m$ 精确消去，仍需 4D 对数跑动确定 $m$）。

---

### §3.2 定理 3.2（精确 3D 格点规范轨道体积 Jacobian 与 3+1D Karabali–Nair 边际性障碍，`[T]` + `[NG]`）

在 3D 空间环面 $T_L^3$ 上，规范群 $\mathcal{G} = SU(2)^{L^3}$ 在配备双不变 Killing 度量的构型空间 $\mathcal{A}_{\rm 3D} = SU(2)^{3L^3}$ 上等距作用，切映射为 $(D_U \omega)_{x,\mu} = \omega_{x+\hat\mu} - \mathrm{Ad}_{U_{x,\mu}}(\omega_x)$。由此，商空间 $\mathcal{A}_{\rm 3D}/\mathcal{G}_{\rm 3D}$ 上精确诱导的 Haar 轨道体积 Jacobian 为：
$$\mathcal{J}_{\rm 3D}^{\rm lat}(U) \;=\; \mathrm{Vol}(\mathcal{O}_U) \;\propto\; \sqrt{\det{}'\big(-\Delta_U^{\rm adj}\big)}, \qquad -\Delta_U^{\rm adj} = D_U^\dagger D_U.$$

**定理 3.2（精确三试金石通过 + 精确 3D 反屏蔽闭式系数 + 3+1D 维度边际性障碍，`[T]`）**：
1. **严格通过全部三项试金石**：在 4D Free Maxwell 与 4D Compact $U(1)$ 中，$\mathrm{Ad}_U \equiv \mathrm{Id} \implies -\Delta_U^{\rm adj} \equiv -\Delta_0 \implies \mathcal{J}_{\rm 3D}^{\rm lat}(U) \equiv \text{常数}$（零势能）；在 Litmus 3 冻结背景 Ad-APBC 中同样无动力学 Jacobian。在 $SU(2)$ 中，$\mathcal{J}_{\rm 3D}^{\rm lat}(U)$ 100% 规范不变（`p2_r577_dir5_part3` Exp 3A 实测规范不变误差 `2.84e-14`）。
2. **精确 3D 连续/红外闭式反屏蔽定律**：在弱横向磁场 $B^a(k)$ 下，伴随表示分解为 1 个电荷为 1 的复标量加 1 个中性标量。因 $\mathcal{J}_{\rm 3D} = \sqrt{\det(-\Delta_U^{\rm adj})} = \det(H_{\rm complex})$ 位于分子（与标量配分函数 $(\det)^{-1/2}$ 符号相反，与鬼/费米子圈同号），其 1-圈红外真空极化给出精确闭式（Ward 恒等式减去 $k=0$ 后）：
   $$\Pi_{11}^{\rm cont}(k) = \int \frac{d^3p}{(2\pi)^3} 2 p_1^2 \left(\frac{1}{p^4} - \frac{1}{p^2(p+k)^2}\right) = \frac{|k|}{4\pi}\int_0^1 \sqrt{x(1-x)}\,dx = +\frac{1}{32}\,|k|,$$
   从而轨道体积测度因子为**严格正号（反屏蔽，排斥平坦真空 $B=0$）**：
   $$\ln \mathcal{J}_{\rm 3D}(U) \;=\; \text{const} \;+\; \frac{1}{32} \int \frac{d^3k}{(2\pi)^3} \frac{|\vec{B}^a(k)|^2}{|k|} \;+\; O(B^4).$$
   （数值复核：`p2_r577_dir5_part3b_ir_exact_verify.py` 在 $L=6, m_0^2=0.05$ 与直接精确矩阵行列式比对误差仅 `5.05e-06`；$L=24, 48, 72$ 格点积分沿 $m_k$ 单调逼近 $+\frac{1}{32} = +0.03125$。）
3. **UV 格点 $n=4$ 展开与热化 4D $SU(2)$ 3D 切片实测**：因 $\mathrm{Tr}(-\Delta_U^{\rm adj})^n$ 对 $n=1,2,3$ 均与 $U$ 无关，首次在 $n=4$ 出现格面项，给出解析 UV 斜率 $\Delta\beta_{\rm orb}^{\rm UV} \approx \frac{8}{6^4} = \frac{1}{162} \approx 0.00617$。在 4D $SU(2)$ 真实热化 3D 切片（$L=4$，`p2_r577_dir5_part3` Exp 3C）上直接回归 $\Delta\beta_{\rm orb} = \mathrm{Cov}(\ln\mathcal{J}_{\rm 3D}, S_{\rm 3D}) / \mathrm{Var}(S_{\rm 3D})$：

| $\beta_W$ | $\langle S_{\rm 3D}\rangle/(3L^3)$ | 实测 $\Delta\beta_{\rm orb}$ | 相关系数 $\mathrm{corr}(\ln\mathcal{J}_{\rm 3D}, S_{\rm 3D})$ |
|---:|---:|---:|---:|
| `1.00` | `0.74564` | `+0.00114` | `+0.2371` |
| `1.50` | `0.64822` | `+0.00034` | `+0.1173` |
| `2.00` | `0.49191` | `+0.00116` | `+0.2942` |
| `2.30` | `0.39005` | `-0.00031` | `-0.0739` |
| `3.00` | `0.27392` | `+0.00136` | `+0.1857` |
| `4.00` | `0.19821` | `-0.00312` | `-0.3367` |
| `5.00` | `0.15570` | `-0.00151` | `-0.1456` |

4. **核心维度障碍：为何 Karabali–Nair 在 2+1D 给出质量隙，而在 3+1D 彻底失效（`[NG]`）**：
   - 在 **2+1D**（空间 2D）：$\ln \mathcal{J}_{\rm 2D} = 2 C_A S_{\rm WZW}(H) \propto +\frac{C_A}{2\pi}\int \frac{d^2k}{(2\pi)^2} \frac{|B(k)|^2}{k^2}$，呈**红外相关 $1/k^2$**，对任意弱耦合 $g_3^2 > 0$ 在 $|k| < \frac{g_3^2 C_A}{2\pi}$ 必然压倒 2+1D 自由真空波函数的 $-\frac{1}{g_3^2}\frac{|B(k)|^2}{|k|}$，从而直接生成质量隙 $m_{\rm 2+1D} \sim \frac{g_3^2 C_A}{2\pi}$。
   - 在 **3+1D**（空间 3D）：$\ln \mathcal{J}_{\rm 3D} = +\frac{1}{32}\int \frac{d^3k}{(2\pi)^3} \frac{|B^a(k)|^2}{|k|}$ 与 3+1D 自由真空波函数 $|\Psi_0|^2 = \exp\!\big(-\frac{\beta}{4}\int \frac{d^3k}{(2\pi)^3}\frac{|B^a(k)|^2}{|k|}\big)$ 具有**完全相同的 $1/|k|$ 标度（精确边际！）**，仅产生与 $\beta$、$k$ 均无关的微小常数偏移：
     $$\beta_{\rm eff}^{\rm IR} = \beta - 4 \cdot \frac{1}{32} = \beta - \frac{1}{8} = \beta - 0.125.$$
   因此单切片 3D 轨道体积 Jacobian 在一切 $\beta > \frac{1}{8}$ 处都无法翻转有效耦合符号，**不可能跨越 $\beta \in (1.0, 5.3)$**！

---

## §4 脚本审计台账（全部经 `tools/mem_guard.ps1` 护航，单线程 BLAS，`TOOL-FAIL=0`）

| 脚本路径 | 峰值内存 | 耗时 | 退出码 / Verdict | 核心核验内容 |
|---|---:|---:|---|---|
| [p2_r577_dir5_part1_vortex_localization_and_mk_litmus.py](file:///d:/Dev/math/research/c2attack/p2_r577_dir5_part1_vortex_localization_and_mk_litmus.py) | `72 MB` | `71.1 s` | `0 / OK` | Exp 1A Dirichlet vs Torus ($10^{-15}$ 核验)；Exp 1B 4D MK Litmus 2 否证；Exp 1C $s$-积分 $F_{\rm tw}(T_L^4)$ |
| [p2_r577_dir5_part2_spinfoam_15j_sign_and_decimation.py](file:///d:/Dev/math/research/c2attack/p2_r577_dir5_part2_spinfoam_15j_sign_and_decimation.py) | `87 MB` | `3.9 s` | `0 / OK` | $6j$ 正交（`2.22e-16`）；$15j$ 符号相消（`0.0947`）；$\Theta$-图精确转移矩阵；6-staple 单连键消元 |
| [p2_r577_dir5_part2b_k4_and_part3b_ir_coeff.py](file:///d:/Dev/math/research/c2attack/p2_r577_dir5_part2b_k4_and_part3b_ir_coeff.py) | `168 MB` | `2.1 s` | `0 / OK` | $K_4$ 真符号 $\{6j\}^3$（`[M0,M1]=8.88e-16`）vs $|\{6j\}|^3$ 对易破缺（`0.192`）与谱隙塌化 |
| [p2_r577_dir5_part3_3d_orbit_jacobian_and_transfer_matrix.py](file:///d:/Dev/math/research/c2attack/p2_r577_dir5_part3_3d_orbit_jacobian_and_transfer_matrix.py) | `107 MB` | `5.0 s` | `0 / OK` | $\mathcal{J}_{\rm 3D}^{\rm lat}(U)$ 规范不变性（`2.84e-14`）；热化 4D $SU(2)$ 切片 $\Delta\beta_{\rm orb} \le 0.003$ |
| [p2_r577_dir5_part3b_ir_exact_verify.py](file:///d:/Dev/math/research/c2attack/p2_r577_dir5_part3b_ir_exact_verify.py) | `49 MB` | `0.7 s` | `0 / OK` | 3D 轨道 Jacobian 1-圈精确矩阵验证（`rel_err=5.05e-6`）与 $L=24,48,72$ 红外系数收敛至 $+1/32$ |

---

## §5 战略总结：Direction 5 给交叉窗 $\beta \in (1.0, 5.3)$ 指明的唯一真瓶颈

将本轮三大前沿的 4 条 `[NG]` 障碍并置，浮现出一个极其尖锐、高度统一的数学结构：
1. **单尺度局域化不行**（Dirichlet 测地三角不等式 $\Rightarrow$ 与 $U(1)$ 经典同价）；
2. **破坏 4D Bianchi 恒等式的粗化不行**（4D MK 键移 $\Rightarrow$ Litmus 2 灾难性失败）；
3. **逐项绝对值自旋泡沫不行**（$K_4$ $|\{6j\}|^3$ 破坏格面对易代数、$15j$ 在 $j \sim \sqrt{\beta}$ 处 50/50 符号相消）；
4. **单切片 3D 轨道体积 Jacobian 不行**（3+1D 下为边际 $1/|k|$，仅给固定常数 $\Delta\beta_{\rm orb}^{\rm IR} = +1/8$，不像 2+1D 的相关 $1/k^2$）。

**唯一剩下的、能同时过全部三项试金石并跨越 $\beta \in (1.0, 5.3)$ 的数学机制**，必须是把 **3D/4D 轨道体积 Jacobian（Faddeev–Popov 鬼 + 非阿贝尔胶子反屏蔽）在保持 4D Bianchi 恒等式的前提下沿多尺度 $b^k \to b^{k+1}$ 逐层累积**（即将单切片固定的 $+\frac{1}{8}$ 升级为每尺度因子 $b$ 的真 4D 渐近自由漂移 $+\frac{11}{6\pi^2}\ln b$，且在进入中窗 $\beta \in (1.0, 5.3)$ 时通过非微扰/计算机辅助认证精确控制大场与中场聚合物，如 **中窗 4D 涂抹块 RG 步 $\beta \to \beta - \Delta\beta(\beta)$** 或 **精确有限体步阶标度（step-scaling）无条件证书**）。
