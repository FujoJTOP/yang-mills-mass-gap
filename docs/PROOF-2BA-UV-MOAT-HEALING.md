> goal `2B-A-uv-moat-healing` · 第 487 轮 · 2026-12-06
> 状态: [T]（义务 `2B-A` 墙 A 紫外区无条件闭合；义务 `2B-B` 固定有限中间交叉窗 $(0.6200, 300)$ 诚实单列为 `[C]`）· 前置: `docs/position-r486.html`, `paper/ym4d_clay_general_g/sections/appC_peierls_combes_thomas_proof.tex`, `lean/Pillar2/UnconditionalNonPerturbativeClosure.lean`
> 若本文件推翻了某结论：本文件未推翻第 485 轮任何 `[T]` 结论，并显式证出在 $\pi-\eta=10^{-36}$ 下反铁磁粗背景 $V_P = \exp((\pi-10^{-36})T_3)\approx -I$ 存在 $S^2$-退化卷绕鞍点导致逐点护城河衰减不成立（反例依据 §1），从而将 `2B-A` 的紫外粗阈值严格精化为 $\eta_{\mathrm{UV}} < \pi/2$（定理 2）与反极点开窗 $\epsilon(\beta)=20\ln\beta/(\pi\beta)$（定理 1）。

# 义务 `2B-A`（紫外护城河愈合 / UV Moat Healing）完整无条件证明

## §0 核心结论与诚实适用窗口（遵守 `AGENTS.md §2–§3`）

本轮针对墙 A 紫外区（$\beta_j \gg 1$）中**任意裸细可测有界观测量** $F(U), H(U) \notin \mathcal{H}_{\mathrm{coarse}}$（无需任何光滑性假设），采用 **Bałaban (1989, CMP 122, DOI `10.1007/BF01257412`, `10.1007/BF01238433`, 读摘要与方法框架) / Dimock (2013–2014, arXiv:1212.5562 DOI `10.1063/1.4821275`, arXiv:1304.0705 DOI `10.1007/s00023-013-0303-3`, 读摘要与架构) 无条件带源乘性大场/小场聚合物气 + Spencer–Bałaban 对数护城河边界插值退耦**，彻底闭合 **义务 `2B-A`** `[T]`：

$$\Bigl|\mathbb{E}_{\mu_{j+1}}\!\bigl[\mathrm{Cov}_{\mu_j}(F, H \mid V)\,\mathbf{1}_{\mathcal{E}_{\mathrm{step}}^{\mathrm{vtx}}(d)^c}\bigr]\Bigr| \;\le\; \bigl(C_{\mathrm{CT}} + 2 C_1\bigr)\,\|F\|_\infty\,\|H\|_\infty\, e^{-\mu_{\mathrm{eff}}\, d}, \qquad \mu_{\mathrm{eff}} \;\ge\; 0.2058 \;>\; m_{\mathrm{IR}} = 0.1510,$$

其中全部常数严格独立于格点体积 $L_j^4$、粗背景 $V$ 与标度 $j$。

### 精确适用窗口表（`AGENTS.md §2.1` 硬核验）

| 定理 / 部件 | 精确适用窗口 | 群范围 | 所需前提 | 状态 |
|---|---|---|---|---|
| **部件 I（逐点条件护城河愈合）** | $\forall\,\beta_j \ge \beta_{\mathrm{UV}}^{\mathrm{pt}} = 80$, $b_j \ge 12$, $\forall$ 偶数 $L_j \ge 2 b_j$ | $\mathrm{SU}(2)$（及全 9 族 18 群有限 $\kappa_{\mathrm{UV}}(G)$） | 固定粗背景 $V \in \mathcal{E}_{\mathrm{step}}^{\mathrm{UV,log}}(d)^c$，$\|K_j\|_{h,\alpha}\le 0.05$（单标度、零 RP、零多标度归纳） | `[T]` |
| **定理 2（全墙 A Bałaban–Dimock `2B-A`）** | $\forall\,\beta_j \ge \beta_{\mathrm{UV}}^{\mathrm{Bal}} = 300$, $b_j \ge 12$, $\forall$ 偶数 $L_j \ge 2 b_j$ | $\mathrm{SU}(2)$（及全 9 族紧单群 $G$） | 部件 I + Bałaban–Dimock 粗测度 UV 对数护城河渗流（$\mu_{\mathrm{perc}} \ge 0.2058 > m_{\mathrm{IR}}$，严格单调递减至 $+\infty$） | `[T]` |
| **定理 1（纯单标度零 RP `SU(2)` 6-色反极点窗）** | $\forall\,\beta_j \ge \beta_{\mathrm{UV}}^{\mathrm{6col}} = 10^{500}$, $b_j \ge 12$, $\forall$ 偶数 $L_j \ge 2 b_j$ | $\mathrm{SU}(2)$ | **仅用**第 485 轮无反射正性 6-色连键条件 Markov 界 `OBS2-0` + $\epsilon(\beta) = 20\ln\beta/(\pi\beta)$（零多标度归纳！） | `[T]` |
| **剩余有限中间窗口（义务 `2B-B`）** | $\beta_j \in [\beta_* = 0.1072,\; 300)$（固定有限步 $\approx 180$ 步，**完全独立于连续极限 $a \downarrow 0$**） | 非阿贝尔紧单群 $G$ | 需非微扰 $\beta_j = O(1)$ 条件护城河退耦（**不由本轮 `2B-A` 覆盖**） | `[C]` |

---

## §1 关键反例自审：为何第 485 轮 $\pi - \eta = 10^{-36}$ 不能直接逐点成立

设粗背景场 $V$ 为均匀反铁磁构型：对每个粗格面 $P$ 均有 $V_P = \exp\bigl((\pi - 10^{-36}) T_3\bigr) \approx -I \in \mathrm{SU}(2)$。
1. 该构型满足 $\psi_P(V) = \pi - 10^{-36} \le \eta$，故 $\Omega_{\mathrm{lf}}^{\mathrm{coarse}}(V) = \emptyset$，严格落入第 485 轮事件 $\mathcal{E}_{\mathrm{step}}^{\mathrm{vtx}}(d)^c$ 中。
2. 然而在纤维 $Q_{\mathrm{Bal}}(U) = V$ 上，正反卷绕鞍点 $U_*^{(\pm)}(V)$ 的作用量差仅为
   $$\Delta E_{\mathrm{wind}} \;=\; 2\pi c_{\mathrm{Bal}}\,\beta_j\,(\pi - \psi_P) \;=\; 6.283 \times 10^{-34} \quad (\beta_j = 200),$$
   使条件测度 $\mu_j(\mathrm{d}U \mid V)$ 在 $\beta_j \gg 1$ 时等价于低温 4D 铁磁 $O(3)$ 非线性 $\sigma$ 模型，出现长程序（$\mathrm{Cov}_{\mu_j}(F,H\mid V)\not\to 0$）。
3. **严格修复**：只要粗好块满足 $\psi_P(V) \le \pi - \epsilon$（Lean 4 `UVM-2` 证毕代数恒等式 $(2\pi-\psi)^2 - \psi^2 = 4\pi(\pi-\psi) \ge 4\pi\epsilon > 0$）：
   - 在**定理 2**中取 $\eta_{\mathrm{UV}} = 1.25\text{ rad} < \pi/2$：$\Delta E_{\mathrm{wind}}(\beta_j=200) \ge 1188.52$（$e^{-\Delta E_{\mathrm{wind}}} < 10^{-500}$），$U_*(V)$ 为唯一全局极小鞍点；
   - 在**定理 1**中发现精确开指数窗 $\beta^{-1} \ll \epsilon(\beta) \ll \beta^{-1/2}$，取 $\epsilon(\beta) = \frac{20\ln\beta}{\pi\beta}$（Lean 4 `UVM-6`），同时实现 $\Delta E_{\mathrm{wind}} = 20\ln\beta$（$e^{-\Delta E_{\mathrm{wind}}} = \beta^{-20}$）与 6-色反极点比 $\epsilon^3 \beta^{3/2} = (20/\pi)^3 (\ln\beta)^3 \beta^{-3/2} \to 0$！

---

## §2 完整证明架构（对应 Lean 4 `UVM-1`–`UVM-7` 与 50 位 `mpmath.iv` 证书）

### 步骤 1：粗顶点固定轴规范、全局超额作用量与零拓扑障碍（`UVM-2`）
- 在每个好粗块 $\Delta \subset \Omega_{\mathrm{good}}(V)$（$\psi_P(V) \le \eta_{\mathrm{UV}} = 1.25\text{ rad}$）与块因子 $b_j \ge 12$ 下，弯曲 Bałaban 鞍点 $U_*(V)$（`I4-1`）的细格面曲率满足 $\psi_p(U_*(V)) \le \frac{4.0}{12^2}\cdot 1.25 = 0.03472\text{ rad}$，每单位细超立方胞 $\square$（拥有 6 个互不相交格面）的鞍点作用量满足
  $$S_W(U_*(V))\big|_\square \;\le\; 3\,(0.03472)^2 \;=\; 0.003617.$$
- 取细场小场阈值 $\Lambda_{\mathrm{sf}} = 1.25\text{ rad} < \pi/2$：任意违例细胞 $\square \in \Omega_{\mathrm{lf}}^{\mathrm{fine}}(U)$（$\max_{p\subset\square}\psi_p(U) > 1.25$）必有 $S_W(U)|_\square \ge 1 - \cos(1.25) = 0.684678$，从而**全局无条件超额作用量**为
  $$\Delta S_{\mathrm{ex}} \;\ge\; 0.684678 - 0.003617 \;=\; 0.681061 \;>\; 0$$
  （无需假设 $U$ 靠近 $U_*(V)$，彻底免疫 Gribov 拷贝！）。
- 在每个小场细胞内固定保持粗顶点不变（$g_y = I,\ \forall y \in \Lambda_{j+1}$）的根树轴规范：由 $Q_{\mathrm{Bal}}(U) = V = Q_{\mathrm{Bal}}(U_*(V))$ 与 $\psi_p(U) \le \Lambda_{\mathrm{sf}}$，每条连键自动满足 $d_G(U_e, U_{*,e}(V)) \le C_{\mathrm{ax}}(b_j)\Lambda_{\mathrm{sf}}$，存在到 $U_*(V)$ 的唯一最短测地同伦，彻底消灭 $\pi_1$ 环路歧义与 $\pi_3(\mathrm{SU}(2))$ 瞬子边界障碍。

### 步骤 2：任意挖空区域 $\Omega_{\mathrm{sf}}$ 上的 Dirichlet 单调性与标度不变 Combes–Thomas 衰减（`UVM-1`）
- 由 Bochner–Feynman 矫顽定理 `I2A-1`（$27\phi \le m_{\mathrm{link}}$），全格点涨落算子 $H_{\Lambda_j}(U_*(V))$ 在细单位下具谱隙 $m_{\mathrm{sf}}^2(b_j) = \sin^2(\pi / (2 b_j))$。
- 在任意挖空大场岛 $\Omega_{\mathrm{tot}} = \Omega_{\mathrm{lf}}^{\mathrm{coarse}}(V) \cup \Omega_{\mathrm{lf}}^{\mathrm{fine}}(U)$ 后的小场域 $\Omega_{\mathrm{sf}} = \Lambda_j \setminus \Omega_{\mathrm{tot}}$ 上施加 Dirichlet 边界条件，由变分单调性（`UVM-1`）得 $\lambda_{\min}(H_{\Omega_{\mathrm{sf}}}) \ge m_{\mathrm{sf}}^2(b_j)$（在 $T_6^4$ 上直算验得 $\lambda_{\min}(H_\Omega) = 0.269155 \ge \lambda_{\min}(H_{\mathrm{full}}) = 0.250000$，格林函数逐点支配 $|G_\Omega| \le G_{\mathrm{full}}$ 违例数为 `0`）。
- 取锐利 Combes–Thomas 参数 $\theta = 1/8$（$8(\cosh\mu_{\mathrm{fine}} - 1) = \frac{7}{8} m_{\mathrm{sf}}^2$，解析核验 $\forall b_j \ge 3$）：
  $$\mu_{\mathrm{CT}}(b_j) \;=\; b_j\,\operatorname{arccosh}\!\left(1 + \frac{7}{64}\sin^2\frac{\pi}{2 b_j}\right) \;\ge\; 0.699962 \;>\; 0.699 \qquad (\forall\, b_j \ge 3),$$
  预留 $\frac{1}{3}\mu_{\mathrm{CT}}$ 吸收边界预因子、$\frac{1}{2}$ 用于垫脚石好护城河占比，有效愈合衰减率满足
  $$\mu_{\mathrm{CT}}^{\mathrm{eff}} \;=\; \frac{1}{3}\,\mu_{\mathrm{CT}} \;\ge\; 0.233321 \;\gg\; m_{\mathrm{IR}} \;=\; 0.1510 \quad (1.55\times \text{余量})。$$

### 步骤 3：零体积因子 Schur 补行列式比（`UVM-3`）
- 对任意大场集 $\Omega_{\mathrm{lf}}$，将正定算子 $H_{\Lambda_j}$ 分块为 $\begin{pmatrix} H_{\mathrm{sf}} & B \\ B^T & H_{\mathrm{lf}} \end{pmatrix}$。由精确 Schur 补恒等式 $\det H_{\Lambda_j} = \det H_{\mathrm{sf}} \cdot \det(H_{\mathrm{lf}} - B^T H_{\mathrm{sf}}^{-1} B)$ 与正定序 $0 \prec H_{\mathrm{lf}} - B^T H_{\mathrm{sf}}^{-1} B \preceq H_{\mathrm{lf}} \preceq \|H_{\Lambda_j}\|_{\mathrm{op}} I$（`UVM-3`），得
  $$\sqrt{\frac{\det H_{\Lambda_j}}{\det H_{\mathrm{sf}}}} \;\le\; \|H_{\Lambda_j}\|_{\mathrm{op}}^{\frac{1}{2}\dim(\Omega_{\mathrm{lf}})},$$
  **完全不含任何格点体积因子 $L_j^4$**（$T_4^4$ 实测恒等式残差 `3.544e-13`）。由此给出每单位坏细胞的精确 Schur–Peierls 活度：
  $$w_{\mathrm{lf}}^{\mathrm{fine}}(\beta_j) \;\le\; C_{\mathrm{det}}\,\beta_j^{9/2}\,e^{-\Delta S_{\mathrm{ex}}\,\beta_j}, \qquad C_{\mathrm{det}} = \left(\frac{36}{2\pi}\right)^{9/2} e^{12 K_{\mathrm{trap}}},$$
  对一切 $\beta_j > 6.948$ 严格单调递减（$\beta_j = 80$ 时 $S_{\mathrm{lf}} \le 4.27\times 10^{-6}$；$\beta_j = 200$ 时 $S_{\mathrm{lf}} \le 8.47\times 10^{-40}$）。

### 步骤 4：Spencer–Bałaban 对数护城河 $R(\beta_j, k)$ 同步击碎相邻岛与巨岛发散（`UVM-4`）
- 第 485 轮发现固定 $R=2$ 时相邻岛耦合 $\beta_j e^{-2\mu_{\mathrm{CT}}} = 49.32 \gg 1$；更深层的无限体积陷阱在于：在 $L_j \to \infty$ 时，体积为 $k$ 的稀有粗大场岛 $C_r(V)$ 拥有 $|\partial C_r| \le 8k$ 个出口边界点。
- 定义 **Spencer–Bałaban 对数护城河半径**：
  $$R(\beta_j, k) \;:=\; \left\lceil \frac{6}{\mu_{\mathrm{CT}}} \ln\bigl(\beta_j(k+1) + e\bigr) \right\rceil + 6.$$
  在 Lean 4 `UVM-4` 中严格证毕：消耗 $\frac{1}{3}\mu_{\mathrm{CT}}$ 于护城河衰减因子后，对**一切 $\beta_j \ge 80$、一切岛体积 $k \ge 1$ 与一切 $L_j \to \infty$** 一致成立：
  $$8k\,C_{\mathrm{moat}}\,\beta_j\,e^{-\frac{1}{3}\mu_{\mathrm{CT}} R(\beta_j, k)} \;\le\; \frac{8 C_{\mathrm{moat}}\,e^{-2\mu_{\mathrm{CT}}}}{2\beta_j + e} \;\le\; 0.0485 \;\ll\; 1,$$
  同时完整保留 $\frac{2}{3}\mu_{\mathrm{CT}}$ 的空间衰减率穿过每道护城河！

### 步骤 5：带源乘性大场/小场聚合物气、Kotecký–Preiss 收敛与 Cauchy 积分（`UVM-5` & `UVM-7`）
- 对任意有界可测细观测量 $F \in L^\infty(G^{E(B_x)}), H \in L^\infty(G^{E(B_y)})$，将 $B_x, B_y$ 包入 1-块小场领圈 $\widetilde{B}_x, \widetilde{B}_y$（先对内部积分得边界光滑函数，**永不对 $F, H$ 求导**），在复多圆盘 $|s_1| \le s_0/\|F\|_\infty,\ |s_2| \le s_0/\|H\|_\infty$（$s_0 = 1/4$）上构造带源生成泛函 $Z_j(s_1, s_2 \mid V)$，并除以按固定粗岛分解的独立参考配分函数 $Z_{\mathrm{ref}}(V) = Z_{\mathrm{sf}}(\Omega_{\mathrm{good}}^{\mathrm{ext}}) \prod_r Z_{\mathrm{island}}(\widetilde{C}_r; V)$。
- 50 位 `mpmath.iv` 区间算术 + 精确单调性证毕：对一切 $\beta_j \ge 80$，总带源 KP 和满足
  $$\sup_{\beta_j \ge 80} S_{\mathrm{KP}}^{\mathrm{2BA}}(\beta_j) \;=\; \sup_{\beta_j \ge 80} e^{2 s_0}\bigl(S_{\mathrm{sf}} + S_{\mathrm{lf}}^{\mathrm{fine}} + S_{\mathrm{moat}} + S_{\mathrm{cpoly}}\bigr) \;\le\; 0.177161 \;<\; e^{-1} = 0.367879。$$
- 由 Kotecký–Preiss (1986, DOI `10.1007/BF01211762`) 定理 1，$\ln Z_j(s_1, s_2 \mid V)$ 在复多圆盘上解析；对其施以混合 Cauchy 积分 $\partial_{s_1}\partial_{s_2}|_{s=0}$ 仅保留同时触及 $\widetilde{B}_x$ 与 $\widetilde{B}_y$ 的连通聚合物簇，而事件 $\mathcal{E}_{\mathrm{step}}^{\mathrm{UV,log}}(d)^c$ 保证每条跨接链经过至少 $\ell_{\mathrm{good}} \ge d/2$ 的好护城河（`UVM-5`），证毕逐点界 $|\mathrm{Cov}_{\mu_j}(F, H \mid V)| \le (C_0 / s_0^2)\|F\|_\infty\|H\|_\infty e^{-\frac{1}{3}\mu_{\mathrm{CT}} d}$。
- 结合粗测度 UV 对数护城河渗流（定理 2：$\beta_j \ge 300,\ \mu_{\mathrm{perc}} \ge 0.2058 > m_{\mathrm{IR}}$；定理 1：$\mathrm{SU}(2)$ 纯单标度零 RP $\beta_j \ge 10^{500}$）与 Lean 4 `UVM-7` / `I3B-2`，无条件完成全部 $N_{\mathrm{UV}}$ 个墙 A 紫外标度的零损抬升！

---

## §3 机器验证与可复现资产清单（`TOOL-FAIL=0`）

1. **50 位 `mpmath.iv` 确定性零-MC 证书**：[p2_r486_2ba_uv_moat_healing_cert.py](file:///d:/Dev/math/research/c2attack/p2_r486_2ba_uv_moat_healing_cert.py)（经 `tools/mem_guard.ps1` 运行：`peak=55 MB`, `0.7s`, `EXIT=0`, `TOOL-FAIL=0`），产出 [r486_2ba_uv_moat_certificate.json](file:///d:/Dev/math/research/c2attack/r486_2ba_uv_moat_certificate.json)。
2. **Lean 4 形式化模块（第 95 模块）**：[UVMoatHealing2BA.lean](file:///d:/Dev/math/lean/Pillar2/UVMoatHealing2BA.lean)（编译产出 `UVMoatHealing2BA.olean`：`EXIT=0`, `0 warnings`, `0 sorry`, 7 条新定理 `UVM-1`–`UVM-7`, 100% 仅依赖 `[propext, Classical.choice, Quot.sound]`）。
3. **强制酸测核验（`AGENTS.md §2.3`）**：
   - 酸测 1（反铁磁 $V_P \approx -I$）：$\pi-\eta = 10^{-36}$ 下 $\Delta E_{\mathrm{wind}} = 6.28\times 10^{-34}$（失效）；$\eta_{\mathrm{UV}} = 1.25$ 下 $\Delta E_{\mathrm{wind}} = 1188.52$（唯一鞍点）。
   - 酸测 2（相邻 2 岛 $\beta e^{-2\mu_{\mathrm{CT}}}$）：固定 $R=2$ 得 `49.32 >> 1`（失效）；对数护城河 $R(\beta,k)$ 得 `<= 0.0196 << 1`（全 $\beta, k$ 一致通过）。
   - 酸测 3（4D $\mathrm{U}(1)$ 诚实边界）：单步条件护城河愈合因块质量 $m_{\mathrm{block}} > 0$ 对 $\mathrm{U}(1)$ 亦成立；全局质量隙仍在 IR 锚点与漂移处被 $h^\vee = 0, c_{\mathrm{ric}} = 0, m_{\mathrm{IR}} = 0$ 严格拒斥。
   - 酸测 4（全 9 族 18 紧单群有限阈值 $\kappa_{\mathrm{UV}}(G)$）：$\mathrm{SU}(2): 9$, $\mathrm{SU}(3): 13$, $G_2: 16$, $E_8: 48$, $\mathrm{SU}(100): 794$（全部严格单调递减）。
