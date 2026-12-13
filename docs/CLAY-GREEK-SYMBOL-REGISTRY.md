> goal `clay-2bb-closure` · 第 219 轮 · 2026-12-12
> 状态: `[T]/[C]/[U]`（严格按各环节实测等级诚实标注） · 前置: `docs/INDEX-CANONICAL.md`, `research/c2attack/p2_r1184..p2_r1246`
> 声明：本文件为全项目 Clay 千禧年证明链统一古希腊符号总表（**Ϟ-体系**），不推翻任何已有 `[T]` 结论；`LEAN_DIFF_COUNT = 0`（Lean 4 保持暂停）。

# 4D 纯 Yang–Mills 存在性与质量隙 · Clay 完整证明链古希腊符号总表（Ϟ-体系）

> **强制双口径恒等式 `[T]`（`p2_r1027`）**：
> $$\beta_{\mathrm{Vol1}} \equiv 2\,\beta_{\mathrm{fcrt}} \qquad \big(u_{1/2} = e^{-3/(2\beta_{\mathrm{Vol1}})} = e^{-3/(4\beta_{\mathrm{fcrt}})},\quad \phi''(0) = \beta_{\mathrm{Vol1}} - \tfrac{1}{3} = 2\beta_{\mathrm{fcrt}} - \tfrac{1}{3}\big).$$
> 交叉窗：`OBS2-31 = 0.7420_Vol1 (0.3710_fcrt)` ↔ `UVM-35 = 5.4000_Vol1 (2.7000_fcrt)`。

---

## 一、总链结构与总印（Master Seal）

- **总印**：**Ϟ / ϟ**（Numeric Koppa，数值古科普帕，`U+03DE / U+03DF`）—— 代表整条 4D 纯 Yang–Mills Clay 千禧年问题证明链（**Ϟ-链**）。
- **端到端依赖拓扑**：

```text
  [Link I: Ͳ]  Vol I 热核作用量与精确 OS2 反射正性
       │
       ├──► [Link II: Ϳ]  IR 强耦合地板 (β_Vol1 <= 0.7420)  ──┐
       │                                                       ├──► [Link IV (2B-B 核心桥)]
       └──► [Link III: Ϝ] UV 渐近自由走廊 (β_Vol1 >= 5.4000) ─┘        Ϙ · Ϡ · Ϛ · Ͷ · Ͱ · Ϻ · Ϗ
                                                                                │
                                                                                ▼
                                                                       [Link V: ϒ]
                                                                 L-一致热力学极限 & 尺度一致连续极限 (a -> 0, m_phys > 0)
                                                                                │
                                                                                ▼
                                                                       [Link VI: ϼ] (+ [Link VI-B: ϶])
                                                                 OS0–OS4 -> Wightman 量子场论重构 (+ 一般紧单群 G 扩展边界)

  [全链横切护航]  Ϸ (4/4 物理试金石与对抗红队闸门机)   ·   Ͽ (Lean 4 全链 0 sorry 形式化认证机，阶段 3 解冻)
```

---

## 二、全链古希腊符号总表（1 枚总印 + 15 台在役机器，零重名、零传统占号）

| 符号（大/小） | 古希腊名称与 Unicode | 机器全称 | 所属证明链环节 | 核心数学功能与权威文件 | 当前诚实状态 |
| :---: | :--- | :--- | :--- | :--- | :---: |
| **Ϟ / ϟ** | **Numeric Koppa**<br>`U+03DE / U+03DF` | **Clay 完整证明总链总印** | **全链（Links I–VI）** | 统摄 4D 纯 Yang–Mills 存在性与质量隙完整证明体系（阶段 1→2→3→4） | `[C]/[U]`<br>（阶段 1 收口中） |
| **Ͳ / ͳ** | **Archaic Sampi**<br>`U+0372 / U+0373` | **Vol I 热核作用量与 OS2 反射正性机** | **Link I**<br>格点作用量、紧致性与转移矩阵正定 | 构造 4D 热核测度 $K_\beta(U_p)$，证毕时间+空间精确 `OS2`（$T \succeq 0$）与无双井定理（$\phi_\beta(r)+\phi_\beta(\pi-r)$ 在 $r=\pi/2$ 严格凸） | **`[T]`**<br>（Lean 4 `0 sorry`） |
| **Ϳ / ϳ** | **Yot**<br>`U+037F / U+03F3` | **IR 强耦合质量隙地板机** | **Link II**<br>强耦合区域 $\beta_{\mathrm{Vol1}} \le 0.7420$（$\beta_{\mathrm{fcrt}} \le 0.3710$） | 严格零 MC 强耦合质量隙地板：`OBS2-31 = 0.7420_Vol1`（Lean 4 `0 sorry`）、30 位 `OBS2-34 = 0.7460_Vol1`（`p2_r1036`）、连续 $S^3$ `FCRT-IR14 = 0.7750_Vol1`（`p2_r1061`） | **`[T]`**<br>（已闭合） |
| **Ϝ / ϝ** | **Digamma (Wau)**<br>`U+03DC / U+03DD` | **UV 渐近自由与 Wall 1 / Wall 2a 走廊机** | **Link III**<br>弱耦合走廊 $\beta_{\mathrm{Vol1}} \ge 5.4000$（$\beta_{\mathrm{fcrt}} \ge 2.7000$） | `UVM-35` 弱耦合走廊 + **Wall 1** `FCRT-188n`（`0.68_Vol1 <= OBS2-31`, `p2_r1063`）+ **Wall 2a** `FCRT-188n + 192e`（`100%` 覆盖全交叉窗） | **`[T]`**<br>（已闭合） |
| **Ϙ / ϙ** | **Archaic Koppa**<br>`U+03D8 / U+03D9` | **奇层抽样与四轴 RG 锥机** | **Link IV（2B-B · Track C）**<br>交叉窗重整化流 $5.4000 \to 0.7420_{\mathrm{Vol1}}$ | 直接奇层抽样 $U^{(2t+1)} \mid (U^{(2t)}, U^{(2t+2)})$（精确保持 $T_{\mathrm{coarse}} \equiv T^2 \succeq 0$、`1.85e-15`）、`F_DB2` 3D Schur-CG、24 点连续 $\beta$（`M=6`）四轴不变锥与实时 `k -> k+1` 归纳（`p2_r1184, r1200, r1205, r1243, r1245`） | **`[T]`**（锥与底盘）<br>`C80` 实时全程冲线中 |
| **Ϡ / ϡ** | **Sampi**<br>`U+03E0 / U+03E1` | **4-链 `(S^3)^4` Bochner–Cramér–Rao 方差机** | **Link IV（2B-B · Track C）**<br>零继承常数 $C_g^{\mathrm{ZMC}}$ 底座 | 1-行无 $F_{\mathrm{UB}}/F_{\mathrm{LB}}$、零 $L^4$ 闭式方差下界，将 $\mathrm{Var}_{\mathrm{LB}}^{\mathrm{ZMC}}$ 抬升 $+1.0\times 10^{+56}\times$ 直达精确 MC 方差的 **`73.2%–94.1%`**（`0/84` 双 MC 违例，`p2_r1226`） | **`[T]`**<br>（已闭合） |
| **Ϛ / ϛ** | **Stigma**<br>`U+03DA / U+03DB` | **3-行无染色自举方差机** | **Link IV（2B-B · Track C/B）**<br>将单块局域估计提升至全局 $V_{p12}, V_{\mathrm{sub6}}$ | 无染色自举不等式 $V \le (\sqrt{V_{\mathrm{near}} + \tfrac14 V_h} + \tfrac12 \sqrt{V_h})^2$，证毕 $T_{12}^3$ 精确重叠数 $d_{\max}^{(R)}\equiv 3, d_{\max}^{(B_c)}\equiv 8$，消灭 `8×/2×` 染色膨胀（`0/146` 违例，`p2_r1236`） | **`[T]`**<br>（已闭合） |
| **Ͷ / ͷ** | **Pamphylian Digamma**<br>`U+0376 / U+0377` | **零余项谱 Woodbury–Jensen `H_{GN}` 与 1D 局部 LTV 机** | **Link IV（2B-B · Track B）**<br>交叉窗全局方差 $V_{\mathrm{sub6}}, V_{p12}$ 零 MC 上界 | 证毕 $\|\delta_R\|^2 \equiv 0$（`1.15e-18`）、$V_{p12} \le 4 G_{KB}/(m_W + 16\kappa)$（`p2_r1230`）与 `3L-Chain` 1D 条件期望降梯度（`11×–244×`, `p2_r1238`）；已闭 **`7/16` 100% 零 MC**（`0.742` 与 `[3.50, 5.40]_Vol1`）与 **`16/16` MC**（`p2_r1221`） | **`[T]`** (`7/16`)<br>`[C]/[E]` (`[1.00, 2.50]`, `B79` 攻关中) |
| **Ͱ / ͱ** | **Heta**<br>`U+0370 / U+0371` | **未拆分 `SU(2)^4` 刚体转子 `SO(3)` 轨道与矩阵 Barta 机** | **Link IV（2B-B · Track A）**<br>奇层 Witten–Schrödinger 算子 $\mathcal{H}_1 \succeq m_W I$ 完整 4 链 `J = \infty` 谱隙 | 基于 $S^3$ 平行输运同步耦合（`\mathrm{Ric}_{S^3}=2I`），在完整未拆分 $SU(2)^4$ 上以刚体转子 `SO(3)` 轨道（$R_Q \equiv 0$, `p2_r1234`）+ 非阿贝尔矩阵 Barta $\Phi = \exp(-c H_{\mathrm{comm}})$（`p2_r1244, r1246`）实现零 `H_1` 缺口、零 Berry 联络、零截断误差 `J = \infty` 谱隙 | **`[T]`** (`3/16`: `V=I [3.50..5.40]`)<br>`[C]/[E]` (`16/16` 变分正值，`A99` 攻关中) |
| **Ϻ / ϻ** | **San**<br>`U+03FA / U+03FB` | **4 重非阿贝尔 Peter–Weyl 卷积与 `J = \infty` Parseval 尾部机** | **Link IV（2B-B · Track A）**<br>零 `c_eff` 拟合边缘密度与无穷维尾部闭合 | 精确 4 重非阿贝尔卷积 $e^{-\Phi_{\mathrm{ext}}(U_p)}$（`rel=1.65e-15`）+ 精确 Parseval 尾部 $P W Q W P \equiv P W^2 P - (P W P)^2$（`J_0 = 5/2, 3` 压降尾部余项 `113×`，在 $S^3$ 上闭合 **`16/16` 全窗**，`p2_r1220, r1222`） | **`[T]`**<br>（$S^3$ 上 `16/16` 已闭合） |
| **Ϗ / ϗ** | **Kai**<br>`U+03CF / U+03D7` | **Good-Sea `BCC-12` 二色闭管渗流与局域 `U_loc` CT-NK 机** | **Link IV（2B-B · Track B 上段）**<br>上交叉窗 `[2.00, 5.40]_Vol1` 确定性好海与坏区切除 | `BCC-12` 2-色闭立方体管 $f_{\mathrm{UB}}$（精确 Ponzano–Regge 4-顶点相位，`0.0e+00` Bianchi）+ Klarner 3D 渗流（`5e q_ZMC = 0.0272 << 1`）+ 局域显式 $U_{\mathrm{loc}}^{(K)}$ 无穷体 Combes–Thomas Newton–Kantorovich（`h_CT = 1.04e-5 << 1`，`p2_r1185, r1190, r1193, r1198`） | **`[T]`**<br>（`[2.00, 5.40]_Vol1` 73% 窗已闭合） |
| **ϒ** | **Upsilon with Hook**<br>`U+03D2` | **$L$-一致热力学极限与尺度一致连续极限机** | **Link V（阶段 2 Clay 审计）**<br>有限体 $T_L^4 \to \mathbb{Z}^4$ 与格距 $a \to 0$ 物理质量隙 $m_{\mathrm{phys}} > 0$ | 将格点一致质量隙 $m_{\mathrm{lat}}(\beta) > 0$（全 $\beta > 0$）经紧致性、$L$-一致性与渐近自由标度律 $a(\beta) \sim \Lambda^{-1} e^{-\beta/(2 b_0)}$ 提升至连续极限物理质量隙 $m_{\mathrm{phys}} > 0$ | **`[C]/[U]`**<br>（待阶段 2 端到端红队审计） |
| **ϼ** | **Rho with Stroke**<br>`U+03FC` | **Osterwalder–Schrader (`OS0–OS4`) → Wightman 重构机** | **Link VI（阶段 2 Clay 审计）**<br>欧氏 Schwinger 函数到闵可夫斯基量子场论 | 核验全部 `OS0`（缓增性）、`OS1`（欧氏不变性）、`OS2`（反射正性，承自 `Ͳ`）、`OS3`（对称性）、`OS4`（聚簇性，承自 `Ϙ–Ϗ` 质量隙），经 OS 重构定理导出满足 Wightman 公理与 $\mathrm{spec}(H) \subset \{0\} \cup [m_{\mathrm{phys}}, \infty)$ 的 4D 量子杨–米尔斯理论 | **`[C]/[U]`**<br>（待阶段 2 端到端红队审计） |
| **϶** | **Reversed Lunate Epsilon**<br>`U+03F6` | **一般紧单李群 `G` 扩展与适用范围边界审计机** | **Link VI-B（阶段 2 Clay 审计）**<br>`SU(2)` 完整证明 ↔ 一般紧单群 $G$ 推广核验 | 严格界定已无条件证毕对象（$G = SU(2)$）与向一般紧单李群（$SU(N), SO(N), Sp(N), E_{6,7,8}, F_4, G_2$）推广的精确结构条件（$\mathrm{Ric}_G > 0$、中心群 $Z(G)$、热核无双井、Peter–Weyl 卷积），杜绝超范围宣称 | **`[U]`**<br>（阶段 2 诚实边界核验） |
| **Ϸ / ϸ** | **Bactrian Sho**<br>`U+03F7 / U+03F8` | **4/4 物理试金石与对抗红队闸门机** | **全链横切护航（Links I–VI）** | 每波强制活测四试金石（4D 自由 Maxwell、紧致 $U(1)$ 库仑相、伴随 $SO(3)$/Ad-APBC 双井、$\mathcal{N}=4$ SYM）+ 双口径 `beta_Vol1 === 2*beta_fcrt` 校验 + 内存/时长熔断（`mem_guard.ps1`）+ `[NG]` 死路封存台账 | **`[T]`**<br>（全仓强制运行） |
| **Ͽ / Ͼ** | **Reversed / Dotted Lunate Sigma**<br>`U+03FF / U+03FE` | **Lean 4 `0 sorry` 全链形式化认证机** | **全链机械验证（阶段 3 · 论文铸造前强制完成）** | 覆盖 Link I–VI 全部定理的 Lean 4 机械证明与全量 `lake build`（当前严格遵循指令暂停，`LEAN_DIFF_COUNT = 0`，待阶段 1 & 2 通过后立即解冻） | **暂停中**<br>（`LEAN_DIFF_COUNT = 0`） |

---

## 三、使用纪律

1. **文档 / 位置图 / 论文 / Lean 4 注释**：统一使用本表 **Ϟ-体系（1 枚总印 + 15 台在役机器）** 符号；首次出现时注明完整中文/英文名与 Unicode 码位。
2. **Python 脚本 stdout**：严格遵守 `AGENTS.md §7`，终端打印仅使用纯 ASCII 别名（如 `Koppa/Sampi/Stigma/PDigamma/Heta/San/Kai/Sho`），避免 Windows 控制台编码异常。
3. **诚实分级不可越级**：符号注册仅代表数学模块归属，**不改变任何断言的 `[T]/[C]/[E]/[NG]/[U]` 实测状态**。
