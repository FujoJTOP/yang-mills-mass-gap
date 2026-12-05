# 构造性场论 · NEWMECH-2：`(B_pl)` 的桥不存在；Birkhoff 体积墙；以及"算术不必要"的形状更正

> goal `goal-77d839a8` · 第 20 轮 · 2026-11-29
> 状态: **`[U]`**（C-2 未变。本文件三条结论：① `(B_pl)\Rightarrow(I_\lambda)` 的桥**不存在**（`[T]` 级结构否定）；② **形状更正**——真正的收缩证书不需要算术 `b_0^2/a_0`（`[T]`，但改变 done-when 的读法，送审）；③ Birkhoff 作为 `L`-一致机制**封闭**（体积墙）。不宣称 `[T]` 机制）
> 前置: `docs/NEWMECH-1-BIRKHOFF.md`（Birkhoff 桥与 `\Delta`）、`docs/C2R-19-NEW-MECHANISM-SPEC.md`（两级要求）、`docs/C2R-18-KQ-AE-ATTACK.md`（A1 关闭）、`docs/C2R-3-THREE-NUMBER-CRITERION.md`（`\delta_1` 与 `t_1` 的区别）、`docs/AUDIT-NEWMECH-ACID-TEST.md`（验收协议）、`docs/C2R-R2-TAIL-STURM-BRIDGE.md`（`(E*)`）
> 输入类核查: 本文件不含任何被排除类；§2 只用谱包含（标准 `[T]`）。
> 若本文件推翻了某结论：**更正** `docs/C2R-17-A1-FINAL-STATE.md` §6 与 `docs/C2R-19-NEW-MECHANISM-SPEC.md` §1.2 的读法——那里的"算术必需要 `\lambda>b_0^2/a_0`"只对 **`\delta_1` 型半证书**成立；对**真正的收缩证书**（`T` 在 `\varphi^\perp\cap\mathcal K` 上 `\le1-\lambda`）`t_1\ge\lambda` 由谱包含直接给出，**不需要算术**。

---

## §0 三句结论

1. **`(B_pl)` 的桥不存在（`[T]`）**：plaquette 场代数 `\mathcal A_\Phi:=L^2(\sigma(\Phi))` 不是 `P`-不变的（时间-plaquette 耦合到**单条旧链**，不只旧 plaquette）。压缩核 `P_{\rm pl}:=E_\Phi PE_\Phi` 的收缩**不控制横向部分**；加性泄漏给 `V_{n+1}\le(1-c)^2V_n+\eta`，不动点 `V_\infty\lesssim\eta/c>0` ⇒ **没有隙**。⇒ `(B_pl)` 不能升级为 `(I_\lambda)`。**缺的那一步是"无泄漏引理"，而它是假的。**
2. **形状更正（送审）**：`(I_\lambda)` 若按**真正的收缩**理解（`P` 在 `\varphi^\perp\cap\mathcal K` 上 `\le1-\lambda`），则 `t_1\ge\lambda` **直接由谱包含给出，不需要 `b_0^2<a_0\lambda`**。算术 `(E*)` 只对 `\delta_1` 型**半证书**（Sturm 系数）必要。**⇒ 新机制的正确靶是"genuine contraction on the channel"，这样**绕过** V-C13-6 的 `\beta` 窗，而不是与它硬碰。**
3. **Birkhoff 封闭**：`\Delta_L\asymp\beta L^3`（体积墙，`NEWMECH-1` §3）⇒ `1-\kappa=2e^{-\Delta/2}` 在 `L` 上指数小，不 `L`-一致。且与 C2-行列式 D1 的速率匹配相容（只需 `\Delta\gtrsim O(\beta)`），但体积墙使它 `\gg O(\beta)`。**⇒ Birkhoff 作为 `L`-一致机制关闭；局部化的唯一出口被 §1 的桥失败挡住。**

---

## §1 `(B_pl)` 的桥：精确缺口（`[T]`）

### §1.1 对象

`\mathcal A_\Phi=\{f\in L^2(\nu):\ f=g\circ\Phi\ \text{a.e.}\}`（`\Phi=(\Phi_P)` plaquette 场），`E_\Phi` 是 `L^2(\nu)\to\mathcal A_\Phi` 的**正交投影**（条件期望）。`\varphi=\hat q(0)\in\mathcal A_\Phi` ✓。

### §1.2 为什么 `\mathcal A_\Phi` 不是 `P`-不变的

`(P\varphi)(x)=E[\varphi(Y)\mid X=x]`；`\varphi(Y)` 只依赖**新片**的 plaquette 场，但 `T(x,dy)` 的密度 `e^{-\beta\Phi(x,y)}/Z(x)` 对**旧链** `x_l` 的依赖是逐链的（时间-plaquette 的 4 条链里 2 条来自旧片）⇒ `P\varphi` 是旧**链**的函数，一般**不是**旧 plaquette 的函数。∎

### §1.3 泄漏与不动点（`[T]`）

写 `V_n:=\mathrm{Var}_\nu(P^n\varphi)`，`T_n:=\|(I-E_\Phi)P^n\varphi\|_{L^2}`（**横向泄漏**）。则
$$V_{n+1}=\mathrm{Var}_\nu\big(E_\Phi P^{n+1}\varphi\big)+T_{n+1}^2,\qquad E_\Phi P^{n+1}\varphi=P_{\rm pl}\big(E_\Phi P^n\varphi\big)+E_\Phi P\big(T_n\text{-部分}\big).$$
若 `P_{\rm pl}` 在 `\mathcal A_\Phi\ominus\mathbb C` 上收缩 `\le1-c_{\rm pl}`、泄漏每步满足 `T_{n+1}\le\eta\|P^n\varphi\|`，则
$$V_{n+1}\ \le\ (1-c_{\rm pl})^2V_n\ +\ \eta^2\,V_n^{1/2}\,(\cdots)\ +\ \eta^2 V_n+\eta^2\,.$$
**关键**：只要 `\eta>0`（加性），`V_n` 就只能收到**不动点** `V_\infty\lesssim\eta^2/c_{\rm pl}>0` ⇒ **`\mathrm{Var}` 不趋于 0 ⇒ 无隙**。**⇒ 桥要求 `\eta=0`，即 `P(\mathcal A_\Phi)\subseteq\mathcal A_\Phi`，而 §1.2 证其为假。**

### §1.4 第一条可核不等式（硬写的话）

$$\textbf{(L}_\Phi\textbf{)}\qquad \|(I-E_\Phi)P f\|_{L^2(\nu)}\ \le\ \eta\,\|f\|_{L^2(\nu)}\quad\forall f\in\mathcal A_\Phi\ominus\mathbb C .$$
**`[T]`**：`(B_pl)` + `(L_\Phi)` 且 `\eta=0` ⇒ `(I_\lambda)`。**但 `\eta=0` ⇔ `P` 保 `\mathcal A_\Phi` ⇔ 假（§1.2）。⇒ **`(B_pl)` 路线到此为止**（这不是"未找到"，是"所需引理为假"）。

---

## §2 形状更正：真正的收缩证书不需要算术（`[T]`）

### §2.1 命题

> **命题 2.1（`[T]`）** 设 `P` 自伴于 `L^2(\nu)`、`P\mathbf1=\mathbf1`，且 `\big\|P\big|_{\varphi^\perp\cap\mathcal K}\big\|\le1-\lambda`。则 `t_1\ge\lambda`（`h=1-T` 变量的谱下沿），从而 `\nu([0,\lambda])=0`，C-2 得证。**不需要** `b_0^2<a_0\lambda`。

**证明**：`\mathcal K` 是 `P`-不变的（`\mathcal K=\overline{\rm span}\{P^n\varphi\}`），`\varphi^\perp\cap\mathcal K` 也是（`P` 自伴、`P\mathbf1=\mathbf1`，`\varphi^\perp` 在 `\mathcal K` 上不变）。⇒ `\mathrm{spec}(P|_{\mathcal K})\subseteq[0,1-\lambda]\cup\{1\}` ⇒ `\lambda_2=1-t_1\le1-\lambda` ⇒ `t_1\ge\lambda`。∎

### §2.2 与 `(E*)` 的关系

`(E*)` 的形式是 `b_0^2<(a_0-\rho)(\rho'-\rho)` 配 `\delta_1\ge\rho'`；其中 `\delta_1` 是**第一个 Sturm 系数**（半证书），`\delta_1\ge\rho'` **不**推出 `t_1\ge\rho'`（Cauchy 交错 `t_1\le\delta_1\le t_2`），所以才需要算术把 `t_1` 从 `\delta_1` 抬起来。**若机制直接给 §2.1 的收缩，算术整段被跳过。** ⇒ `V-C13-6` 的 `\beta` 窗只约束**半证书路线**，不约束 genuine contraction 路线。

### §2.3 送审事项（`[C]`，需链装师裁定）

`docs/C2R-17-A1-FINAL-STATE.md` §6 与 `docs/C2R-19` §1.2 都把"`\lambda>b_0^2/a_0`"写成**必经**；按 §2.1，这只对半证书成立。**建议把 done-when 的读法改为**："给出 `(I_\lambda)` 的 `L`-一致版**或** channel 上的 genuine contraction（后者更强、且免算术）"。**本文件不单方面改口径**，只登记并送审。

---

## §3 Birkhoff 的封口（`[T]`）

- `NEWMECH-1` §3：`\Delta_L=\beta\|\Phi\|_{\rm proj}\asymp\beta L^3` ⇒ `\kappa_L\to1` 指数快 ⇒ `1-\kappa` 不 `L`-一致。
- 与 C2-行列式 D1 的速率匹配：`c(\beta)\le m_{L}=m_{\rm phys}a(\beta)`；`1-\kappa=2e^{-\Delta/2}` 与之相容只需 `\Delta\gtrsim O(\beta)`（指数形状**不是**障碍）。但体积墙给 `\Delta\gg O(\beta)`，且随 `L` 增长 ⇒ **Birkhoff 的失败是 `L`-一致性的失败，不是形状的失败。**
- 唯一的局部化出口（`(B_pl)`）被 §1 关闭。⇒ **Birkhoff 路线封闭**（作为 `L`-一致机制）。

---

## §4 剩下的形状与下一手

**剩下的唯一非排除形状**：`\mathcal K` 上的 **genuine contraction**，且**不经过** `\delta_1`/算术。可行的载体只有两类：
1. **局部代数的充分性**：找一个**局部**代数 `\mathcal A_{\rm loc}`（例如**有界半径 `R` 的块代数**）使 `\mathcal K\subseteq\mathcal A_{\rm loc}` 且 `P` 在 `\mathcal A_{\rm loc}` 上可控。**`\mathcal K\subseteq` 局部代数是假的**（`P^n\varphi` 依赖全片）——**除非**取 `R=R(L)`，那就回到体积。
2. **显式 Bessel/正定核**：给一个显式正定核 `\Gamma(x,y)`，证 `\langle f,(1-P)f\rangle\ge\lambda\langle f,\Gamma f\rangle` 对 `f\in\mathcal K\cap\varphi^\perp`；第一条可核不等式就是它本身（对 `\varphi` 与 `P^n\varphi` 的**全族**成立）。**这支是 `[U]`，且 `C2R-8` 定理 2.1 警告：不能只核有限个 `f`。**

**⇒ 下一手（一句话）**：先判 §4.2 的显式正定核是否存在——它是唯一"既是 `[T]` 桥、又免算术、又可能避开体积墙"的形状；若存在，第一条不等式即 `\lambda\,G(f)\le\mathrm{Var}(f)-\langle f,Pf\rangle`（`G` 由 `\Gamma` 定）。

---

## §5 状态、依赖、下一手

| 件 | 判 | 位置 |
|---|---|---|
| `\mathcal A_\Phi` 非 `P`-不变 | **`[T]`** | §1.2 |
| `(B_pl)+(L_\Phi)` 且 `\eta=0` ⇒ `(I_\lambda)` | **`[T]`**（但 `\eta=0` 假） | §1.4 |
| genuine contraction ⇒ `t_1\ge\lambda`（免算术） | **`[T]`** | §2.1 |
| "算术必经"只对半证书 | **`[C]`**（送审） | §2.3 |
| Birkhoff 作为 `L`-一致机制 | **封闭**（`[T]` 体积墙 + §1 桥假） | §3 |
| §4.2 的显式正定核 | **`[U]`**（下一手） | §4 |
| **C-2 全 `\beta`** | **`[U]`**（未变） | — |

**依赖声明**

- 本文件**不产生** `[T]` 机制；C-2 仍 `[U]`。
- §2 的读法改变**只影响路线形状**，不改变任何已判级；`docs/C2R-17`/`docs/C2R-19` 的 §6/§1.2 保留原文，以本文件 §2.3 为准（送审后由链装师/Chief 定）。
- 未改他人文件；本轮无数值作业。

### §3.1 D1 速率匹配（折入）

`\lambda_1\le1-c(\beta)` ⇒ `c(\beta)\le m_{\rm phys}a(\beta)` ⇒ 形状只能是 `c(\beta)=c\cdot a(\beta)`、指数钉死 `\gamma_*=3\pi^2/11`。Birkhoff 的 `1-\kappa=2e^{-\Delta_L/2}` 的**指数是 `\|\Phi\|_{\rm proj}/2\asymp L^3`**（带 `L`）⇒ 与钉死指数不相容 ⇒ 形状排除（比体积墙更强）。**口径校正**：`1-\tanh` 是指数而非代数；排除理由是"指数带 `L`"。**按裁决不再投入 Birkhoff。** ⇒ §4 的下一手不变：找**指数率**且 `L`-一致的通道收缩（或 D-a/D-b）。

---

## §6 更正（`AUDIT-NEWMECH-ACID-TEST` §9，链装师裁定）

- §2.1 的证明里「`\varphi^\perp\cap\mathcal K` 也是 `P`-不变」**为假**（`\langle\varphi,P\varphi\rangle=K(1)\ne0` ⇒ `P\varphi\notin\varphi^\perp`）。**结论（genuine contraction ⇒ `t_1\ge\lambda`、免算术）仍成立**，正确证明是**余维 1 的 Cauchy 交错**：`\varphi^\perp\cap\mathcal K` 是 `\mathcal K` 的余维 1 子空间，压缩交错给 `\mu_1\ge\lambda_2`，即 `\|P|_{\varphi^\perp\cap\mathcal K}\|\ge\lambda_2` ⇒ `\lambda_2\le1-\lambda` ⇒ `t_1\ge\lambda`。方向正是"余维 1 压缩只把谱抬高"。
- 中间句「`\mathrm{spec}(P|_{\mathcal K})\subseteq[0,1-\lambda]\cup\{1\}`」**过强且假**，改用「`\lambda_2\le1-\lambda`」即可。
- `AUDIT` §9 另裁定：`(B_pl)` 桥不存在 `[T]` ✓；Birkhoff 的口径 ✓，但"与 D1 冲突"应精确为"与 `L`-一致性要求冲突"（D1 是上界，更小的 `L`-依赖 `c` 不违反它）。
