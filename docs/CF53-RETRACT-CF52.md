# 构造性场论 · CF53：**撤回 `CF52$`** —— `F$` 与 `\beta$` 不匹配（混用 `\beta=0.5$` 的 `F$`）

> goal `goal-ccf82ca9` · 第 98 轮 · 2026-11-28
> 状态: `[T]`（**撤回 + 诊断**）· 前置: `CF52`
> 若本文件推翻了某结论：**撤回 `CF52$ 全部数值**

---

## §1 `[T]$ 诊断

**`[T]$ `CF52$` 的脚本：`F=np.load("research/cf/F_222_b0.5.npy")$`（**`\beta=0.5$` 时构造的**），但 `Mf=np.exp(-beta/2\cdots)$` 用 `\beta=1.0$`。**

**`[T]$ `F$` 依赖 `\beta$`：`F[\delta]=\sum_{u_0}\exp(\beta\sum_\ell d_\ell s_\ell)$`。**

**`[C]$ 症状：`CF52$` 报 `\lambda_0=4.909394\times10^{7}$`，而 `CF43$` 的 `\beta=1.0$` 正确值是 `6.79635635\times10^{12}$`。**

$$\boxed{\ \textbf{⇒ }CF52\ \textbf{算的是一个}\beta\textbf{-混合的、不存在的模型};\quad \textbf{全部数值作废}\ }$$

---

## §2 `[T]$ 一个自洽性检查也暴露了它

**`[T]$ `q_P^2\equiv1$` ⇒ `\mathrm{Var}(q_P)=1-\langle q_P\rangle^2$`。**

**`[C]$ `CF52$` 报 `\mathrm{Var}=1.4403\times10^{-3}$` ⇒ `\langle q_P\rangle=\sqrt{1-1.4403\times10^{-3}}=0.99928$`。**

**`[T]$ 而 `CF43$` 的 `\beta=1.0$` 正确值是 `\langle q_P\rangle=0.9999470022$`。**

**`[T]$ ⇒ 不一致 ⇒ 模型不对。**

**`[T]$ ⇒ 以后任何 `Z_2$` 计算必须核：`\mathrm{Var}(q_P)=1-\langle q_P\rangle^2$`（**精确恒等式**，是免费的自检）。**

---

## §3 `[T]$ 已启动的正确版本

**`[T]$ `research/cf/_spatial_sweep.py$`：**每个 `\beta$` 重新构造 `F$`**，`\beta\in\{0.3,0.5,0.7,1.0,1.5,2.0\}$`。**

**`[T]$ 且它会打印 `\mathrm{Var}$` 与 `\langle q\rangle$`，可用 §2 的恒等式自检。**

**`[U]$ 结果待出。**

---

## §4 `[T]$ 顺带更正 `CF52` §1 的 `\chi_L$` 换算

**`[T]$ 即便 `F$` 是对的，`CF52$ §1 的 `\chi_L=0.1425555/9$` 也**错**。**

**`[T]$ `\sum_{A,B}\mathrm{Cov}=9\sum_{s,t\in\text{spatial}}\mathrm{Cov}=9L^3\sum_{s}\mathrm{Cov}$`。**

**`[T]$ `L^3=8$` ⇒ 除数是 `72$`，不是 `9$`。**

**`[T]$ 且 `\chi_L=\sum_{x\in\mathbb Z^4}\mathrm{Cov}$` 需**时间**方向求和；等时切片只是其中一部分。**

**`[T]$ ⇒ `CF52$ 的 `\chi_L$` 不是 4D 的 `\chi_L$`。**

---

## §5 状态

| 件 | 判 |
|---|---|
**`CF52$ 全部数值** | **`[T]` 撤回** |
**原因：`F$` 与 `\beta$` 不匹配** | **`[T]`** |
**`\mathrm{Var}(q_P)=1-\langle q\rangle^2$` 是免费自检** | **`[T]`** |
**`CF52$ 的 `\chi_L$` 换算** | **`[T]` 撤回** |
**正确版本** | **`[U]` 运行中** |
