# 独立研究者直接期刊投稿操作清单（无需 arXiv 背书）

本目录 `submission/` 已按主流数学物理期刊（*Communications in Mathematical Physics*、*Annales Henri Poincaré*、*Reviews in Mathematical Physics*、*Journal of Mathematical Physics*）的在线投稿要求整理完毕。

## 目录文件清单

| 文件 | 用途 |
|---|---|
| `main.pdf` | 41 页终稿 PDF（唯一人类作者 `Yuxuan Jiang`，含 `Independent Researcher`、`Statements and Declarations`、人机协同研究披露与致谢，0 引用警告、0 hyperref 警告、0 overfull hbox） |
| `source_for_journal.zip` | 纯净 LaTeX 源码包（`main.tex`、`refs.bib`、`main.bbl`、`sections/*.tex`，无临时编译产物），可直接上传期刊系统 |
| `continuum_limit.zip` | 补充验证材料包（`lean/` 22 条 Lean 4 零 `sorry` 定理 + `Python/` 3 个数值诊断脚本 + `README.md`） |
| `COVER_LETTER.txt` | 英文投稿信模板（需填入你的联系邮箱；如已注册 Zenodo DOI，可一并填入） |

---

## 推荐投稿步骤（全程无需机构邮箱，无需 arXiv 背书）

### 第 1 步：在 Zenodo 免费托管代码与预印本，立即获取永久 DOI（约 5 分钟）
- 网址：https://zenodo.org （欧洲核子中心 CERN 运营，**无背书门槛、免费、全球学术界认可、立即可得永久 DOI**）。
- 注册后新建 Upload：
  1. 上传 `continuum_limit.zip`（可选同时上传 `main.pdf`），标题与论文一致，作者填 `Jiang, Yuxuan`（Affiliation 填 `Independent Researcher`），许可证选 `CC BY 4.0` / `MIT`；
  2. 点击 Publish 即刻获得 `10.5281/zenodo.xxxxxxx` 永久 DOI，建立公开时间戳；
  3. 将该 DOI 填入 `COVER_LETTER.txt`（也可顺手补进 `main.tex` 的 `Data Availability` 段落并重新运行 `build.ps1`）。

### 第 2 步：推荐投稿目标期刊（按梯队排序，均支持独立研究者直接在线投稿）
1. **首选冲击（顶级数学物理期刊）**：
   - ***Communications in Mathematical Physics* (CMP)**（Springer Nature）
     - 投稿入口：https://link.springer.com/journal/220 → *Submit manuscript*（SNAPP 系统）
     - 适配原因：Balaban (1987–1989)、Osterwalder–Schrader (1973/1975)、Magnen–Rivasseau–Sénéor (1993) 全部发表于 CMP，编辑部对构造量子场论与多尺度 RG 桥梁定理最为熟悉。
2. **次选（一流数学物理期刊，审稿更高效）**：
   - ***Annales Henri Poincaré* (AHP)**（Springer Nature / Birkhäuser）
     - 投稿入口：https://link.springer.com/journal/23 → *Submit manuscript*
     - 适配原因：极欢迎严密构造场论与格点规范理论长文，且对独立研究者与形式化验证持开放态度。
3. **备选（稳健专业期刊）**：
   - ***Reviews in Mathematical Physics* (RMP)**（World Scientific）或 ***Journal of Mathematical Physics* (JMP)**（AIP Publishing）
     - 适配原因：非常适合 40 页左右、逻辑自洽且附带形式化验证包的完整技术长文。

> **重要提醒**：学术期刊严格禁止**一稿多投**，每次只能投上述清单中的**一家**；若初审拒稿，再按梯队顺延投下一家。

### 第 3 步：投稿系统填写要点
- **Article Type**：Original Research Article / Regular Paper
- **Affiliation**：`Independent Researcher`（所有正规期刊系统均支持，填完城市/国家即可）
- **Email**：建议使用长期稳定的个人邮箱（避免临时邮箱）
- **ORCID**：强烈建议花 2 分钟在 https://orcid.org 免费注册一个 ORCID ID 并绑定到投稿表单（极大提升独立研究者账号可信度）
- **Manuscript File**：上传 `main.pdf`（初审通常仅需 PDF）或按系统提示同时上传 `source_for_journal.zip`
- **Supplementary Material**：上传 `continuum_limit.zip`
- **Cover Letter**：将 `COVER_LETTER.txt` 中方括号里的期刊名、邮箱和（可选）Zenodo DOI 替换后粘贴或上传。
- **AI Disclosure 表单项**（Springer Nature 系统有专门勾选项）：如实选择“使用了 AI 工具”，并复制论文 `Statements and Declarations` 中的 `Joint Human--AI Research Disclosure` 原文即可，完全合规。
