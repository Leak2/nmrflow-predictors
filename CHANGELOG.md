# nmrflow CHANGELOG

## 0.3.7 (2026-12-09) — 静默错误与假溯源

### 修复

- **`-f` / 批量输入把 SMILES 的三键 `#` 当成行注释截断**（静默产出错误化学）。
  `cli.py::_read_inputs` 与 `app.py::_parse_batch` 都写着 `line.split("#", 1)[0]`，
  而 `#` 在 SMILES 里是三键。实测：`CC#N`（乙腈）被当成 `CC`（乙烷）、`C#C`（乙炔）
  被当成 `C`（甲烷）、`N#Cc1ccccc1`（苯甲腈）被当成 `N`（氨）——**退出码 0、零告警、
  manifest 自洽**，出了一张氨的 ¹H 谱。随包 `examples/smiles.txt` 那 25 条里一个三键
  都没有，所以一直没被发现。位置参数（`python -m nmrflow.cli "CC#N"`）本来是对的，
  只有 `-f` 与 Streamlit 批量两条路径有问题。
  现在新增 `core/smiles_text.py`：只有**行首或空白之后**的 `#` 才算注释。
  `CCO    # 乙醇` → `CCO`；`# 基础链状` → 整行注释；`CC#N` → 原样保留；
  `CC#N   # 乙腈` → `CC#N`。
  > **兼容性变更（有意）**：注释紧贴 SMILES、中间没有空格的写法（`CCO#乙醇`）无法与
  > 三键区分，现在会按 SMILES 处理 → RDKit 解析失败 → `[跳过]` 并计入失败（退出码 1）。
  > 以前是静默按前半截预测。宁可报错，也不静默产出错误化学。

  验证：`pytest` **362 passed**（+3）；`examples/smiles.txt` 追加 `CC#N` 与 `C#Cc1ccccc1`
  两条，随包示例从 25 个分子变 27 个，端到端全绿。

- **非对映异位 CH2 从来没有被真正拆开过**：`SpinGroup.diastereotopic_pair` 恒为 `-1`。
  `mol/equivalence.py::hydrogen_groups` 构造 `SpinGroup` 时没传这个字段，于是
  `shift_1h.py:247` 的 ±0.1 ppm 分裂分支永不进入、`shift_hose.py::_diastereotopic_adjust`
  恒返回 `{}`。分组本身早就拆好了（`_ch2_is_diastereotopic` 把 CH2 分成 `(cls,0)`/`(cls,1)`），
  只是两条信号拿到完全相同的位移，在谱图上叠成一个看着像 2H 的单峰。
  `tests/test_shift_hose.py:240` 因此是**空转测试**——它测的是生产代码进不去的分支。

  修法是让 `hydrogen_groups` 给配对的两个组互指 `diastereotopic_pair`。配对**必须按
  `(cls, sub)` 键做，不能按 `heavy_indices[0]`**：甲基环丙烷 `C1CC1C` 的两个环 CH2
  对称等价且都在刚性小环里，被拆成**各自跨两个碳**的两组（`heavy=[0,1]`），
  按首个重原子配对只是侥幸正确。另加一道防御：两组的重原子集合必须相同才配对。
  同时把 `shift_1h.py::_aliphatic` 的定号从 `group_id % 2` 改成按配对关系定号
  （奇偶只在两组 id 相邻时才恰好一正一负，那是不在契约里的巧合）。
  `_olefin` 里那处 `group_id % 2`（`=CH2` 的 cis/trans 指派）**没动**，只加注释说明无关。

  可观测差异（`C[C@H](Cl)CC`，重原子 3 的两个 H）：
  改前两条信号都是 `δ=1.600`、无分裂；改后 `gid=2 δ=1.700` / `gid=3 δ=1.500`，
  都是 `low` 置信度，并带 ²J 偕偶 −12.50 Hz（偕偶本来就由 `coupling_hh.py:87` 按重原子
  重叠触发，不依赖这个字段）。Tier B 下两条改用 HOSE 查表后仍保留这 0.20 ppm 的相对差。
  报告提示语也换成了分裂后的版本：「已按 ±0.1 ppm 经验分裂输出（非实测 AB 分裂，
  真实 Δδ 可能显著更大）」。

  > **行为变更面**：所有含显式立体化学（`@` / `/` `\`）或含 3/4 元环 CH₂ 的分子，¹H 输出会从
  > 「一个 2H 峰」变成「两个 1H 峰 + ²J 偕偶」，`report.txt` 峰表 / 谱图 / 积分曲线 / JSON 全变。
  > 随包 25 个示例**不受影响**（实测 0/25，它们既没有 `@` 也没有小环）。
  > 这是 `shift_hose.py` 模块文档早就承诺的行为，本次只是让它兑现；±0.1 ppm 仍是经验值，未调。

  验证：`pytest` **367 passed**（+5）；`tests/run_tests.py` OK；
  新增 `tests/test_regressions.py::DiastereotopicTests` 五条（生产路径分组、Tier A 分裂、
  Tier B 保留、²J 偕偶、对称跨碳配对）。

- **`--no-ms` 时 `report.formula` 是空字符串**（界面上「分子式」那一格空白）。
  `pipeline.py` 里写着 `formula=ms.formula if ms else ""`，把「分子式」这件与质谱无关的事
  绑在了质谱结果上。实测：`CCO` 开质谱 `C2H6O`、关质谱 `''`；
  `CC(=O)[O-].[Na+]` 开质谱 `C2H3O2-`、关质谱 `''`。
  `report.formula` 被 `dump_json()` 的顶层 `"formula"` 与 Streamlit 界面的「分子式」消费；
  `report.txt` 不受影响（`FullReport.text` 不含 formula）。

  顺带发现同一处还有个语义错位：带电物种在开质谱时 `report.formula` 是**离子式**
  （`C2H3O2-`），却被界面标成「分子式」。那是 `ms.formula` 的语义被误用。

  改成 `formula=hill_notation(prep.formula)` **恒定**：分子式取自 `prep`（去盐后的有机部分），
  与是否算质谱无关。HRMS 行仍用 `ms.formula`（离子式带 +/-），两条路径不再混用。

  > **JSON 契约变更（有意）**：带电物种的顶层 `"formula"` 从 `C2H3O2-` 变成 `C2H3O2`、
  > `C4H12N+` 变成 `C4H12N`。字段语义本来就是「分子式」而不是「离子式」，
  > 离子式仍在 `ms.formula` 与 HRMS 行里。`schema_version` 不变。

  验证：`pytest` **371 passed**（+4）；`tests/run_tests.py` OK；
  新增 `tests/test_regressions.py::ReportFormulaTests` 四条（无质谱仍有分子式、
  两种模式一致、JSON 顶层字段、离子式不带电荷后缀）。

- **`HoseHit.level` 报的是「请求的层数」，不是「实际匹配到的层数」**（假溯源 + 置信度虚高）。
  `hose_index.py::lookup` 从 `max_level` 往下逐层试，`HoseHit.level` 直接填了循环变量。
  但 HOSE 码有前缀性质，`truncate(code, k)` 对一个只有 d 层球的短码（分子小、BFS 提前终止），
  `k = d+1 … 4` 返回的是**同一个字符串**；`_query_prefix` 的 `WHERE level >= ?` 于是命中库里
  以该短码为前缀的**更深的行**，报出「4 层球」——而查询侧只有 d 层环境信息。
  连锁后果：`_CONFIDENCE["1H"][4] = high` 会授给实际只有 1~2 层环境的原子；
  `DEFAULT_MIN_LEVEL["19F"] = 2` 这类门槛对浅码失效；`HoseHit.note` 写的球层数是假的。
  修法是把请求层数**封顶到码自身的层数**（`top = min(max_level, code.count(";"))`，
  与索引 `level` 列同口径）。`_query_prefix` 的 SQL 没动——`level >= ?` 的语义本身是对的。

  实测（`tools/eval_hose_index.py`，留出 20% 化合物后重建训练索引，全库跑）：
  命中的 ¹³C 4 层球条目从 30,924 降到 30,836
  （−88，占 0.3%），3 层球相应从 19,085 升到 19,159；¹H 4 层球 10,899 → 10,888。
  总体 MAE 不变（¹³C 3.08、¹H 0.29），**4 层球的 MAE 1.21 → 1.20**——所以 README §5 的
  MAE-by-sphere 表不需要改。审查初稿说的「分桶算错、MAE 系统性偏乐观」不成立（触发率 0.3%）。

  唯一在 pipeline 层面看得见差异的是吲哚 `c1ccc2[nH]ccc2c1` 的 C-7：
  `127.900 / low / 4球·n=1` → `121.272 / medium / 3球·n=9`。注意这**不是**「变准了」——
  吲哚 C-7 实测约 111 ppm，三个值（128.20 / 127.90 / 121.27）都偏 10 ppm 以上，
  根因是 Tier A 对稠环 / 邻 N 芳碳的处理，**本条只保证报出来的层数是真的**。
  甲基环丙烷 `C1CC1C` 的环上甲基同样由「4球·n=187·high」回到「2球·n=190·medium」。

  验证：`pytest` **374 passed**（+3，新增 `test_hose_index.py` 三条）；
  `tools/eval_hose_index.py` 与 `tools/eval_tier_ab.py` 全量重跑，结论不变。

Zenodo 版本 DOI：`10.5281/zenodo.25007969`（reserved，上传 source.zip 并发布后生效）；
概念 DOI：`10.5281/zenodo.23923954`。

## 0.3.6 (2026-12-01) — ¹³C 规则遮蔽与标签误标

这一批的共同点是**规则写在表里却从不生效**，或者**表里根本没有条目**。两者都不抛
异常，只是静默落到邻近条目，输出看着仍像正常位移。所以每一项都配了断言
`provenance.key` 的回归测试（新增 `tests/test_shift_13c_ketones.py` 53 条、
`tests/test_labels_and_formula.py` 6 条）。

- **`ketone_aryl` / `ketone_unsat` 是死规则**：两条一直写在表里，却排在
  `ketone_aliphatic` 之后。functional 按表内顺序匹配、先命中先生效，而芳香酮和烯酮
  的 SMARTS 都是脂肪酮那条的子集，于是永远命不中。苯乙酮 208.0（实测 197.0，+11）、
  二苯甲酮 208.0（实测 196.0，+12）、丙烯酰苯 208.0（实测 190，+18）。两条调到
  `ketone_aliphatic` 之前。
- **烯酮还要再分两档**：芳基取代的烯酮（丙烯酰苯 190、查尔酮 190）比烷基取代的
  （甲基乙烯基酮 198、丙烯基甲基酮 198）低 8 ppm。原本共用一个 190 会把烷基烯酮
  从 +10 反向拉到 −8。拆成 `ketone_unsat_aryl`(190) 与 `ketone_unsat`(198)。
- **尿素被 `amide` 遮蔽**：N-C(=O)-N 走 amide 得 168.0，实测 162.5（+5.5）；
  苯基脲更差（+12.5）。**不能只调顺序**——旧的 `urea_carbamate` 值是 156.0，
  那是对苯基脲的数字，把尿素挪过去会变成 −6.5，误差反而变大。按实测拆两档：
  `urea_aryl` 155.5（苯基脲）/ `urea` 161.0（脂肪脲，实测跨度 158.6~162.5）。
- **氨基甲酸酯掉到 ester**：N-C(=O)-O 走 ester 得 171.0，实测 157.0（+14）。
  原 `urea_carbamate` 只写了 N-C(=O)-N，补 `carbamate` =
  `[CX3](=[OX1])([NX3])[OX2;H0]`。
- **硫酯、甲酰卤、甲醛、中性甲酸全无条目**，一律掉到 `[alkene]` 的两端加和 123.3：
  硫代甲酸甲酯实测 190（错 67）、甲酰氟实测 155（错 32）、甲醛实测 50（错 73）、
  甲酸 166（错 12）。新增 `thioester`(192) / `formyl_halide`(157) /
  `formaldehyde`(50) / `formic_acid`(166)。
- **`formyl_halide` 必须排除 Cl**：甲酰氯本来就走 `acid_chloride` 的 170.0
  （实测 172，−2），SMARTS 若写成含 Cl 就会被捞到 157。
- **`CF3_aryl` 的 SMARTS 少一对括号**：`[CX4](F)(F)F[c]` 让 `[c]` 挂在最后一个 F 上，
  命中为空（三氟甲苯一路走 `CF3_alkyl` 的 125.0）。改成 `[CX4](F)(F)(F)[c]`。
- **`labels.toml` 的 `-COO-` 匹配所有酯**：`[CX3](=[OX1])[OX2;H0]` 不等于羧酸根，
  乙酸乙酯、苯甲酸甲酯、γ-丁内酯、乙酸酐的羰基碳全被标成 `-COO-`；而真正的羧酸根
  阴离子（氧是 `[OX1-]`）反倒匹配不上，乙酸钠被标成 `C=O`、甲酸钠被标成 `-CHO`。
  改成 `[CX3](=[OX1])[OX1-]`。
- **`ms/formula.py` 的 `_known_symbols()` 是死代码**，全仓库零调用（真正用的是模块级
  常量 `_KNOWN_SYMBOLS`）；同处 docstring 还写着「调用前需确保已 AddHs」，而实现里
  已经用 `GetTotalNumHs()` 补了隐式氢。删掉函数、改正注释。
- **¹⁹F：CH2-SO2F 补齐 + CH-SO2F 收紧**：`CH-SO2F` 的 `[CX4;H1]` 会抢走 CHF2-SO2F
  （它的碳也是 H1），得到 63.7 而实测是 43.0。收紧为 `[CX4;H1;!$(C(F))]`，并新增
  `CH2-SO2F` 62.5（无实测，由 CH3/CH 插值，标 low）。
- **`j_hetero.toml` 的 [H_F] 段加说明**：这些值只按键数/芳环位置估计，不含 R/S 或
  二面角。配套在 pipeline 新增 `_stereo_hf_coupling_warnings()`：分子同时含 ¹H 与
  ¹⁹F 且有潜在手性中心时，提示 J(H,F) 是拓扑近似而非立体特异值。
- **`make_release.py` 的 `EVAL_TOOLS` 补 `diag_curated_override.py`**：0.3.5 出包时是
  手工补进包的（`check_eval_kit.py` 的 `KIT_FILES` 早已含它），现在脚本与之一致。

验证时注意：上面这些是 **Tier A（官能团锚定）**的修复。开 Tier B（HOSE 索引）时，
其中一部分会被 4 球查表改写（苯乙酮 197.00 → 197.21、氨基甲酸酯 157.00 → 151.88、
硫酯 192.00 → 187.70、甲酸 166.00 → 162.81、甲醛 50.00 → 98.00），少数在 A+B 下
仍走新条目（尿素 161.00、甲酰卤 157.00 不变）。要看规则本身的行为请用 `--no-tier-b`。

测试：仓库全量 **359 条 / 21 个模块**（+53）。把两个新文件放到未修复的 main 上跑，
**28 条失败**（`test_shift_13c_ketones.py` 26 条、`test_labels_and_formula.py` 2 条），
失败的正是上面逐条列出的断言——说明这批测试确实钉得住，不是空转。

Zenodo 版本 DOI：`10.5281/zenodo.24714832`（published）；
概念 DOI：`10.5281/zenodo.23923954`。

## 0.3.5 (2026-11-28) — ¹³C 羧酸根与甲酰类化合物规则错配修复

修 ¹³C 带电羧酸根与甲酰类化合物的规则错配。这两类问题都不抛异常，只是静默命中
邻近条目，输出看起来像正常位移，所以只能靠回归测试钉住。

- **羧酸根（COO⁻）此前没有任何规则**：中性羧酸的 `[OX2H]` 匹配不上阴离子氧，
  羰基碳一路掉到 `[alkene]` 的两端加和，乙酸钠得到乙烯基值 123.3 —— 实测 182.0，
  误差 59 ppm。新增三条锚定：`carboxylate` 182.0 / `carboxylate_conjugated` 174.0 /
  `carboxylate_formate` 171.8。修复后乙酸钠 182.00、甲酸钠 171.80（误差均为 0）。
  注意 SMARTS 里 `X` 是**总连接数**（含隐式 H），羧酸根氧只有 1 个邻居，
  必须写 `[OX1-]`；写成 `[OX2-]` 匹配为空。
- **`aldehyde` 的 SMARTS 过宽**：`[CX3H1]=[OX1]` 只要"碳上带 H 且连羰基"就算醛，
  于是甲酰胺（连 N）被抢成 200.0 —— 实测 165，误差 35 ppm；甲酸根同样被抢。
  收紧为 `[CX3H1](=[OX1])[#6,#1]`（另一个邻居必须是碳或氢）后，甲酰胺回到
  `amide` 168.00（误差 3.0），乙醛 / 丙醛 / 苯甲醛均不受影响。
- 新增 `tests/test_shift_13c_ions.py`（13 条）。断言全部走 `CarbonShiftPredictor`
  直连的纯 Tier A 路径，HOSE 命中与否都不影响结论。
- 表版本 0.5.0 → 0.5.1。README「已知局限」补一条：磺酸根 / 铵盐 / 烷氧负离子
  仍未建模，中性甲酸（实测 166）仍沿用 `carboxylic_acid` 的 178。
- 顺带去掉 CHANGELOG 里重复的 0.3.4 段落（后补的 Zenodo DOI 版与旧版并存）。
- **版本号新增跨文件一致性测试**（`tests/test_version_consistency.py`，6 条）：
  pyproject.toml / CITATION.cff / .zenodo.json 三处此前没有任何守护。漏改的后果
  比代码侧更重——Zenodo 的 DOI 记录**不可修改**，只能发新版本覆盖。
- **`prepare(add_hs=False)` 会漏掉全部氢**：分子式只数原子槽位，而隐式 H 不占槽位，
  乙醇会算成 C2O。现有调用都走默认 `add_hs=True`，所以一直没暴露。改为计数时补
  `GetTotalNumHs()`；AddHs 之后该值为 0，两种模式用同一段代码不会重复计数。
- **`.gitignore` 的 `build/` 与已跟踪的 `app/build/*.sqlite` 语义打架**：已跟踪文件
  虽不受影响，但将来新建的索引会被静默忽略。改为精确忽略 `/app/build/runtime/`
  与 `/app/build/pyinstaller/` 两个由 make_release 生成的目录。
- **`prepare(add_hs=False)` 的修复补了回归测试**（`tests/test_ms.py`，4 条参数化）：
  这条分支此前没有任何测试覆盖，改回旧算法不会有测试变红。断言
  `prepare(smiles, add_hs=True/False).formula` 两者相同且等于真实分子式。
- **版本守卫改用 `utf-8-sig` 读受守护的配置**：原实现用 `encoding="utf-8"`，遇到
  UTF-8 BOM 时首行变成 `\ufeffcff-version: 1.2.0`，`^cff-version:` 的正则去不掉它，
  `1.2.0` 会被当成杂散软件版本号而误报。三个文件当前都无 BOM，但用记事本或 VSCode
  另存一次就会假红。
- README 的测试数字更新为 **306 条 / 19 个模块**，并把羧酸根以外的带电基团、
  甲酰卤 / 硫代甲酸酯「未建模」两条局限同步到 `README-EN.md`。
- 同步示例图与评估套件的口径：`assets/example-predicted-13c.png` 的 `Software`
  元数据改成 0.3.5（包内 `test_example_predicted_image` 直接断言它）；评估脚本计数
  统一成实际的 14 个（README 原写 12、REPRODUCE 原写 12、`app/tools/README.md` 原写 13）。

Zenodo 版本 DOI：`10.5281/zenodo.24623229`（published）；
概念 DOI：`10.5281/zenodo.23923954`。

## 0.3.4 (2026-11-13) — curated 覆盖诊断

新增 `tools/diag_curated_override.py`：对每个核构造“不保护”的合并结果，
逐原子比较 Tier A / 合并 / 实测，统计浅层（<4 球）HOSE 覆盖的净影响。

当前仓库（2026-11-13）实测口径：

| 核 | 钉死值原子 | 被 <4 球覆盖 | MAE 前 → 后 | 变差 >1 / >5 | 变好 |
|---|---|---|---|---|---|
| ¹⁹F | 64 | **3** | **6.38 → 3.32** | 0 / 0 | 3 |
| ³¹P | 214 | 205 | **10.42 → 6.14** | 40 / 25 | 153 |

结论：**浅层覆盖整体是净收益**，不能因 CF₃SO₂F 一个点给整类 `CF3-SO2-`
加保护；应拆 SMARTS（`CF3-SO2-F` 与 `CF3-SO2-O/N` 分开）。
本仓库已把 `CF3-SO2F`、triflate 拆开；0.2.9 分支的 8 / 5.11 口径与此处的
64 / 3、6.38 / 3.32 差异来自这些拆分。

³¹P 的 `protect_curated` 默认值不动：不保护 MAE 更好，但有 25 例变差 >5 ppm
（磷酸三甲酯 0.00 → 14.35，实测 −3.00），是真实取舍。

`R-SO2F` 的 46.00 已按 26 条 SD 记录拆成三档：CH3 61.6、CH 63.7、CF2 43.0；
其余 R-SO2F 保留 46.00 low，让 HOSE 决定。S 上只有 F/O、没有 C 的 11 条
SO2F 另列：SO2F2 33.0（protect）、FSO3F 的 S-F 35.0 / O-F 235.0、
FSO3H 41.7、R-O-SO2F 47.0。拆分后 19F 钉死值 64 个 / 3 个浅层覆盖 /
MAE 6.38 → 3.32（3 个全部变好，0 个变差）。测试：**283 passed**。

Zenodo 版本 DOI：`10.5281/zenodo.24199403`（published）；
概念 DOI：`10.5281/zenodo.23923954`。



## 0.3.3 (2026-11-13) — 测试/打包补口 + CF3SO2F 保护

- 增加 P1 测试：CLI 批量部分失败、`>10` 自旋 warning、`M⁺·`、ZIP 内容、
  bat 生成器、卸载安全闸、`停止 NMR.bat`、`check_layout`/`check_bat_files`。
- 把打包工具链纳入仓库：`app/tools/make_release.py`、`packaging/bat/` 模板。
- 中文 bat 测试改为验证生成器（GBK + CRLF + 拒绝 chcp 65001），不再依赖空转扫描。
- CI actions 升级：`checkout@v5` / `setup-python@v6`。
- `CF3-SO2-` 表项加 `protect = true`：浅层 HOSE 不再把 -78 拉到 -58。
- 仓库全量测试：**278 条**；便携包仍为 36 条交付回归。
- AB 分裂与全局 19F MAE 重算仍留在 0.4.0。


## 0.3.2 (2026-11-13) — 19F 卤代乙烷环境与完整开发测试



- 新增 6 条按“两个碳的卤素”钉死的 ¹⁹F 环境：CF2Cl-CFClI、CFClI-CF2Cl、

  CF2I-CFCl2、CFCl2-CF2I、CF2Cl-CFCl2、CFCl2-CF2Cl；并加 `R-CF(X)2`

  单氟二卤代 sp³ 碳兜底，堵住 `CFClI` 掉进 −120。

- 表项支持 `protect = true`；浅层（<4 球）HOSE 不再覆盖这些文献/实测钉死值。

- 新增 `potential_stereocenters()` 与 CF₂ 非对映异位警告：紧邻手性中心时提示真实谱

  应为 AB 分裂，不再静默输出 2F 单峰。

- 仓库并入完整开发测试套件：16 个模块 / **265 条**；便携包仍只带 36 条交付回归。

- 目标分子与副产物对齐：I −63.4 / −71.9；II −54.8 / −67.3；ClCF2CFCl2 −68.1 / −72.4。

- 已知限制：AB 分裂本身未实现；全局 ¹⁹F MAE 未重算（无 SD）。





## 0.3.1 (2026-11-05) — 修复发布可安装性、pytest 路径与 bat 换行







- `pyproject.toml`：`package-dir = {"" = "app"}` + `packages.find where = ["app"]`，



  修复 `pip install .` 安装空包；删除与 PEP 639 冲突的 License classifier。



- `pytest`：增加 `pythonpath = ["app"]` / `testpaths = ["tests"]`，干净克隆可直接跑。



- `.gitattributes`：`*.bat` / `*.cmd` 锁定 `text eol=crlf`；源码归档里的 bat 不再 LF-only。



- GitHub Actions：Windows + Python 3.13，跑 36 项测试 + wheel 构建。



- 文档：源码归档只带 36 条交付回归；不再声称 258 条 / 引用不存在的 `test_app.py`。



- 测试：包内 36 项；wheel 7,950,507 B / 72 条目 / 52 个 `.py`。







## 0.3.0 (2026-11-03) — 防误用收口 + 发布元数据







这是 0.2.9 之后的**行为版本**：应用、exe、包名统一为 0.3.0；核心预测逻辑不变。







### 防误用







- **删除模拟 Found**：CLI `--found` / `--no-found` / `--seed`、`RunOptions(ms_found_mode=...)`、



  `AdductResult.found` / `found_is_simulated`、`SIMULATED_FOUND_NOTE` 全部移除；HRMS 只给 Calculated。



- **默认预测页脚**：所有 `report.txt` 末尾带



  `Predicted by nmrflow 0.3.0 - not experimental data.`



- **PNG 水印/metadata**：右下角 `PREDICTED - not experimental`；PNG 写



  `Software=nmrflow 0.3.0`、`Description=Predicted NMR spectrum - not experimental data`。



- **JSON provenance**：顶层 `schema_version` / `data_type` / `generator` / `generated_at` /



  `input` / `options`。



- **manifest.json**：CLI / GUI / batch 每次运行都写，含输出 SHA256。



- **ETHICS.md**：预测≠实验、禁止用途、合法用途、输出标记、代码/数据许可区别。







### 发布元数据







- **`CITATION.cff`** + **`.zenodo.json`**：Zenodo 归档后把 DOI 填进 CITATION。



- **README 许可 FAQ**：代码 BSD-3-Clause；HOSE 索引是 NMRShiftDB2 衍生数据，按



  nmrshiftdb2 Database License 分发。



- **README 示例图**：`assets/example-predicted-13c.png`，右下角带 `PREDICTED` 水印。



- **版本**：应用 `0.3.0`、exe `0.3.0.0`、包名 `nmrflow-0.3.0-portable`。



- **测试**：仓库 258 passed；包内 **36 项**。







## 0.2.9 (2026-11-03) — 修 0.2.8 的两个交付缺陷（bat 换行 / 自检编码）







0.2.8 的**功能**没问题，但**交付物**有两个只有用户双击才会发现的坑。



2026-11-02 的外部交付（`update_26.11.03`）把它们指了出来，本版修掉，并补上能拦住它们的检查。







### 1. 所有 .bat 是 LF-only（严重：卸载向导不可用）







`make_release` 把 bat 当普通文本写（`text.encode()`），于是换行全是 LF。



cmd.exe 读 LF-only 的批处理时，一遇到多行 `if (...)`、标签、`%~1` 子串就把行拼错：



实测 `卸载.bat` 被拆成 `'cho'`、`'HOICE"=="3" goto cancel'` 这样的碎片**去执行**，



窗口刷一堆 `不是内部或外部命令`，选 2 完全没反应。







修法不是改某一个文件，而是把生成器改对：新增 `bat_bytes()`，写出前统一转 CRLF



（`\r\n`），任何 bat 都走这条路径。







### 2. 含中文的 bat 还必须是 GBK，且不能带 `chcp 65001`







外部版本只改了换行，我这边仍能复现两处错位（`'会' is not recognized`）。



原因是 cmd 按**当前代码页**读批处理，而 `chcp 65001` 是第 2 行才生效：



之前读进缓冲区的 UTF-8 汉字按 CP936 解码，三字节字符被当成 1.5 个字符，行从汉字中间断。







三组实测（同一份 `卸载.bat 3`，输出重定向到文件后按 GBK 解码）：







| 编码 / 换行 | 解析错误 |



|---|---|



| UTF-8 + LF | 7 处以上碎片 |



| UTF-8 + CRLF + `chcp 65001` | 仍有 2 处 |



| **GBK + CRLF，无 chcp** | **0 处** |







所以：含非 ASCII 的 bat 存 GBK 并去掉 `chcp`；纯 ASCII 的（启动/停止/自检/安装）



保留 `chcp 65001`——那是给下面 Python 的输出用的，没有解码风险。



`自检.bat` 另加 `set PYTHONUTF8=1`。







### 3. `check_eval_kit.py` 在 GBK 控制台直接崩







`¹H / ¹³C` 里的 `¹`(U+00B9) 在 GBK 里没有，`print` 抛



`UnicodeEncodeError: 'gbk' codec can't encode character '\xb9'`——



用户双击 `自检.bat` 看到的第一件事就是崩溃。







修法：核名一律用 ASCII（`1H / 13C / 19F / 31P`），并给 stdout/stderr 加



`reconfigure(errors="backslashreplace")` 兜底。诊断工具里可读性优先于排版。







### 4. 打包环节加字节级检查（防第三次）







`make_release.check_bat_files()`：每个 bat 必须全 CRLF；非 ASCII 的必须是 GBK



（能按 GBK 解、**不能**按 UTF-8 解）、且不含 `chcp 65001`。不合格直接中止打包。



`tests/test_regressions.py` 增加同名的两条断言，包内跑测试就能发现。







### 5. 顺带







- **zip 压缩级别 1 → 6**：条目数不变（12,935），包从 246 MB 降到约 220 MB。



- **版本号 0.2.8 → 0.2.9 并重新冻结 exe**（`0.2.9.0`）。



  0.2.8 已经发过一版有问题的包，再叫 0.2.8 会让"手上这份到底是哪版"无法判断。



- UI 右上角版本角标随之显示 `v0.2.9`（沿用外部交付的实现）。



- 测试：仓库 **258 passed**，包内 **33 项**。



- **删除模拟 Found**：CLI `--found` / `--no-found` / `--seed`、`RunOptions(ms_found_mode=...)`、`AdductResult.found` / `found_is_simulated` 全部移除；HRMS 只给 Calculated。



- **防误用 P0**：`report.txt` 默认带 `Predicted by nmrflow ... - not experimental data.` 页脚；PNG 加 `PREDICTED - not experimental` 水印与 `Software`/`Description` 元数据；JSON 顶层加 `schema_version` / `data_type` / `generator` / `generated_at` / `input` / `options`；新增 3 条回归测试。



- **P1 manifest / ETHICS**：每次运行写 `manifest.json`（输入、选项、输出 SHA256）；新增 `ETHICS.md` 和 README 使用边界；新增 manifest/`--found` 拒绝/ETHICS 回归。







## 0.2.8 (2026-11-02) — 吸收外部交付的界面/脚本改进，拒绝「恢复小双环守卫」







2026-10-30 收到一份外部交付（0.2.8 / 0.2.8-r2 / 0.2.9 三个包 + 补丁）。逐项复核后



**拆成两半处理**：界面与脚本的改进照收，位移层的改动退回。







### 采纳







- **关闭所有页面后自动停止**（`nmrflow/autostop.py`）：每个会话每 30 s 心跳，



  守护线程在最后心跳超过 **180 s** 后 `os._exit(0)`。侧栏可勾选，**默认关闭**；



  不用本地 HTTP 端点，因此没有"别的网页能关你的服务"的攻击面。



  代价写在文档里：刷新/切标签/休眠不会误停，但关页面 3 分钟后才退出，



  正在跑批量任务时可能被中断。



- **`停止 NMR.bat` 重写**：可带端口参数、`/quiet`（供卸载向导调用）、



  `taskkill /T` 带走子进程、结束后复查端口是否真的释放、失败返回 1。



- **卸载向导**（`卸载.bat`）：三选一。选 2 时先把 `results` 移到桌面、再停服务、



  最后删除目录；**服务停不掉就中止删除**，不留删一半的目录。



- **`自检.bat`**：双击跑 `check_eval_kit.py`，用户自己能确认包没坏。



- **SD 的校验值**：`158,569,118 B / 58,187 条 / sha256 0E86…0AFE`。



  这正好补上 0.2.7 REPRODUCE 里承认的缺口。







### 拒绝：恢复 (5,5)/(6,6) 窄守卫







外部版本认为「0.2.6 撤特例的依据是 SD 错记录」，于是把特例加回来并收窄到 (5,5)/(6,6)。



核对文献后**没有采纳**，理由是那份"文献值"本身错了：







| 分子 | 文献值 | 外部版本用的"文献值" |



|---|---|---|



| 降冰片烷 | C7 = **39.2**（全分子最去屏蔽） | C7 = 24.5（弄反了） |



| 十氢萘 trans | 桥头 **44.0**（cis 才是 36.0，差 8 ppm） | 「44.2 不合理」 |







两处根因：① 把 `InChIKey` 前 14 位（骨架哈希）当成完整键，cis/trans 十氢萘本就共用它，



于是"同一分子两条记录冲突"被当成脏数据；② 拿 24.5 当 C7 的文献值，而 C7 恰恰是



降冰片烷里最去屏蔽的碳。实测对比（同 SMILES，默认路径）：







| 分子 | 文献 | 本版（HOSE） | 外部 0.2.9（窄守卫） |



|---|---|---|---|



| 十氢萘 桥头 | 44.0 | 42.5（1.5） | 34.7（**9.3**） |



| 十氢萘 CH₂ | 34.7 | 32.6（2.1） | 26.4（**8.3**） |



| 降冰片烷 C7 | 39.2 | 38.2（1.0） | 24.9（**14.3**） |







外部版本同时把 ¹³C 合并 MAE 从 3.41 推到 3.46 并解释为"正确参考的代价"——方向读反了。



本版保持 3.41 / P90 8.60。







### 新增与修正







- **`tools/check_reference_records.py`**（自写，未采用外部的版本）：把 SD 里十氢萘/



  降冰片烷的每条记录聚成 `(位移, 碳数)`，与文献值逐项比对，判定 **trans / cis / 无法解释**。



  外部版本把 `34.5/26.9/26.3` 和 `36.8/28.5/24.5` 写成期望值，会对正确的 SD **永远报 FAIL**——



  一个反向的守卫，比没有守卫更糟。本版把文献出处写进 docstring，容差 2 ppm。



- 卸载向导增加**安全闸**：必须先看到 `NMR-Predictor.exe` 与 `app\nmrflow\app.py`



  才允许删除；拒绝在磁盘根目录执行。外部版本直接 `rmdir /s /q "%~dp0"`，



  单独把这个 bat 拷到别的文件夹双击就会删掉无关目录。



- `停止 / 卸载 / 自检` 三个 bat 改为 `packaging/bat/` 下的文件模板（`%` 与引号太多，



  内联成 Python 字符串无法维护），打包时只做 `{{PORT}}` 替换。



- 测试回退 `tempfile.mkdtemp()`（外部版本改成固定 `tests/.work`，包内原地跑会



  PermissionError，还会留下目录）。



- **exe 重新冻结**：版本资源 `0.2.8.0`，与应用版本、包名、CHANGELOG 对齐



  （外部三个包的 exe 都还停在 0.2.7.0）。



- 测试：仓库 **254 passed**，包内 **27 项**（新增 4 条 autostop、3 条参考记录）。







## 0.2.7 (2026-10-28) — 评估套件随包（可复核）+ exe 版本资源







评审原文（0.2.1 快照）：「0.39 / 3.41 / 7.32 等留出法数字……包里没有 `tools/eval_*.py`，



也没有原始 SD 文件或索引构建参数……**无法从交付物复核**。」这一版把这条补上。







- **`tools/` 随包**，放在 `app/tools/`（12 个文件）。放这里而不是包根目录，是因为



  脚本开头就是 `sys.path.insert(0, Path(__file__).parent.parent)`——只有让 `tools/`



  与 `nmrflow/` 同级，`import nmrflow` 才成立。好处是**源码仓库与便携包共用同一份



  文件，不给随包版本打补丁**。



- **两份训练索引随包**：`app/build/hose_index_train.sqlite`（¹H+¹³C，25.2 MB）与



  `hose_index_hetero.sqlite`（¹⁹F+³¹P，1.5 MB）。运行时那份是全量索引，拿它评估



  等于拿答案考自己；这两份是留出 20% 之后的 80%，与出数字时逐字节相同，



  也省掉从 151 MB 的 SD 重建的 6 分钟。



- **新增 `tools/check_eval_kit.py`**（stdlib，不依赖 rdkit）。九项检查，把"文件在"



  升级成"文件是那一份"：逐字节哈希、四核齐全、训练索引的核种隔离、¹³C 训练/全量



  行数比 0.82、以及**训练索引的每个 (核, HOSE 码) 键都能在全量索引里找到**



  （证明留出集确实没漏进训练索引）。任何一项不过，后面跑出来的数字都不算数。



- **新增 `tools/README.md`**：命令 ↔ README 数字的对应表（含 `--nuclei`、



  `--train-index` 该指哪个文件）、留出法的确切定义（`blake2b("nmrflow-hose-v1:"+InChIKey)`）、



  以及会说谎的三个地方（RDKit 版本、SD 版本、`--salt`）。



- `SHA256SUMS.txt` 增列两份训练索引；`make_release.py` 新增 `copy_eval_kit()`，



  随包清单写死在 `EVAL_TOOLS` / `EVAL_INDICES` 里，`check_layout()` 逐项核对。



- 回归从 17 条扩到 **20 条**：`--help` 能跑通（验证 `app/` 的路径假设）、



  `check_eval_kit --quick` 全 PASS、以及把训练索引指向全量时**自检必须报错**



  （守住"守卫本身不是走过场"）。



- 仍然没做到：**SD 文件没有校验值**。当初那份 151 MB 文件没留 sha256，



  无法确认复算者下到的是同一版——这一条写在 `tools/README.md` §6 与 REPRODUCE.md，



  没有藏起来。







**exe 版本资源（评审 P2 遗留）**







- `NMR-Predictor.exe` 以前没有 VS_VERSIONINFO：右键属性是空白，任务管理器只显示文件名，



  用户报问题时"你用的哪一版"只能靠猜。



- 新增 `tools/version_info.py`：从 `nmrflow/__init__.py` 读 `__version__`（单一口径），



  生成 PyInstaller 的 `--version-file`。带 zh-CN(0x0804) 与 en-US(0x0409) 两个语言块，



  属性页显示 `FileVersion 0.2.7.0` / `ProductName nmrflow` /



  `FileDescription NMR 谱图预测 (SMILES → NMR + HRMS)` / `LegalCopyright BSD 3-Clause License`。



- 两个容易踩的坑写在那个文件的 docstring 里：① PyInstaller 读该文件的方式变过，



  非 ASCII 直接写有被按 cp1252/cp936 解码的风险，所以文件**保持纯 ASCII**、



  中文一律写成 `\uXXXX`；② `--version-file` / `--icon` 的路径是**相对 `--specpath`**



  解析的，传相对路径会拼成 `build/pyinstaller/build/pyinstaller/...`。



- 打包时新增两道核对：`make_release.VERSION` 必须等于 `nmrflow.__version__`；



  exe 产出后用 `pefile` 把版本资源读回来比对（`--version-file` 拼错时 PyInstaller



  可能只警告不报错，产出照样能跑的"无版本" exe）。



- `--skip-exe` 现在会**校验被回收的 exe 的版本号**：沿用上一版 exe 会让属性页写着旧版本，



  而包名/CHANGELOG/SHA256SUMS 都是新的——比没有版本号更糟。对不上就要求重新冻结。



- 启动器新增 `--version`（弹窗，因为窗体程序没有 stdout）与 `--selftest` 里的



  `version` / `built` 两行；支持排错时先问版本。







## 0.2.6 (2026-10-28) — 界面修复 + 评审遗留项清理







- **修「点一次下载就跳回首页、第二张图下不了」**。`st.download_button` 被点击同样会



  触发一次脚本重跑，而 `st.button` 在重跑时返回 `False`；此前结果只活在



  「点了生成」那一支里，于是任何一次重跑（下载、打开目录、改任意控件）都会把



  整屏结果丢掉，页面上只剩「输入 SMILES 后点生成」的提示。



  现在生成结果与已算好的下载内容一起存进 `st.session_state`，重跑只做渲染。



- 顺带的好处：ZIP 与 report 的字节只在生成时算一次，重跑不再重复打包；



  下载到的内容也不再随重跑变化。



- 结果区顶部新增「当前显示：<SMILES> · 溶剂 · 频率（生成于 hh:mm:ss）」标注。



  持久化之后「输入框改了、下面还是旧图」是正常状态，不标注就成了误导。



- 结果区顶部新增「清空结果」按钮。放在主区而非侧栏：侧栏先于生成渲染，



  放侧栏会等到下一次交互才出现。



- 批量模式同样常驻；「超过 30 个只取前 30」的提示随结果一起保留，不再重跑后消失。



- **「示例分子」下拉默认改为「（自定义）」**。原先默认选中「乙酸乙酯」，而输入框里



  显示的正是它的 SMILES——下拉与输入框看起来对不上，用户容易以为选错了。



  改为默认「（自定义）」+ 输入框留空 + 占位提示 `例如 CCO、c1ccccc1`。



  同时修掉这条路径上的一个坑：旧写法 `st.text_input(value=示例的 SMILES)`，



  选「（自定义）」时 `value` 变成 `"CCO"`，Streamlit 会重建控件、把用户手打的 SMILES



  清掉。改成显式 `key` + 只在「换了另一个示例」时写入。



- 输入框为空时点生成，给的是「请先输入 SMILES」的提示，而不是一句 SMILES 解析失败。



- 测试：`tests/test_app.py` 从 2 条扩到 11 条，覆盖连续重跑、换分子替换、清空、



  非法 SMILES 不残留、批量常驻、下拉默认值、示例填充与自定义保留手输内容、



  以及"界面不得再出现模拟 Found 开关"。



- **「模拟 Found」从界面撤下（功能保留）**。它是内测期的排版演示开关



  （Found = Calculated + 随机抖动）。正式版不再在侧栏出现，界面固定走



  `MS_FOUND_MODE = "none"`，只给 Calculated。功能本身保留在 CLI `--found`



  与 `RunOptions(ms_found_mode="simulate")`，导出物照旧带 `[SIMULATED]` 标注，



  所以即便绕道开启也不会被误当成实测值。加了一条护栏测试钉住"界面不能再出现该开关"。



  （0.2.9 已彻底删除 `--found`、`ms_found_mode` 与所有 Found 字段。）



- README 里三处写着 `Found` 的样例输出已改回默认形态（只有 Calculated），



  并在格式说明、精度表、便携包《安装使用说明》里同步注明"默认不给 Found"。







**稠环/桥环：撤掉「小双环特例」（评审 P1-1 的收尾）**







- 0.2.3 加过一条特例：判定「恰好 2 个环 + 环原子 ≤10 + 有桥头」就放弃 HOSE、



  改用经验规则 + 三个硬编码常数（`(6,6)桥头 −7.0`、`(5,5)桥头 −2.2`、`(5,5)桥碳 −9.0`）。



  本轮整段删除（`shift_hose` 的 ¹³C 拒绝、`shift_13c` 的桥头补丁、`pipeline` 的提示、



  `prepare.is_small_aliphatic_bicycle`）。



- **原因是标定用的参考值错了**：旧常数照「34.5 / 26.9 / 26.3」标定，而 NMRShiftDB2 里



  十氢萘的两条独立谱都是 **27.1 / 34.7 / 44.2**。照错值改出来的 34.7/26.4/25.2



  反而比 HOSE 原始预测 42.5/32.6/25.9 更远离实测（9.5 vs 2.1）。



  降冰片烷同理：旧补丁 36.8/27.4/24.9 对实测 38.3/36.3/29.6 差 8.9，



  HOSE 给 38.2/36.3/29.6 几乎完全对上。



- 量化（留出集，262 个脂肪族多环分子 / 2452 个 ¹³C 信号）：



  旧特例 MAE 7.19 / P90 16.00，关掉补丁 7.15 / 15.47，**放开 HOSE 4.07 / 9.40**。



  逐分子：227 变好、24 变差（2~5 ppm）、11 持平，平均 +3.16 ppm。



- 全库不变：仅 Tier A 6.94 / 合并 3.41（P90 8.60），与上一版一致——特例只影响那 262 个分子。



- 新增 `tools/diag_bicyclic.py`：按「环体系签名」统计多环体系的 A/B 误差，



  以后要再动这类规则，先用它出数。



- 回归测试改为断言**库内实测值**（十氢萘 27.1/34.7/44.2、降冰片烷 29.6/36.3/38.3），



  并检查这些分子现在走 Tier B。原来的测试断言的正是那组错的参考值。







**清理评审遗留项（第二批）**







- **删除 `cn-pdf` 排版档**。它是为一次性对照交付做的（复刻中文 PDF 复制稿的全角 ＝、



  整数与小数点间插空格、U+2011 连字符），实际使用频率极低，却会让输出出现



  `3 .64`、`J＝` 这类东西，容易被误当成产品缺陷。整档移除：`RunOptions.style`、



  CLI `--style`、界面「报道值排版」单选、`formatter` 里的 `pdf` 分支与对应测试。



- **`M+.` → `M⁺·`**（EI 的自由基阳离子）。原先输出 `... 46.0413 M+.`，既不是



  `M⁺·` 也不是 `[M]+`。`M⁺·` 自带结尾符号，所以行尾不再叠句点。



  （`HRMS (EI)` 这个名字保留：高分辨 EI 在文献里就是这么写的。）



- **CLI 部分失败返回非零**。原先 `return 0 if ok else 1`，批量里 3 个成功 1 个失败



  仍返回 0，脚本会拿一份不完整的结果继续跑。现在有任何失败就返回 1，



  并在 stderr 打一行 `[汇总] 成功 n，失败 m`。



- **依赖分家**：`requirements.txt` 去掉 `pytest`，新增 `requirements-dev.txt`



  （`-r requirements.txt` + `pytest`）。运行时不再需要测试框架。



- **删死代码**：`Signal.second_order`（从未赋值，`Peak.apparent` 因此恒为 False）、



  `Peak.apparent`、`magnetic_equivalence_ok`（定义后从未调用）。



  `hose_codes_with_hydrogens` **保留**——它被 `tests/test_hose.py` 用来钉住



  "氢作为节点参与展开"以及记录"非对映异位氢同码"这条已知局限，不是死代码。



- README 流程图里「Tier B 指纹检索（可选，未启用）」已过期，改为「默认开启」；



  删掉 `--style cn-pdf` 示例。



- 测试：**229 passed**（删掉 1 条 cn-pdf 用例，其余不变）。







## 0.2.5 (2026-10-28) — 回灌 0.2.2–0.2.4，并修 AX/AB 丢线







- 把 0.2.2（5 个 P0）、0.2.3（P1）、0.2.4（P2 可做部分）的改动合并回**源码仓库**。



  此前这些改动只存在于便携包与补丁里，从仓库打包会退回 0.2.1。



- **修 `exact_transitions` 的耦合预算**：0.2.4 用全局 `Σ|J|/2` 判断“谱线离所属自旋



  太远就丢”，而 AX / AB 体系的四条线正好落在 ±J/2 附近，二阶修正后略超即被丢弃——



  AX、AB 都只剩 2 条线，强度又被重新归一化，总积分仍然正确，所以不报警。



  改为**每个自旋自己的** `Σ|J|`。



- **强度归一化移到所有过滤之后**：此前被过滤掉的线会带走强度（胆固醇 ¹H 46.0 → 45.99）。



- 仓库测试扩到 **222 条**，其中包内那 17 条（`tests/test_regressions.py`）现在也由 pytest 执行，



  避免再出现“包里测不出、仓库测得到”的分离；新增 AB 体系 4 条线的回归。







## 0.2.4 (2026-10-27) — P2 交付/交互







- GUI 单分子模式增加 **2D 结构预览**（RDKit），便于发现 SMILES 输错。



- GUI 增加 **批量模式**：每行一个 SMILES，一次最多 30 个；结果写到



  `results/batch_时间戳/`，提供汇总表与整包 ZIP。



- GUI 增加 **下载全部结果（ZIP）**（单分子也支持）。



- 新增 `停止 NMR.bat`：结束监听 8901 的 nmrflow 服务，替代“去任务管理器找进程”。



- CLI 新增 `--version`。



- 新增 `CHANGELOG.md`、`SHA256SUMS.txt`。



- `NMR-Predictor.exe` 仍未签名（无代码签名证书）；README/说明里明确提示核对 SHA256



  或改用 `启动 NMR.bat`。exe 的版本资源仍未补（需要重新冻结 exe）。







## 0.2.3 (2026-10-27) — P1 科学/置信度/可复现边界







- 置信度改为“球层 + n=1 折扣”；与 Tier A 分歧只提示、不降 HOSE 置信度。



- 十氢萘/降冰片烷等小双环脂肪体系不再采信 HOSE，改走经验规则 + 桥头/桥碳修正；



  双环[2.2.2]辛烷等仍未标定。



- ³¹P 默认 `protect_curated`：磷酸三甲酯回到 0.00（不再被 2 层球 HOSE 带到 14.35）；



  ³¹P 整体 MAE 19.71 / P90 51 未变。



- 强耦合伪线增加逐跃迁归属距离过滤；合并峰增加跨度上限；胆固醇 ¹H 最大峰跨度 0.14 ppm。



- 包内新增 17 项回归（stdlib unittest）、`REPRODUCE.md`、索引 SHA256。



- 完整 202 条测试 / `tools/` 评估脚本 / 原始 SD 仍不随包。







## 0.2.2 (2026-10-26) — P0 修复







- 默认不生成 Found；`--found` 显式开启，导出物带 `[SIMULATED]`（0.2.9 已删除该参数）。



- ¹H 低置信度线宽按核限幅（2 Hz），乙醇 CH₂ 恢复四重峰。



- 强耦合不再输出负 ppm 镜像线；>10 自旋 warning 接回报告。



- 带电物种按 [M]⁺/[M]⁻ 报；Na⁺/Cl⁻ 不再出 HRMS。



- GUI 把 PNG/TXT 落到 `results/` 并提供下载。







## 0.2.1 (2026-10-26)







- HOSE 索引、四核预测、FluoBase 对照、便携包 0.2.1。



