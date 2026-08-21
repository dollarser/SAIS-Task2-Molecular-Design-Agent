# 初赛得分优化方案

## 真实约束

- 输入：单个 `target.pdb`。
- 输出：`result.zip`，仅含 `result.csv` 与 `result.log`。
- `result.csv` 字段为 `mol_smiles,route`；多步反应用逗号分隔，最后一步产物必须与
  `mol_smiles` 表示同一分子。
- 初赛分子与路线权重为 7:3。
- 允许 Agent 调用 API、本地模型、开源分子生成器和逆合成工具。
- 初赛未指定商业库存、固定候选数、特定生成模型或特定逆合成模型。

复赛的三个靶点、6:4 权重、容器路径和复赛固定结果限制不作为初赛约束。

## 评分目标

由公开榜单第一名字段可精确复算：

```
total = 0.7 * mol_score + 0.3 * route_score
mol_score ~= 0.8 * binding + 0.1 * validity + 0.1 * sa
```

因此最终分的近似贡献为：binding 56%，route 30%，validity 7%，SA 7%。这只是基于
榜单的可验证推断，不冒充官方未公开公式。

## 已取消的自加限制

- AiZynth/ZINC 未解不再等于路线不存在；论文和专利实验路线是更强证据。
- 不要求所有候选来自同一生成器。
- 不使用 SA <= 3、QED >= 0.65、Murcko 去重等硬门槛。
- 不因骨架相似而淘汰高结合候选。
- 不固定只保留 10 个，最终行数应结合平台 `sample_count` 反馈确定。
- 不把单次 Vina 或 P2Rank 分数当最终结合证据。

## 当前目标与证据

2026-08-20 重新检索全部公开 TYK2-JH2 共晶后，确认盲测结构与 PDB **7K7O** 的链 A
序列完全相同，257 个 C-alpha 对齐 RMSD 为 `1.0e-14 A`，即坐标在数值精度内完全一致。
7K7O 的共晶配体是论文化合物 12（VZJ，TYK2-JH2 IC50 0.48 nM），配体中心为
`(14.3521, -3.3377, 28.8696)`。7K7Q 的共晶配体化合物 29（VZG）活性小于 0.25 nM。

因此 8TB6/ABBV-712 系列只保留为跨骨架对照，不再作为盲测结构来源。主证据改为 Liu
et al., J. Med. Chem. 2021, DOI `10.1021/acs.jmedchem.0c01698` 的 BMS-986202 系列、
官方 ACS CSV 实测 SAR、7K7O/7K7Q 共晶和论文实验合成步骤。

## 候选生成路线

1. 文献锚点：保留有实验 TYK2-JH2 IC50 和专利路线的分子作为校准与候选。
2. Agent 演化：优先复用 BMS-986202 论文中 0.19--0.48 nM 的 nicotinamide/
   pyridazine-carboxamide 系列及其实测取代基扫描；在证据充分后才做局部新取代。
3. 结构先导：围绕 7K7O/VZJ 与 7K7Q/VZG 的真实共晶姿态生成口袋互补变体，但不因
   ZINC 未解自动淘汰。
4. 组合筛选：实验活性优先，其次使用 GNINA、Vina、共晶 pose 保真度和关键残基
   相互作用的共识，而非单打分器排序。

## 路线策略

路线证据按以下优先级管理：

1. 论文或专利实际制备路线；
2. AiZynth/OpenRetro/ASKCOS 等多个规划器一致路线；
3. 基于已验证中间体的晚期一到两步衍生路线；
4. 仅由 LLM 猜测的路线不得直接进入结果。

商业可及性可以由多个供应商或公共数据库证明；ZINC 只是其中之一。路线经济性优先考虑
步数、收敛性、起始原料复杂度、危险条件、保护/脱保护次数和手性拆分。

## 最终候选选择

- binding-heavy：实测纳摩尔 TYK2-JH2 配体或在共晶口袋下多评分器一致的演化分子。
- balanced：GNINA 较高且有两到四步库存闭环路线的候选。
- route-safe：高可信一到两步路线候选只占少量，用于避免整批路线失败。

所有行必须通过 RDKit 解析、无盐/价态异常、最终产物 canonical exact-match、逐步前体连续、
路线正向可解析及重复分子检查。最终 `result.log` 必须记录 Agent 的文献检索、假设、代码修改、
实验、失败分支与选择理由。

## 2026-08-20：跳出局部优化后的主线

### 局部优化诊断

当前 `TYK2 文献骨架/小规模取代基枚举 -> GNINA -> AiZynthFinder` 路线的多次官方 A/B
只产生约千分级变化；将 4 nM 文献化合物换入但降低路线库存覆盖后，成绩反而下降。这说明：

1. GNINA 不是隐藏 binding 指标的充分代理；
2. 事后逆合成使高结合搜索与路线经济性彼此冲突；
3. 只在一个已知骨架附近搜索，无法覆盖隐藏评分器偏好的其他高分模式。

### 已否决的直接主线：旧 SynFlowNet + Boltz-2 配置

Boltz-2（Passaro et al., 2025）论文正好在 TYK2 上验证了与本题同构的流程：用
SynFlowNet 在反应模板和可购 building blocks 定义的空间内生成，再以 Boltz-2 的
`binder probability` 与 `affinity` 联合奖励进行异步 off-policy 训练。论文报告其
TYK2 筛选使用 400k 生成样本、117,199 个唯一 Boltz-2 评分分子，并进一步经过
REAL-space、药化与多样性过滤；最终 top-10 均被 ABFE 判为 binder。

开源 `recursionpharma/synflownet-boltz` 提供 TYK2 示例、Enamine building blocks、
Hartenfeller 反应模板、reward queue、replay buffer 和 Boltz worker。不过复核发现
其示例 YAML/MSA 使用的是以 `TVFHKRYL...` 开头的 TYK2 JH1 催化结构域，而比赛
`target.pdb` 是以 `SFHRVDQK...` 开头的 JH2 结构域。旧本地运行因此不能作为本题
结合证据，已停止；只有换成 target 提取的 257-aa 序列和对应 MSA 后才允许恢复。

### 当前主线：精确共晶来源 + 实测 SAR + 合成闭环

1. 从 ACS 官方 CSV 选取化合物 7、15、18、19、21、25、27、29、30、33，并加入
   7K7O 的精确共晶化合物 12；同时比较论文 d3 形式和普通 h3 同系物。
2. 使用 target 的正确 257-aa 序列重新运行 Boltz-2，MSA 由服务器按该序列生成；
   禁止复用旧 JH1 MSA。
3. 直接对映射后的真实共晶姿态评分：VZJ 的 GNINA CNNaffinity 为 7.805，VZG 为
   7.960，均高于旧方案大部分候选，且有 0.48/<0.25 nM 实验活性作独立验证。
4. 用 AiZynthFinder 深搜和论文 Scheme 1/4 的实际 Suzuki/Buchwald-Hartwig 路线交叉
   验证。路线选择同时看库存闭环、步数、复杂起始原料和实验文献证据。
5. 最终优先组成“精确共晶 + 临床候选 + 实测亚纳摩尔 SAR”的 10 分子集合；只有新
   证据链完整并优于 `0.498937` 基线时才生成新提交。

论文路线按候选分组：化合物 12、15、18、19、25、27、29 走 Scheme 1，即芳基卤化物
与硼酸酯 35 Suzuki 得到 aniline 36，36 与二氯吡嗪酰胺 37 区域选择性偶联得到 38，
最后以 cyclopropanecarboxamide 作 Buchwald-Hartwig 偶联；化合物 7、30、33 走
Scheme 4，将核心换为二氯烟酰胺 49，其余仍是 Suzuki、区域选择性偶联和末步酰胺
偶联。化合物 21 因还需酯水解和酰胺化而从当前 10 分子集合剔除。

2026-08-21 又增加 `hybrid5` 路线：在上述论文三步主路线之前，显式展开芳基溴化物经
双联频哪醇硼酸酯生成 aryl-BPin，以及二氯杂环羧酸与甲胺生成 N-methyl core 两个
中间体。它保留论文反应逻辑，将整批总反应数从 AiZynth 首选树的 72 步降至 50 步，
同时避免把复杂 aryl-boronate 和 N-methyl core 直接作为路线起始物。三套包使用完全
相同的 10 个分子，因此可通过官方 A/B 单独辨别路线评分器偏好。

同日完成全部 27 个论文实测分子的统一复筛：正确 JH2 MSA 的 Boltz-2、7K7O 口袋
GNINA、AiZynth 深搜、SA/QED 和论文路线共同排序。27/27 Boltz 和 27/27 GNINA 成功；
11 个跨种子重复分子的 binder-probability 标准差均值为 0.0031。最终用化合物 21、31
替换旧集合中的 19、25：21 的 Boltz 信号跨种子保持最高，并按论文 Scheme 2 展开为
7 步；31 具有 0.27 nM 实测活性、较好 QED/SA 和 5 步路线。新共识集合总计 52 个反应，
本地 ZINC 叶节点平均覆盖 67.1%，同时保留精确共晶化合物 12 和 29。

修正后的生成模型仅作为第二阶段扩展：

1. 用正确 JH2 序列的 Boltz-2 对实测候选和共晶配体校准，检查其排序是否与实验一致；
2. 只使用 GPU 0--3 的剩余显存运行低 batch worker，测量显存、吞吐和失败率；
3. 先以较小 replay/warmup 运行资源受控的 SynFlowNet 主动学习，保存完整反应轨迹；
4. 对 top Boltz 候选用 GNINA、多 pose、药化过滤和路线经济性复核，不再让 GNINA
   单独决定 binding 排名；
5. 每次官方黑盒提交只替换少量行，分离 binding、路线与样本数假设。

### 候选多样性支线

- DiffInt（JCIM 2024）显式生成蛋白-配体氢键 interaction particles；后续若恢复该支线，
  必须改用已映射到比赛 target 坐标系的 7K7O/VZJ 共晶，而不是旧 8TB6 配体。
- ClickGen（Nature Communications 2024）采用模块化反应、inpainting 与 MCTS/RL，
  其反应空间搜索思想纳入主线；官方仓库没有预训练权重，因此不把完整复训作为当前
  最快路径。
- PILOT（Chemical Science 2024）用多目标 importance sampling 同时引导 affinity、
  SA 与 drug-likeness，但官方权重需邮件申请，暂不作为可立即复现的主线。

主要实现与论文：

- Boltz-2: https://github.com/jwohlwend/boltz ，DOI 10.1101/2025.06.14.659707
- SynFlowNet-Boltz: https://github.com/recursionpharma/synflownet-boltz
- SynFlowNet: https://github.com/mirunacrt/synflownet ，ICLR 2025
- DiffInt: https://github.com/sekijima-lab/DiffInt ，DOI 10.1021/acs.jcim.4c01385
- ClickGen: https://github.com/mywang1994/cligen_gen ，DOI 10.1038/s41467-024-54456-y
- PILOT: https://github.com/pfizer-opensource/e3moldiffusion ，DOI 10.1039/D4SC03523B
