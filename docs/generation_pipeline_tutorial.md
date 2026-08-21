# 初赛赛题 2 分子与合成路线生成教程

更新时间：2026-08-21
适用范围：世界科学智能大赛初赛赛题 2，本项目当前 TYK2-JH2 数据与脚本。

## 1. 教程目标

本教程说明如何从比赛提供的单个 `target.pdb` 出发，生成可提交的：

```text
5_result.zip
├── result.csv
└── result.log
```

其中 `result.csv` 只有两个字段：

```csv
mol_smiles,route
```

- `mol_smiles`：为比赛靶点设计的最终分子；
- `route`：正向合成路线，每一步写成 `reactants>>product`；
- 多步反应用英文逗号连接；
- 最后一步的产物必须与 `mol_smiles` 表示同一个分子。

本项目有两条可以复现的生成路线：

1. **最高官方分基线**：文献 pyrrolopyridine 锚点 + 同骨架局部枚举 + GNINA + 短路线，
   官方最高分 `0.498937`；
2. **当前推荐主线**：精确识别 7K7O/JH2 + BMS-986202 全 27 个实测 SAR + Boltz-2 +
   GNINA + AiZynth/论文混合路线，目前尚无官方分数。

下面重点完整复现第二条主线，并在最后解释如何复现最高分基线的设计思想。

## 2. 方法总览

完整数据流如下：

```text
比赛 target.pdb
  │
  ├─ 提取链 A 序列并与公开 PDB 比对
  │      └─ 确认 target == PDB 7K7O chain A，TYK2 JH2，257 aa
  │
  ├─ 解析 Liu 2021 补充数据 CSV
  │      └─ 27 个有实验 TYK2-JH2 IC50 的 BMS-986202 系列分子
  │
  ├─ RDKit 标准化
  │      ├─ d3：论文氘代形式
  │      └─ h3：普通氢同系物，作为主要提交候选
  │
  ├─ Boltz-2：正确 JH2 序列/MSA下的 binder probability 与 affinity
  ├─ GNINA：7K7O 共晶口袋中的 CNNaffinity/CNNscore/Vina affinity
  ├─ AiZynthFinder：USPTO 模板 + ZINC 库存的自动逆合成与路线经济性
  ├─ 论文路线：Scheme 1/2/4 转成可机读正向反应
  │
  ├─ 共识排序
  │      ├─ 实验 IC50
  │      ├─ Boltz-2
  │      ├─ GNINA
  │      ├─ 路线步数/库存覆盖
  │      └─ SA/QED/有效性
  │
  └─ 选择 10 个分子，验证终产物，生成 result.csv、result.log 和 ZIP
```

这里不需要传统意义上的监督训练集。Boltz-2、GNINA 和 AiZynthFinder 使用各自已有模型；
比赛侧只提供蛋白结构。本项目做的是文献数据解析、结构推断、候选筛选、合成规划和多证据排序。

## 3. 项目文件与环境

### 3.1 工作目录

后续命令默认从比赛项目根目录运行：

```bash
cd /mnt/nvme7/lingzhang/sais
export TASK2_ROOT=/mnt/nvme7/lingzhang/sais/task2_drug_agent
```

关键输入：

```text
task2_drug_agent/inputs/target.pdb
task2_drug_agent/reference_research/tyk2_cross_scaffold/7K7O.pdb
task2_drug_agent/reference_research/tyk2_cross_scaffold/7K7Q.pdb
task2_drug_agent/reference_research/tyk2_cross_scaffold/VZJ_ideal.sdf
task2_drug_agent/reference_research/tyk2_cross_scaffold/VZG_ideal.sdf
task2_drug_agent/reference_research/tyk2_cross_scaffold/jm0c01698_si_001.csv
```

关键脚本：

```text
scripts/build_bms986202_panel.py          解析实测 SAR、生成标准候选面板
scripts/prepare_boltz_panel.py            生成 Boltz-2 YAML，并校验蛋白序列
scripts/collect_boltz_panel.py            汇总 Boltz-2 JSON 输出
scripts/analyze_boltz_seed_stability.py   比较不同随机种子的稳定性
scripts/run_gnina_rescore.py              生成 3D 构象并运行 GNINA
scripts/merge_gnina_shards.py             合并多 GPU GNINA 分片
scripts/run_aizynth_clean.py              隔离环境运行 AiZynthFinder
scripts/build_bms986202_paper_routes.py   构造 paper3/hybrid5 正向路线
scripts/audit_route_starting_materials.py 审计路线叶节点库存覆盖
scripts/rank_bms986202_all27.py            多证据共识排序
scripts/build_ranked_bms986202_result.py  终产物检查、日志拼接和打包
```

### 3.2 本机已经存在的环境

```text
.venv                                      RDKit、PyYAML、Torch 等常规脚本环境
task2_drug_agent/.venv_retro               AiZynthFinder 环境
conda env: sais_boltz2                     Boltz-2 环境
Docker image: sais-gnina:1.3.3             H100/CUDA 兼容 GNINA 1.3.3
```

快速检查：

```bash
.venv/bin/python -c "import rdkit, yaml, torch; print(rdkit.__version__, torch.__version__)"
task2_drug_agent/.venv_retro/bin/python -c "import aizynthfinder; print('AiZynthFinder OK')"
/home/lingzhang/workspace/miniconda3/bin/conda run -n sais_boltz2 boltz predict --help
docker image inspect sais-gnina:1.3.3 >/dev/null
```

GNINA 镜像来自 `docker/gnina/Dockerfile`。宿主机旧 GNINA 1.1 在 H100 上可能出现
`invalid device function`，宿主 GNINA 1.3.3 又可能缺少 `GLIBC_2.35`，因此不要混用这些
失败输出；当前有效路径是 CUDA 12.8 Ubuntu 22.04 Docker 镜像。

## 4. 第一步：确认蛋白身份和正确序列

### 4.1 为什么必须先识别靶点

如果只对未知 PDB 运行口袋预测，可能找到空间上合理但并非真实变构配体口袋的位置。更严重的
错误是把 TYK2 JH1 催化域的序列/MSA 用于 JH2 变构域，这会让 Boltz-2 的所有结合信号失去
本题意义。

当前已经确认：

- 比赛 `target.pdb` 链 A 与公开 PDB 7K7O 链 A 含 257 个对应 C-alpha；
- 对齐 RMSD 约 `1.014e-14 Å`，在数值精度内完全相同；
- 正确蛋白是 TYK2 JH2；
- 正确序列以 `SFHRVDQK...` 开头；
- 旧 SynFlowNet 示例的 `TVFHKRYL...` 属于 JH1，禁止复用。

当前完整序列为：

```text
SFHRVDQKEITQLSHLGQGTRTNVYEGRLRELRVVLKVLDPSHHDIALAFYETASLMSQVSHTHLAFVHGVCVRGPENIMVTEYVEHGPLDVWLRRERGHVPMAWKMVVAQQLASALSYLENKNLVHGNVCGRNILLARLGLAEGTSPFIKLSDPGVGLGALSREERVERIPWLAPECLPLSTAMDKWGFGATLLEICFDGEAPLQSRSPSEKEHFYQRQHRLPEPSCPQLATLTSQCLTYEPTQRPSFRTILRDLT
```

`prepare_boltz_panel.py` 在传入 `--target-pdb` 时会重新从链 A 提取序列，并与
`--sequence` 逐字符比较；不一致时直接终止。这是防止再次用错结构域的硬检查。

### 4.2 共晶口袋

7K7O 的共晶配体是 VZJ（论文 compound 12），配体中心：

```text
14.3521 -3.3377 28.8696
```

7K7Q 的 VZG（compound 29）是第二个同系列共晶锚点。GNINA 对候选统一使用 7K7O 中心和
22 Å 立方盒，避免不同候选使用不同口袋造成不可比较。

## 5. 第二步：从论文补充数据生成 27 分子面板

主数据来自 Liu et al., *J. Med. Chem.* 2021，DOI
`10.1021/acs.jmedchem.0c01698` 的 ACS 补充 CSV：

```text
task2_drug_agent/reference_research/tyk2_cross_scaffold/jm0c01698_si_001.csv
```

CSV 包含 compounds 7～33，共 27 行，字段包括：

```text
Compound
Smile
Tyk2 JH2 IC50 (nM)
IFN-alpha IC50 (nM)
hWB IC50 (nM)
```

生成完整面板：

```bash
.venv/bin/python task2_drug_agent/scripts/build_bms986202_panel.py \
  --input task2_drug_agent/reference_research/tyk2_cross_scaffold/jm0c01698_si_001.csv \
  --output task2_drug_agent/runs/tutorial_bms986202_all27_panel \
  --count 27
```

输出：

```text
tutorial_bms986202_all27_panel/
├── manifest.csv
├── candidates_d3.smi
└── candidates_h3.smi
```

脚本对每个分子执行：

1. RDKit 解析与 canonical SMILES；
2. 同时保留论文氘代 `d3` 和移除氘同位素后的 `h3`；
3. 计算 MW、cLogP、HBD、HBA、可旋转键、QED、SA；
4. 标记 PAINS；
5. 保留实验 IC50 和文献来源。

当前提交主线使用 `h3`，原因是常规氢形式更容易被反应模板、库存和隐藏评分器一致解析；`d3`
保留为可以单独 A/B 的实验变量，不能把 d3/h3 混合差异归因于其他模型。

检查面板：

```bash
wc -l task2_drug_agent/runs/tutorial_bms986202_all27_panel/manifest.csv
wc -l task2_drug_agent/runs/tutorial_bms986202_all27_panel/candidates_h3.smi
```

预期分别为 55 行（表头 + 27×2 变体）和 27 行。

## 6. 第三步：运行 Boltz-2 结合预测

### 6.1 生成 Boltz 输入

本项目已经有由正确 JH2 序列生成并保存的 MSA：

```text
task2_drug_agent/runs/boltz2_7k7o_panel_v1/predictions/
  boltz_results_inputs/msa/query_000_0.csv
```

复用该 MSA 可以避免对 27 个相同蛋白重复访问 MSA server。设置序列并生成 YAML：

```bash
export TYK2_JH2_SEQUENCE=SFHRVDQKEITQLSHLGQGTRTNVYEGRLRELRVVLKVLDPSHHDIALAFYETASLMSQVSHTHLAFVHGVCVRGPENIMVTEYVEHGPLDVWLRRERGHVPMAWKMVVAQQLASALSYLENKNLVHGNVCGRNILLARLGLAEGTSPFIKLSDPGVGLGALSREERVERIPWLAPECLPLSTAMDKWGFGATLLEICFDGEAPLQSRSPSEKEHFYQRQHRLPEPSCPQLATLTSQCLTYEPTQRPSFRTILRDLT

.venv/bin/python task2_drug_agent/scripts/prepare_boltz_panel.py \
  --smi task2_drug_agent/runs/tutorial_bms986202_all27_panel/candidates_h3.smi \
  --sequence "$TYK2_JH2_SEQUENCE" \
  --target-pdb task2_drug_agent/inputs/target.pdb \
  --target-chain A \
  --msa task2_drug_agent/runs/boltz2_7k7o_panel_v1/predictions/boltz_results_inputs/msa/query_000_0.csv \
  --output task2_drug_agent/runs/tutorial_boltz2_all27
```

每个 YAML 包含一个 protein A、一个 ligand B，以及：

```yaml
properties:
  - affinity:
      binder: B
```

如果在全新机器上没有 MSA，可先将 `--msa` 写为 `server`，运行 Boltz 时加
`--use_msa_server`；成功后保存生成的 MSA，再让整个面板共用它。

### 6.2 执行 Boltz-2

以下示例使用 GPU 0。运行前应先用 `nvidia-smi` 确认该卡确实空闲：

```bash
CUDA_VISIBLE_DEVICES=0 \
/home/lingzhang/workspace/miniconda3/bin/conda run -n sais_boltz2 \
  boltz predict task2_drug_agent/runs/tutorial_boltz2_all27/inputs \
  --out_dir task2_drug_agent/runs/tutorial_boltz2_all27/predictions \
  --cache task2_drug_agent/models/boltz2_cache \
  --model boltz2 \
  --devices 1 \
  --accelerator gpu \
  --seed 20260821
```

这是推理，不是针对比赛数据训练。重要输出是每个 query 目录下的：

```text
affinity_query_xxx.json
confidence_query_xxx.json
```

### 6.3 汇总结果

```bash
.venv/bin/python task2_drug_agent/scripts/collect_boltz_panel.py \
  --manifest task2_drug_agent/runs/tutorial_boltz2_all27/manifest.csv \
  --predictions task2_drug_agent/runs/tutorial_boltz2_all27/predictions/boltz_results_inputs/predictions \
  --output task2_drug_agent/runs/tutorial_boltz2_all27/scores.csv
```

检查：

```bash
python - <<'PY'
import csv
p = 'task2_drug_agent/runs/tutorial_boltz2_all27/scores.csv'
rows = list(csv.DictReader(open(p, encoding='utf-8')))
print('total=', len(rows), 'ok=', sum(r['status'] == 'ok' for r in rows))
PY
```

预期 `total=27, ok=27`。主要字段：

- `affinity_probability_binary1`：binder probability，适合 binder/decoy 层面的筛选；
- `affinity_pred_value1`：更适合近邻分子的活性变化比较；
- `boltz_reward_raw`：本项目保留的连续代理信号；
- `confidence_score`：结构预测置信度。

### 6.4 随机种子稳定性

对高价值短名单用另一个随机种子重复运行，然后比较共同分子：

```bash
.venv/bin/python task2_drug_agent/scripts/analyze_boltz_seed_stability.py \
  --scores task2_drug_agent/runs/tutorial_boltz2_all27/scores.csv \
  --scores task2_drug_agent/runs/boltz2_7k7o_panel_v1/scores.csv \
  --output task2_drug_agent/runs/tutorial_boltz2_all27/seed_stability.csv
```

当前历史结果中 11 个重复分子的 binder probability 标准差均值为 `0.0031`。稳定性用于发现
模型噪声，不能把同一模型的多种子重复当成独立科学证据。

## 7. 第四步：运行 GNINA 共晶口袋复评分

### 7.1 构建或确认 Docker 镜像

如果镜像不存在，将 GNINA 1.3.3 CUDA 12.8 静态二进制放到 Dockerfile 同目录，然后：

```bash
docker build \
  -t sais-gnina:1.3.3 \
  task2_drug_agent/docker/gnina
```

### 7.2 单 GPU 运行

```bash
.venv/bin/python task2_drug_agent/scripts/run_gnina_rescore.py \
  --smiles task2_drug_agent/runs/tutorial_bms986202_all27_panel/candidates_h3.smi \
  --receptor task2_drug_agent/inputs/target.pdb \
  --gnina /usr/local/bin/gnina \
  --center 14.3521 -3.3377 28.8696 \
  --box-size 22 \
  --exhaustiveness 8 \
  --cpu 8 \
  --docker-image sais-gnina:1.3.3 \
  --docker-gpu 0 \
  --output task2_drug_agent/runs/tutorial_gnina_all27
```

使用 Docker 时 `--gnina` 是参数接口要求，实际执行的是镜像入口 `/usr/local/bin/gnina`。
脚本为每个 SMILES：

1. RDKit ETKDG/随机坐标嵌入 3D；
2. MMFF 优化；
3. 在固定 7K7O box 中对接；
4. 从 docked SDF 属性读取 `CNNaffinity`、`CNNscore`、`minimizedAffinity`；
5. 保存原始 `.log` 和 `_docked.sdf`，防止只剩汇总表而不可审计。

### 7.3 使用 GPU 0～3 分片

四个命令只负责各自 `index % 4` 的分子：

```bash
for SHARD_INDEX in 0 1 2 3; do
  .venv/bin/python task2_drug_agent/scripts/run_gnina_rescore.py \
    --smiles task2_drug_agent/runs/tutorial_bms986202_all27_panel/candidates_h3.smi \
    --receptor task2_drug_agent/inputs/target.pdb \
    --gnina /usr/local/bin/gnina \
    --center 14.3521 -3.3377 28.8696 \
    --box-size 22 \
    --exhaustiveness 8 \
    --cpu 4 \
    --docker-image sais-gnina:1.3.3 \
    --docker-gpu "$SHARD_INDEX" \
    --num-shards 4 \
    --shard-index "$SHARD_INDEX" \
    --output "task2_drug_agent/runs/tutorial_gnina_all27/shard_${SHARD_INDEX}" &
done
wait
```

合并时拒绝重复 index：

```bash
.venv/bin/python task2_drug_agent/scripts/merge_gnina_shards.py \
  --shard task2_drug_agent/runs/tutorial_gnina_all27/shard_0/gnina_scores.csv \
  --shard task2_drug_agent/runs/tutorial_gnina_all27/shard_1/gnina_scores.csv \
  --shard task2_drug_agent/runs/tutorial_gnina_all27/shard_2/gnina_scores.csv \
  --shard task2_drug_agent/runs/tutorial_gnina_all27/shard_3/gnina_scores.csv \
  --output task2_drug_agent/runs/tutorial_gnina_all27/gnina_scores.csv
```

检查 `error` 列必须为空；不要把失败行用 0 分悄悄参与排序。

## 8. 第五步：生成和审计合成路线

本项目同时保留自动逆合成与论文路线，因为二者回答不同问题：

- AiZynthFinder 能证明路线在给定 USPTO 模板与 ZINC stock 下自动闭环；
- 论文路线有真实实验依据，但某些复杂中间体未必在 ZINC 库存中；
- 比赛初赛没有指定 ZINC 为唯一库存，因此“ZINC 不存在”不等于“不可合成”。

### 8.1 AiZynthFinder 全面板逆合成

```bash
task2_drug_agent/.venv_retro/bin/python \
  task2_drug_agent/scripts/run_aizynth_clean.py \
  --smiles task2_drug_agent/runs/tutorial_bms986202_all27_panel/candidates_h3.smi \
  --config task2_drug_agent/external/aizynth_public/config_deep.yml \
  --policy uspto ringbreaker \
  --filter uspto \
  --stocks zinc \
  --nproc 6 \
  --output task2_drug_agent/runs/tutorial_routes_all27/routes.json
```

`config_deep.yml` 当前设置为最多 8 次变换、每个分子最多 1000 次迭代/600 秒。输出 JSON
保存完整逆合成树、是否 solved、步骤数、前体数和库存命中。

### 8.2 论文三步路线

```bash
.venv/bin/python task2_drug_agent/scripts/build_bms986202_paper_routes.py \
  --panel task2_drug_agent/runs/tutorial_bms986202_all27_panel/manifest.csv \
  --route-mode paper3 \
  --output task2_drug_agent/runs/tutorial_paper3_routes_all27
```

`paper3` 根据 JMC 2021 Scheme 1/4 构造：

1. 芳基硼酸/硼酸酯与杂芳基卤化物 Suzuki 偶联；
2. aniline 与二氯杂环羧酰胺区域选择性偶联；
3. cyclopropanecarboxamide 末步 Buchwald-Hartwig 偶联。

### 8.3 展开关键前体的 hybrid5 路线

```bash
.venv/bin/python task2_drug_agent/scripts/build_bms986202_paper_routes.py \
  --panel task2_drug_agent/runs/tutorial_bms986202_all27_panel/manifest.csv \
  --route-mode hybrid5 \
  --output task2_drug_agent/runs/tutorial_hybrid_routes_all27
```

`hybrid5` 在论文三步主路线前显式补充：

1. aryl bromide 经双联频哪醇硼酸酯生成 aryl-BPin；
2. 二氯杂环羧酸与甲胺生成 N-methyl core carboxamide。

对带 diethylamide 的 compound 21，脚本按 Scheme 2 继续展开酯水解和二乙胺偶联，因此是
7 步。其余通常为 5 步。

### 8.4 库存覆盖审计

```bash
task2_drug_agent/.venv_retro/bin/python \
  task2_drug_agent/scripts/audit_route_starting_materials.py \
  --result task2_drug_agent/runs/tutorial_hybrid_routes_all27/result.csv \
  --config task2_drug_agent/external/aizynth_public/config_deep.yml \
  --output task2_drug_agent/runs/tutorial_hybrid_routes_all27/starting_material_audit.csv
```

该脚本先找出所有没有在路线中作为产物出现的叶节点，再逐个查询 ZINC stock。审计结果仅是路线
证据的一部分，不是官方库存判定。

## 9. 第六步：共识排序与最终 10 个分子

### 9.1 排序公式

运行：

```bash
.venv/bin/python task2_drug_agent/scripts/rank_bms986202_all27.py \
  --panel task2_drug_agent/runs/tutorial_bms986202_all27_panel/manifest.csv \
  --boltz task2_drug_agent/runs/tutorial_boltz2_all27/scores.csv \
  --gnina task2_drug_agent/runs/tutorial_gnina_all27/gnina_scores.csv \
  --routes task2_drug_agent/runs/tutorial_routes_all27/routes.json \
  --output task2_drug_agent/runs/tutorial_bms986202_all27_panel/ranking_consensus.csv
```

脚本的本地代理逻辑是：

```text
experimental = 在 27 个分子内归一化实验 pIC50
structure    = 在 27 个分子内归一化 Boltz reward
gnina        = 在 27 个分子内归一化 CNNaffinity

binding_proxy = 0.55 * experimental
              + 0.30 * structure
              + 0.15 * gnina

route_proxy = 0.65 * stock_fraction
            + 0.35 * route_economy

sa_proxy = clip((10 - SA) / 9, 0, 1)

score_proxy = 0.56 * binding_proxy
            + 0.30 * route_proxy
            + 0.07
            + 0.07 * sa_proxy
```

其中 `0.56/0.30/0.07/0.07` 来自对公开榜单字段的近似拆分：binding 约占总分 56%、
route 30%、validity 7%、SA 7%。这不是官方公开公式，`score_proxy` 只能用于同一面板内部排序，
不能当比赛成绩。

### 9.2 强制锚点与最终选择

脚本强制保留 compounds 7、12、29：

- 7：临床候选/高活性锚点；
- 12：7K7O 精确共晶配体；
- 29：7K7Q 精确共晶配体。

其余按 `score_proxy` 补足 10 个。当前最终集合：

```text
30, 33, 7, 15, 21, 27, 18, 31, 12, 29
```

本地排序不是简单按 GNINA 最大值取前 10。实验 IC50 是第一层独立证据，Boltz 和 GNINA 是
互补结构代理，路线指标用于防止高结合候选全部在合成项失分。

## 10. 第七步：生成 result.csv、result.log 和提交 ZIP

### 10.1 日志要求

`result.log` 应来自真实 Agent/工具执行记录，并追加最终选择审计。不要人工伪造一段“看起来像
Agent”的日志，也不要把没有对应工具调用的代码描述写进去。当前构建脚本会读取已有真实
`base-log`，再追加机器可读的最终选择事件。

应把本轮代理导出的真实日志保存为：

```text
task2_drug_agent/runs/tutorial_agent/result.log
```

日志至少应能追溯到本轮使用的文献、脚本读取/修改、Boltz/GNINA/AiZynth 执行、失败修复、
排序判断和最终打包。不要把 `task2_boltz_safe_v1` 的旧日志移植到新的 7K7O 包；旧日志只对应
旧候选和旧决策。项目中已经生成的正式 7K7O 包带有当时归档的日志，但重新执行本教程时仍应
导出一份新的本轮日志。

### 10.2 构建最终包

```bash
.venv/bin/python task2_drug_agent/scripts/build_ranked_bms986202_result.py \
  --ranking task2_drug_agent/runs/tutorial_bms986202_all27_panel/ranking_consensus.csv \
  --hybrid-routes task2_drug_agent/runs/tutorial_hybrid_routes_all27/result.csv \
  --auto-routes task2_drug_agent/runs/tutorial_routes_all27/routes.json \
  --base-log task2_drug_agent/runs/tutorial_agent/result.log \
  --output task2_drug_agent/submissions/tutorial_7k7o_all27_consensus
```

脚本执行以下硬检查：

1. 排名表必须恰好选择 10 个分子；
2. 优先使用 `hybrid5`，不存在时才使用 AiZynth solved route；
3. 每条路线最后一个 `>>` 后的产物 canonical SMILES 必须等于候选 SMILES；
4. 生成 `payload/result.csv`；
5. 将真实基础日志与最终审计事件写入 `payload/result.log`；
6. ZIP 内只写根目录的 `result.csv` 和 `result.log`；
7. 额外保存不进 ZIP 的 `selection_audit.json` 便于追溯。

输出：

```text
task2_drug_agent/submissions/tutorial_7k7o_all27_consensus/
├── 5_result.zip
├── payload/
│   ├── result.csv
│   └── result.log
└── selection_audit.json
```

### 10.3 提交前检查

```bash
unzip -l task2_drug_agent/submissions/tutorial_7k7o_all27_consensus/5_result.zip
sha256sum task2_drug_agent/submissions/tutorial_7k7o_all27_consensus/5_result.zip
```

ZIP 清单必须只有：

```text
result.csv
result.log
```

再执行独立检查：

```bash
.venv/bin/python - <<'PY'
import csv
import zipfile
from io import TextIOWrapper
from rdkit import Chem

path = 'task2_drug_agent/submissions/tutorial_7k7o_all27_consensus/5_result.zip'
with zipfile.ZipFile(path) as archive:
    assert sorted(archive.namelist()) == ['result.csv', 'result.log']
    with archive.open('result.csv') as raw:
        rows = list(csv.DictReader(TextIOWrapper(raw, encoding='utf-8')))

assert rows
assert set(rows[0]) == {'mol_smiles', 'route'}
canonical = lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s), canonical=True)
assert len({canonical(row['mol_smiles']) for row in rows}) == len(rows)
for row in rows:
    steps = row['route'].split(',')
    assert all(step.count('>>') == 1 for step in steps)
    terminal = steps[-1].split('>>')[1]
    assert canonical(terminal) == canonical(row['mol_smiles'])
print('PASS:', len(rows), 'unique molecules; all terminal products match')
PY
```

## 11. 如何生成最高官方分 0.498937 的基线方案

最高分基线保存于：

```text
task2_drug_agent/submissions/task2_boltz_safe_v1/5_result.zip
```

其 SHA-256：

```text
4af8d288e47da0054fa6720b92016a8521e90bdf11c09334aec6b47114c69de2
```

### 11.1 候选生成方式

该方案不是从 27 个 BMS-986202 分子得到，而是较早的 pyrrolopyridine 主线：

1. 从公开 TYK2-JH2 文献提取 3 个有实验活性的 pyrrolopyridine 锚点；
2. 固定核心骨架，只枚举外围取代基；
3. 主要变化包括 NMe2/NHMe/NH2/Me/Et sulfonyl，以及 difluoroacetamide/urea；
4. 用 GNINA CNNaffinity/CNNscore 排序局部变体；
5. 保留 3 个实测锚点，防止 10 个位置全由结构评分器生成；
6. 对候选生成 AiZynth/人工校验的 2～4 步路线；
7. 最终由 3 个文献锚点 + 7 个局部生成变体组成 10 行结果。

### 11.2 路线结构

10 条路线的反应数为：

```text
4, 3, 4, 3, 4, 4, 4, 2, 2, 2
```

总计 32 个反应。常见操作包括：

- aryl boronic acid 与溴代核心 Suzuki 偶联；
- 核心 N-甲基化；
- Boc/imine 类保护与脱保护；
- 末步 acylation 或 urea formation。

### 11.3 为什么保留它

平台分数演化为：

```text
0.490290 -> 0.494127 -> 0.497749 -> 0.498937
```

说明这一保守组合确实能稳定通过分子有效性、路线格式与终产物检查，并在旧主线上取得当前最高
官方反馈。但它只在单一骨架附近局部搜索，后续 anchor batch 得到 0.494116、Boltz union 得到
0.497165，均未突破 0.498937，说明旧主线已经进入局部平台。

因此正确使用方式是：

- 把它作为官方最高分回退包；
- 用它做后续官方 A/B 的固定对照；
- 不继续只靠同骨架 GNINA 小改动；
- 用 7K7O/BMS-986202 新主线测试是否能产生结构性提升。

## 12. 常见错误与排查

### 12.1 Boltz 序列用错

症状：输入序列以 `TVFHKRYL...` 开头。

处理：立即停止；这是 JH1，不是比赛 JH2。使用 `prepare_boltz_panel.py --target-pdb` 强制校验。

### 12.2 GNINA GPU 输出无效

症状：`invalid device function`，或旧二进制在 H100 上失败。

处理：只使用 `sais-gnina:1.3.3` Docker 镜像，并从 docked SDF 属性读分，不用 stdout 正则。

### 12.3 GNINA 有分数但无 pose

处理：要求 `_docked.sdf` 可被 RDKit 读取；脚本已把无可读 pose 记入 `error`，不得进入排序。

### 12.4 AiZynth 未解就删除候选

处理：先检查论文/专利路线。初赛没有规定 ZINC 是唯一库存，AiZynth 未解只是自动规划器未在
当前模板和预算下闭环。

### 12.5 路线方向写反

比赛需要正向：

```text
reactants>>product
```

AiZynth 原始树是逆合成树，必须通过 `assemble_result.route_text()` 后序遍历转换为前体到产物的
正向顺序。

### 12.6 最终产物看起来相同但字符串不同

处理：不能直接比较原始字符串。先用 RDKit canonicalize、清除 atom map，再比较；构建脚本已经
执行该检查。

### 12.7 ZIP 目录层级错误

错误：

```text
5_result.zip/submission/result.csv
```

正确：

```text
5_result.zip/result.csv
5_result.zip/result.log
```

### 12.8 把本地 proxy 当官方得分

`score_proxy`、CNNaffinity、binder probability 只能用于候选排序。只有比赛平台返回的值才是
官方成绩。每次提交必须记录 ZIP SHA-256，防止把成绩对应到错误包。

## 13. 后续实验建议

为了从 0.498937 跳出局部最优，推荐按以下顺序做官方单变量 A/B：

1. 提交当前全 27 SAR 共识包，先判断新骨架/正确靶点是否产生净提升；
2. 固定同一 10 个分子，对比 paper3、hybrid5、AiZynth 72-step 三种路线；
3. 路线偏好确定后，每次只替换 1～2 个分子，区分 binding 变化与 route 变化；
4. 再考虑用正确 JH2 序列运行 SynFlowNet-Boltz 主动生成，生成分子必须经过 GNINA、药化和
   路线闭环后才能替换实测锚点；
5. 永远保留 `task2_boltz_safe_v1` 作为 0.498937 回退基线。

近期方案、包哈希和成绩对应关系见
[`recent_submission_schemes.md`](./recent_submission_schemes.md)，更完整的研究判断和文献方向见
[`preliminary_score_optimization.md`](./preliminary_score_optimization.md)。
