# 赛题 2 自主 Agent 上下文与当前最优执行路线

更新时间：2026-08-21

用途：自主 Agent 每次新实验的首要上下文入口。

## 0. 阅读顺序

开始工作时按顺序读取：

1. 本文件：当前事实、最优路线、停止条件；
2. [`official_task2_requirements.md`](./official_task2_requirements.md)：官方任务与提交边界；
3. [`generation_pipeline_tutorial.md`](./generation_pipeline_tutorial.md)：逐条可执行命令；
4. 只有在需要详细研究历史时，读取 `preliminary_score_optimization.md`、
   `recent_submission_schemes.md` 和 `literature_and_experiment_design.md`。

不要把旧实验笔记中的过时目标结构、代理分数或复赛要求覆盖本文件中更新的事实。

## 1. 当前任务定义

初赛输入是一个 `target.pdb`。输出是针对该蛋白设计的分子 SMILES 和正向合成路线。官方评分
关注分子结合/合理性/可合成性，以及原料可及性/路线经济性；分子与路线权重为 7:3。

任务不是有监督训练集竞赛。当前最有效的工作方式是：

```text
结构身份识别
→ 靶点特异文献与实测 SAR
→ 预训练结构模型和 docking 推理
→ 论文路线与自动逆合成
→ 多证据排序
→ 官方黑盒单变量 A/B
```

Agent 可以训练模型，但在没有训练集且已有强文献先验的条件下，不应为了“体现训练”盲目复训大
模型。每次计算必须服务于一个可以被结果证伪的假设。

## 2. 已确认且不得回退的靶点事实

### 2.1 精确结构身份

比赛 `target.pdb` 链 A 与 PDB **7K7O chain A** 对应 257 个 C-alpha，RMSD 为
`1.014e-14 Å`，在数值精度内相同。靶点是 **TYK2 JH2** 变构结构域。

正确序列以：

```text
SFHRVDQK...
```

开头，共 257 aa。

### 2.2 禁止复用的错误配置

- 旧 SynFlowNet-Boltz TYK2 示例序列以 `TVFHKRYL...` 开头，对应 JH1 催化域；
- 任何使用该 JH1 序列或旧 JH1 MSA 的 Boltz 结果都不能作为本题结合证据；
- 8TB6/ABBV pyrrolopyridine 系列可以作为跨骨架对照，但不再作为比赛结构身份或主口袋来源；
- 原始 P2Rank 中心与共晶中心约偏移 4.5 Å，不作为主对接中心。

### 2.3 共晶锚点

- 7K7O 配体 VZJ：论文 compound 12，TYK2-JH2 IC50 0.48 nM；
- 7K7Q 配体 VZG：论文 compound 29，TYK2-JH2 IC50 `<0.25` nM；
- 7K7O/VZJ 对接中心：`14.3521 -3.3377 28.8696`；
- 当前 GNINA 使用 22 Å 盒和统一共晶口袋。

## 3. 当前最强靶点特异证据

主文献：Liu et al., *J. Med. Chem.* 2021，DOI
[`10.1021/acs.jmedchem.0c01698`](https://doi.org/10.1021/acs.jmedchem.0c01698)，
BMS-986202/TYK2-JH2 系列。

仓库内保留的最小结构化证据：

```text
reference_research/tyk2_cross_scaffold/jm0c01698_si_001.csv
```

公开结构与配体使用稳定下载地址，不依赖未跟踪的本机副本：

- [7K7O PDB](https://files.rcsb.org/download/7K7O.pdb)
- [7K7Q PDB](https://files.rcsb.org/download/7K7Q.pdb)
- [VZJ ideal SDF](https://files.rcsb.org/ligands/download/VZJ_ideal.sdf)
- [VZG ideal SDF](https://files.rcsb.org/ligands/download/VZG_ideal.sdf)

ACS 补充 CSV 含 compounds 7～33 共 27 个实测分子，以及 TYK2-JH2 IC50、IFN-alpha IC50、
hWB IC50。实验活性优先级高于单次 docking 或单次生成模型分数。

## 4. 成绩与候选状态

### 4.1 官方已验证最高分基线

```text
submissions/task2_boltz_safe_v1/5_result.zip
SHA-256 4af8d288e47da0054fa6720b92016a8521e90bdf11c09334aec6b47114c69de2
官方分数 0.498937
```

组成：10 个唯一分子、32 个总反应，3 个旧文献锚点 + 7 个旧 pyrrolopyridine 局部变体。

它是当前唯一最高官方验证回退点，但科学主线已过时。不得删除或覆盖；新实验要与它进行官方
A/B，而不能用本地 proxy 直接宣称超越。

历史平台反馈：

| 版本阶段 | 官方分数 |
|---|---:|
| 初始可评分结果 | 0.490290 |
| 第一轮优化 | 0.494127 |
| 受控替换 result.csv | 0.497749 |
| 当前最高旧基线 | **0.498937** |
| 后续锚点批次 | 0.494116 |
| Boltz union | 0.497165 |

### 4.2 当前科学证据最强、尚未官方评分

```text
submissions/task2_7k7o_all27_consensus_v1/5_result.zip
SHA-256 e72e29edaa83d965cee83a95bb4a8796e6ba3cb9172324daf84c3ba0bc170543
状态：本地验证完成，官方分数未知
```

最终 compounds：

```text
30, 33, 7, 15, 21, 27, 18, 31, 12, 29
```

属性：

- 10 个唯一分子；
- 27/27 Boltz-2 完成；
- 27/27 GNINA 完成；
- 11 个跨种子重复分子的 binder probability 标准差均值 0.0031；
- compounds 12、29 是精确共晶锚点；
- compound 7 是临床候选/高活性锚点；
- 9 条 hybrid5 路线 + compound 21 的 7 步 Scheme 2 路线；
- 52 个总反应；
- 42 个中间体依赖连接；
- 10/10 终产物 canonical exact-match；
- 本地 ZINC 叶节点覆盖均值 67.1%。

`score_proxy=0.7044～0.9221` 只是面板内排序代理，不是官方分数。

## 5. 当前最优执行路线

### 阶段 A：运行前审计

1. 读取官方要求和本文件；
2. 检查当前 Git 状态，保留用户已有修改；
3. 读取最高官方基线和最新未评分候选的哈希/审计；
4. 检查是否已有相同实验，避免重复计算；
5. 使用 `gpu_status` 确认 GPU 0～3 实际可用后才启动 GPU 作业；
6. 写出一个明确假设、单变量变化、预期指标和停止条件。

### 阶段 B：生成实测 SAR 面板

入口脚本：

```text
scripts/build_bms986202_panel.py
```

输入 ACS CSV，生成：

- `manifest.csv`：实验活性、标准化 SMILES、QED、SA、PAINS 和来源；
- `candidates_d3.smi`：论文氘代形式；
- `candidates_h3.smi`：普通氢形式，当前主提交候选。

必须保留原始 compound id 和来源。禁止从官方样例分子或固定答案库抽取结果。

### 阶段 C：Boltz-2

脚本：

```text
scripts/prepare_boltz_panel.py
scripts/collect_boltz_panel.py
scripts/analyze_boltz_seed_stability.py
```

硬约束：

- 用 `--target-pdb` 对 257-aa 序列逐字符校验；
- 使用正确 JH2 MSA；
- 保存每个 `affinity_*.json`、`confidence_*.json` 和汇总 CSV；
- 记录模型版本、checkpoint、seed 和 GPU；
- 至少对最终高价值候选做第二种子稳定性检查；
- binder probability、affinity value 与 confidence 分开记录，不把它们混成实验活性。

### 阶段 D：GNINA

脚本：

```text
scripts/run_gnina_rescore.py
scripts/merge_gnina_shards.py
```

使用：

- Docker 镜像 `sais-gnina:1.3.3`；
- 7K7O 中心 `14.3521 -3.3377 28.8696`；
- 22 Å box；
- 从 docked SDF 属性读取 CNNaffinity、CNNscore、minimizedAffinity；
- 保留原始 log 和 pose；
- `error` 行不得以 0 分伪装成有效结果。

不要使用在 H100 上报 `invalid device function` 的旧 GNINA 1.1 GPU 结果。

### 阶段 E：路线

自动路线：

```text
scripts/run_aizynth_clean.py
config/aizynth_public.example.yml
```

策略、模板和库存模型按 [AiZynthFinder 官方仓库](https://github.com/MolecularAI/aizynthfinder)
说明下载；仓库中的示例配置只保存可复现参数和相对资源路径，不提交大型模型文件。

论文路线：

```text
scripts/build_bms986202_paper_routes.py --route-mode paper3
scripts/build_bms986202_paper_routes.py --route-mode hybrid5
```

路线证据优先级：

1. 论文/专利实际制备路线；
2. 多个规划器一致路线；
3. 基于已验证中间体的晚期衍生；
4. 仅 LLM 猜测的路线不得直接提交。

ZINC 只是一种本地库存证据。对每条路线检查：

- 每个 SMILES 可解析；
- 每一步为正向 `reactants>>product`；
- 非终端中间体在后续被消费；
- 最终产物等于 `mol_smiles`；
- 步数、起始原料数、库存覆盖、危险条件、保护/脱保护和手性问题。

### 阶段 F：共识排序

脚本：

```text
scripts/rank_bms986202_all27.py
```

当前面板内代理：

```text
binding_proxy = 0.55 * normalized experimental pIC50
              + 0.30 * normalized Boltz reward
              + 0.15 * normalized GNINA CNNaffinity

route_proxy = 0.65 * stock_fraction
            + 0.35 * route_economy

score_proxy = 0.56 * binding_proxy
            + 0.30 * route_proxy
            + 0.07 * validity
            + 0.07 * sa_proxy
```

这是候选排序启发式。Agent 应分别报告各原始量，不能只报告最终 proxy。compounds 7、12、29
作为临床/共晶锚点强制保留；其余候选按证据和路线权衡。

### 阶段 G：结果验证与日志

脚本/工具：

```text
scripts/build_ranked_bms986202_result.py
Agent tool: validate_result_csv
Agent tool: validate_submission_zip
```

成功前必须确认：

- CSV 表头精确为 `mol_smiles,route`；
- 分子 canonical 去重；
- 反应和中间体连续；
- 终产物精确匹配；
- ZIP 根目录只有 `result.csv`、`result.log`；
- `result.log` 非空并与本轮 Agent/API/工具执行一致；
- 保存 SHA-256、候选清单和 selection audit。

### 阶段 H：官方黑盒 A/B

平台只返回总分时，每次提交只改变一种因素：

1. 固定分子，仅比较 auto72、paper3、hybrid5 路线；
2. 固定路线策略，每次替换 1～2 个分子；
3. 固定候选和路线，只测试 d3/h3 或明确格式变量；
4. 每次记录提交时间、ZIP 哈希、唯一变化和官方分数。

没有平台分数时，结论只能是“本地证据更强/待验证”，不能写“成绩提升”。

## 6. 下一优先实验

当前最有信息增益的动作是：

1. 若 `task2_7k7o_all27_consensus_v1` 尚未提交，先提交它，判断正确靶点/实测 SAR 主线能否超过
   0.498937；
2. 固定同一 10 分子，对 auto72、paper3、hybrid5 做路线 A/B，定位隐藏 route scorer 偏好；
3. 根据官方反馈再做 1～2 分子的受控替换；
4. 只有当文献面板仍明显不足时，才启动正确 JH2 条件下的 SynFlowNet-Boltz 生成扩展；
5. 生成扩展必须通过实验锚点校准、GNINA 多 pose、药化检查和路线闭环后才能进入提交候选。

不要再次陷入“单一旧骨架附近只按 GNINA 小修取代基”的局部优化。

## 7. Agent 决策和完成协议

每轮研究至少记录：

```text
hypothesis
independent variable
fixed controls
command/code change
actual artifact paths
measured output
failure/repair
decision
```

Agent 可以调用 `finish(status=success)` 的条件：

- 目标确实完成；
- 所有声明的产物存在；
- 实验已经终态，不能只看到进程启动；
- 真实指标和日志已读取；
- 结果验证通过；
- 未将本地 proxy 冒充官方成绩。

如果长实验仍在运行，应保存 job id 和状态后等待后续会话；如果失败，应先读取日志、定位原因、
修改并复跑。只有缺少外部权限、官方反馈或必要输入且无法继续时才标记 blocked。

## 8. 最短复现命令入口

完整命令见 `generation_pipeline_tutorial.md`。核心顺序：

```text
build_bms986202_panel.py
→ prepare_boltz_panel.py
→ boltz predict
→ collect_boltz_panel.py
→ run_gnina_rescore.py
→ run_aizynth_clean.py
→ build_bms986202_paper_routes.py
→ audit_route_starting_materials.py
→ rank_bms986202_all27.py
→ build_ranked_bms986202_result.py
→ validate_submission_zip
```

所有新实验运行后写入 `runs/<unique-run-name>/`，新提交候选运行后写入
`submissions/<unique-version-name>/`；这些是生成目录，默认由 `.gitignore` 排除。仓库只精确
保留文档所引用的两套小型基线证据。不要覆盖最高分基线或已有审计产物。
