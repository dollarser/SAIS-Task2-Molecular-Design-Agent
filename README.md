# SAIS 初赛赛题 2：TYK2-JH2 分子设计与合成规划

本仓库保存世界科学智能大赛初赛赛题 2 的代码和方法文档。目标是从比赛提供的
`target.pdb` 出发，设计候选分子并给出正向合成路线，最终生成只包含
`result.csv` 和 `result.log` 的提交 ZIP。

大型模型、第三方项目和运行中间产物通过 `.gitignore` 排除。文档直接引用且没有稳定下载地址的
最小输入/证据已纳入 Git；公开资料则使用官方 DOI、RCSB 或项目下载链接。

## 当前结论

- 比赛靶点已确认与 PDB 7K7O chain A 的 TYK2 JH2 结构一致。
- 当前官方最高分基线为 `0.498937`，方法是文献锚点、同骨架局部枚举、GNINA 筛选和
  2～4 步合成路线。
- 当前新主线使用 BMS-986202 论文的 27 个实测 SAR 分子、正确 JH2 序列的 Boltz-2、
  7K7O 口袋 GNINA、AiZynthFinder 和论文混合路线；该版本仍需官方评分验证。

## 仓库结构

```text
task2_drug_agent/
├── README.md
├── requirements.txt
├── agent/                 # 可恢复的轻量科研 Agent、工具层和任务 YAML
├── config/                # 可移植的第三方工具配置模板
├── inputs/target.pdb      # 已跟踪的比赛官方输入
├── reference_research/    # 已跟踪的最小结构化文献证据
├── scripts/               # 候选生成、筛选、逆合成、排序和打包代码
├── docker/gnina/          # GNINA 1.3.3 CUDA 12.8 镜像定义
├── submissions/           # 文档引用的两套小型、可核验评分/候选证据
├── submission_assets/     # 晋级后代码评审的历史草案；不进入初赛评分 ZIP
└── docs/
    ├── agent_context_task2.md
    ├── generation_pipeline_tutorial.md
    ├── literature_and_experiment_design.md
    ├── official_task2_requirements.md
    ├── preliminary_score_optimization.md
    └── recent_submission_schemes.md
```

运行后可能存在但默认不纳入版本控制的目录：

```text
models/                    # Boltz 等模型权重与缓存
external/                  # Boltz、DiffInt、SynFlowNet 等第三方代码
tools/                     # GNINA、P2Rank 等下载工具
runs/                      # 对接、生成、逆合成和排序中间结果
submissions/               # 除两套明确保留证据外的历史/新提交包
.venv*/                    # 本机虚拟环境
```

## 文档入口

- [Agent 单一上下文入口](docs/agent_context_task2.md)：当前事实、最高分基线、最优执行路线、
  禁止回退结论和完成判据。
- [官方赛题与提交要求](docs/official_task2_requirements.md)：官方页面的可检索整理和约束边界；
  明确区分初赛评分包与晋级后的代码评审包。
- [完整生成教程](docs/generation_pipeline_tutorial.md)：从靶点识别、27 分子面板、Boltz/GNINA、
  合成路线、共识排序到最终 ZIP 的可执行流程。
- [近期提交方案](docs/recent_submission_schemes.md)：最高分包、近期包、文件哈希与成绩对应关系。
- [初赛得分优化](docs/preliminary_score_optimization.md)：评分拆解、失败方向和后续研究策略。
- [文献与实验设计](docs/literature_and_experiment_design.md)：模型、文献和实验假设背景。
- [Agent 使用说明](agent/README.md)：代理启动、工具、状态恢复、后台作业和安全边界。

## 轻量单 Agent

新入口为 `agent/lightweight_agent.py`。它每轮向 DeepSeek 发送相同的完整工具 schema，并提供
文件/PDF阅读、搜索、代码修改、Bash、后台实验、GPU 查询、网页/论文抓取、结果验证和显式
完成协议。完整 API 与工具事件写入 `events.jsonl`，当前消息状态写入 `state.json`，中断后可用
`--resume` 继续。

无 API 配置检查：

```bash
.venv/bin/python agent/lightweight_agent.py \
  --task agent/task2.yaml \
  --repository . \
  --workspace runs/agent_task2_v1 \
  --check
```

旧 `agent/run_preliminary_research_agent.py` 仅保留为最小审计原型，不再作为完整 Agent 入口。

## 核心流水线

```text
target.pdb
  -> 7K7O/TYK2-JH2 身份与序列校验
  -> 文献实测 SAR 面板
  -> Boltz-2 + GNINA 结合证据
  -> AiZynthFinder + 论文正向路线
  -> 实验活性/结构/路线/SA 共识排序
  -> 终产物一致性验证
  -> result.csv + result.log -> 5_result.zip
```

主要脚本：

- `build_bms986202_panel.py`：解析论文实测 SAR 并标准化分子；
- `prepare_boltz_panel.py`、`collect_boltz_panel.py`：生成和汇总 Boltz-2 输入输出；
- `run_gnina_rescore.py`、`merge_gnina_shards.py`：GNINA 单卡或多卡复评分；
- `run_aizynth_clean.py`：运行 AiZynthFinder；
- `build_bms986202_paper_routes.py`：构建论文 `paper3`/`hybrid5` 路线；
- `rank_bms986202_all27.py`：实测活性、结构预测与路线的共识排序；
- `build_ranked_bms986202_result.py`：终产物验证、日志拼接和最小 ZIP 打包。

## 环境

常规脚本环境：

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Boltz-2、AiZynthFinder、GNINA/CUDA 环境具有额外的模型与 GPU 依赖，完整配置和运行命令见
[生成教程](docs/generation_pipeline_tutorial.md)。不要在 Git 中提交模型权重、Docker 二进制、
虚拟环境或实验输出。

## 最终输出约束

初赛排行榜评分只上传以下结果 ZIP；完整源码/数据复现包仅在通过初赛后的代码评审阶段准备。

```text
5_result.zip
├── result.csv             # 字段：mol_smiles,route
└── result.log             # 与本轮 Agent/工具执行一致的真实日志
```

路线中的每一步必须采用 `reactants>>product`，多步用英文逗号连接，最后一步产物经 RDKit
canonicalize 后必须与 `mol_smiles` 相同。本地模型分数只能用于排序，只有比赛平台返回值才是
官方成绩。
