# 文献调研与首轮实验设计

## 任务约束

初赛只提供一个无配体的 `target.pdb`，评分同时考虑结合能、结构合理性、可合成性、
路线起始原料可及性和路线经济性。因此单一生成器或单一 docking 分数都不够；口袋
不确定性和合成路线必须显式进入选择过程。

## 可复用的强方法

| 方向 | 参考方法 | 本项目使用方式 | 不直接照搬的原因 |
|---|---|---|---|
| 口袋识别 | P2Rank (Krivak & Hoksza, 2018) | 输出带校准概率的多个 pocket center 和邻近残基 | 目标没有共晶配体，不能假定唯一口袋 |
| 3D SBDD | Pocket2Mol (ICML 2022), TargetDiff (ICLR 2023), DiffSBDD | 以同一 top pockets 进行条件采样，作为深度生成对照 | 生成有效性与姿态质量须再经 RDKit 和 docking 筛选 |
| 2D/3D 优化 | AutoGrow/AutoGrow4、GENERA | 以 docking 作为黑箱、Pareto 保留结合能/SA/QED/多样性的变异候选 | 公开基准显示 3D 与组合搜索各有失效模式，必须并行比较 |
| 逆合成 | AiZynthFinder (MCTS + 模板策略), Retro* | 对短名单做真实多步搜索并保留可购起始原料路线 | SA score 只是代理，不能替代实际路线 |

主要来源：P2Rank 官方仓库与 J. Cheminformatics 2018；Pocket2Mol 官方实现；
TargetDiff 官方实现；CBGBench (ICLR 2025) 的统一 SBDD 对照；GenBench3D (2024)
关于构象与化学有效性的评估；AiZynthFinder 官方仓库；Retro* (NeurIPS 2020)。

## 冻结的比较协议

所有候选经过同一 RDKit 标准化与性质过滤。对于每个 P2Rank pocket：

- 生成：每条方法至少生成相同数量的候选；
- 有效性：sanitize、无 PAINS、150 <= MW <= 500、cLogP <= 5、HBD <= 5、HBA <= 10、
  可旋转键 <= 10；
- 优先级：GNINA CNN affinity 与 Vina affinity（独立再评分）、QED、SA score、
  pocket 内 pose、Murcko scaffold 多样性；
- 路线：AiZynthFinder 成功率、步数、起始原料是否在 stock 中、路线末端产物精确匹配；
- 选择：在对接更优的候选中保留 Pareto 前沿，不用一个未经校准的加权总分吞掉
  可合成性或化学质量。

## 首轮淘汰门槛

先完成 P2Rank 与 docking/路线的闭环基线。TargetDiff 或 Pocket2Mol 只有在以下
至少一项正向时扩大计算量：有效分子比例更高、GNINA 前 10 中位 affinity 更优、
可规划路线比例更高、或 scaffold 多样性更强。否则保留闭环搜索为主线。
