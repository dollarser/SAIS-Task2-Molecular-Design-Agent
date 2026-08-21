# 靶向分子研发与合成规划 Agent

> 注意：本目录是晋级后代码评审/复现材料的历史草案，不是初赛排行榜评分提交。初赛评分 ZIP
> 只包含根目录下的 `result.csv` 和 `result.log`。本草案仍基于旧 8TB6 路线，不代表当前推荐的
> 7K7O/TYK2-JH2 主线；需要评审包时应按届时官方通知和仓库当前文档重新生成。

入口是 `python main.py`。它从 `../Data/target.pdb` 开始，将目标与公开 TYK2-JH2
共晶结构 8TB6 对齐以校准口袋；Agent 读取与共晶对应论文的分子与活性数据，运行
GNINA 1.3.3 复评分，并用 AiZynthFinder（USPTO 策略、ZINC 原料库存）验证路线。
三个纳摩尔且路线自动闭环的 TYK2 先导与上一轮七个路线安全候选合并，生成
`../Output/result.csv`、`result.log` 与 `result.zip`。ZINC 未解只影响自动验证，
并不被解释为初赛指定库存或不存在论文/专利路线。

依赖：Python 3.12、RDKit 2024.03、Meeko 0.6、Vina 1.2、AiZynthFinder 4.0、
ONNX Runtime、Docker，以及 GNINA Docker 镜像 `sais-gnina:1.3.3`。需要通过
`mk_prepare_receptor.py` 提供受体 PDBQT 转换。`Reference/` 包含 8TB6、论文补充活性
数据、AiZynthFinder 的策略模型/模板/ZINC 库，以及上一轮已由 Agent 生成并验证的七个
路线安全候选作为回退证据。

运行过程中产生的所有候选和路线均位于 `Output/agent_work/`，可审计每个决策阶段。
