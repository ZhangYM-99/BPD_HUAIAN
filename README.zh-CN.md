# BPD论文分析代码

本仓库按分析项目类型整理，英文README适合GitHub首页。完整运行顺序见[WORKFLOW](docs/WORKFLOW.md)，图件对应关系见[FIGURE_MAP](docs/FIGURE_MAP.md)，182个小图逐面板说明见`docs/figure_panel_index.csv`。

本次工作包含64份既有脚本的分类、个人绝对路径迁移、紧凑语句展开，以及NicheScope拟合和空间置换检验的可读性重构。新空间模块将数据准备、拟合、汇总、导出和统计拆成短函数，使用明确参数与提前报错，避免长函数内反复嵌套判断。原始脚本仍保留以便核对分析过程，不混称为全部重新验证过的流程。

## 推荐顺序

1. 阅读英文README和路径配置，准备输入对象；不要将患者数据放入Git。
2. `python -m unittest discover -s tests -v`运行轻量检验。
3. 先用已有样本表运行`analysis/06_spatial/spatial_statistics.py`，复核当前统计。
4. 根据需要运行bulk、Scissor、单细胞、通讯、空间、候选及MD模块。
5. 使用`analysis/10_figures/revision_figures.py`生成全部基础面板，再运行同目录的`polish_figure_layout.py`生成终稿布局。必须先准备所有对应源表；这些脚本不是原始数据预处理程序。

## 与论文结果保持一致

空间分析剔除gxz12，当前统计采用修正后的性别分层置换。MCN阈值为合并Air目标细胞得分的90%分位数，比较符号保留`>=`；零阈值不等于所有细胞都具有强邻域活性。AT2和肺泡巨噬模型各6成分，Mono/Macro只有5成分。不同目标模型的同号成分不代表同一邻域。

原始NicheScope拟合分两个作业执行。新统一入口的顺序及随机数消耗可能影响重新拟合的成分，精确复现既有Figure应使用归档系数及表格。计算推断模块已与现有58项统计结果核对；R原生解析和重型模型端到端重跑尚未完成。具体检查记录见`docs/VALIDATION.json`。

本仓库仅在本地创建，没有上传GitHub。作者、许可证、文章DOI和数据代码存储链接需要作者决定后填写。未擅自声明代码为MIT或其他开源许可证。
