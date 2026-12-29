# 本地重跑与缓存

## 公开输入及顺序

1. 下载 GEO 系列矩阵、GPL570/GPL6104/GPL15207 注释和 GDC 的 TCGA-COAD/READ STAR Counts、公开临床快照并完成 QC。核对本地清单、公开访问类别、文件哈希及来源。历史发布不能单从当前端点推定，保留实际 GDC 工作流、发布版本、文件 UUID 和 SHA-256。缺失公开输入时显式停止。
2. 第二阶段通过 limma、edgeR 构建分队列差异表，并运行 R 与 Spark SQL 的同向交集、方向核验和 Parquet 支撑表。
3. 阶段三可用 `./run.ps1 -Mode Real -Stage 3 -Source Cache -Cache <本地缓存目录>` 或 `-Source Online`。缓存根需有 sources/ 下的 STRING 映射与网络、DAVID 列表及默认和自定义背景回包，另有 four_cohort_background_Entrez.tsv。完整文件见 scripts/stage3_cache_lock.json。历史快照用已记录哈希验证，本地在线获取后另存 cache_sha256.json。缓存缺文件或校验不符时停止。联网使用 [DAVID](https://davidbioinformatics.nih.gov/) 当前知识库及 [STRING 12.0](https://version-12-0.string-db.org/)，记录服务版本和日期。默认人体背景与四队列共有可测背景分开；后者由阶段二统计和基因映射生成。服务更新可能改变结果。NetworkX 在本地排名，Cytoscape 仅为可选会话渲染，需要空白 CyREST 实例。
4. 第四阶段通过 stage4_prepare.py 从阶段二和公开 GDC 临床原件生成本地 clinical_OS.tsv、clinical_raw_audit.tsv 及 input_sha256.json，随后运行修正版。stage4_plan.json 保留原文九基因系数、时间点和候选设置，出处为 [Chen 2019](https://doi.org/10.1016/j.gene.2019.01.001)。expression_mapping.tsv、univariate_Cox.tsv 和 A_patient_score.tsv 的初版版本仅在本地可选提供，用于历史对照。未提供时仍执行修正版当前分析。
5. 阶段五使用修正后的模型和原发瘤数据拟合迁移、做分型并锁定模型。正式外部 OS 受历史门槛限制；保留阶段五的冻结预测及输入哈希，供下一阶段核验。
6. 阶段六重新估计内部和迁移模型、做板号敏感性分析，并在验证冻结的预测后才衔接外部 OS。阶段六使用探索性外部终点。历史审核 ZIP 仅用于独立归档审计，本地新计算仍检查输入 SHA-256、前置阶段锁与模型冻结记录。

## 运行环境

公开副本不包含解释器、原始矩阵、患者级数据、Cytoscape 安装包、第三方回包或旧审核压缩包。Python 依赖见 env/requirements-python.txt；预览可选 env/requirements-preview.txt；R 包依赖及实测版本见 env/r-lock.tsv。用安装脚本建立项目 R 库，若需精确复现按 R 锁逐项固定版本与对应 Bioconductor 发行版。Windows 本机 MLlib 参数用 JSON 导出，Parquet 由 PyArrow 写出。代码许可与适用范围见[项目首页](../README.md)。
