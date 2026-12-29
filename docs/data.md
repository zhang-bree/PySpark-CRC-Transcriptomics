# 数据获取与版本记录

## 发现队列

从 GEO 各条目获取 Series Matrix，并核对对应 GPL 注释。保留下载日期、原始文件名、平台版本、文件大小及 SHA-256。

- [GSE32323](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32323)
- [GSE74602](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74602)
- [GSE113513](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113513)

从 GDC 的 [TCGA-COAD](https://portal.gdc.cancer.gov/projects/TCGA-COAD) 与 [TCGA-READ](https://portal.gdc.cancer.gov/projects/TCGA-READ) 获取公开的 STAR Counts 和临床信息。记录发布版本、工作流、筛选条件及校验值。按患者与组织类型去重后纳入 624 份原发肿瘤与 51 份正常组织。历史快照版本待核实，若新下载的内容有差异，单独记录并保留历史基准。

## 外部队列

[GSE39582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582) 含 566 份肿瘤与 19 份非肿瘤组织。总生存分析纳入 556 人。第五阶段暂缓外部总生存评价，第六阶段以探索性分析报告。请勿将 566 与 556 作为同一人群的计数。

个人级数据、样本映射和原始临床信息留在本地。请按各数据源的适用条款获取和使用数据。

平台配对和 GDC 来源字段应按本地下载清单核查。GSE32323 与 GSE39582 对应 GPL570，GSE74602 对应 GPL6104，GSE113513 对应 GPL15207。更多依赖见[本地重跑与缓存](reproduction.md)。
