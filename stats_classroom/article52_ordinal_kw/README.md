# 统计课堂52｜四级疗效怎样比较？从构成比到Kruskal–Wallis检验

用254名患者的四级疗效频数表，比较完整构成的Pearson χ²与利用等级次序的Kruskal–Wallis检验。三套脚本分别在R、Python、MATLAB中原生完成计算。

- [下载第52篇练习ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article52_ordinal_kw/%E7%BB%9F%E8%AE%A1%E8%AF%BE%E5%A0%8252_%E6%9C%89%E5%BA%8F%E7%AD%89%E7%BA%A7%E4%B8%8EKW_%E7%BB%83%E4%B9%A0.zip)
- [进入脚本和数据目录](练习项目/)
- [运行说明与预期输出](练习项目/README.md)

完整解压本篇ZIP后，进入“第52篇练习”目录，先读README。

|语言|入口|运行方式|
|---|---|---|
|R|[article52.R](练习项目/article52.R)|打开同目录的统计课堂52.Rproj，从第1节依次运行|
|Python|[article52.py](练习项目/article52.py)|在Spyder将该目录设为工作目录，或整文件运行|
|MATLAB|[article52.m](练习项目/article52.m)|将该目录设为Current Folder，从第1节依次运行|

数据来源：颜艳、王彤《医学统计学》第5版，例8-7、表8-11，p.133。CSV保留三种方案、无效/好转/显效/痊愈四级的原始频数；总人数254，组人数100、80、74。

三套脚本按节解释函数参数、返回字段和索引；第5、6节根据当前P输出整体结论，第7节用数值容差核对改编码结果。

七节练习包括读取频数、按人数展开、共同编秩、H与并列校正、原生KW核对、完整3×4构成χ²，以及改为1/2/5/10编码后的不变性。

本题核对值：KW Hc≈20.45758864、df=2、P≈3.61152869×10⁻⁵；完整构成χ²≈51.47334420、df=6、P≈2.37956262×10⁻⁹。各语言依赖与详细输出见项目内README。
