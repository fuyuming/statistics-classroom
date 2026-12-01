# 第11篇第三节：两个情境的P都约为0.06，区间有多宽？
# 差值和标准误的单位均为g/L。仅使用Python标准库。
import csv
from math import erfc, sqrt
from pathlib import Path

# 每行是一种情境；从项目根或code目录均可逐节运行。
data_file = Path("data/hemoglobin_examples.csv")
if not data_file.exists():
    data_file = Path("../data/hemoglobin_examples.csv")
with data_file.open(encoding="utf-8") as source:
    cases = list(csv.DictReader(source))

# erfc(|z|/√2) 给出标准正态分布的双侧尾概率。
print("情境       z       双侧P     区间下限    区间上限    区间宽度")
for case in cases:
    difference = float(case["difference"])
    se = float(case["se"])
    z = difference / se
    p = erfc(abs(z) / sqrt(2))
    lower = difference - 1.96 * se
    upper = difference + 1.96 * se
    width = upper - lower
    print(f"{case['scenario']:>3} {z:9.4f} {p:10.6f} {lower:11.5f} {upper:11.5f} {width:11.5f}")
