"""Python 中独立复现课程的投影式联合 Shapiro–Wilk 检验。"""
import numpy as np
from scipy.stats import shapiro


def joint_shapiro_wilk(differences):
    """输入为完整的 n 行×p 列差值，每行保留同一人的 p 个差值。

    投影方向的选择与 rstatix::mshapiro_test 相同。不同的是此处
    通过 QR 分解得到投影，避免显式求逆。返回 SciPy 的 statistic 和 pvalue。
    """
    observations = np.asarray(differences, dtype=float)
    if observations.ndim != 2 or not np.isfinite(observations).all():
        raise ValueError("请输入不含缺失和无穷值的二维差值矩阵。")
    count, dimensions = observations.shape
    if not 3 <= count <= 5000 or not 2 <= dimensions < count:
        raise ValueError("需要3至5000行及至少两列，列数须小于行数。")

    # 中心化后，先用一组正交坐标表示原先的变化方向。
    centered = observations - observations.mean(axis=0)
    if np.linalg.matrix_rank(centered) < dimensions:
        raise ValueError("基本差值应提供不同的比较方向，差值表不能有线性冗余列。")
    basis, _ = np.linalg.qr(centered, mode="reduced")

    # 每行平方和与该人离中心的马氏距离平方成正比。
    # argmax 取最大分数的行；把所有人的向量投向这行给出的方向。
    distances = np.sum(basis**2, axis=1)
    furthest = int(np.argmax(distances))
    projected = basis @ basis[furthest]
    return shapiro(projected)
