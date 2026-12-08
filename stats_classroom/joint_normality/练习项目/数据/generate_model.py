from pathlib import Path
import numpy as np

out = Path(__file__).resolve().parent / "model.csv"
rng = np.random.default_rng(20261208)
x = rng.standard_normal(2000)
z = rng.standard_normal(2000)
sign = rng.choice([-1, 1], size=2000)
np.savetxt(out, np.column_stack((x, z, sign)), delimiter=",", header="x,z,sign", comments="", fmt="%.17g")
print(f"wrote {out} (n=2000, seed=20261208)")
