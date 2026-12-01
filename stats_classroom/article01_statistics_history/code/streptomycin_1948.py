"""后来随文章补配的教学复算：MRC 1948 链霉素试验六个月死亡率。"""
from pathlib import Path
import csv

DATA = Path(__file__).resolve().parents[1] / "data" / "mrc_streptomycin_1948.csv"
with DATA.open(newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

s, c = rows
p_s = int(s["patients"])
d_s = int(s["deaths"])
p_c = int(c["patients"])
d_c = int(c["deaths"])
risk_s = d_s / p_s
risk_c = d_c / p_c
risk_difference = risk_c - risk_s
relative_risk = risk_s / risk_c

print(f"streptomycin: {d_s}/{p_s} = {risk_s:.6f} ({risk_s:.1%})")
print(f"bed-rest control: {d_c}/{p_c} = {risk_c:.6f} ({risk_c:.1%})")
print(f"risk difference (control - streptomycin) = {risk_difference:.6f} ({risk_difference:.1%})")
print(f"relative risk (streptomycin/control) = {relative_risk:.6f}")
