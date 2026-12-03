"""第50篇公式与科学图。输入为共享CSV；--output指定图像目录。"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy import stats

parser = argparse.ArgumentParser()
parser.add_argument('--data', type=Path, required=True)
parser.add_argument('--output', type=Path, required=True)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
available_fonts = {item.name for item in font_manager.fontManager.ttflist}
font = next((name for name in ['Arial Unicode MS', 'Noto Sans CJK SC', 'Noto Sans CJK JP', 'Microsoft YaHei', 'SimHei', 'PingFang SC'] if name in available_fonts), 'DejaVu Sans')
plt.rcParams.update({'font.family': font, 'mathtext.fontset': 'stix', 'axes.unicode_minus':False, 'svg.fonttype':'path'})
# 一式可拆成多行，固定宽度和字号，避免长式缩小。
formulas = [['$x_{ij}-\\bar{x}=(x_{ij}-\\bar{x}_i)+(\\bar{x}_i-\\bar{x})$', '$\\mathrm{SS}_{\\mathrm{total}}=\\mathrm{SS}_{\\mathrm{within}}+\\mathrm{SS}_{\\mathrm{between}}$', '$=92+\\frac{200}{3}=\\frac{476}{3}\\approx158.6667$'], ['$s_p^2=\\mathrm{MSE}=\\frac{(n_A-1)s_A^2+(n_B-1)s_B^2}{n_A+n_B-2}$', '$=\\frac{12+80}{10}=9.2$'], ['$\\bar{x}=\\frac{n_A\\bar{x}_A+n_B\\bar{x}_B}{N}$', '$=\\frac{8\\times10+4\\times15}{12}=\\frac{35}{3}$', '$\\mathrm{SS}_{\\mathrm{between}}=8\\left(10-\\frac{35}{3}\\right)^2$', '$+\\ 4\\left(15-\\frac{35}{3}\\right)^2=\\frac{200}{3}$'], ['$F=\\frac{\\mathrm{MS}_{\\mathrm{between}}}{\\mathrm{MSE}}$', '$=\\frac{\\mathrm{SS}_{\\mathrm{between}}/(k-1)}{\\mathrm{SS}_{\\mathrm{within}}/(N-k)}$', '$=\\frac{200/3}{9.2}\\approx7.2464$'], ['$\\bar{x}_A-\\bar{x}=-\\frac{n_B}{N}d$', '$\\bar{x}_B-\\bar{x}=\\frac{n_A}{N}d$'], ['$\\mathrm{SS}_{\\mathrm{between}}$', '$=n_A\\left(-\\frac{n_B}{N}d\\right)^2+n_B\\left(\\frac{n_A}{N}d\\right)^2$', '$=\\frac{n_An_B(n_A+n_B)}{N^2}d^2$', '$=\\frac{n_An_B}{N}d^2=\\frac{d^2}{1/n_A+1/n_B}$'], ['$\\mathrm{SE}_p=\\sqrt{s_p^2\\left(\\frac{1}{n_A}+\\frac{1}{n_B}\\right)}$', '$=\\sqrt{9.2\\left(\\frac{1}{8}+\\frac{1}{4}\\right)}\\approx 1.8574$', '$t_p=\\frac{d}{\\mathrm{SE}_p}=\\frac{5}{1.8574}\\approx 2.6919$'], ['$F_p=\\frac{\\mathrm{SS}_{\\mathrm{between}}/1}{\\mathrm{MSE}}$', '$=\\frac{d^2}{s_p^2(1/n_A+1/n_B)}=t_p^2$'], ['$Z=\\frac{D}{\\sigma\\sqrt{1/n_A+1/n_B}}\\sim N(0,1)$', '$U=\\frac{\\mathrm{SS}_{\\mathrm{within}}}{\\sigma^2}\\sim\\chi^2(\\nu),\\quad Z\\perp U$', '$T=\\frac{Z}{\\sqrt{U/\\nu}}\\sim t(\\nu)$', '$T^2=\\frac{Z^2/1}{U/\\nu}\\sim F(1,\\nu)$'], ['$P\\left(|T|\\geq |t_0|\\right)$', '$=P\\left(T\\leq-|t_0|\\right)+P\\left(T\\geq |t_0|\\right)$', '$=P\\left(T^2\\geq t_0^2\\right)$'], ['$v_A=\\frac{12/7}{8}\\approx0.214286$', '$v_B=\\frac{80/3}{4}\\approx6.666667$'], ['$w_A=\\frac{1}{v_A}\\approx4.6667,\\quad w_B=\\frac{1}{v_B}=0.15$', '$\\bar{x}_w=\\frac{w_A\\bar{x}_A+w_B\\bar{x}_B}{w_A+w_B}$', '$\\approx 10.1557$'], ['$F_W=w_A(\\bar{x}_A-\\bar{x}_w)^2$', '$+\\ w_B(\\bar{x}_B-\\bar{x}_w)^2$', '$=\\frac{w_Aw_B}{w_A+w_B}d^2$', '$=\\frac{d^2}{1/w_A+1/w_B}=\\frac{d^2}{v_A+v_B}$', '$=\\frac{25}{0.214286+6.666667}\\approx3.6332$'], ['$\\mathrm{SE}_W=\\sqrt{v_A+v_B}\\approx2.6232$', '$t_W=\\frac{d}{\\sqrt{v_A+v_B}}\\approx1.9061$', '$F_W=\\frac{d^2}{v_A+v_B}=t_W^2$'], ['$\\frac{(n_i-1)s_i^2}{\\sigma_i^2}\\sim\\chi^2(n_i-1)$', '$E(v_i)=\\tau_i,\\quad \\mathrm{Var}(v_i)=\\frac{2\\tau_i^2}{n_i-1}$', '$E(\\widehat{V})=V=\\tau_A+\\tau_B$', '$\\mathrm{Var}(\\widehat{V})=2\\left(\\frac{\\tau_A^2}{n_A-1}+\\frac{\\tau_B^2}{n_B-1}\\right)$'], ['$\\widehat{\\nu}=\\frac{(v_A+v_B)^2}{v_A^2/(n_A-1)+v_B^2/(n_B-1)}$', '$=\\frac{(0.214286+6.666667)^2}{0.214286^2/7+6.666667^2/3}$', '$\\approx 3.1945$'], ['$\\nu_{W,F}=[\\frac{(1-w_A/W)^2}{n_A-1}$', '$+\\ \\frac{(1-w_B/W)^2}{n_B-1}]^{-1}$', '$=\\frac{(v_A+v_B)^2}{v_A^2/(n_A-1)+v_B^2/(n_B-1)}$']]
for i, lines in enumerate(formulas, 1):
    # 宽1280像素；每个公式都用相同24pt字体，不按长式缩放。
    fig = plt.figure(figsize=(7.1, len(lines)*0.9+0.15), dpi=180, facecolor='white')
    texts=[]
    for j, line in enumerate(lines):
        texts.append(fig.text(.5,1-(j+.6)/(len(lines)+.16),line,fontsize=24,ha='center',va='center',color='#202d3d'))
    fig.canvas.draw()
    for t in texts:
        box=t.get_window_extent()
        if box.x0<10 or box.x1>fig.bbox.width-10:
            raise RuntimeError(f'公式{i}越界: {t.get_text()}')
    fig.savefig(args.output/f'公式{i:02d}.png')
    plt.close(fig)

# 从数据重新计算所有绘图量。
data=pd.read_csv(args.data)
a=data.loc[data.group=='A','seconds'].to_numpy()
b=data.loc[data.group=='B','seconds'].to_numpy()
fig,ax=plt.subplots(figsize=(7.1,4.7),dpi=180,constrained_layout=True)
for pos, values, color in [(0,a,'#007b91'),(1,b,'#d45e00')]:
    ax.scatter(pos+np.linspace(-.12,.12,len(values)),values,s=65,color=color,zorder=3,label='原始读数' if pos==0 else None)
    ax.scatter(pos,values.mean(),marker='D',s=100,color='#182c4c',zorder=4,label='组均数' if pos==0 else None)
ax.set_xticks([0,1],[f'A型（n＝{len(a)}）',f'B型（n＝{len(b)}）'],fontsize=16)
ax.set_ylabel('稳定时间（秒）',fontsize=16)
ax.tick_params(axis='y',labelsize=14)
ax.set_ylim(7,23)
ax.grid(axis='y',alpha=.2)
ax.spines[['top','right']].set_visible(False)
ax.legend(frameon=False,fontsize=13,loc='upper left')
fig.savefig(args.output/'图1.png')
plt.close(fig)

nu=len(a)+len(b)-2
mse=((a-a.mean())**2).sum()+((b-b.mean())**2).sum()
mse/=nu
t=(b.mean()-a.mean())/np.sqrt(mse*(1/len(a)+1/len(b)))
f=t*t
p=2*stats.t.sf(t,nu)
fig,axes=plt.subplots(2,1,figsize=(7.1,7.5),dpi=180,constrained_layout=True)
x=np.linspace(-5.7,5.7,1600)
y=stats.t.pdf(x,nu)
axes[0].plot(x,y,color='#18345c',lw=2)
axes[0].fill_between(x,y,where=np.abs(x)>=t,color='#d56a1a',alpha=.65)
for sign in [-1,1]:
    axes[0].axvline(sign*t,color='#d56a1a',lw=1,ls='--')
axes[0].set_xlabel('t',fontsize=16)
axes[0].set_title('t(10)：左右两尾一起计算',fontsize=17,loc='left',color='#0000f5')
axes[0].text(.98,.85,f'两尾合计 P＝{p:.6f}',transform=axes[0].transAxes,ha='right',fontsize=14)
axes[0].set_xticks([-t,0,t],[f'−{t:.4f}','0',f'{t:.4f}'])
x=np.linspace(.025,23,1800)
y=stats.f.pdf(x,1,nu)
axes[1].plot(x,y,color='#18345c',lw=2)
axes[1].fill_between(x,y,where=x>=f,color='#d56a1a',alpha=.65)
axes[1].axvline(f,color='#d56a1a',lw=1,ls='--')
axes[1].set_xlabel('F',fontsize=16)
axes[1].set_title('F(1,10)：平方后落在同一片右尾',fontsize=17,loc='left',color='#0000f5')
axes[1].text(.98,.85,f'右尾 P＝{stats.f.sf(f,1,nu):.6f}',transform=axes[1].transAxes,ha='right',fontsize=14)
axes[1].set_xticks([0,f,15,23],['0',f'{f:.4f}','15','23'])
axes[1].set_ylim(0,.52)
for ax in axes:
    ax.set_ylabel('概率密度',fontsize=15)
    ax.tick_params(labelsize=13)
    ax.spines[['top','right']].set_visible(False)
fig.savefig(args.output/'图2.png')
plt.close(fig)
print(f'已生成17式、2图；绘图计算 t={t:.12f}, F={f:.12f}, P={p:.12f}。')
