"""Render the manuscript Figure 6A-C from the corrected coloc association table."""
import argparse
from pathlib import Path
from PIL import Image
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("statistics", type=Path)
parser.add_argument("output_png", type=Path)
args = parser.parse_args()
stats = pd.read_csv(args.statistics)
if len(stats) == 0 or set(stats["gene_id"]) != {"ENSG00000170961"}:
    raise ValueError("Input must contain corrected HAS2 variant statistics.")
if stats["rsid"].isna().any() or stats["rsid"].duplicated().any():
    raise ValueError("Expected one row per matched variant.")
top = stats["SNP.PP.H4"].idxmax()
width, cut = 3472, 1627
dpi=450
fig=plt.figure(figsize=(width/dpi,cut/dpi),dpi=dpi,facecolor='white')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.linewidth':0.6,'svg.fonttype':'none'})
axA=fig.add_axes((.082,.61,.452,.300))
axB=fig.add_axes((.082,.145,.452,.320))
axC=fig.add_axes((.656,.145,.285,.765))
cax=fig.add_axes((.659,.035,.275,.017))
pos=stats['hg19_position']/1e6
a=-np.log10(stats['P_value_exp'])
b=-np.log10(stats['P_value_out'])
c=stats['SNP.PP.H4']
sort=np.argsort(c.values)
norm=Normalize(0,c.max())
for ax,xx,yy in ((axA,pos,a),(axB,pos,b),(axC,a,b)):
    ax.grid(True,color='#e4e4e4',lw=.42,alpha=.85)
    ax.set_axisbelow(True)
    ax.scatter(xx.iloc[sort],yy.iloc[sort],c=c.iloc[sort],cmap='plasma',norm=norm,s=2.6,lw=0,alpha=.92,clip_on=True)
    ax.scatter(xx.iloc[top],yy.iloc[top],marker='D',c='#faf4c7',s=25,edgecolors='#222222',linewidth=.8,zorder=5)
    ax.annotate(stats.loc[top,'rsid'],(xx.iloc[top],yy.iloc[top]),xytext=(-5,0 if ax!=axB else 3),textcoords='offset points',ha='right',va='center',fontsize=6,fontweight='bold',bbox={'facecolor':'white','edgecolor':'none','alpha':.86,'pad':.8},zorder=6)
    ax.tick_params(labelsize=6.5,pad=2,length=2,width=.55)
    for spine in ax.spines.values(): spine.set_color('#8b8b8b')
    ax.set_ylim(-.14,max(yy)*1.12)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
for ax in [axA,axB]:
    ax.set_xlim(pos.min()-.035,pos.max()+.035)
    ax.set_xticks([122.0,122.5,123.0,123.5])
    ax.axvline(pos.iloc[top],ls=(0,(3,3)),lw=.65,color='#777777',zorder=1)
    ax.set_ylabel(r'$-\log_{10}(P)$',fontsize=7,labelpad=2)
axA.tick_params(labelbottom=False)
axB.set_xlabel('Chromosome 8 position (Mb, GRCh37)',fontsize=7,labelpad=2)
axC.set_xlabel(r'$\mathit{HAS2}$ eQTL $-\log_{10}(P)$',fontsize=7,labelpad=1.2)
axC.set_ylabel(r'FEV1/FVC GWAS $-\log_{10}(P)$',fontsize=7,labelpad=2)
axC.set_xlim(-.12,max(a)*1.07)
axC.xaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
axA.set_title(r'$\mathit{HAS2}$ expression in cultured skin fibroblasts',fontsize=8.3,fontweight='bold',loc='left',pad=2.5)
axB.set_title('FEV1/FVC (GCST007431)',fontsize=8.3,fontweight='bold',loc='left',pad=2.5)
axC.set_title('Regional association statistics',fontsize=8.3,fontweight='bold',loc='left',pad=2.5)
for char,x,y in [('A',.008,.931),('B',.008,.486),('C',.580,.931)]:
    fig.text(x,y,char,fontsize=11,fontweight='bold',va='baseline')
bar=fig.colorbar(ScalarMappable(norm=norm,cmap='plasma'),cax=cax,orientation='horizontal',ticks=[0,.01,.02,.03])
bar.ax.tick_params(labelsize=5.3,pad=1,length=1.5)
cax.text(-.035,.50,'PIP | H4',transform=cax.transAxes,ha='right',va='center',fontsize=6.5)
fig.canvas.draw()
topimg=Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy())
assert abs(topimg.width-width)<=1 and abs(topimg.height-cut)<=1,(topimg.size,width,cut)
canvas = Image.new("RGB", (width, cut), "white")
canvas.paste(topimg, (0, 0))
canvas.save(args.output_png)
plt.close(fig)
