"""Draw reusable English-language vector figures from the analysis tables."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FormatStrFormatter

ROOT=Path(__file__).resolve().parents[1]
def table(name):
    with (ROOT/'results'/name).open(newline='') as f:
        return list(csv.DictReader(f))
def save(fig, name):
    folder=ROOT/'figures'
    folder.mkdir(exist_ok=True)
    fig.savefig(folder/f'{name}.svg',metadata={'Date':None})
    fig.savefig(folder/f'{name}.png',dpi=215)
    plt.close(fig)

ink='#142F45'
teal='#007567'
blue='#5979BA'
orange='#BD4A28'
muted='#486071'
plt.rcParams.update({'svg.hashsalt':'sram2026','font.family':'DejaVu Sans','font.size':11,
    'axes.labelcolor':muted,'text.color':ink,'xtick.color':ink,'ytick.color':muted,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
    'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0})

def allocations():
    data=table('designs.csv')
    plans=['shared','independent','balanced']
    labels=['Same dates for all','Independent dates','Balanced date pairs']
    rows=[r for r in data if r['design']==plans[0]]
    x=np.arange(len(rows))
    fig,ax=plt.subplots(figsize=(10.25,4.15))
    fig.subplots_adjust(left=.073,right=.995,top=.795,bottom=.19)
    ax.set_axisbelow(True)
    ax.grid(axis='y',c='#DDE5EA',lw=.8)
    ax.set_yticks(np.arange(0,.51,.1))
    ax.set_ylim(0,.51)
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    for i,d in enumerate(plans):
        y=[float(r['rmse_pp']) for r in data if r['design']==d]
        xp=x+(i-1)*.237
        ax.bar(xp,y,width=.205,color=[orange,blue,teal][i],label=labels[i])
        ix=int(np.argmin(y))
        # Report minima in the table. Only the shared minimum needs extra emphasis.
        if d=='shared':
            ax.text(xp[ix],y[ix]+.012,f'{y[ix]:.3f}',color=orange,
                    ha='center',va='bottom',fontsize=10,fontweight='bold')
    ax.set_xlim(-.53,len(x)-.47)
    ax.set_xticks(x,[r['boards']+' × '+r['dates_per_board'] for r in rows],fontweight='bold')
    ax.set_xlabel('Boards × reads per board',labelpad=9)
    ax.text(0,1.14,'RMSE (pp)',transform=ax.transAxes,weight='bold',va='center')
    ax.legend(loc='center right',bbox_to_anchor=(1.012,1.14),ncol=3,frameon=False,
              handlelength=1.1,handletextpad=.5,columnspacing=1.6,fontsize=10.5)
    save(fig,'allocation')
def calendar():
    times=json.loads((ROOT/'data/audit.json').read_text())['dates']
    x=np.full((9,9),np.nan)
    for r in table('date_pairs.csv'):
        i,j=times.index(r['date_a']),times.index(r['date_b'])
        x[i,j]=x[j,i]=float(r['mean_disagreement_pct'])
    palette=LinearSegmentedColormap.from_list('delta',['#086C66','#CBE7E4','#F6F7F4','#F6D3BF','#B14525'])
    fig,ax=plt.subplots(figsize=(6.3,5.42))
    fig.subplots_adjust(left=.125,right=.986,bottom=.019,top=.902)
    ax.imshow(x,cmap=palette,vmin=3.7,vmax=5.7,aspect='auto')
    for i in range(9):
        for j in range(9):
            d=x[i,j]
            if i==j:
                ax.text(j,i,'–',ha='center',va='center',color='#8B9DA5')
            else:
                ax.text(j,i,f'{d:.2f}',ha='center',va='center',fontsize=10.2,
                        color='white' if d<4.04 or d>5.35 else ink)
    tick=[s[5:].replace('-','/') for s in times]
    ax.set_xticks(range(9),tick,fontsize=9.6,weight='bold')
    ax.set_yticks(range(9),tick,fontsize=9.6,weight='bold')
    ax.xaxis.tick_top()
    for d in np.arange(.5,8.5):
        ax.axhline(d,c='white',lw=1.6)
        ax.axvline(d,c='white',lw=1.6)
    save(fig,'calendar')
if __name__=='__main__':
    allocations()
    calendar()
