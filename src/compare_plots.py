"""Generate comparative figures with exact design-based RMSE."""
from plots import table, save, plt, np, ink, muted, teal, orange, blue

def panels():
    data=table('replication_details.csv')
    fig,ax=plt.subplots(figsize=(10.5,3.96))
    fig.subplots_adjust(left=.07,right=.98,top=.81,bottom=.18)
    ax.set_axisbelow(True)
    ax.grid(axis='y',c='#dce4e7',lw=.8)
    ax.set_ylim(.055,.427)
    ax.set_yticks([.1,.2,.3,.4])
    for c,legend,color,marker in [('STM32','STM32 · dates',teal,'o'),('XMC2015','XMC · 2015',blue,'s'),('XMC2016','XMC · 2016',orange,'^')]:
        z=[r for r in data if r['window'] in ('calendar','spread') and r['cohort']==c and r['design']=='balanced']
        x=np.arange(len(z))
        y=np.array([float(r['rmse_pp']) for r in z])
        ax.plot(x,y,marker=marker,markersize=7,color=color,lw=2.5,label=legend)
        i=np.argmin(y)
        ax.scatter(i,y[i],s=190,facecolors='white',edgecolors=color,lw=2,zorder=4)
        ax.scatter(i,y[i],s=40,c=color,zorder=5)
    ax.set_xticks(x,[r['n']+' × '+r['k'] for r in z],fontweight='bold')
    ax.set_xlim(-.23,5.24)
    ax.set_xlabel('Boards × retained readouts per board',labelpad=8)
    ax.text(0,1.14,'RMSE (pp)',transform=ax.transAxes,weight='bold',va='center')
    ax.legend(loc='center right',bbox_to_anchor=(1.012,1.14),ncol=3,frameon=False,
              handlelength=1.6,handletextpad=.55,columnspacing=1.55,fontsize=11)
    save(fig,'cross_panel')
def tradeoff():
    data=table('cost_frontier.csv')
    fig,ax=plt.subplots(figsize=(10.5,3.58))
    fig.subplots_adjust(left=.071,right=.975,top=.815,bottom=.21)
    ax.set_axisbelow(True)
    ax.grid(axis='y',c='#dce4e7',lw=.8)
    ax.set_yticks([.1,.2,.3,.4,.5])
    ax.set_ylim(.06,.54)
    for c,legend,color in [('STM32','STM32',teal),('XMC2015','XMC · 2015',blue),('XMC2016','XMC · 2016',orange)]:
        z=[r for r in data if r['chip']==c]
        x=[float(r['cost_krw'])/1e6 for r in z]
        y=[float(r['rmse_pp']) for r in z]
        ax.step(x+[3],y+[y[-1]],where='post',lw=2,color=color,label=legend)
    ax.set_xlim(.45,2.60)
    ax.set_xlabel('Budget ceiling (million KRW)',labelpad=7)
    ax.text(0,1.14,'RMSE (pp)',transform=ax.transAxes,weight='bold',va='center')
    ax.legend(loc='center right',bbox_to_anchor=(1.012,1.14),ncol=3,frameon=False,fontsize=11)
    save(fig,'cost_frontier')
if __name__=='__main__':
    panels();tradeoff()
