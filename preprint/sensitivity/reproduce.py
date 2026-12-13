from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from itertools import combinations,product
a=Path(__file__).resolve().parent/'inputs'
out=a.parent/'results'
out.mkdir(exist_ok=True)
def read(p):return pd.read_table(a/p)
def save(x,f):x.to_csv(out/(f+'.tsv'),sep='\t',index=False)
s=a
g=read(s/'mouse_consensus_end_counts.tsv').query('end!="middle"')
h=g.groupby(['sample','definition'])[['retained99','bypassed99']].min().min(axis=1).unstack()
print(h.gt(0).value_counts());save(h.reset_index(),'07_mice')
save(read(s/'G3bp2_stratified_sensitivity.tsv'),'07_ends')
d=read(a/'mouse_consensus_end_counts.tsv').query('end!="middle"')
depth=d.assign(dep=d.retained99+d.bypassed99).groupby(['sample','definition']).dep.min().unstack()
assert depth.index.equals(h.index)
save(depth.reset_index(),'07_minimum_depth')
print('opportunity',depth.ge(2).sum())
print(h.gt(0)[depth.min(axis=1)>=2].value_counts())
assert (depth.ge(2) | ~h.gt(0)).all().all()


eligible=depth.index[depth.min(axis=1)>=2]
sub=d[d['sample'].isin(eligible)].copy()
rows=[]
for method in ['fixed_two','matched_depth']:
 for (mouse,end),x in sub.groupby(['sample','end']):
    draw=2 if method=='fixed_two' else (x.retained99+x.bypassed99).min()
    for u in x.itertuples():
        total=u.retained99+u.bypassed99
        p=1-hypergeom.pmf(0,total,u.retained99,draw)-hypergeom.pmf(0,total,u.bypassed99,draw)
        rows.append([method,mouse,end,u.definition,draw,np.clip(p,0,1)])
dt=pd.DataFrame(rows,columns=['rule','mouse','end','definition','draw','p_both'])
assert len(dt)==156
save(dt,'07_depth_match')
print(dt.groupby(['rule','mouse','definition']).p_both.prod().groupby(['rule','definition']).agg(['sum','mean']))
print('13 mice',list(eligible))


from itertools import product
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
teal='#00756F';coral='#B34B21';navy='#16324A';gray='#627484';light='#DDE6EB';plum='#75478A'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.6,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.45,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':1.35,'legend.handletextpad':.45,'legend.columnspacing':1.2})
figs=out
def file(s):return read(out/(s+'.tsv'))
def start(titles,rects=None):
 global fig,axes
 fig=plt.figure(figsize=(7.1,3.16))
 rects=rects or [[.085,.2,.37,.57],[.59,.2,.37,.57]]
 axes=[fig.add_axes(r) for r in rects]
 for j,(ax,t) in enumerate(zip(axes,titles)):
    x=.012 if not j else rects[j-1][0]+rects[j-1][2]+.042
    fig.text(x,.923,chr(j+97),weight='bold',size=12,color=teal)
    fig.text(x+.031,.923,t,weight='bold',size=9.6)
    ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.5)
 return axes
def sub(ax,label,**kw):
 ax.text(0,1.103,label,size=8.1,transform=ax.transAxes,color=gray,**kw)
def end(i):
 for ext in ['pdf','svg']:fig.savefig(figs/(str(i).zfill(2)+'.'+ext))
 fig.savefig(out/(str(i)+'.png'),dpi=122);plt.close(fig)
def horiz(ax):
 ax.grid(False);ax.grid(axis='x',color=light,lw=.5);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
def dots(ax,x,y,c=teal,**kw):ax.scatter(x,y,c=c,edgecolors='white',linewidths=.55,zorder=4,**kw)
def band(ax,vals,y,col):
 ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1)
 dots(ax,vals,np.repeat(y,len(vals)),col,s=15)
a1,a2=start(['End definitions at matched depth','Four splice and end combinations'],[[.09,.21,.35,.56],[.575,.2,.38,.57]])
g=file('07_depth_match').groupby(['rule','mouse','definition']).p_both.prod().groupby(['rule','definition']).sum().unstack()
sub(a1,'Number with all four among 13 eligible animals')
for i,(c,k,sym) in enumerate(zip([teal,plum,coral],['M21','v2','v3'],['o','s','^'])):
 vals=[[9,9,7][i],g.loc['matched_depth'].iloc[i],g.loc['fixed_two'].iloc[i]]
 x=np.arange(3)+.09*(i-1)
 a1.plot(x,vals,color=c,marker=sym,ms=5,label=k)
a1.set(xticks=[0,1,2],xticklabels=['Observed','Matched\nper end','Two per\nend'],xlim=(-.28,2.28),ylim=(0,11.4),yticks=[0,2,4,6,8,10])
a1.legend(ncol=3,loc='upper left',borderaxespad=.15)
v=file('07_mice').set_index('sample').gt(0).sort_values(['PolyASite v3.0','M21 +/-50'],ascending=False)
opp=file('07_minimum_depth').set_index('sample').ge(2).loc[v.index];order=sorted(v.index,key=lambda i:(-int(v.loc[i].iloc[2]),-int(v.loc[i].iloc[0]),-int(opp.loc[i].iloc[2]),-int(opp.loc[i].iloc[0]),i));v=v.loc[order];opp=opp.loc[order]
sub(a2,'48 mice  •  At least two records per end')
a2.axis('off');a2.set(xlim=(0,48),ylim=(-.4,3.2))
for k,(lab,col) in enumerate(zip(['M21 ±50 nt','PolyASite v2','PolyASite v3'],v.columns)):
 y=2.24-k
 a2.text(0,y+.42,lab,weight='bold');a2.text(48,y+.42,f'{v[col].sum()} of {opp[col].sum()} eligible',ha='right')
 for j,x in enumerate(v[col]):a2.add_patch(Rectangle((j,y-.18),.84,.46,fc=teal if x else (plum if opp[col].iloc[j] else light)))
a2.text(0,-.32,'All four',size=8,color=teal,weight='bold');a2.text(10,-.32,'Incomplete',size=8,color=plum,weight='bold');a2.text(25,-.32,'Too few records',size=8,color=gray)
end(7)
