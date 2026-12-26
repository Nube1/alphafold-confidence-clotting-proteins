"""Figures 1-4 and Supplementary Figure S1. Run after analyse.py, study.py, extended.py, model_selection.py
and burial.py. Needs matplotlib."""
import csv,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':9,'axes.labelsize':9,'axes.titlesize':9,
 'legend.fontsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'legend.frameon':False,'savefig.dpi':400,'axes.titlelocation':'left'})
INK,PC,BC,G1,G2='#1F2A36','#B8461B','#2C6DA4','#4A4A4A','#A6A6A6'
NAME={'FVIII':'Factor VIII','FIX':'Factor IX','VWF':'von Willebrand factor'}
def read(f): return list(csv.DictReader(open(f+'.csv')))
conf,sites,cov,dom=read('confidence'),read('sites'),read('pdb_observed'),read('domains')
def spans(m):
    d=np.diff(np.r_[0,m.astype(int),0]); return list(zip(np.flatnonzero(d==1)+1,np.flatnonzero(d==-1)))
def letter(ax,l,dx=-.12,dy=1.04): ax.text(dx,dy,l,transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom')
SHORT={'Signal':'S','a1 linker':'a1','a2 linker':'a2','Propeptide':'Pro','Activation peptide':'AP','Peptidase S1':'Peptidase','Unassigned':''}
def figure1():
    fig,axs=plt.subplots(3,1,figsize=(7.0,7.9)); fig.subplots_adjust(left=.115,right=.985,top=.975,bottom=.06,hspace=.34)
    for ax,n,l in zip(axs,NAME,'abc'):
        r=[q for q in conf if q['protein']==n]; x=np.arange(1,len(r)+1); s=np.array([float(q['score']) for q in r]); N=len(x)
        if n=='VWF':
            ax.fill_between(x,[float(q['min']) for q in r],[float(q['max']) for q in r],color='#C9D3DC',lw=0)
            k=np.array([int(q['models']) for q in r])
            for lo,hi,sh in ((1,2,'#F0F0F0'),(3,5,'#C9D3DC'),(6,7,'#8FA3B5')):
                m=(k>=lo)&(k<=hi)
                for a,b in spans(m): ax.add_patch(Rectangle((a-.5,-6.5),b-a+1,5,fc=sh,ec='#6E7780',lw=.3))
            for xx,t in ((.02,'1–2'),(.20,'3–5'),(.47,'6–7'),(.80,'3–5')):
                ax.text(xx*N,-4,t,fontsize=5.5,ha='center',va='center',color='#2B3A47')
        ax.axhline(70,color='#BBBBBB',lw=.6,ls=(0,(4,3)),zorder=0); ax.plot(x,s,color=INK,lw=.7)
        prim=np.array([q['experimental_match']=='1' for q in r]); M=np.zeros(N,bool)
        for c in cov:
            if c['protein']==n and not(c['resolution'] and float(c['resolution'])>5): M[int(c['start'])-1:int(c['end'])]=True
        for y,m,c in ((-13,prim,G1),(-24,M,G2)):
            for a,b in spans(m): ax.add_patch(Rectangle((a-.5,y-3.5),b-a+1,7,fc=c,ec='none'))
        for y,k,c,mk in ((-36,'P',PC,'|'),(-47,'B',BC,'|')):
            p=[int(q['position']) for q in sites if q['protein']==n and q['category']==k]; ax.plot(p,[y]*len(p),mk,color=c,ms=6,mew=.8)
        for q in dom:
            if q['protein']!=n or q['region']=='Unassigned': continue
            a,b=int(q['start']),int(q['end']); f=q['folded']=='1'
            ax.add_patch(Rectangle((a-.5,104),b-a+1,11,fc='#E3E8ED' if f else 'white',ec='#6E7780',lw=.5,hatch=None if f else '//////' if b-a>25 else None,alpha=1))
            t=SHORT.get(q['region'],q['region']); 
            if n=='VWF': t={'D-type 1':'D1','D-type 2':'D2','D-type 3':'D3','D-type 4':'D4','C-type 1':'C','C-type 2':'C','C-type 3':'C','CTCK':'CK'}.get(t,t if t.startswith('A') else '')
            w=(b-a)/N
            if t and (w>.028 or t in('C','CK')): ax.text((a+b)/2,109.3,t,ha='center',va='center',fontsize=7,bbox=None if f else dict(fc='white',ec='none',pad=.6))
        ax.set_ylim(-53,117); ax.set_xlim(-N*.004,N*1.004); ax.spines['left'].set_bounds(0,100)
        ticks=[0,50,70,90,-13,-24,-36,-47]; names=['0','50','70','90','Primary entry','Any PDB entry','P sites','B sites']
        if n=='VWF': ticks.insert(4,-4); names.insert(4,'Fragments')
        ax.set_yticks(ticks); ax.set_yticklabels(names)
        for t,c in zip(ax.get_yticklabels()[4:],(('#6E7780',G1,'#666666',PC,BC) if n=='VWF' else (G1,'#666666',PC,BC))): t.set_color(c)
        ax.tick_params(axis='y',length=2); ax.set_title(f'{NAME[n]} ({N:,} residues)',pad=5); letter(ax,l,-.12,1.02)
        ax.set_ylabel('pLDDT',y=.62,labelpad=-6)
    axs[-1].set_xlabel('Position in the UniProt precursor sequence, numbered from the initiator methionine')
    return fig
def figure2():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(7.0,2.95),gridspec_kw=dict(width_ratios=[1.5,1,1])); fig.subplots_adjust(left=.07,right=.965,top=.86,bottom=.27,wspace=.45)
    o=read('outliers'); p=np.array([int(q['position']) for q in o]); d=np.array([float(q['distance']) for q in o]); s=np.array([float(q['pLDDT']) for q in o])
    lo=s<50; a.plot(p[~lo],d[~lo],'o',ms=2.2,color=G2,mew=0,label='pLDDT 50 or higher'); a.plot(p[lo],d[lo],'^',ms=3.4,color=PC,mew=0,label='pLDDT below 50')
    a.axhline(10,color='#888888',lw=.6,ls=(0,(4,3))); a.set_ylim(-1,max(d)*1.30); a.set_xlabel('FVIII heavy-chain position'); a.set_ylabel('Distance to 2R7E (Å)'); a.legend(loc='upper left',handletextpad=.1,borderaxespad=0)
    a.set_title('Most outliers have low pLDDT'); letter(a,'a',-.16)
    bins=read('confidence_bins'); lab=['<50','50–70','70–90','≥90']; order=['0-50','50-70','70-90','90-100']
    counts={}
    for nm,col,mk,ls,t in (('AF FVIII / 2R7E',INK,'o','-','FVIII'),('AF FIX / 1RFN',BC,'s','--','FIX')):
        r={q['bin']:q for q in bins if q['comparison']==nm}
        counts[t]=[int(r[k]['N']) for k in order]
        b.plot(range(4),[float(r[k]['mean_lddt']) for k in order],mk+ls,color=col,ms=4.5,lw=1.2,label=t)
        c.plot(range(4),[float(r[k]['rmsd_contribution_percent']) for k in order],mk+ls,color=col,ms=4.5,lw=1.2,label=t)
    tick=[f"{l}\n{counts['FVIII'][i]}\n{counts['FIX'][i]}" for i,l in enumerate(lab)]
    for ax in (b,c):
        ax.set_xticks(range(4)); ax.set_xticklabels(tick,fontsize=6.5); ax.set_xlim(-.25,3.25)
        ax.set_xlabel('pLDDT band, with residues compared\n(FVIII above, FIX below)',fontsize=7.5)
        ax.text(-.22,-.145,'n',transform=ax.transAxes,fontsize=6.5,color=G1,ha='right')
    b.set_ylim(.35,1.02); b.set_ylabel('Mean Cα lDDT'); b.set_title('Agreement rises with pLDDT'); b.legend(loc='lower right')
    c.set_ylim(-3,90); c.set_ylabel('Share of squared deviation (%)',labelpad=2); c.set_title('Low pLDDT holds the error'); c.legend(loc='upper right'); letter(b,'b',-.3); letter(c,'c',-.3)
    return fig
def figure3():
    rng=np.random.default_rng(1); fig=plt.figure(figsize=(7.0,5.3)); gs=fig.add_gridspec(2,3,left=.085,right=.985,top=.93,bottom=.1,hspace=.62,wspace=.16,height_ratios=[1,.95])
    for k,n in enumerate(NAME):
        ax=fig.add_subplot(gs[0,k]); t=[]
        for i,(g,cat) in enumerate((('1','P'),('1','B'),('0','P'),('0','B'))):
            v=np.array([float(q['pLDDT']) for q in sites if q['protein']==n and q['category']==cat and q['primary']==g]); x=i+(i>1)*.35
            ax.plot(x+rng.uniform(-.24,.24,len(v)),v,'o' if cat=='P' else 'D',ms=2.6,color=PC if cat=='P' else BC,alpha=.5,mew=0); ax.plot([x-.32,x+.32],[v.mean()]*2,color='black',lw=1.6)
            t.append((x,f'{cat}\n{len(v)}'))
        ax.set_xticks([q[0] for q in t]); ax.set_xticklabels([q[1] for q in t],fontsize=7); ax.set_ylim(15,102); ax.set_title(NAME[n],pad=5)
        for xx,w in ((.5,'inside'),(2.85,'outside')): ax.text(xx,-.265,w,transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=8)
        if k: ax.set_yticklabels([])
        else: ax.set_ylabel('pLDDT at annotated site'); letter(ax,'a',-.25)
    D=[q for q in read('component_ranges') if q['rule']=='main']; S=['primary entry','any PDB entry','folded domain']
    for k,n in enumerate(NAME):
        ax=fig.add_subplot(gs[1,k]); 
        for i,s in enumerate(S):
            r=next(q for q in D if q['protein']==n and q['division']==s); y=2-i
            for key,a,dy,c,m in (('composition_points','comp',.14,G1,'s'),('within_points','within',-.14,'#7A3E9D','o')):
                ax.plot([float(r[a+'_low']),float(r[a+'_high'])],[y+dy]*2,color=c,lw=1.3); ax.plot(float(r[key]),y+dy,m,color=c,ms=4.5,label={'composition_points':'Composition','within_points':'Within strata'}[key] if i==0 else None)
            if r['stratum_support']=='unsupported': ax.text(-5.4,y,'*',fontsize=10,color=G1,va='center',ha='left')
        g=float(r['total_points']); ax.axvline(g,color=PC,lw=.8,ls=(0,(4,3))); ax.axvline(0,color='#888888',lw=.6)
        ax.set_xlim(-6,50); ax.set_ylim(-.5,2.95); ax.set_yticks([2,1,0]); ax.set_yticklabels(['Primary\nentry','Any PDB\nentry','Folded\ndomain'] if k==0 else [])
        ax.text(g+1.0 if n!='FVIII' else g-1.0,2.72,f'total {g:.1f}',fontsize=8,color=PC,ha='left' if n!='FVIII' else 'right',va='center')
        ax.set_xlabel('Contribution to P − B (points)' if k==1 else ''); ax.set_title(NAME[n],pad=5)
        if k==0: letter(ax,'b',-.25)
        if k==2: ax.legend(loc='lower right',handlelength=1.2,bbox_to_anchor=(1.02,-.02))
    return fig
FIG={'Figure_1':figure1,'Figure_2':figure2,'Figure_3':figure3}

def figure4():
    """Posterior model weights as annotated sites accumulate (model_selection.py)."""
    q=read('prequential'); fig,axs=plt.subplots(1,3,figsize=(7.0,2.8),sharey=True); fig.subplots_adjust(left=.085,right=.99,top=.88,bottom=.3,wspace=.08)
    sty={'null':('Intercept only',G2,':'),'region':('Region',BC,'--'),'pLDDT':('pLDDT',PC,'-.'),'both':('Region + pLDDT',INK,'-')}
    for k,(ax,n) in enumerate(zip(axs,NAME)):
        for m,(lab,c,ls) in sty.items():
            r=[x for x in q if x['protein']==n and x['model']==m]; t=[int(x['sites']) for x in r]
            ax.fill_between(t,[float(x['q25']) for x in r],[float(x['q75']) for x in r],color=c,alpha=.15,lw=0)
            ax.plot(t,[float(x['median_weight']) for x in r],ls,color=c,lw=1.3,label=lab)
        ax.set_xlim(0,max(t)); ax.set_ylim(-.02,1.02); ax.set_title(NAME[n],pad=4); ax.set_xlabel('Annotated sites seen' if k==1 else '')
        if k==0: ax.set_ylabel('Posterior model probability\n(equal priors)')
    h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=4,handlelength=2.4,bbox_to_anchor=(.53,-.01))
    return fig
FIG['Figure_4']=figure4

def figure_s1():
    """Burial and packing density from the reference models against crystal structures (burial.py)."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    q=read('burial_agreement'); order=['0-50','50-70','70-90','90-100']; lab=['<50','50–70','70–90','≥90']
    fig,axs=plt.subplots(1,2,figsize=(7.0,3.0),sharey=True); fig.subplots_adjust(left=.10,right=.99,top=.90,bottom=.27,wspace=.07)
    for ax,(n,x1,x2),l in zip(axs,(('FVIII','2R7E','3CDZ'),('FIX','1RFN','3LC3')),'ab'):
        ref=[r for r in q if r['comparison']==f'{x1} / {x2}'][0]
        ax.axhspan(float(ref['rsa_low']),float(ref['rsa_high']),color='#DDDDDD',lw=0,zorder=0); ax.axhline(float(ref['spearman_rsa']),color=G1,lw=.9,ls=(0,(4,3)),zorder=1)
        ax.text(-.52,float(ref['rsa_low'])-.03,f'{x1} and {x2}',fontsize=7,color=G1,va='top'); ax.axhline(0,color='#BBBBBB',lw=.6,ls=':',zorder=0)
        for j,b in enumerate(order):
            r=[t for t in q if t['comparison']==f'AF {n} / {x1}' and t['band']==b]
            if not r: ax.text(j,.5,'fewer than\n20 residues\nin the crystal',ha='center',va='center',fontsize=7,color=G1); continue
            r=r[0]
            for dx,k,mk,fc in ((-.12,'rsa','o',INK),(.12,'packing','s','white')):
                ax.plot([j+dx,j+dx],[float(r[k+'_low']),float(r[k+'_high'])],color=INK,lw=1.0,zorder=2)
                ax.plot([j+dx],[float(r['spearman_'+k])],mk,ms=5,mfc=fc,mec=INK,mew=1.0,zorder=3)
            ax.text(j,-.40,f"n = {r['N']}",ha='center',va='center',fontsize=7,color=G1)
        ax.set_xticks(range(4)); ax.set_xticklabels(lab); ax.set_xlim(-.6,3.6); ax.set_ylim(-.48,1.02); ax.set_title(f'{NAME[n]}: model against {x1}')
        letter(ax,l,-.06 if l=='b' else -.13)
    axs[0].set_ylabel('Spearman correlation,\nmodel against crystal'); fig.supxlabel('pLDDT band',fontsize=9,y=.135)
    fig.legend(handles=[Line2D([],[],marker='o',ls='',ms=5,mfc=INK,mec=INK,label='Burial (relative solvent accessibility)'),
                        Line2D([],[],marker='s',ls='',ms=5,mfc='white',mec=INK,mew=1.0,label='Packing density'),
                        Line2D([],[],color=G1,lw=.9,ls=(0,(4,3)),label='Two crystal structures, burial'),Patch(color='#DDDDDD',label='95% range')],
               loc='lower center',ncol=4,bbox_to_anchor=(.545,0),fontsize=7.5,handletextpad=.5,columnspacing=1.4)
    return fig
FIG['Figure_S1']=figure_s1

if __name__=='__main__':
    for k,f in FIG.items(): g=f(); g.savefig(k+'.png'); plt.close(g)
