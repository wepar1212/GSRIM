"""Render a static scientific figure for the Revision 14 project report."""
import argparse
import csv
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, GRAY, BLUE, AMBER, TEAL = '#152e40', '#486276', '#20589c', '#a64614', '#00786e'


def main(base):
    out=base/'analysis'
    result=json.loads((out/'summary.json').read_text(encoding='utf8'))
    with (out/'depth.csv').open(encoding='utf8') as f:
        rows={(int(d['MeV']),d['view']):d for d in csv.DictReader(f)}
    def series(field,view='all'):
        return np.array([float(rows[i,view][field]) for i in range(6,11)])

    z=[]; peak=[]
    for file in sorted((base/'replay/repeat').glob('optical-*.npz')):
        with np.load(file,allow_pickle=False) as d:
            r,g=d['records'],d['primary_log']
            mask=r[:,0]==0
            z.extend(r[mask,3]*1e-4)
            peak.extend(g[mask,8]*.001)
    z,peak=np.array(z),np.array(peak)
    tail=result['repeat']['fresh_budget']
    if len(z)!=tail['n'] or sum((z<6.44)&(peak>=100))!=tail['shallow_T100']:
        raise ValueError('Unexpected profile')
    plt.rcParams.update({'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#afc2ca','text.color':INK,'axes.labelcolor':GRAY,
                         'xtick.color':GRAY,'ytick.color':GRAY,'legend.frameon':False,
                         'axes.titleweight':'bold','axes.titlepad':12,'axes.titlesize':13,
                         'axes.labelpad':7,'axes.axisbelow':True,'legend.fontsize':9.4,
                         'lines.markersize':6,'lines.linewidth':2})
    fig, axes=plt.subplots(2,2,figsize=(12.8,8.65))
    fig.subplots_adjust(left=.087,right=.97,top=.793,bottom=.158,hspace=.6,wspace=.26)
    fig.text(.06,.954,'GSRIM     /     REVISION 14                                      ION TRANSPORT     •     DIAGNOSTICS',fontsize=9.2,color=TEAL,weight='bold')
    fig.text(.06,.904,'Shallow stops widen the simulated nitrogen profile',fontsize=21,weight='bold')
    fig.text(.06,.866,'¹⁵N in silicon   /   7° incidence   /   solid-local stopping and optical transport   /   unchanged physics',color=GRAY,fontsize=11)
    for ax in axes.flat:
        ax.grid(axis='y',color='#dbe5eb',linewidth=.8)
    ax=axes[0,0]
    ax.set_title('A    Where the 9 MeV ions stop',loc='left')
    ax.axvspan(0,6.44,color=AMBER,alpha=.065)
    ax.axvline(6.44,ls=':',lw=1.6,color=AMBER)
    for a,name,c,ls in [(z,'All implants',BLUE,'-'),(z[peak>=100],'Peak transfer ≥ 100 keV',AMBER,'--')]:
        # Common denominator, so the orange curve is a subdistribution.
        ax.step(np.sort(a),np.arange(1,len(a)+1)/len(z),where='post',label=name,color=c,ls=ls,lw=1.9)
    ax.set(yscale='log',xlim=(0,8),ylim=(1e-5,1.2),xlabel='Depth from original surface (µm)',ylabel='Cumulative share of all implants')
    ax.set_yticks([1e-5,1e-4,.001,.01,.1,1],labels=['0.001%','0.01%','0.1%','1%','10%','100%'])
    ax.legend(loc='upper left',borderaxespad=.6)
    ax.text(6.28,1.8e-5,'6.44 µm',ha='right',fontsize=10,color=AMBER)
    ax.text(.38,.47,f"{tail['shallow_T100']} of {tail['n_shallow']} shallow stops\nhad a transfer ≥ 100 keV",transform=ax.transAxes,ha='center',fontsize=10,color=AMBER)
    ax=axes[0,1]
    ax.set_title('B    Mean depth deficit of shallow implants',loc='left')
    gap=tail['gap']
    labels=['Largest transfer · turn','Largest transfer · energy','Other transfers · energy','Other transfers · turns']
    names=['peak_turn_loss_nm','peak_path_loss_nm','other_path_loss_nm','other_turn_loss_nm']
    for i,(name,label) in enumerate(zip(names,labels)):
        v=gap[name]
        ax.barh(3-i,v,color=TEAL if i<2 else '#86a4ae',height=.38)
        ax.text(0,3-i+.31,label,fontsize=10.1)
        ax.text(v+12,3-i,f'{v:.0f} nm',va='center',weight='bold',fontsize=10)
    ax.grid(False)
    ax.grid(axis='x',color='#dbe5eb',linewidth=.8)
    ax.set(yticks=[],xlim=(0,770),ylim=(-.38,3.78),xlabel='Contribution relative to all implants (nm)')
    ax.spines['left'].set_visible(False)
    for ax,field,ref,tag,title,yl in [(axes[1,0],'sd_nm','ref_width_nm','C','Depth width','Standard deviation (nm)'),
                                       (axes[1,1],'skew','ref_skew','D','Profile asymmetry','Skewness')]:
        ax.set_title(f'{tag}    {title} across five energies',loc='left')
        x=np.arange(6,11)
        if field=='sd_nm':
            ax.fill_between(x,series(field,'floor_minus'),series(field,'floor_plus'),color=TEAL,alpha=.12)
        else:
            ax.axhline(0,color=GRAY,lw=.75)
        ax.plot(x,series(field),'o-',color=BLUE,label='All implants')
        ax.plot(x,series(field,'floor'),'s--',color=TEAL,label='After depth cut')
        ax.plot(x,series(ref),'D',color=AMBER,label='Published fit')
        ax.set(xticks=x,xlabel='Incident energy (MeV)',ylabel=yl)
        ax.legend(loc='lower left',ncol=3,handlelength=1.6,columnspacing=1.2,fontsize=9.2)
    axes[1,0].set_ylim(78,255)
    axes[1,1].set_ylim(-9.8,.95)
    fig.text(.06,.061,'A–B    Eight new seeds. Depth statistics include 79,999 implants and exclude one reflection. The remaining signed depth term is below 0.01 nm.',fontsize=9.6,color=GRAY)
    fig.text(.06,.034,'C–D    Original 20,000 implants per energy. Shading varies the crater depth by its reported uncertainty. Fitted moments from Ahlgren et al. (1995), Tables 1–2.',fontsize=9.4,color=GRAY)
    fig.savefig(out/'profiles.png',dpi=165)
    fig.savefig(out/'profiles.svg',metadata={'Date':None})
    plt.close(fig)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('base',type=Path)
    main(ap.parse_args().base)
