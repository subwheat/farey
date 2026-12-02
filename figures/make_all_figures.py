#!/usr/bin/env python3
"""Seven vector figures, generated from certified records and exact constructions.
No sampling of feasibility or interpolation of a limiting law is performed.
"""
from pathlib import Path
from fractions import Fraction
from collections import defaultdict,deque
from itertools import chain,repeat
import json,math,re,sys
from style import configure,save,plt
import numpy as np
from matplotlib.patches import Polygon,Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator,FuncFormatter
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'
configure()
def load(p):return json.loads((DATA/p).read_text())
def panel(ax,letter,title):ax.set_title(f'({letter}) {title}',loc='left',pad=5)
def norm(v):p,q=v;return p*p-p*q+q*q
def angle(v):p,q=v;return 2*math.atan2(math.sqrt(3)*q,2*p-q)
def point(a):return np.array([math.sin(a-math.pi/6),math.cos(a-math.pi/6)])
def arc(a,b):
    lo,hi=sorted([angle(a),angle(b)]);mid=(lo+hi)/2-math.pi/6;d=(hi-lo)/2;r=math.tan(d);c=1/math.cos(d)
    beta=np.linspace(-math.pi/2+d,math.pi/2-d,65)
    x=r*np.sin(beta);y=c-r*np.cos(beta)
    xy=np.column_stack([x*math.cos(mid)+y*math.sin(mid),-x*math.sin(mid)+y*math.cos(mid)])
    return xy if angle(a)<angle(b) else xy[::-1]
def facepoly(f):return np.concatenate([arc(f[0],f[1])[:-1],arc(f[1],f[2])[:-1],arc(f[2],f[0])])
def centroid(poly):
    p=poly;q=np.roll(p,-1,axis=0);cross=p[:,0]*q[:,1]-q[:,0]*p[:,1];return ((p+q)*cross[:,None]).sum(axis=0)/(3*cross.sum())
def fig1():
    M=291;theta=math.pi/6;h=math.pi/24
    # Certify membership and purity using the original outward interval primitives.
    sys.path.insert(0,str(ROOT/'src/archive/laser'))
    import controle_intervalles_v3 as iv
    v1=iv.v1;pi=v1.constants()[0];tl=v1.tan_interval(pi.over(16));tr=v1.tan_interval(pi.scale(5).over(48));tc=v1.tan_interval(pi.over(12));bounds=iv.slope(tr),iv.slope(tl);xc=iv.slope(tc)
    # angle window 22.5--37.5 degrees: half-angle pi/16 to 5pi/48.
    stack=[((1,0),(2,1))];faces=[]
    while stack:
        a,b=stack.pop();m=(a[0]+b[0],a[1]+b[1])
        if norm(m)<=M:faces.append((a,m,b));stack.extend([(a,m),(m,b)])
    def inside(v):return v1.cmp_slope(v,bounds[0])>0 and v1.cmp_slope(v,bounds[1])<0
    kept=[f for f in faces if all(map(inside,f))];assert len(kept)==7
    path=[((4,1),(19,5),(15,4)),((4,1),(15,4),(11,3)),((4,1),(11,3),(7,2)),((11,3),(18,5),(7,2))]
    assert all(f in kept for f in path) and all(len(set(a)&set(b))==2 for a,b in zip(path,path[1:]))
    assert all(v1.cmp_slope(v,xc)>0 for v in path[0]) and all(v1.cmp_slope(v,xc)<0 for v in path[-1])
    assert all({v1.cmp_slope(v,xc) for v in f}=={-1,1} for f in path[1:-1])
    fig,axs=plt.subplots(1,2,figsize=(6.55,3.15),gridspec_kw={'width_ratios':[1,1.35]},layout='constrained')
    for ax in axs:
        ax.set_aspect('equal'); ax.axis('off');a=np.linspace(-math.pi/6,math.pi/6,300);ax.plot(np.sin(a),np.cos(a),color='black',lw=1)
        for deg in (-30,-7.5,0,7.5,30):
            a=math.radians(deg);ax.plot([0,math.sin(a)],[0,math.cos(a)],color='.38' if abs(deg)<=7.5 else '.68',ls='--' if deg==0 else ':',lw=.8,zorder=1)
        seen=set()
        for f in faces:
            for a,b in zip(f,f[1:]+f[:1]):
                k=tuple(sorted((a,b)))
                if k not in seen:
                    p=arc(a,b);ax.plot(*p.T,color='.74',lw=.48,zorder=2);seen.add(k)
        for f in kept:ax.add_patch(Polygon(facepoly(f),closed=True,facecolor='.93',edgecolor='.57',lw=.55,zorder=3))
        for i,f in enumerate(path):
            poly=facepoly(f);ax.add_patch(Polygon(poly,closed=True,facecolor=['.62','.83','.83','.62'][i],edgecolor='.12',lw=.8,hatch=['////',None,None,'\\\\\\\\'][i],zorder=4))
        centers=[centroid(facepoly(f)) for f in path];
        for i,(a,b) in enumerate(zip(path,path[1:])):
            edge=tuple(set(a)&set(b));mid=arc(*edge)[32];pts=np.vstack([centers[i],mid,centers[i+1]])
            ax.plot(*pts.T,color='black',lw=1.05,ls='--',zorder=5)
        ax.scatter(*np.array(centers).T,c='black',s=9,zorder=6)
    ax=axs[0];ax.set_xlim(-.54,.54);ax.set_ylim(-.03,1.16);panel(ax,'a','Height-truncated sector')
    ax.text(.045,.14,r'$\theta$',ha='center',fontsize=9);ax.annotate(r'$\theta-h$',xy=point(theta-h),xytext=(-.28,1.09),arrowprops={'arrowstyle':'-','lw':.65},ha='center');ax.annotate(r'$\theta+h$',xy=point(theta+h),xytext=(.28,1.09),arrowprops={'arrowstyle':'-','lw':.65},ha='center')
    ax.text(0,-.015,r'$M=291,\ \theta=30^\circ,\ h=7.5^\circ$',ha='center',va='top',fontsize=8)
    ax=axs[1];panel(ax,'b','Full-edge crossing (detail)');ax.set_xlim(-.055,.052);ax.set_ylim(.965,1.019)
    # Direct labels with fixed positions in the zoom, avoiding overlapping tiny faces.
    for v,y,xoff in [((4,1),1.010,-.006),((19,5),1.013,-.012),((15,4),1.016,-.004),((11,3),1.013,.009),((18,5),1.009,.013),((7,2),1.006,.003)]:
        p=point(angle(v));ax.annotate(f'{v[0]}/{v[1]}',xy=p,xytext=(p[0]+xoff,y),arrowprops={'arrowstyle':'-','lw':.45,'color':'.2'},fontsize=7.3,ha='center',va='bottom')
    ax.legend(handles=[Patch(facecolor='.62',edgecolor='.12',hatch='////',label='Pure left'),Patch(facecolor='.83',edgecolor='.12',label='Mixed'),Patch(facecolor='.62',edgecolor='.12',hatch='\\\\\\\\',label='Pure right'),Line2D([0],[0],ls='--',color='black',marker='o',ms=3,label='Dual path')],loc='lower center',bbox_to_anchor=(.5,-.33),ncol=2,columnspacing=.8,handlelength=1.7)
    save(fig,'fig1_sector')
def fig2():
    txt=(DATA/'static/resultats_statiques.txt').read_text();rows=[]
    for l in txt.splitlines():
        m=re.match(r'10e° R(\d+) M=(\d+).* bit=(\d)',l)
        if m:rows.append(tuple(map(int,m.groups())))
    assert len(rows)==60
    ks=np.array([k for k,M,b in rows]); costs=np.array([M/(100*2**(k-1)) for k,M,b in rows]);bits=np.array([b for k,M,b in rows]);sl=(ks>=25)&(ks<=46)
    fig,ax=plt.subplots(figsize=(6.35,3.0),layout='constrained');ax.set_yscale('log');ax.axhspan(.035,1,color='.95');ax.axhline(1,color='black',lw=.8,ls=':');ax.plot(ks[sl],costs[sl],'-',color='.15',label='Observed required cost');ax.scatter(ks[sl & (bits==0)],costs[sl & (bits==0)],s=20,facecolors='black',edgecolors='black',zorder=3);ax.scatter(ks[sl & (bits==1)],costs[sl & (bits==1)],s=20,facecolors='white',edgecolors='black',zorder=3)
    n=np.arange(30,44);c=27202084961061/(100.*2.**(n-1));ax.plot(n,c,'--',color='.42',label='First plateau continued');ax.scatter([39],[c[9]],marker='x',color='.25',s=36,zorder=4);ax.annotate(r'Counterfactual $R_{39}$',(39,c[9]),(35,.12),arrowprops={'arrowstyle':'->','lw':.7},fontsize=8)
    y43=costs[list(ks).index(43)];ax.annotate(r'Reopens $R_{43}$',(43,y43),(43,5),ha='center',arrowprops={'arrowstyle':'->','lw':.7},fontsize=8)
    ax.annotate('13 closed levels',xy=(36,720),xytext=(36,900),ha='center',fontsize=8);ax.plot([30,42],[720,720],color='.25',lw=.8);ax.plot([30,30],[630,720],color='.25',lw=.8);ax.plot([42,42],[630,720],color='.25',lw=.8)
    ax.text(31.2,390,r'$N=27\,202\,084\,961\,061$',fontsize=7.7);ax.text(37.8,64,r'$N=417\,616\,144\,293\,541$',fontsize=7.7);ax.set(xlim=(24.5,46.6),ylim=(.045,1500),xlabel='Dyadic level $k$',ylabel=r'$U_k/B_0$');ax.set_xticks([25,30,34,38,39,42,43,46]);ax.legend(loc='lower left');save(fig,'fig2_blackout')
def fig3():
    bands=load('laser/v3_bandes.json')['resultats'];fig,axs=plt.subplots(2,2,figsize=(6.4,4.0),layout='constrained');names=['Noble','Argent','Cristal','Bronze'];eng=['Noble (1)','Silver (2)','Crystal (1, 2)','Bronze (3)']
    for ax,key,title,letter in zip(axs.flat,names,eng,'abcd'):
        stages=bands[key]['phases_actives_coins'];start=0.;ax.set_yscale('log');ax.axhline(30,color='.3',ls=':',lw=.9);ax.axhspan(5,30,color='.95',zorder=0)
        for i,(lo,hi) in enumerate(stages):
            length=math.log(hi/lo);x=np.linspace(start,start+length,80);y=hi*np.exp(-(x-start));ax.plot(x,y,color='black',lw=1.5);ax.scatter([start,start+length],[hi,lo],facecolors=['white','black'],edgecolors='black',s=15,zorder=3)
            if i+1<len(stages):ax.plot([start+length]*2,[lo,stages[i+1][1]],ls=':',color='.55',lw=.8)
            if key=='Bronze':ax.text(start+length/2,5.6,f'{length:.3f}',ha='center',fontsize=7)
            start+=length
        ax.set(xlim=(-.05,start+.06),ylim=(5,104));ax.set_yticks([10,30,90],labels=['10','30','90']);ax.set_xticks([0,start],labels=['0',f'{start:.3f}']);panel(ax,letter,title);ax.text(.98,.94,f"open {100*bands[key]['taux_dyadiques_par_budget_normalise']['30']:.2f}%",transform=ax.transAxes,ha='right',va='top',fontsize=7.6)
        ax.set_ylabel('Reduced cost');ax.set_xlabel('Logarithmic refinement')
    save(fig,'fig3_periodic')
def fig4():
    sys.path.insert(0,str(ROOT/'src/archive/line'));from ligne1d_banc import Centre
    rec=load('line/fente_t14.json');x=Centre(chain([0],repeat(1,8),[59],repeat(1)))
    while x.hi-x.lo>Fraction(1,10**24):x.refine()
    xc=(x.lo+x.hi)/2;h=Fraction(rec['h']);fig,ax=plt.subplots(figsize=(6.45,2.4),layout='constrained');ax.axvspan(-1,0,color='.95');ax.axvspan(0,1,color='.985');ax.axvline(0,color='.25',ls='--',lw=.8)
    for y,terrain in zip([1,0],rec['terrains']):
        vs=sorted(Fraction(v) for v in terrain['sommets']);pos=[float((v-xc)/h) for v in vs];ax.hlines(y,-1,1,color='.75',lw=.6);ax.plot(pos,[y]*len(pos),'-o',color='black',ms=4.5)
        if y:
            for i,(p,v) in enumerate(zip(pos,vs)):ax.annotate(str(v),(p,y),(p,1.23+(i%2)*.15),fontsize=7,ha='center',arrowprops={'arrowstyle':'-','lw':.45})
        else:
            for p,v in zip(pos,vs):ax.text(p,-.16,str(v.numerator*(rec['S']//v.denominator)),ha='center',fontsize=7)
    ax.text(-.98,1.4,'Closed: 0 left, 3 right',fontsize=8,ha='left');ax.text(-.98,.40,'Open: 3 left, 3 right',fontsize=8,ha='left');ax.text(.98,-.40,r'Grid indices over $996022$',ha='right',fontsize=7.3);ax.set_yticks([1,0],['Farey','Equal count']);ax.set_xticks([-1,-.5,0,.5,1]);ax.set(xlim=(-1.025,1.025),ylim=(-.50,1.58),xlabel=r'Position relative to centre, $(v-x)/h$');ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0);save(fig,'fig4_matched')
def fig5():
    local=load('lamp/certificat_active_lamp_v2.json');f=local['fan_trap_diagnostic'];gel=load('lamp/resultats_gel_active_v2.json')['results'];b=load('laser/balayage_budget_v3.json')['budgets'];fig=plt.figure(figsize=(6.55,6.0),layout='constrained');gs=fig.add_gridspec(3,1,height_ratios=[1.05,1,1.12]);ax=fig.add_subplot(gs[0]);ax2=ax.twinx();x=[r['dist_in_h'] for r in f];ax.plot(x,[r['F'] for r in f],'-o',color='.12',ms=3,label='$F$');ax.plot(x,[r['max_tri_deg'] for r in f],'--s',color='.4',ms=3,label='$D$');ax2.plot(x,[r['F_over_deg'] for r in f],':^',color='.2',ms=3,label='$F/D$');ax.axvline(0,color='.65',lw=.6);ax2.spines['right'].set_visible(True);ax2.set_ylabel('$F/D$');ax.set_ylabel('Faces / incidence');ax.set_xlabel(r'Offset from $3/1$ in units of $h$');ax.set_xticks(x[::2]);ax.set_xticklabels([f'{v:.2f}' for v in x[::2]]);ax.set_ylim(0,18);ax2.set_ylim(0,3.1)
    for v,r in zip(x,f):ax.scatter(v,16.3,marker='o',s=14,facecolor='black' if r['crossing'] else 'white',edgecolor='black',lw=.6)
    ax.text(-1.32,17,'Crossing bit: filled = open',fontsize=7.6);ax.legend(handles=ax.lines[:2]+ax2.lines[:1],loc='lower center',ncol=3,fontsize=7.4);panel(ax,'a','Cusp profile')
    ax=fig.add_subplot(gs[1]);t=list(range(21,38));ax.plot(t,gel['cross_and_F_over_deg']['open_counts_by_t'],'-o',ms=3,color='black',label='Combined grid');ax.plot(t,gel['passive']['open_counts_by_t'],'--s',ms=3,color='.45',label='Passive');ax.axvline(21,color='.6',ls=':');ax.set(xlim=(20.7,37.3),ylim=(0,160),ylabel='Open / 150',xlabel='Frozen level $t$');ax.set_xticks([21,22,25,29,33,37]);ax.legend(loc='upper right');panel(ax,'b','Freeze at the last controlled level')
    ax=fig.add_subplot(gs[2]);ax2=ax.twinx();x=[r['budget_en_unites_sqrt3'] for r in b];ones=[100*r['uns']/r['chiffres_hors_a0'] for r in b];g=[r['G'] for r in b];ax.scatter(x,ones,marker='o',facecolors='white',edgecolors='black',s=30,label='Ones (%)');ax2.scatter(x,g,marker='s',color='.3',s=22,label='Geometric mean');ax2.spines['right'].set_visible(True);ax2.set_ylabel('Geometric mean');ax.set(xlim=(9,58),ylim=(30,89),ylabel='Ones (%)',xlabel='Realized reduced budget $B$');ax2.set_ylim(1.05,2.0)
    for i,(v,p,r) in enumerate(zip(x,ones,b)):ax.annotate(str(r['chiffres_hors_a0']),(v,p),xytext=(0,-6 if i==0 else 6),textcoords='offset points',ha='center',va='top' if i==0 else 'baseline',fontsize=7)
    ax.legend(handles=[Line2D([],[],marker='o',ls='',color='black',mfc='white',label='Ones (labels: $N_d$)'),Line2D([],[],marker='s',ls='',color='.3',label='Geometric mean')],loc='lower center',ncol=2,fontsize=7.5);panel(ax,'c','Nine measured budgets (no interpolation)');save(fig,'fig5_lamp')
def fig6():
    x=load('laser/controle_laser_apparie_v3.json')['modes'];keys=['W1','W2','W3','hybride'];peaks=np.array([[max(r['costs'][12:]) for r in x[k]['trajectoires']] for k in keys]);assert (peaks[2]<peaks[1]).sum()==30;assert ((peaks[1]<peaks[0]).sum(),(peaks[1]==peaks[0]).sum(),(peaks[1]>peaks[0]).sum())==(13,2,15)
    fig,ax=plt.subplots(figsize=(6.4,3.4),layout='constrained');ax.set_yscale('log');ax.axhline(40.5,ls=':',color='black',lw=1.1,label='Budget 40.5');
    for ys in peaks.T:ax.plot(range(4),ys,'-o',ms=2,lw=.6,color='.53',alpha=.73)
    med=np.sort(peaks,axis=1)[:,15];ax.plot(range(4),med,'-s',ms=5,lw=1.7,color='black',label='Upper median of maxima');ax.set_xticks(range(4),['$W=1$','$W=2$','$W=3$','Hybrid']);ax.set_xlim(-.16,3.25);ax.set_ylabel('Maximum reduced cost, levels 12-35');ax.legend(loc='upper right');ax.text(.97,.81,'30 paired starts; 30/30 improve from $W=2$ to $W=3$\nHybrid: 720/720 deep; 1058/1080 full run',transform=ax.transAxes,ha='right',va='top',fontsize=8,bbox={'facecolor':'white','edgecolor':'.75','pad':4});save(fig,'fig6_lookahead')
def fig7():
    d=load('coupled/nested_lower_cert.json');bs=int(d['B_isole_encadrement'][0])/10**80;bp=int(d['B_reouverture_necessaire_encadrement'][0])/10**80;s=math.radians(float(d['theta_depart_degres']));c=angle((13,2));v=angle((11,2));fig,ax=plt.subplots(figsize=(6.4,3.55),layout='constrained');X=np.linspace(0,bp,100);sdeg=math.degrees(s);cd=math.degrees(c);vd=math.degrees(v)
    for j in range(-32,33):ax.plot(X,np.degrees(s+j*math.sqrt(3)*X/12800),color='.77',lw=.45,zorder=1)
    for j,l in [(9,'$j=9$'),(32,'$j=32$')]:ax.plot(X,np.degrees(s+j*math.sqrt(3)*X/12800),color='.1',lw=1.65 if j==9 else 1.15,ls='-' if j==9 else '--',label=l,zorder=2)
    ax.axhline(cd,color='.15',ls='--',lw=.9);ax.axhline(vd,color='.15',ls=':',lw=.9);ax.text(.25,cd+.05,'$13/2$ contact',fontsize=8);ax.text(.25,vd+.06,'$11/2$ next component',fontsize=8)
    lower=np.array([9*bs/j for j in range(10,33)]);ax.scatter(lower,[cd]*len(lower),marker='x',s=16,color='.2',zorder=4,label='23 excluded contacts');ax.scatter([bs,bp],[cd,vd],s=35,marker='o',edgecolor='black',facecolor='black',zorder=5);ax.annotate('$B_*$',(bs,cd),(bs-2,cd-.38),arrowprops={'arrowstyle':'->','lw':.7},fontsize=9);ax.annotate('$B_+$',(bp,vd),(bp-2.6,vd+.25),arrowprops={'arrowstyle':'->','lw':.7},fontsize=9)
    ax.set(xlim=(0,bp+.5),ylim=(sdeg-1.6,vd+.6),xlabel='Reduced budget $B$',ylabel='First pointing angle (degrees)');ax.legend(loc='lower left',ncol=1,fontsize=7.5);ins=ax.inset_axes([.45,.07,.50,.23]);ins.set_xlim(bs-.045,bp+.055);ins.set_ylim(-.14,.24);ins.set_yticks([]);ins.spines[['left','right','top']].set_visible(False);ins.spines['bottom'].set_position(('data',0));ins.axvspan(bs,bp,color='.9');ins.scatter([bs,bp],[0,0],s=27,color='black',zorder=3);ins.set_xticks([bs,bp],[r'$B_*\,=\,17.6483$',r'$B_+\,=\,17.9683$']);ins.tick_params(axis='x',labelsize=7,pad=2);ins.text((bs+bp)/2,.12,'Infeasible open interval',ha='center',fontsize=7.4);save(fig,'fig7_isolated')
if __name__=='__main__':
    for fn in (fig1,fig2,fig3,fig4,fig5,fig6,fig7):fn()
