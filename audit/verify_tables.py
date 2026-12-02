#!/usr/bin/env python3
"""Bind replayed numeric records to the displayed manuscript rows.
This check is not a proof checker for the symbolic mathematics in the paper.
"""
from pathlib import Path
from collections import defaultdict
from itertools import groupby
from decimal import Decimal as D, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import json, math, re, sys
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
def read(p):return json.loads((DATA/p).read_text())
def num(x,n):return f'{x:.{n}f}'
def ceilstr(x,n):return f'{D(x).quantize(D(10)**-n,rounding=ROUND_CEILING):.{n}f}'
def floorstr(x,n):return f'{D(x).quantize(D(10)**-n,rounding=ROUND_FLOOR):.{n}f}'
def gm(d):return math.exp(sum(map(math.log,d))/len(d))
def compact(s):return re.sub(r'\s+','',str(s))
def verify_tables():
    s=(ROOT/'paper/main.tex').read_text(); text=compact(s); counts=defaultdict(int)
    def contains(tab,needle):
        assert compact(needle) in text, f'{tab}: manuscript mismatch: {needle}'
        counts[tab]+=1
    def row(tab,*cols):contains(tab,'&'.join(map(str,cols))+r'\\')
    # Static extrema from integer heights, not rounded non-reduced transcript.
    data=defaultdict(list)
    for line in (DATA/'static/resultats_statiques.txt').read_text().splitlines():
        m=re.match(r'(.*?) R(\d+) M=(\d+).* bit=(\d)',line)
        if m:
            name,k,M,b=m.groups();k,M,b=map(int,(k,M,b));data[name].append((k,M*math.pi/(6*math.sqrt(3)*2**(k-1)),b))
    assert len(data)==6 and all(len(v)==60 for v in data.values())
    for v in data.values():
        k,hi,_=max(v,key=lambda x:x[1]);lo=min(x[1] for x in v);bits=[x[2] for x in v];r=max([len(list(g)) for b,g in groupby(bits) if not b] or [0]);row('2',sum(bits),num(lo,5),num(hi,5),k,r)
    # Symbolic coefficients in a+b sqrt(D), and logarithmic phase frequencies.
    bands=read('laser/v3_bandes.json')['resultats']
    expected=[('Noble',r'$(1)$',5,['15/2','7/2'],['20','9'],r'$(15+7\sqrt5)/2$',r'$20+9\sqrt5$'),('Argent',r'$(2)$',2,['3','11/4'],['20','57/4'],r'$3+11\sqrt2/4$',r'$20+57\sqrt2/4$'),('Cristal',r'$(1,2)$',3,['3','2'],['45','26'],r'$3+2\sqrt3$',r'$45+26\sqrt3$'),('Bronze',r'$(3)$',13,['4','17/13'],['85/2','307/26'],r'$4+17\sqrt{13}/13$',r'$85/2+307\sqrt{13}/26$')]
    for key,p,d,lo,hi,a,b in expected:
        v=bands[key];assert (v['radicande'],v['liminf_coefs_a_b'],v['limsup_coefs_a_b'])==(d,lo,hi);row('3',p,a,b,num(100*v['taux_dyadiques_par_budget_normalise']['30'],2)+r'\%')
    line=read('line/v3_controle_terrain.json');persistent=read('line/v3_temoin_emboite.json');ps={(v['axe'],v['B']):v['ouverts'] for v in persistent['series']};ls={(v['axe'],v['B']):[v['synthese'][k]['ouverts'] for k in ('farey','uniforme_pas_1_sur_M','uniforme_effectif_apparie')]+[ps[(v['axe'],v['B'])]] for v in line['series']}
    for b in (2,10):
        rows=[v for (k,c),v in ls.items() if c==b];n=len(rows)*36;row('4',f'$b={b}$',*(f'{sum(v[i] for v in rows)}/{n}' for i in range(4)))
    for k in dict.fromkeys(k for k,b in ls):row('A1',*ls.get((k,2),['--']*4),*ls[(k,10)])
    row('A1','Total',*[sum(v[i] for (k,b),v in ls.items() if b==B) for B in (2,10) for i in range(4)])
    local=read('lamp/certificat_active_lamp_v2.json');pref=read('lamp/resultats_controle_prefixes_v2.json')['series'];labels=['Passive','Maximize $F$','Crossing only','Ratio only','Crossing then ratio','Minimize $F$','Combined, refreshed'];keys=list(pref)
    for label,key,v in zip(labels,keys,local['policies']+[local['random_probes_control']]):
        row('5a',label,round(v['open_rate']*3300),round(v['well_rate']*3300),num(v['mean_F'],2),num(v['mean_cf_len'],2))
        for p,k in [('5b','tous_rangs_hors_a0'),('5c','rangs_depuis_n3')]:
            v=pref[key][k];row(p,label,v['nombre'],v['egaux_a_1'],v['au_plus_2'],v['au_moins_5'],num(v['moyenne_geometrique'],3))
    tails=read('laser/audit_v3_observations.json')['tail'];assert sum(sum(v['bits']) for v in tails)==1477
    for a,b in [(1,5),(6,10),(11,15),(16,20),(1,23)]:
        vals=[x for v in tails for x in v['cf'][a:b+1]];row('6a','All (1--23)' if b==23 else f'{a}--{b}',len(vals),vals.count(1),vals.count(2),sum(x>=3 for x in vals),num(gm(vals),3))
    for v in read('laser/balayage_budget_v3.json')['budgets']:
        vals=[x for prefix in v['prefixes'] for x in prefix];assert (len(vals),vals.count(1),vals.count(2))==(v['chiffres_hors_a0'],v['uns'],v['deux']);assert math.isclose(gm(vals),v['G']);row('6b',v['m0'],num(v['budget_en_unites_sqrt3'],5),v['ouverts'],len(vals),vals.count(1),vals.count(2),num(gm(vals),3))
    matched=read('laser/controle_laser_apparie_v3.json')['modes']
    for label,key in zip(['Passive','$W=1$','$W=2$','$W=3$','Hybrid'],matched):
        v=matched[key];r=v['profond'];row('7a',label,*(num(r[k],2) for k in ('mediane_superieure','p95','mediane_superieure_maxima')),r['N_oui_30'],r['N_oui_40p5'],v['ensemble']['N_oui_40p5'])
        ds=[x for tr in v['trajectoires'] for x in tr['cf'][4:]];row('7b',label,num(sum(len(tr['cf'])-1 for tr in v['trajectoires'])/30,3),len(ds),ds.count(1),ds.count(2),num(gm(ds),3))
    fixed=read('fixed/budget_36_points_pilotes.json');rec=read('fixed/seuil_farey_postpointage.json');lower=read('coupled/nested_lower_cert.json');Q=10**80
    dp=rec['borne_inferieure']['calcul_minimax_des_trois_premiers_niveaux']
    for v in dp:
        l,h=map(int,v['intervalle_entier_sur_10e80']);row('8',v['t'],v['nombre_etats'],num(l/Q,6))
        with localcontext() as ctx:
            ctx.prec=100;row('A3d',v['t'],v['nombre_etats'],v['noeud'][0],v['noeud'][1]//2,'$['+floorstr(D(l)/Q,12)+r',\,'+ceilstr(D(h)/Q,12)+']$')
    for label,mob,wh,x in [('Held candidate','nominal','3',fixed['seuil']['maximum_reduit']),('Recenter within forecast','nominal','3--6',int(dp[-1]['intervalle_entier_sur_10e80'][0])/Q),('Recenter within forecast','coupled','4--6',int(lower['B_isole_encadrement'][0])/Q),('Fixed noble, same clock','none','--',fixed['comparaison_noble_memes_36']['maximum']),('Fixed noble, asymptotic ceiling','none','--',bands['Noble']['limsup'])]:row('8',label,mob,wh,num(x,6))
    for name in ['budget_horizons_w36.json','budget_horizons_grilles_denses.json']:
        for K,byw in read('fixed/'+name)['resultats'].items():row('A3a',K,*(num(byw[str(w)]['T_entier']['maximum_reduit'],2) for w in range(3,7)))
    # Reconstruct the continuum initial cells using the exact same public oracle.
    sys.path.insert(0,str(ROOT/'src/archive/fixed'))
    import controle_budget_universel as cert
    # Recompute the continuous and sampled ejection products using 80-decimal
    # outward intervals, including the two complete-quotient corrections.
    iv=cert.iv; v1=cert.v1; pi,e=v1.constants(); S=v1.S
    tr=v1.tan_interval((pi*e).over(36)); x=iv.slope(tr); v,u,a=(12385,3034),(94504,23151),59
    w=tuple(b+(a+2)*c for b,c in zip(v,u)); assert v1.norm(w)==27202084961061
    d=iv.angular_distance(v,tr); h=pi.over(6<<29); rho=h.div(d)
    rr=v1.integer(v[1]).over(u[1]); tau=(v1.integer(v[0])-x.scale(v[1])).div(x.scale(u[1])-v1.integer(u[0])) if (x.scale(u[1])-v1.integer(u[0])).lo>0 else (x.scale(v[1])-v1.integer(v[0])).div(v1.integer(u[0])-x.scale(u[1]))
    A0=v1.integer((a+2)**2*u[1]).over(v[1]); A1=(v1.integer(a+2)+rr)*(v1.integer(a+2)+rr).div(rr)*tau.div(tau+rr); A2=d.scale(v1.norm(w)).div(iv.S3)
    def rnd(q,n):
        k=10**n; lo=(2*q.lo*k+S)//(2*S); hi=(2*q.hi*k+S)//(2*S);assert lo==hi
        return f'{lo//k}.{lo%k:0{n}d}'
    for q in (A0,A1,A2):row('2-ejection',rnd(q,6),rnd(q*rho,6))
    assert rnd((A2-A0).div(A2).scale(100),4)=='0.2094'
    cuts=cert.split(Fraction(15),Fraction(45),200)
    def lab(v):return '$'+('/'.join(map(str,v)) if isinstance(v,(list,tuple)) else v+r'^\circ')+'$'
    for i,((l,ll),(r,rr)) in enumerate(zip(cuts,cuts[1:]),1):
        a,b=cert.bracket(200,(l+r).over(2));q=max((cert.iv.angular_distance(u,x).scale(200).div(cert.iv.S3) for u,x in ((a,r),(b,l))),key=lambda v:v.hi)
        row('A3b',i,lab(ll),lab(rr),lab(a),lab(b),cert.enclosure(q,12)[1])
    tubes=read('fixed/budget_universel.json')['cibles_par_K']['7']
    for v in tubes:
        w=max(v['niveaux'],key=lambda x:D(x['coût_pire_encadrement'][1]));row('A3c',v['cible_en_degrés'],w['niveau'],sum(x['cellules'] for x in v['niveaux']),w['coût_pire_encadrement'][1])
    for t,rs in enumerate(zip(*(v['niveaux'] for v in tubes)),1):row('A3c',t,*(x for v in rs for x in (v['cellules'],ceilstr(v['coût_pire_encadrement'][1],6))))
    bis=fixed['seuil']['dichotomie'];contains('A3d','['+floorstr(bis['borne_fermee_non_suffisante'],15)+r',\;'+ceilstr(bis['borne_suffisante'],15)+']')
    for i,v in enumerate(lower['enveloppe_initiale']['composantes'],1):row('A3e',i,v['F'],lab(v['debut']),lab(v['fin']))
    for v in lower['exclusions_des_budgets_inferieurs']:
        vals=[x for r in v['levels'] for x in (r['tested'],r['viable'])];row('A3f',v['j'],*vals,*(['--']*(6-len(vals))))
    chars='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+/-';enc=lambda a,signed=False:''.join(chars[j+32 if signed else j] for j in a)
    starts=fixed['departs_deg_exacts'];r=rec['pilotage_en_horizon_glissant']['W3']
    for i,(v,w,start) in enumerate(zip(fixed['trajectoires'],r,starts),1):row('A3g',i,start,enc(v['sondes_base_zero']),enc(w['sondes']))
    # Order of the coupled columns in the manuscript: W4, W5/6 (same), W3, next budget, as indicated by headings.
    # The actual row has three words: W4--6, W3, B_plus.
    a,b,c=[read('coupled/'+f)['starts'] for f in ('nested_walk_pure_W4.json','nested_walk_pure_W3.json','nested_walk_main_W4.json')]
    for i,(v,w,z) in enumerate(zip(a,b,c),1):row('A3h',i,enc(v['signed_probes'],True),enc(w['signed_probes'],True),enc(z['signed_probes'],True))
    passive=read('static/certificat_lamp_v1.json')
    for key in ('kappa_scan','alpha_scan'):
        for r in passive[key]:row('A3i',num(r['param'],2),round(r['open_rate']*3200),round(r['well_rate']*3200),num(r['mean_V'],3),num(r['ac1_V'],3))
    # A2 is a scope ledger, not a results table; tie its counts to cohort cardinalities.
    assert line['etats_avec_Euler']+persistent['etats_avec_Euler']==1872
    assert sum(v['fenetres_controlees'] for v in pref.values())==1050
    assert sum(len(v['trajectoires'])*36 for v in matched.values())==5400
    assert len(tubes)*35==105 and sum(x['cellules'] for v in tubes for x in v['niveaux'])==466
    for n in ('360 certified integer thresholds','36 independent triangulations','468 distinct windows','1872 Euler checks','1050 terminal prefixes','5400 outward cost checks','7200 independent triangulations','105 full target tubes','466 cells','23 lower-budget exclusions'):contains('A2',n)
    # Additional route and finite-window witnesses stated outside the main rows.
    iso=read('coupled/nested_verify_iso.json')['horizons']; pfx=[v['prefixe_avec_a0'] for v in iso['W4']['comptages_par_depart']]; vals=[a for v in pfx for a in v[1:]];deep=[a for v in pfx for a in v[4:]]
    assert (len(vals),vals.count(1),vals.count(2),len(deep),deep.count(1))==(676,665,11,586,586)
    assert read('coupled/nested_walk_noble.json')['nested_walk_pure_W4.json']['exclut_la_prolongation_noble'][0]==21
    alt=read('coupled/nested_verify_autre_cf.json')['horizons']['horizon_libre'];assert alt['comptages_par_depart'][14]['prefixe_avec_a0'][16:18]==[2,3]
    altpath=read('coupled/nested_verify_autre_candidat.json')['starts'][14]['signed_probes'];contains('A3h-extra',enc(altpath,True));v=read('coupled/nested_exemple_15_2.json');assert v['ouvertures_et_controles_Euler']==36;contains('A3h-extra',enc(v['sondes_signees'],True))
    assert read('line/v3_brut_denominateurs.json')['denominateurs_testes']==164545914
    assert line['enumerations_Farey_independantes']==65
    assert max(Fraction(2*r['M'],r['D_apparie']) for v in line['series'] for r in v['niveaux'])==Fraction(1600,241)
    assert num(float(read('line/ligne1d_banc.json')['series'][0]['pic']),6)=='6.517148'
    contains('A1-extra','6.517148');contains('A1-extra','1600/241')
    gel=read('lamp/resultats_gel_active_v2.json')['results'];a=gel['cross_and_F_over_deg'];b=gel['passive'];assert (a['open_counts_by_t'][0:2],a['open_counts_next8'],a['open_counts_next8_bis'],a['open_and_open_all_first8_future'],b['open_counts_next8'],b['open_counts_next8_bis'])==([150,64],454,389,0,369,369)
    for mode in iso.values():assert (mode['ouvertures'],mode['controle_Euler'])==(1080,1080)
    assert sum(v['triangulations_avec_Euler'] for v in read('laser/controle_laser_apparie_v3.json')['verification_intervalles'].values())==7200
    assert len(lower['exclusions_des_budgets_inferieurs'])==23
    assert len(cuts)-1==20
    assert all(v['ouvertures']==1080 for v in read('coupled/nested_verify_regular.json')['horizons'].values())
    assert sum(len(v) for v in read('fixed/budget_horizons_w36.json')['resultats'].values())+sum(len(v) for v in read('fixed/budget_horizons_grilles_denses.json')['resultats'].values())==28
    print('PASS manuscript numerical rows:',dict(counts),flush=True);return dict(counts)
if __name__=='__main__':verify_tables()
