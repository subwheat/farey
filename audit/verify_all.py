#!/usr/bin/env python3
"""Finite certificates and replay in disposable workspaces. Not a proof assistant."""
from pathlib import Path
import argparse,hashlib,json,os,shutil,subprocess,sys,tempfile,time
from concurrent.futures import ThreadPoolExecutor,as_completed
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'; OUT=ROOT/'audit'/'out'
GROUPS=('static','line','lamp','laser','fixed','coupled')
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def equal(a,b,what):
    if a!=b:raise AssertionError(f'Different result: {what}')
def check_hashes():
    seen=set()
    for line in (DATA/'SHA256SUMS.txt').read_text().splitlines():
        digest,name=line.split('  ',1);p=DATA/name
        assert p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==digest,name
        seen.add(name)
    assert seen=={p.relative_to(DATA).as_posix() for p in DATA.rglob('*') if p.is_file() and p.name!='SHA256SUMS.txt'}
    print(f'PASS SHA-256 ({len(seen)} data files)',flush=True)
def stage(group,d):
    for folder in (ROOT/'src'/'archive'/group,DATA/group):
        for p in folder.iterdir():
            if p.is_file():shutil.copy2(p,d/p.name)
    if group in ('fixed','coupled'):shutil.copy2(DATA/'laser'/'controle_laser_apparie_v3.json',d/'controle_laser_apparie_v3.json')
def run_group(group,full=False,compiled=True):
    started=time.perf_counter();records=[]
    with tempfile.TemporaryDirectory(prefix=f'farey-{group}-') as tmp:
        d=Path(tmp);stage(group,d)
        def run(label,argv,outputs=(),compare=None):
            t=time.perf_counter();env=dict(os.environ,PYTHONHASHSEED='0',PYTHONUNBUFFERED='1');env.pop('PYTHONOPTIMIZE',None)
            cmd=[sys.executable,'-c',argv] if isinstance(argv,str) else [sys.executable,*argv]
            p=subprocess.run(cmd,cwd=d,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            log=OUT/f'{group}-{label}.log';log.write_text(p.stdout,encoding='utf-8')
            if p.returncode:raise RuntimeError(f'{group}/{label}: {p.stdout[-2000:]}')
            for name in outputs:equal(read(d/name),read(DATA/group/name),name)
            if compare:compare(p.stdout)
            records.append(dict(check=label,seconds=round(time.perf_counter()-t,3),status='PASS',log=log.name));print(f'PASS {group}/{label} ({records[-1]["seconds"]:.2f} s)',flush=True)
        if group=='static':
            run('360-thresholds-36-triangulations',['farey_note_v1_audit.py','--detail'],compare=lambda s:equal(s,(DATA/group/'resultats_statiques.txt').read_text(),'static transcript'))
            run('lag-19',['certifier_8541.py'],compare=lambda s:equal('R8541' in s,True,'lag-19'))
            run('passive-baseline',['farey_wandering_lamp_v1.py','--walks','200','--steps','16','--json','replayed_passive.json'])
            a=read(d/'replayed_passive.json');b=read(DATA/group/'certificat_lamp_v1.json')
            for k in ('params','kappa_scan','alpha_scan','well_escape'):equal(a[k],b[k],k)
        elif group=='line':
            run('fixed-line-costs',['ligne1d_banc.py'],['ligne1d_banc.json'])
            run('guided',['ligne1d_pilotage.py'],['ligne1d_pilotage.json'])
            run('three-terrains',['v3_controle_terrain.py'],['v3_controle_terrain.json'])
            run('persistent',['v3_temoin_emboite.py'],['v3_temoin_emboite.json'])
            if compiled and shutil.which('g++'):run('independent-denominators',['v3_brut_denominateurs.py'],['v3_brut_denominateurs.json'])
            else:
                a=read(d/'v3_controle_terrain.json');b=read(d/'v3_brut_denominateurs.json');idx={(z['axe'],z['B'],v['t']):v['farey'] for z in a['series'] for v in z['niveaux']}
                for z in b['resultats']:equal({k:z[k] for k in ('V','E','ouvert')},idx[z['axe'],z['B'],z['t']],'archived denominator witness')
                records.append(dict(check='independent-denominators',status='ARCHIVE ONLY (g++ unavailable or disabled)'))
            if full:run('totient-sieve',['v3_densite.py','--verifier-crible'])
        elif group=='lamp':
            run('local-simulation',['farey_active_lamp_v2.py','--walks','150','--steps','22','--probes','7','--json','replayed_local.json'])
            a=read(d/'replayed_local.json');b=read(DATA/group/'certificat_active_lamp_v2.json')
            for k in ('policies','random_probes_control','fan_trap_diagnostic'):equal(a[k],b[k],k)
            run('1050-prefixes',['controle_prefixes_active_v2.py'],['resultats_controle_prefixes_v2.json'])
            run('freeze',"""import json
from pathlib import Path
from controle_gel_active_v2 import simulate
w=json.loads(Path('intermediaire_fenetres_active_v2.json').read_text());a=json.loads(Path('resultats_gel_active_v2.json').read_text());keys=['passive','cross_and_F_over_deg'];res=simulate({k:w[k] for k in keys});assert res['results']=={k:a['results'][k] for k in keys};print('4800 future bits, 300 independent initial triangulations')""")
            if full:run('full-window-replay',['controle_prefixes_active_v2.py','--run-both'],['resultats_controle_prefixes_v2.json','intermediaire_fenetres_active_v2.json'])
        elif group=='laser':
            run('periodic-bands',['v3_bandes.py'],['v3_bandes.json'])
            run('block-and-matched-certificates',"""import json
from pathlib import Path
from controle_laser_apparie_v3 import check_blocks,tapes,summary
from controle_intervalles_v3 import verify_observations
x=json.loads(Path('controle_laser_apparie_v3.json').read_text());tail=json.loads(Path('audit_v3_observations.json').read_text())['tail'];assert check_blocks()==x['verifications'];assert tapes(30,36)[0]==x['departs_degres'];rows={k:v['trajectoires'] for k,v in x['modes'].items()};assert verify_observations(rows,tail)==x['verification_intervalles']
for k,vs in rows.items():
 for name,a,b in [('debut',0,12),('profond',12,36),('ensemble',0,36)]:assert summary([r['costs'][a:b] for r in vs])==x['modes'][k][name]
print('5400 costs; 7200 triangulations; 150 matched and 40 lamp prefixes; 1182 block comparisons')""")
            if full:
                run('matched-controller',['controle_laser_apparie_v3.py','--certifier','--json','controle_laser_apparie_v3.json'],['controle_laser_apparie_v3.json'])
                run('nine-budget-controller',['controle_budget_v3.py'],['balayage_budget_v3.json'])
                run('deep-lamp-controller',"""import json
from pathlib import Path
from farey_tail_and_laser_v3 import run_tail_depth_profile
obs=[];res=run_tail_depth_profile(n_walks=40,t_steps=38,observations=obs);assert obs==json.loads(Path('audit_v3_observations.json').read_text())['tail'];assert res==json.loads(Path('certificat_laser_v3.json').read_text())['tail_profile']""")
        elif group=='fixed':
            run('continuum',['controle_budget_universel.py'],['budget_universel.json'])
            run('28-initial-policy-thresholds',"""import json,math
from pathlib import Path
from fractions import Fraction
from budget_horizons_w36 import cost_interval,analyze_subset
for file in ['budget_horizons_w36.json','budget_horizons_grilles_denses.json']:
 d=json.loads(Path(file).read_text());starts=d['departs_deg_exacts']
 for K0,byw in d['resultats'].items():
  K=int(K0)
  for W,rec in byw.items():
   cs=[]
   for start,row in zip(starts,rec['trajectoires']):
    x=Fraction(start)/180;costs=[]
    for t,val in enumerate(row['couts_par_niveau']):
     c=cost_interval(x,t);assert math.isclose(c[0]/10**80,val,rel_tol=2e-14,abs_tol=1e-12);costs.append(c)
     if t<35:x+=Fraction(row['sondes_choisies_base_0'][t]-K//2,12*(K-1)*(1<<t))
    cs.append(costs)
   for name,t in [('T_entier',0),('apres_premier_choix',1),('bloc_t12_35',12)]:assert analyze_subset(cs,t)==rec[name],(K,W,name)
   print(K,W,'PASS',flush=True)""")
            run('held-post-pointing',['budget_36_points_pilotes.py'],['budget_36_points_pilotes.json'])
            run('recentered-post-pointing',"""import json
from pathlib import Path
from fractions import Fraction
from seuil_farey_postpointage import Axis,lower_three,verify_route,STEPS
from budget_36_points_pilotes import certified_brute
from seuil_farey_trajets import bisection
x=json.loads(Path('seuil_farey_postpointage.json').read_text());starts=list(map(Fraction,json.loads(Path('controle_laser_apparie_v3.json').read_text())['departs_degres']));(binding,threshold),levels=lower_three(Axis(starts[18]));assert json.loads(json.dumps(levels))==x['borne_inferieure']['calcul_minimax_des_trois_premiers_niveaux'] and list(binding)==x['borne_inferieure']['noeud'];assert bisection(threshold.lo,threshold.hi)==x['dichotomie'];hi=Fraction(x['dichotomie']['borne_faisable']);lo=Fraction(x['dichotomie']['borne_infeasible'])
for mode,paths in x['pilotage_en_horizon_glissant'].items():
 for i,(start,row) in enumerate(zip(starts,paths)):
  axis=Axis(start);r=row['sondes'];assert len(r)==36 and all(0<=j<65 for j in r);assert verify_route(axis,r,binding,threshold,i==18)==row['majorant_pic_sur_10e80']
  if mode=='W3':
   n=0
   for t,j in enumerate(r,1):
    n=2*n+STEPS[j];assert certified_brute(axis.degrees(t,n)/180,t,hi)
  else:assert r==x['pilotage_en_horizon_glissant']['W3'][i]['sondes']
assert not certified_brute(Axis(starts[18]).degrees(*binding)/180,binding[0],lo)
print('65/193/449 DP states; all four route sets; 1081 independent triangulations')""")
            if full:
                run('initial-grid-controller',['budget_horizons_w36.py','--grilles','9','3','5','7','17','--json','budget_horizons_w36.json'],['budget_horizons_w36.json'])
                run('dense-grid-controller',['budget_horizons_w36.py','--grilles','33','65','--json','budget_horizons_grilles_denses.json'],['budget_horizons_grilles_denses.json'])
                run('recentered-controller',['seuil_farey_postpointage.py'],['seuil_farey_postpointage.json'])
        elif group=='coupled':
            run('23-exclusions',['nested_lower_cert.py'],['nested_lower_cert.json'])
            run('isolated-routes',['nested_verify.py',*[f'nested_walk_pure_W{w}.json' for w in (3,4,5,6)],'--sortie','nested_verify_iso.json'],['nested_verify_iso.json'])
            run('next-feasible',['nested_verify.py','nested_walk_main_W4.json','--cusp','11','2','--coefficient','1/2','--sortie','nested_verify_regular.json'],['nested_verify_regular.json'])
            run('noble-continuations',"""import json
from fractions import Fraction
from pathlib import Path
from nested_walk_noble import run,audit
audit.set_contact((13,2),Fraction(9,64));x={f:run(f) for f in ['nested_walk_pure_W3.json','nested_walk_pure_W4.json']};assert x==json.loads(Path('nested_walk_noble.json').read_text());print(x)""")
            run('mixed-route',['nested_verify.py','nested_verify_autre_candidat.json','--sortie','nested_verify_autre_cf.json'],['nested_verify_autre_cf.json'])
            run('15p2',['nested_exemple_15_2.py'],['nested_exemple_15_2.json'])
            if full:
                run('coupled-controller',['nested_walk_pure.py'],[f'nested_walk_pure_W{w}.json' for w in (3,4,5,6)])
                run('mixed-route-search',['nested_verify_variante.py'],['nested_verify_autre_candidat.json'])
    return dict(group=group,seconds=round(time.perf_counter()-started,3),checks=records)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--group',choices=GROUPS,action='append');p.add_argument('--jobs',type=int,default=2);p.add_argument('--full',action='store_true');p.add_argument('--no-compiled',action='store_true');args=p.parse_args()
    if not __debug__:raise SystemExit('Assertions must be enabled')
    OUT.mkdir(exist_ok=True);start=time.perf_counter();check_hashes();report=dict(scope='Finite replay, not machine verification of analytic proofs',full_controller_replay=args.full,groups=[],failures=[])
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures={pool.submit(run_group,g,args.full,not args.no_compiled):g for g in args.group or GROUPS}
        for f in as_completed(futures):
            try:report['groups'].append(f.result())
            except Exception as e:report['failures'].append(dict(group=futures[f],error=str(e)));print('FAIL',futures[f],e,flush=True)
    if not args.group:
        try:
            from verify_tables import verify_tables
            report['table_checks']=verify_tables()
        except Exception as e:report['failures'].append(dict(group='tables',error=str(e)));print('FAIL tables',repr(e),flush=True)
    report['seconds']=round(time.perf_counter()-start,3);report['status']='FAIL' if report['failures'] else 'PASS';(OUT/'verification.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print(report['status'],report['seconds'],'s; see audit/out/verification.json',flush=True);return bool(report['failures'])
if __name__=='__main__':sys.exit(main())
