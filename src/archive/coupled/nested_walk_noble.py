"""Teste par encadrements si la prolongation purement noble du préfixe à a3 est dans I36."""
import json
from fractions import Fraction
from pathlib import Path
import nested_verify as audit
from nested_verify import v1, Angle, UNITY, common_prefix

def run(src):
    rows=json.loads(Path(src).read_text())['starts']
    hit=[]; excluded=[]
    phi=(UNITY+v1.root(5)).over(2)
    for row in rows:
        start=Fraction(row['start_deg']); n=0
        for j in row['signed_probes']:
            n=2*n+j
        prefix=common_prefix(start,36,n)
        value=phi
        for digit in reversed(prefix[:4]):
            value=v1.integer(digit)+UNITY.div(value)
        lo=Angle(start,Fraction(n+32,32<<36)).slope
        hi=Angle(start,Fraction(n-32,32<<36)).slope
        if lo.hi < value.lo and value.hi < hi.lo:
            hit.append(row['start_index'])
        else:
            assert value.hi<lo.lo or hi.hi<value.lo
            excluded.append(row['start_index'])
    return {'contient_la_prolongation_noble':[len(hit),hit],'exclut_la_prolongation_noble':[len(excluded),excluded]}
if __name__=='__main__':
    audit.set_contact((13,2),Fraction(9,64))
    print(json.dumps({f:run(f) for f in ['nested_walk_pure_W3.json','nested_walk_pure_W4.json']},indent=2))
