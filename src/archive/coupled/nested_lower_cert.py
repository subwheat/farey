#!/usr/bin/env python3
"""Certificat de borne inférieure pour le laser emboîté, K=65.

Dépend de controle_intervalles_v3.py et farey_note_v1_audit.py.
Les angles sont encadrés par des rationnels aux arrondis extérieurs. Chaque
complexe induit est déterminé sur les paires entières de la triangulation.
"""
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path
import controle_intervalles_v3 as iv

v1 = iv.v1
PI, _ = v1.constants()


def scaled(value, rational):
    f = Fraction(rational)
    if f >= 0:
        return value.scale(f.numerator).over(f.denominator)
    return v1.integer(0) - scaled(value, -f)


def degree(value):
    return scaled(PI, Fraction(value) / 180)


@lru_cache(maxsize=None)
def angle(vertex):
    return iv.angular_distance(vertex, v1.integer(0))


def separate(a, b):
    if a.hi < b.lo:
        return -1
    if a.lo > b.hi:
        return 1
    raise ArithmeticError('Ordre ambigu')


class Mesh:
    def __init__(self, t):
        cap = 200 << t
        root = ((1, 0), (2, 1))
        stack = [root]
        vertices = set(root)
        faces = []
        edges = {root}
        while stack:
            a, b = stack.pop()
            m = v1.add(a, b)
            if v1.norm(m) > cap:
                continue
            vertices.add(m)
            faces.append((a, m, b))
            edges.update(((a,m),(m,b)))
            stack.extend(((a,m),(m,b)))
        self.vertices = sorted(vertices, key=lambda v: angle(v).lo)
        self.angles = [angle(v) for v in self.vertices]
        assert all(a.hi < b.lo for a,b in zip(self.angles, self.angles[1:]))
        self.keys = [a.lo for a in self.angles]
        index = {v:i for i,v in enumerate(self.vertices)}
        self.edges = [(index[a],index[b]) for a,b in edges]
        self.faces = [tuple(index[v] for v in f) for f in faces]

    def position(self, x):
        """Nombre de sommets strictement en-dessous de x, ordre certifié."""
        i = bisect_right(self.keys, x.lo)
        if i > 0:
            assert separate(self.angles[i-1], x) < 0
        if i < len(self.keys):
            assert separate(x, self.angles[i]) < 0
        return i

    @lru_cache(maxsize=None)
    def components(self, left, right):
        """Engendre le complexe fermé sur les indices [left,right)."""
        vertices = max(right - left, 0)
        edges = sum(left <= a and b < right for a,b in self.edges)
        faces = [f for f in self.faces if left <= f[0] and f[2] < right]
        assert vertices - edges + len(faces) == bool(vertices)
        by_edge = defaultdict(list)
        for i,(a,m,b) in enumerate(faces):
            for e in ((a,m),(m,b),(a,b)):
                by_edge[e].append(i)
        unseen = set(range(len(faces)))
        out = []
        while unseen:
            queue = [unseen.pop()]
            for i in queue:
                a,m,b = faces[i]
                for e in ((a,m),(m,b),(a,b)):
                    for j in by_edge[e]:
                        if j in unseen:
                            unseen.remove(j)
                            queue.append(j)
            # Le demi-faisceau gauche est fermé au centre, de même à droite.
            low = min(faces[i][2] for i in queue)
            high = max(faces[i][0] for i in queue)
            out.append((low, high, len(queue)))
        return (vertices,edges,len(faces)),sorted(out)

    def crosses(self, center, radius):
        _, groups = self.components(self.position(center-radius), self.position(center+radius))
        mid = self.position(center)
        return any(lo < mid <= hi for lo,hi,_ in groups)


def accessible(start, h0, meshes):
    last = {0}
    counts = []
    for t,mesh in enumerate(meshes,1):
        candidates = {2*n+j for n in last for j in range(-32,33)}
        acceptable = set()
        for n in candidates:
            center = start + scaled(h0,Fraction(n,32 << t))
            if mesh.crosses(center,h0.over(1<<t)):
                acceptable.add(n)
        counts.append(dict(level=t, tested=len(candidates), viable=len(acceptable)))
        last = acceptable
        if not last:
            break
    return counts


def enclosure(x):
    return [str(x.lo),str(x.hi)]


def run():
    starts=json.loads(Path('controle_laser_apparie_v3.json').read_text())['departs_degres']
    axis=degree(starts[19])
    cusp=(13,2)
    adjacent=(11,2)
    delta=angle(cusp)-axis
    # H est la demi-largeur initiale réelle, B=200 H/sqrt(3).
    h_star=scaled(delta,Fraction(64,9))
    h_regular=(angle(adjacent)-axis).scale(2)
    b_star=h_star.scale(200).div(iv.S3)
    meshes=[Mesh(t) for t in range(1,4)]
    mesh=meshes[0]
    left=mesh.position(axis-h_regular)
    right=mesh.position(axis+h_regular)
    (vertices,edges,faces),groups=mesh.components(left,right)
    cut_pairs=[(mesh.vertices[l],mesh.vertices[r]) for l,r,_ in groups if l<=r]
    assert set(cut_pairs)=={((13,2),(13,2)),((11,2),(16,3))}
    # A H < h_regular le centre t=1 reste strictement à gauche de 11/2.
    # La seule possibilité est son égalité à 13/2. Elle exige H=64 delta/j.
    assert separate(scaled(delta,Fraction(64,8)),h_regular)>0
    assert separate(scaled(delta,Fraction(64,9)),h_regular)<0
    exclusions=[]
    for j in range(10,33):
        h=scaled(delta,Fraction(64,j))
        levels=accessible(degree(starts[6]), h, meshes)
        assert levels[-1]['viable']==0
        exclusions.append(dict(j=j, start=7, levels=levels))
    # Le complexe réellement éclairé au point isolé admet min=max=13/2.
    low=mesh.position(angle(cusp)-h_star.over(2))
    high=mesh.position(angle(cusp)+h_star.over(2))
    triple,g=mesh.components(low,high)
    ci=mesh.vertices.index(cusp)
    assert any(l<=ci<=r for l,r,_ in g)
    certificate=dict(
        B_unite='M h / sqrt(3), h en radians', K=65, depart_limitant=20,
        theta_depart_degres=starts[19],
        B_isole_formule='12800*(theta(13/2)-theta20)/(9*sqrt(3))',
        denominateur_encadrements=str(v1.S), B_isole_encadrement=enclosure(b_star),
        B_reouverture_necessaire_encadrement=enclosure(h_regular.scale(200).div(iv.S3)),
        enveloppe_initiale=dict(V=vertices,E=edges,F=faces,
                                composantes=[dict(F=n, debut=mesh.vertices[l], fin=mesh.vertices[r]) for l,r,n in groups]),
        exclusions_des_budgets_inferieurs=exclusions,
        faisceau_critique=dict(V=triple[0],E=triple[1],F=triple[2],
                               composantes=[dict(F=n,debut=mesh.vertices[l],fin=mesh.vertices[r]) for l,r,n in g]),
    )
    Path('nested_lower_cert.json').write_text(json.dumps(certificate,indent=1,ensure_ascii=False)+'\n')
    print(json.dumps(certificate,ensure_ascii=False))

if __name__=='__main__':
    run()
