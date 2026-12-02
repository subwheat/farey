#!/usr/bin/env python3
"""Contrôles complémentaires, à placer à côté de farey_wandering_lamp_v1.py.

Ces calculs ne modifient ni le protocole v1 ni son JSON. Les intégrales sur
la position initiale sont des sommes finies, évaluées en double précision.
"""
import math
import random
from statistics import mean

from farey_wandering_lamp_v1 import analyze_beam, eisenstein_norm, reflect, theta_deg


def angles(m_max):
    """Angles de tous les sommets admissibles du secteur."""
    values = []
    for p in range(1, math.isqrt(4*m_max//3)+1):
        for q in range(p//2+1):
            if math.gcd(p,q)==1 and eisenstein_norm(p,q)<=m_max:
                values.append(theta_deg(p,q))
    return sorted(values)


def partition(low, high, moves):
    return sorted({low, high, *(v for v in moves if low < v < high)})


def marginals():
    # À t=1 et κ=1/2, S=U[15,45]+U[-7.5,7.5] appartient déjà au domaine.
    def sum_uniform_cdf(x):
        return sum(sign * max(0.,x-v)**2 for v,sign in
                   ((7.5,1),(22.5,-1),(37.5,-1),(52.5,1)))/900
    for name,low,high,cdf in [
        ("κ=0",15.,45.,lambda x:(x-15)/30),
        ("κ=0.5",7.5,52.5,sum_uniform_cdf),
        ("centre uniforme au niveau 1",7.5,52.5,lambda x:(x-7.5)/45),
    ]:
        cuts = partition(low, high, (a+d for a in angles(400) for d in (-7.5,0,7.5)))
        vals = []
        for a,b in zip(cuts,cuts[1:]):
            r = analyze_beam(400,(a+b)/2,7.5)
            vals.append((cdf(b)-cdf(a),r))
        print(name, {key:math.fsum(p*r[key] for p,r in vals)
                     for key in ("V","F","crossing")})


def disjoint_correlation():
    # Témoin à pas fixe ±30°, de t=0 à t=1, symétrie des signes, κ=2.
    # On ne retient que les faisceaux strictement disjoints après réflexion.
    src, dst = angles(200), angles(400)
    rows = []
    for sign in (-1,1):
        shift = sign*30.
        corners = [7.5-shift,52.5-shift]
        base = partition(15.,45.,corners+[a+d for a in src for d in (-15,15)])
        cuts = set(base)
        for left,right in zip(base,base[1:]):
            mid = (left+right)/2
            slope = 1 if 7.5<mid+shift<52.5 else -1
            offset = reflect(mid+shift,7.5,52.5)-slope*mid
            thresholds = [(v+d-offset)/slope for v in dst for d in (-7.5,7.5)]
            if slope==-1:
                thresholds.extend(((offset-22.5)/2,(offset+22.5)/2))
            cuts.update(v for v in thresholds if left<v<right)
        cuts = sorted(cuts)
        for left,right in zip(cuts,cuts[1:]):
            x = (left+right)/2
            y = reflect(x+shift,7.5,52.5)
            if abs(x-y)>22.5:
                first = sum(abs(v-x)<=15 for v in src)
                last = sum(abs(v-y)<=7.5 for v in dst)
                rows.append(((right-left)/60,first,last))
    mass = math.fsum(p for p,a,b in rows)
    x = math.fsum(p*a for p,a,b in rows)/mass
    y = math.fsum(p*b for p,a,b in rows)/mass
    cov = math.fsum(p*(a-x)*(b-y) for p,a,b in rows)
    vx = math.fsum(p*(a-x)**2 for p,a,b in rows)
    vy = math.fsum(p*(b-y)**2 for p,a,b in rows)
    print("P(faisceaux disjoints), corrélation conditionnelle :",mass,cov/math.sqrt(vx*vy))


def gaps_at_4(m):
    # Les voisins sont ku+w, u=(4,1), w=(1,0) ou (3,1).
    # N(ku+w)=13 k²+b k+c. On garde le plus grand k admissible.
    gaps = []
    for b,c in ((7,1),(19,7)):
        k = (math.isqrt(b*b+52*(m-c))-b)//26
        n = 13*k*k+b*k+c
        gaps.append(2*math.asin(math.sqrt(3)/(2*math.sqrt(13*n))))
    return gaps


def shadow_law():
    # Départ au cusp, un pas, tout le faisceau entre les deux voisins suivants.
    h0 = math.pi/12
    for t in (8,16,24,32):
        next_h = h0/2**(t+1)
        gaps = gaps_at_4(200*2**(t+1))
        out = {}
        for alpha in (.25,.5,.75,1.):
            sigma = .5*h0*2**(-alpha*t)
            out[alpha] = sum(min(1.,max(0.,(g-next_h)/sigma)) for g in gaps)/2
        print("t initial",t,out)


def exit_events():
    for kappa in (0,.25,.5,1.,1.5,2.,2.5,3.,5.):
        rng = random.Random(123)
        well_exits, faces = [], []
        for _ in range(200):
            center = theta_deg(4,1)
            first_exit = first_face = None
            for step in range(1,11):
                t = 8+step
                h = 15./2**t
                # Respecter la multiplication par h_prev dans la v1.
                center = reflect(center+kappa*(2*h)*rng.uniform(-1.,1.),h,60.-h)
                r = analyze_beam(200*2**t,center,h)
                if first_exit is None and r["V"]>=2:
                    first_exit = step
                if first_face is None and r["F"]>0:
                    first_face = step
            if first_exit is not None:
                well_exits.append(first_exit)
            if first_face is not None:
                faces.append(first_face)
        print("κ",kappa,"sorties de puits, premières faces, délais conditionnels :",
              len(well_exits),len(faces),mean(well_exits) if well_exits else None,
              mean(faces) if faces else None)


if __name__=="__main__":
    marginals()
    disjoint_correlation()
    shadow_law()
    exit_events()
