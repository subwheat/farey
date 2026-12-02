/*
 * Vérification indépendante d'un bloc visible de la suite de Farey.
 * Pour chaque q de 1 à Q, tester tous les numérateurs possibles sans
 * descente de Stern-Brocot ni formule de voisin. Les bornes s'expriment
 * en unités de 2^-96. Une éventuelle égalité rationnelle se tranche
 * par son numérateur et son dénominateur exacts.
 */
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U128 = unsigned __int128;
using U64 = std::uint64_t;
constexpr unsigned SHIFT = 96;
constexpr U128 UNIT = U128{1} << SHIFT;

U128 parse_integer(const std::string &s) {
    U128 value = 0;
    for (const char ch : s) {
        if (ch < '0' || ch > '9') {
            throw std::runtime_error("Entier non positif ou illisible");
        }
        value = 10*value + static_cast<unsigned>(ch-'0');
    }
    return value;
}

struct Point {
    U64 p;
    U64 q;
};

struct Bound {
    U128 lo, hi, numerator, denominator;

    void read() {
        std::string a,b,c,d;
        std::cin >> a >> b >> c >> d;
        lo = parse_integer(a); hi = parse_integer(b);
        numerator = parse_integer(c); denominator = parse_integer(d);
        if (!(lo <= hi && hi <= UNIT && hi-lo <= 1)) {
            throw std::runtime_error("Encadrement hors domaine");
        }
    }

    int compare(const Point &v) const {
        // Signe de p/q - borne.
        U128 value = U128{v.p}*UNIT;
        if (value < lo*v.q) return -1;
        if (value > hi*v.q) return 1;
        if (denominator != 0) {
            U128 lhs = v.p*denominator, rhs = numerator*v.q;
            return (lhs > rhs) - (lhs < rhs);
        }
        // Bornes dyadiques strictes lorsque le point est irrationnel.
        if (value == lo*v.q) return -1;
        if (value == hi*v.q) return 1;
        throw std::runtime_error("Séparation insuffisante");
    }
};

int main() {
    U64 qmax;
    while (std::cin >> qmax) {
        if (qmax > (U64{1} << 25)) {
            throw std::runtime_error("Ordre au-delà du domaine vérifié");
        }
        Bound left,mid,right;
        left.read(); mid.read(); right.read();
        std::vector<Point> visible;
        for (U64 q = 1; q <= qmax; ++q) {
            U64 first = static_cast<U64>((left.lo*q + UNIT-1) >> SHIFT);
            U64 last = static_cast<U64>(right.hi*q >> SHIFT);
            for (U64 p = first; p <= last; ++p) {
                Point v{p,q};
                if (std::gcd(p,q)==1 && left.compare(v)>=0 && right.compare(v)<=0)
                    visible.push_back(v);
            }
        }
        std::sort(visible.begin(),visible.end(),[](Point a, Point b) {
            return a.p*b.q < b.p*a.q;
        });
        unsigned edges=0;
        bool left_face=false, right_face=false;
        for (std::size_t i=1; i<visible.size(); ++i) {
            Point a=visible[i-1], b=visible[i];
            if (b.p*a.q != a.p*b.q+1 || a.q+b.q<=qmax) {
                throw std::runtime_error("Trou dans la suite ordonnée");
            }
            ++edges;
            if (mid.compare(b)<=0) left_face=true;
            if (mid.compare(a)>=0) right_face=true;
        }
        if (visible.size()-edges != unsigned(!visible.empty())) {
            throw std::runtime_error("Euler");
        }
        std::cout << visible.size() << ' ' << edges << ' ' << (left_face&&right_face) << '\n';
    }
}
