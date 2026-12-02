#!/usr/bin/env python3
"""Fetch numbered main-belt asteroids (class MBA, 2.0 <= a <= 3.5 AU) from the
JPL Small-Body Database query API, cache them to data/mba_jpl.csv and verify
integrity (row count, ranges, SHA-256 manifest).

Usage:  python3 fetch_data.py [--force]
Only the Python standard library is used for the download.
"""
import csv, hashlib, json, os, sys, time, urllib.parse, urllib.request

API = "https://ssd-api.jpl.nasa.gov/sbdb_query.api"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
CSV = os.path.join(DATA, "mba_jpl.csv")
MANIFEST = os.path.join(DATA, "mba_jpl.manifest.json")
FIELDS = ["pdes", "a", "e", "i", "H"]
A_MIN, A_MAX = 2.0, 3.5


def query():
    params = {
        "fields": ",".join(FIELDS),
        "sb-kind": "a",
        "sb-ns": "n",            # numbered objects only
        "sb-class": "MBA",
        "sb-cdata": json.dumps({"AND": [f"a|RG|{A_MIN}|{A_MAX}"]}),
        "full-prec": "true",
    }
    url = API + "?" + urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "kirkwood-farey-test/1.0"})
            with urllib.request.urlopen(req, timeout=600) as r:
                return json.load(r), url
        except Exception as exc:  # network hiccup: back off and retry
            print(f"[fetch] attempt {attempt+1} failed: {exc}", file=sys.stderr)
            time.sleep(5 * 2 ** attempt)
    sys.exit("[fetch] JPL SBDB unreachable")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify():
    n, bad = 0, 0
    with open(CSV) as f:
        rd = csv.DictReader(f)
        assert rd.fieldnames == FIELDS, rd.fieldnames
        for row in rd:
            n += 1
            try:
                a, e, i = float(row["a"]), float(row["e"]), float(row["i"])
                if not (A_MIN <= a <= A_MAX and 0 <= e < 1 and 0 <= i < 180):
                    bad += 1
            except ValueError:
                bad += 1
    man = json.load(open(MANIFEST)) if os.path.exists(MANIFEST) else {}
    digest = sha256(CSV)
    ok = (n >= 50_000 and bad == 0 and man.get("sha256") in (None, digest)
          and man.get("rows") in (None, n))
    print(f"[verify] rows={n} invalid={bad} sha256={digest[:16]}… -> {'OK' if ok else 'FAIL'}")
    return ok, n, digest


def main():
    os.makedirs(DATA, exist_ok=True)
    if os.path.exists(CSV) and "--force" not in sys.argv:
        ok, _, _ = verify()
        if ok:
            return
        print("[fetch] cache invalid, re-downloading")
    js, url = query()
    assert js["fields"] == FIELDS, js["fields"]
    rows = js["data"]
    with open(CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(FIELDS)
        w.writerows(rows)
    man = {"source": url, "signature": js.get("signature"), "count_api": js.get("count"),
           "rows": len(rows), "sha256": sha256(CSV),
           "retrieved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    json.dump(man, open(MANIFEST, "w"), indent=2)
    print(f"[fetch] wrote {len(rows)} objects to {CSV}")
    ok, _, _ = verify()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
