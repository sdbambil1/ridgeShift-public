from pathlib import Path
import csv, json, hashlib
import mpmath as mp

ROOT = Path(__file__).resolve().parent
def read_matrix(path):
    with open(path, newline='') as f:
        return [[mp.mpf(x) for x in row] for row in csv.reader(f)]
def solve(dps):
    mp.mp.dps = dps
    X = read_matrix(ROOT/'scale_imbalance_X.csv')
    y = mp.matrix([r[0] for r in read_matrix(ROOT/'scale_imbalance_y.csv')])
    n,p = len(X), len(X[0]); A=mp.matrix(X); G=A.T*A + mp.mpf('1e-12')*mp.eye(p); b=A.T*y
    beta=mp.lu_solve(G,b)
    return [mp.nstr(v, dps) for v in beta]
r80, r110 = solve(80), solve(110)
rel=max(abs(mp.mpf(a)-mp.mpf(b)) for a,b in zip(r80,r110))/max(abs(mp.mpf(a)) for a in r110)
out={'reference':'independent mpmath Cholesky-equivalent normal-equation solve','digits':[80,110], 'relative_agreement':mp.nstr(rel,30), 'hex_inputs':'R %a serialization retained in *_X.hex and *_y.hex'}
(ROOT/'high_precision_results.json').write_text(json.dumps(out,indent=2)+'\n')
with open(ROOT/'sha256_manifest.txt','w') as f:
    for p in sorted(ROOT.iterdir()):
        if p.name != 'sha256_manifest.txt' and p.is_file():
            f.write(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n')
print(json.dumps(out))
